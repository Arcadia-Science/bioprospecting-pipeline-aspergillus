# Nextflow port — validation & AWS-handoff plan

Status as of this plan: the port is built and the **`local` profile is validated at
single-OG and (domain_only) 11-OG scale** — 11/11 OGs aggregated cleanly, triage +
figures + `outlier_summary.csv` produced, no partial-run sentinels. What remains is
(1) proving correctness vs Snakemake, (2) exercising the untested paths (full mode,
acquisition), and (3) the real work to make the **`awsbatch` profile actually runnable**
distributed. Phases 1–2 gate Phase 3; don't invest in Batch enablement until the outputs
are proven correct.

Owner legend: **[C]** = Claude (code + local runs), **[U]** = you (creds / AWS / git),
**[colleague]** = whoever runs it distributed.

---

## Phase 0 — Baseline (fresh clone: nothing to do here) [U]

`data/summaries/`, `data/figures/`, and `pipeline.lock` are gitignored, so a fresh clone has
no prior run to reconcile — **start at Phase 1**. (This phase only mattered for the original
owner, who had a working tree with a completed 11-OG run to identify.) Parity (Phase 1a) was
already established on the owner's machine — see its ✅ entry — but re-running it from a clean
clone is the right first confidence check anyway.

---

## Phase 1 — Correctness (local; must pass before Batch) [C]

### 1a. Snakemake ↔ Nextflow parity — the primary gate ✅ PASS (2026-07-14)
- [x] Snapshot Nextflow outputs (`/tmp/parity_nf`).
- [x] Independent Snakemake recompute — same 11 OGs + config (domain_only, foldseek_cath,
      supersplit), **fresh** run_id (`2026_07_paritysnk`) so it recomputes from scratch (a
      matching run_id would have read the Nextflow S3 artifacts and skipped).
- [x] Diffed all 8 summary CSVs on scientific columns (dropping `paths_written`, which
      embeds the run_id in S3 URIs). **Result: PARITY PASS** — every scientific column matches,
      incl. `domain_rf` `norm_rf` within the ~1% `-fast` tolerance.
- Confirms the Nextflow port produces byte-identical science to Snakemake for this config.
- ⚠️ **Post-dates this pass:** the `msa_complexity` per-OG step was added **after** 2026-07-14, so
  its per-OG parity is **not yet in this byte-diff set** (only the 8 summary CSVs above were diffed;
  `msa_complexity_index.csv` is a 9th to add). The per-OG task counts below (and in 1b) are likewise
  pre-`msa_complexity` — the real full-mode per-OG task count is now one step higher per OG.

### 1b. Full-mode run on the 11 OGs — exercise the untested steps ✅ DONE (2026-07-14)
- [x] Ran `--mode full` on the 11 (foldseek_cath + supersplit), run_id `2026_07_functest11_full`.
      **123 tasks, 0 failed, 2 h 50 m** wall-clock (~2.85× domain_only; OG0000220 O(N²) dominated).
- [x] All full-mode summaries present (`tm_run_summary`, `og_discordance_summary`,
      `properties_outlier_index`), 11/11 rows, no `.incomplete`. `AGGREGATE_DISCORDANCE` +
      TRIAGE + full-mode FIGURES all completed — the never-before-run paths work.
- [ ] (Optional) parity-diff the three full-mode summaries vs a Snakemake full run.

### 1c. Acquisition — verify wiring + idempotency WITHOUT initiating any download
⚠️ The acquire CLIs skip work whose artifact already exists (no `--force`), but a **live** run
can still download if any artifact is missing — and `acquire_structures --test` fetches up to 5
structures. So the smoke must be **download-free**:
- [x] **Wiring:** `nextflow run acquire.nf -profile local --samplesheet <sheet> -stub-run`
      (zero network — validates the structures→ted / pfam / cath DAG). ✓ done (4/4 tasks)
- [x] **Structures idempotency:** `python -m …steps.acquire.acquire_structures --dry-run
      --samplesheet <sheet>` — makes **NO** network calls; reports the per-proteome skip/download
      plan and exits non-zero (2) if a live run *would* download. ✓ done — **90/90 skip, 0 would
      download**.
- [ ] **TED/Pfam/CATH idempotency:** run each CLI with **no** `--force`/`--rebuild`; with
      artifacts present they short-circuit on existence (`ted` skips if `ted_lookup.pkl` exists,
      `pfam` if `Pfam-A.hmm` exists, `cath` if the local DB exists) → no download.
- **Hard rules for the smoke:** never pass `--force`, `--rebuild`, or `acquire_structures --test`.
- **Only** run a live `acquire.nf` (real downloads) when intentionally (re)acquiring for a **new**
  species set (a new NovelTree sample sheet with proteomes lacking `present_genes`).

---

## Phase 2 — Container (parallel with Phase 1) [C build / U push]

- [ ] `docker build -f pipeline_refactor/nextflow/Dockerfile -t aspergillus-bioutility:test .`
      must succeed (conda solve + `pip install` + the build-time sanity check that
      `mafft`/`hmmsearch`/`foldseek`/`iqtree` resolve and the package imports).
- [ ] Fix any pin/resolution failures (esp. the intentionally-unpinned `iqtree`).
- [ ] **[U]** Push to ECR: `AWS_ACCOUNT=… AWS_REGION=… build_and_push.sh v1`.
- **Acceptance:** `docker run … python -m aspergillus_bioutility.steps.run_step --help` works
      and the four external tools are on PATH inside the image.

---

## Phase 3 — Batch enablement (the real gap; needs Phase 1 green + Phase 2 image) [C code / U infra]

The `local` profile relies on a **shared filesystem** (per-OG tasks `chdir` to the repo to
find reference data; reduces read/write the real `data/` tree). On distributed EC2 each task
runs in a container on a different instance — so this must change:

- [ ] **3a. Reference-data staging.** Bake `ted_lookup.pkl` (55 MB) + pressed Pfam-A into
      the image (or stage from S3 to task scratch); CATH50 (1.9 GB) only for `foldseek_cath`.
- [ ] **3b. De-`chdir` the tasks for `awsbatch`.** Resolve reference paths as absolute/S3
      (not repo-relative), and flow summaries between the reduce stages via the S3 work dir +
      `stageAs` rather than `--project-root` chdir. Touches `run_step`/`aggregate_step`
      invocation, `TRIAGE`, and `FIGURES`.
- [ ] **3c. [U] Provision + wire the profile.** Fill `nextflow.config` `awsbatch`
      placeholders: `queue`, `container` (ECR URI), `aws.region`, and an S3 work dir
      (`-work-dir s3://…`). Stand up the Batch compute env/queue and the IAM task role
      (read `arcadia-noveltree` + structures bucket; write outputs). See README checklist.

---

## Phase 4 — Batch smoke + scale [C drives / U creds] [colleague]

- [ ] **4a.** 1–2 OG end-to-end on `-profile awsbatch` (validates container pull, S3
      work-dir staging, task-role creds, explicit `--run_id`).
- [ ] **4b.** Spot-interruption / `-resume` behaviour with the S3 work dir.
- [ ] **4c.** Memory sizing — validate `params.step_mem` against real member counts
      (OG0000220-class O(N²) steps, esp. `tm_scores` in full mode) so tasks don't OOM.
- [ ] **4d.** Scale test: the 473-OG corpus (`--orthogroups ogs.txt` or a chunk of `all`).

---

## Phase 5 — Handoff to colleague [C doc / U review]

- [ ] Runbook: exact `-profile awsbatch` command, required env/creds, how to set
      `run_id` / config / OG list, and the known caveats (reference staging, spot).
- [ ] Confirm the "different NovelTree output" recipe (README) works for their dataset.

---

## Recommended order of attack

1. **Phase 0** (5 min) → **Phase 1a parity** + **Phase 2 build** in parallel.
2. Phase 1b/1c once 1a is green.
3. Only then Phase 3 (Batch enablement) → Phase 4 → Phase 5.

Rationale: parity (1a) is cheap and catches correctness bugs before we spend effort making
it run distributed. The container build (2) is independent and unblocks everything AWS.
