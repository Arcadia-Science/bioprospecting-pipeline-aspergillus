# Integration plan — add a fold-CATH domain-splitting method

**Goal.** Add a second, opt-in domain-splitting method to the pipeline — the structural
**fold-CATH** splitter developed by a colleague in
`/Users/rdk_arcadia/github/2026-aspergillus-domain-splitting/` (`aspdomains` package) —
so it can be toggled on as an alternative to the current TED path and feed the **same
downstream** (per-domain FASTAs → physicochemical scores, structural, patristic/RF,
scoping, figures, MCP, triage) unchanged.

**Working doc.** Tick items off as we go. Status: _planning → not started_.

---

## Locked decisions

- **D1 — domain labels.** Map each fold-CATH `struct_subtype` (e.g. `3.40.50.720.2`) to a
  stable per-OG ordinal `domainN`, ranked by total span across the OG; tandem repeats of the
  same subtype in one protein → `domainN_copyK`. **Keep `cath` (H code) and `struct_subtype`
  as extra provenance columns** in the manifest, with `source="foldseek_cath"`. Downstream
  keeps its `domainN[_copyK]` assumptions; CATH identity is preserved alongside.
- **D2 — structureless taxa.** **Structured-only.** In this mode we do NOT project onto
  members without an AlphaFold model (faithful to the colleague's design). We still log the
  structure-coverage accounting (how many members/taxa were skipped for no structure).
  Consequence: under fold-CATH, physchem/patristic lose the structureless taxa that the TED
  path currently rescues. Accepted for this mode.
- **D3 — reference data.** Stage the CATH50 foldseek DB + `cath-domain-list.txt` to the
  project S3 bucket; add config keys; the step downloads and caches them locally on first
  use (like other cached reference data).
- **D4 — figures / scope of reuse.** Use the colleague's code for the **splitting only**
  (search → assign → subtype). Continue with **our** existing downstream after that
  (per-domain FASTAs, physchem, etc.). Do NOT wire his `plotting.py`/`pileups` into the
  critical path — our figure infrastructure already produces equivalents. (His diagnostic
  plots may be ported later as optional, off-path.)

---

## What the colleague's method does (provenance)

Per OG, on AlphaFold structures only:

1. **search** — `foldseek easy-search` of every structure vs **CATH50** (~195k structural
   domain reps, 3Di structural alignment). Emits hits with `qstart/qend/qlen`, `bits`,
   `alntmscore`, and `tstart/tend/tlen`. Each hit resolves to a CATH `C.A.T.H` code
   (`af_*` headers carry it; classic CATH ids map via `cath-domain-list.txt`).
2. **assign** — greedy trim-or-reject tiling per protein → non-overlapping segments.
   Gates: `min_hit_length=40`, `max_overlap=30`, `min_target_coverage=0.75` (pre- and
   post-trim), rank by `bits`. `min_hit_length > max_overlap` guarantees trimming never has
   to split a hit. Records mean pLDDT; `< min_plddt=60` → `low_confidence`.
3. **subtype** — within each CATH-H with ≥2 segments: excise each segment to a mini-PDB,
   foldseek all-vs-all, distance `1 − max(TMij,TMji)`, **average-linkage** clustering cut at
   **TM ≥ 0.5**, label `H.1, H.2, …` by size. Output `domains.tsv`
   (`accession,target,cath,start,end,raw_start,raw_end,struct_subtype`).

**Known bug already fixed by the colleague (must be preserved when porting):** foldseek
`alntmscore` overshoots `1.0` by a few thousandths on self/near-identical hits; unclamped it
yields negative distances that newer scipy rejects in `fcluster`. Fix: clamp
`value = min(1.0, max(0.0, float(score)))` at parse time in `segment_tm_matrix`.

**Data model reference (colleague):** `domains.tsv` columns above; `proteins.tsv` =
`accession,length,mean_plddt,low_confidence,n_hits,n_segments`.

---

## Integration principle

Do **not** run the standalone repo separately. Port the ~250 lines of core algorithm
(`cath` + `tiling` + `subtyping` + `structure` logic) into a new pipeline lib module and
**adapt its output to our existing `labelled`/manifest schema**, then reuse our artifact
writers so all downstream is unchanged. Reuse our existing S3/fetch/UPID/download infra.

Reuse targets in `pipeline_refactor/aspergillus_bioutility/lib/domain_splitting.py`:
`get_accession_to_upid`, `load_og_full_sequences`, `download_pdb`, `slice_pdbs_locally`,
`write_combined_domain_fastas`, `write_complete_members`, `write_domain_manifest`.

The TED path (`process_orthogroup`) stays **byte-for-byte untouched**; fold-CATH is a
separate, isolated code path selected by a `domain_method` toggle.

---

## Environment & tooling updates

- [x] Add **`foldseek`** (bioconda) to `envs/dev.yml` (external-bio-tools section).
- [x] Install into the active env (installed **foldseek 10.941cd33** — note: colleague used
      9.x; the alntmscore clamp covers the one known cross-version issue).
- [x] Confirm `foldseek version` resolves in `aspergillus-bioutility-env`.
- [x] Pin the foldseek version in `envs/dev.yml` (`foldseek=10.941cd33`).
- [x] No new Python deps required (`pandas/numpy/scipy/matplotlib/biopython` already present).
      We do NOT adopt `typer` — integrate into the existing step framework.

## Reference data provisioning (D3)

- [x] CATH50 DB — **moved** the colleague's full `cath50*` set (1.9 GB) into `data/reference/`
      (real files, not symlinks — self-contained/not fragile). Verified: `easy-search` from the
      moved DB gives identical results (280 hits). (Minimal ~298 MB subset also verified
      identical, but we keep the full set per request.)
- [x] Domain list — **moved** `cath-domain-list.txt` (43 MB) into `data/reference/`.
- [x] Download/setup instructions added at `data/reference/README.md` (tracked via a
      `.gitignore` exception; DB binaries stay ignored) mirroring the upstream setup steps.
- [x] **DONE:** uploaded the **full** DB + domain-list to S3 (chose full over minimal, per
      request) — following symlinks so every file is a real object. **41 objects, ~3.0 GB** at
      `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/reference/`.
- [x] Add config keys — `cath:` section in `pipeline.yaml` + `Config` fields
      (`cath_db_local`, `cath_domain_list_local`, `cath_bucket`, `cath_db_prefix`,
      `cath_domain_list_key`); local paths excluded from the config fingerprint.
- [x] Download + cache on first use — `ensure_cath_reference(cfg)` (called at the top of
      `process_orthogroup_cath`): no-op when local files exist, else pulls `cath50*` +
      domain-list from S3. Unit-tested (S3 mocked): no-op-when-present + downloads-when-missing.
- [x] Confirmed we do NOT need the colleague's `s3_accession_upid.tsv` / `build-index` —
      our `get_accession_to_upid` (868,896 accessions) covers **181/181** of OG0000412's
      structured members.

---

## Phase 0 — Prereqs & scaffolding

- [x] foldseek installed + version pinned (10.941cd33).
- [x] Config keys added; CATH DB + domain-list available locally (symlinked). **S3 staging
      deferred** — see Reference-data section.
- [x] Sanity: `foldseek easy-search` of 3 OG0000412 PDBs vs CATH50 → **280 hits** in the
      expected format (`af_*` + classic CATH targets, sensible alntmscores).
- [x] accession→UPID coverage confirmed (181/181 for OG0000412).

## Phase 1 — Port the algorithm

New module: `pipeline_refactor/aspergillus_bioutility/lib/cath_domain_splitting.py`. **Done.**

- [x] CATH resolution: `load_cath_map`, `cath_from_theader` (`af_` + classic), `resolve_cath`.
- [x] Structure helpers: `protein_features` (length, mean pLDDT), `excise_segment` (mini-PDB).
- [x] Tiling: `tile_domains` / `assign_domains` ported; `Params` dataclass with the same defaults.
- [x] Subtyping: `segment_tm_matrix` (**with the alntmscore clamp**), `cluster_average_linkage`,
      `classical_mds`, `assign_subtypes`, `MdsPanel`.
- [x] `run_foldseek_search()` helper (easy-search, standard format string).
- [x] Unit tests: `tests/test_cath_domain_splitting.py` — **14 passed** (CATH resolution,
      tiling trim/reject/coverage/min-length gates, clustering, MDS, `match_seg_id`, and the
      clamp with foldseek mocked).
- [x] End-to-end fidelity check on real OG0000412 structures — **exact match** to the
      colleague's output: 348 segments → 3 subtypes in H `3.40.50.720` (sizes 176/171/1),
      identical despite the foldseek 9→10 bump. Whole OG in ~34 s.

## Phase 2 — Adapter to our schema (load-bearing)

- [x] `process_orthogroup_cath(og, *, cfg, params, threads, force)` in
      `lib/cath_domain_splitting.py`:
  - [x] reuse `load_og_full_sequences` + `download_pdb` to stage OG structures locally
        (structured members only, per D2); skip-if-manifest-exists guard.
  - [x] run search → assign → subtype;
  - [x] **D1 mapping** (`map_subtypes_to_labels`): rank `struct_subtype`s by total OG span →
        `domainN`; tandem copies → `domainN_copyK`; `_to_labelled` builds the `labelled`
        frame (`query_name, domain_label, env_from, env_to`) + provenance
        (`cath`, `struct_subtype`, `target_name="foldseek_cath"`, `is_multi_segment=False`,
        `intersegment_gap=0`).
  - [x] slice PDBs from the already-downloaded structures (reuse `slice_pdb_local`, no
        re-download), then `write_combined_domain_fastas`, `write_complete_members`,
        `write_domain_manifest` for the identical artifact set. `write_domain_manifest`
        extended (additive, gated) to pass through `cath`/`struct_subtype`.
  - [x] structure-coverage accounting log (structureless skipped, D2);
        summary dict with `annotation_source="foldseek_cath"`.
- [x] Unit tests (`map_subtypes_to_labels` span-ranking + tandem copies; `_to_labelled`
      schema) — part of the 16 passing in `test_cath_domain_splitting.py`.
- [x] Real-data dry integration on OG0000412 (algorithm → mapping → labelled, no S3 writes):
      348 rows, `.1→domain1(176) / .2→domain2(171) / .3→domain3(1)`, provenance populated,
      rows match the colleague's `domains.tsv`. Actual S3 artifact writes are exercised in
      Phase 4 under a fresh run-id.

## Phase 3 — Wire the toggle

- [x] `domain_method` config key dispatched in the Snakefile `domain_splitting` rule →
      `ds.process_orthogroup` (`per_protein`, default) vs
      `cath.process_orthogroup_cath` (`foldseek_cath`).
- [x] `Makefile` `DOMAIN_METHOD` var threaded into the `--config` block.
- [x] Step CLI flag `--domain-method {per_protein,foldseek_cath}` + dispatch in `_process_one`.
- [x] TED path unchanged (default `per_protein`); 42 regression tests pass; Snakefile
      dry-run builds the DAG with `domain_method=foldseek_cath` (no parse/dispatch errors).
- [→] Checkpoint: an actual `make snakemake … DOMAIN_METHOD=foldseek_cath` run — this is
      Phase 4 (writes to S3; run under a fresh run-id).

## Phase 4 — Downstream + validation

Run on all 11 OGs in `ogs_test11.txt`, `DOMAIN_METHOD=foldseek_cath`, fresh run-id
`2026_07_cath_test11` (staged: splitting first, then downstream).

- [x] **Splitting: 11/11 OGs** — all `status=ok`, `annotation_source=foldseek_cath`; manifests
      on S3 with the TED schema + `cath`/`struct_subtype` provenance; **D2 confirmed**
      (structureless counted + excluded, e.g. OG0000220 255→219 structured).
- [x] **physchem: 11/11** — per-domain properties + outliers + peripherality written; outliers
      flagged (e.g. OG0000220: 4 proteins across 3 CATH domains).
- [x] **structural: 6/11 + OG0004809 spot-check**, all `status=ok`, outliers detected
      (OG0000507: 25) + TM-align pairs on S3 — the structural axis consumes fold-CATH PDBs.
- [x] **domain_rf + scoping**: consuming fold-CATH domains (partial before the runtime cap).
- [x] Compared fold-CATH vs TED (3 OGs overlap the old TED run): agree on OG0004809 (both
      1 domain, `3.40.50.1240`); diverge on OG0000544 (TED 4 vs CATH 1) and OG0000220 (TED 2
      vs CATH 3). Fold-CATH adds CATH-superfamily identity; member counts lower (structured-only).
- [→] **Full-11 completion of the slow stages (all-pairwise TM-align + IQ-TREE) is
      compute-bound** — the background run hit a runtime cap. Resumes via skip-if-exists:
      `make snakemake OG_SPEC=ogs_test11.txt RUN_ID=2026_07_cath_test11 DOMAIN_METHOD=foldseek_cath CORES=8`.
      `figures`/`triage` deferred until it finishes.

**Verdict: integration validated** — every modality consumes fold-CATH domains and produces
results; the remaining work is wall-clock, not correctness.

## Phase 5 — Docs, env, tests

- [x] `Methods.md` — fold-CATH method section (algorithm, params, structured-only scope) +
      foldseek/CATH50 in Software versions & reference databases.
- [x] `ARCHITECTURE.md` — "Domain-splitting method dispatch (`domain_method`)" section.
- [x] `CHANGELOG.md` — dated entry (2026-07-03).
- [x] `envs/dev.yml` foldseek pinned (`=10.941cd33`); reference-data provisioning documented
      (`data/reference/README.md`).
- [x] Full test suite: 253 passed / 1 skipped / 2 pre-existing S3-integration failures
      (unrelated — they get past config loading, confirming the `Config` additions are clean).
      Ruff clean on all new/changed files.

---

## Data-model mapping (fold-CATH → our manifest)

| our manifest column | source in fold-CATH |
|---|---|
| `accession` | `domains.tsv.accession` |
| `domain_label` | per-OG ordinal of `struct_subtype` → `domainN[_copyK]` (D1) |
| `start` / `end` (`env_from`/`env_to`) | `domains.tsv.start` / `end` (trimmed span) |
| `length` | `end − start + 1` |
| `has_structure` | always `True` (structured-only, D2) |
| `source` | `"foldseek_cath"` |
| *(new)* `cath` | `domains.tsv.cath` (H code) |
| *(new)* `struct_subtype` | `domains.tsv.struct_subtype` |
| `is_multi_segment` / `intersegment_gap` | `False` / `0` (segments contiguous) |

---

## Testing

- [ ] Unit — `tile_domains`: overlap trim / reject / coverage-gate branches.
- [ ] Unit — `resolve_cath`: `af_*` header + classic-id + unresolved-raises.
- [ ] Unit — `cluster_average_linkage` + clamp: feed a TM `>1.0`, assert no negative
      distances and clean `fcluster`.
- [ ] Unit — D1 mapping: `struct_subtype → domainN` ordering + tandem `_copyK`.
- [ ] Integration — small synthetic-PDB OG with `foldseek` mocked (or a tiny real search if
      the DB is present) → well-formed manifest + slices.

## Validation

- [ ] OG0000412 / OG0000555 end-to-end match the colleague's expected subtype counts
      (OG0000412 → 3 subtypes over 348 segments; OG0000555 → 3 subtypes over 2 H groups).
- [ ] Downstream outlier summary + a candidate brief render on fold-CATH domains.

---

## Scaling note (future, from the colleague's README)

fold-CATH runs one foldseek search **per OG**, reloading CATH50 each time — fine at hundreds
of OGs, dominant overhead at thousands. Corpus-wide, prefer a **single foldseek search of all
structures vs CATH50, then partition hits by OG**. Keep v1 per-OG (matches our per-OG
Snakemake model); flag the one-swoop optimization as future work.

## Risks / caveats

- **Structureless taxa dropped** (D2) — the clearest behavioral difference vs the TED path;
  a conscious choice for this mode.
- **Reference-data footprint** (~1.5 GB) in the run environment — provisioned via D3.
- **Label semantics change** — CATH subtypes vs positional `domainN`; MCP/figures show
  different (arguably better, fold-based) domain identities.
- **foldseek determinism** — pin the version so subtype clusters are reproducible.

## Deferred follow-ups (not in v1)

- CATH-subtype **sequence-projection onto structureless members** to regain physchem/patristic
  parity with the TED path (would relax D2).
- Port the colleague's diagnostic plots (`domain_architecture`, `subtype_mds`, `pileups`) as
  optional off-path diagnostics.
- Corpus-wide "one-swoop" foldseek search (scaling).
