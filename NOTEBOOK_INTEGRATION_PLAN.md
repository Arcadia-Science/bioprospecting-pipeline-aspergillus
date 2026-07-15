# Notebook feature-integration plan

> **Status (2026-07-15):** Part 1 (`acquire_structures --verify`) ✅ done + tested.
> Part 2 Phase A (`msa_complexity` per-OG step + triage covariate) ✅ done + tested
> (lib/step/paths/run_step/aggregate_step/Snakefile/Nextflow/triage all wired; Nextflow
> stub DAG verified). Part 2 Phase B (Pythia) — still deferred/opt-in, see below.

Fully integrate the two remaining "gap" notebooks so nothing analytical lives only in a notebook.
After this plan lands, `notebooks/prep/afdb_download.ipynb` and `notebooks/full_sequence/msa_complexity.ipynb`
become fully captured and can join `notebooks/legacy/` (or be deleted). Based on a two-agent
deep-read of both notebooks + the current step/triage machinery.

Two independent workstreams:
1. **AFDB download verification** (afdb_download §7) → an `acquire_structures --verify` audit.
2. **MSA complexity/difficulty** (msa_complexity.ipynb) → a new per-OG step + a triage covariate,
   with the heavy Pythia score as an opt-in second phase.

---

## Part 1 — AFDB download verification → `acquire_structures --verify`

**What it does (afdb_download §7).** A read-only integrity audit: per proteome (UPID), compare three
accession sources and flag divergence —
- **TSV** (UniProt `Entry` column, the "should exist" set) vs
- **S3 PDBs** (`list_objects_v2` over `<structures_prefix>/<UPID>/`, `<acc>.pdb`) vs
- **S3 FASTA** (`<sequences_prefix>/<UPID>.fasta` headers).
Flags: `missing` (TSV − S3, the real failure), `extra` (S3 − TSV), `overlap` (acc in both PDB *and*
FASTA), and per-source duplicates. Writes `verification_detail/<UPID>_missing.txt` (machine-readable,
consumed by recovery; deleted if empty), `<UPID>_verification.txt` (human detail, only when not ok),
and a corpus `v6_verification.csv`.

**Design.**
- Add a **`--verify`** flag to `acquire_structures.py` (do NOT overload `--qc`: `--qc` is an offline
  local summary; `--verify` makes read-only S3 reads and is a meaningful standalone audit).
- Three small helpers ported near-verbatim, reusing `AcquireConfig` + the existing
  `parse_fasta_accession`: `_s3_pdb_accessions(cfg, up)`, `_s3_fasta_accessions(cfg, up)`,
  `_tsv_accessions(cfg, up)` (guard `usecols=["Entry"]` with try/except → empty set), plus
  `_write_verification_report(cfg, up_ids)` mirroring the `_write_qc_report` style.
- `main()` hook: after `ensure_proteome_tables`, before `--test`/the download loop (so it can run
  standalone against an already-populated bucket); `if args.verify: n=_write_verification_report(...); return 1 if n else 0`.
- Outputs land under `cfg.work_dir` (= `afdb_check_output/`), matching the notebook.
- Optionally expose via the bootstrap: an `--acquire_verify` param in `acquire.nf` that appends
  `--verify` to `ACQUIRE_STRUCTURES` (or just run the CLI directly — verify is an operator audit).

**Reuse:** `parse_fasta_accession` (acquire_structures.py:157), `AcquireConfig` + its path properties,
`_write_qc_report` (as the style template), `ensure_proteome_tables` (produces the TSVs).

**Effort/risk:** ~100 lines, low complexity, no async. Read-only but **not offline** — ~1–2k LIST +
~90 GET requests for the full set (note this in the flag help so nobody assumes it's like `--dry-run`).
Edge cases: empty/missing TSV → empty set (don't raise); non-UniProt proteomes legitimately report
`extra` (expected — tag them so the summary isn't alarming).

**Done when:** `--verify` reproduces the notebook's `v6_verification.csv` + per-UPID detail →
`afdb_download.ipynb` is fully captured → quarantine/delete it.

---

## Part 2 — MSA complexity → per-OG step + triage covariate

Source scores the **whole-OG NovelTree MSAs** at `cfg.noveltree_msa_prefix` (the same files
`domain_splitting.msa_uri_for_orthogroup(og, cfg)` resolves) — so it's a natural **per-OG** step.

### Phase A — cheap pure-python metrics (zero new deps) — DO THIS FIRST

Everything here uses libs already in the env (numpy/pandas/scipy/biopython).

- **`lib/msa_complexity.py`** (new): port the notebook's `column_metrics`, `longest_run`,
  `pairwise_identity_sample`, `aggregate_msa` (cells 6/10/12) verbatim, with the constants as module
  constants (`STANDARD_AAS`, `LN20`, `CONSERVED=0.2`, `HYPERVARIABLE=0.8`, `HIGH_GAP=0.5`,
  `MIN_SEQS=4`, `MAX_PAIRS_FOR_IDENTITY=200`, `RANDOM_SEED=0`) + `MODES={"full","domain_only"}`.
  - `compute_for_og(og, *, cfg)`: resolve the OG MSA URI via `domain_splitting.msa_uri_for_orthogroup`,
    stream with `bio_io.open_for_read` (replaces the notebook's boto3), encode, return the
    `aggregate_msa` row **including the 4 raw composite components** (`mean_entropy_norm`,
    `overall_gap_fraction`, `length_cv`, `mean_pairwise_identity`) but **NOT** the composite itself.
  - `process_orthogroup(og, *, cfg=None, force=False)`: mirror `patristic_peripherality` — skip if
    `paths.msa_complexity(og)` exists, write the one-row per-OG CSV to S3, return a summary dict with
    `paths_written`. Handle `n_seqs < MIN_SEQS` → `status="too_few_seqs"`.
- **⚠️ Correctness pin — composite is corpus-relative.** `length_cv` min-max scaling and
  `composite_zscore` (notebook cell 16) are computed **across the whole run** — they CANNOT be
  computed per-OG. So the per-OG step emits only raw components; the **aggregate step computes the
  composite** (`COMPOSITE_WEIGHTS`, per-row NaN renormalization) over all fragments. Getting this
  wrong silently diverges from the notebook. Document `COMPOSITE_WEIGHTS` as a module constant.
- **`steps/msa_complexity.py`** (new): copy the `patristic_peripherality` CLI (argparse + joblib
  fan-out → `paths.msa_complexity_index_local`).
- **Wiring** (mirror `patristic_peripherality` exactly):
  - `paths.py`: `msa_complexity(og)` (S3) + `msa_complexity_index_local()`.
  - `run_step.py`: `_run_msa_complexity` handler + `STEP_HANDLERS` entry.
  - `Snakefile`: `rule msa_complexity` (no upstream dep — only needs the NovelTree MSA, an input; can
    run parallel to `domain_splitting`) + `rule aggregate_msa_complexity` (concat **and** compute the
    composite) + add to `TARGETS`.
  - `nextflow/main.nf`: `RUN_STEP as MSA_COMPLEXITY` alias + a no-dep channel + an `agg_specs`
    emission; `params.step_cpus/step_mem['msa_complexity']=1/…`. Generic `RUN_STEP`/`AGGREGATE` unchanged.
  - Add to the smoke test (`test_steps.ALL_STEPS`) like the other steps.
- **Triage covariate** (`lib/triage.py`): after `cross` is built (~triage.py:999), merge
  `msa_complexity_index_local` on `orthogroup` and add `in_high_difficulty_alignment`
  (e.g. `composite_zscore >= 1` or a `composite_difficulty` quantile). It is a **covariate, NOT a
  modality** — do **not** add it to `n_modalities_flagging`; it *contextualises* calls (an outlier in
  a hypervariable/gappy alignment is more likely an alignment artifact). Optionally surface a count
  in `summary.txt`.
- **Effort/risk:** ~1–1.5 days, low risk (follows the template one-for-one). Watch-items:
  (1) composite computed at aggregate, not per-OG; (2) `orthogroup` key — the notebook uses
  `Path(path).stem` (e.g. `OG0001778_famsa`); strip the tool suffix to the pipeline's `OG#######`;
  (3) confirm MSA flavor = `noveltree.msa_prefix` (`alignments/original`).

### Phase B — Pythia phylogenetic-difficulty score (heavy, opt-in) — LATER

- **Deps (the cost):** `pythiaphylopredictor` (pip; imports as `pypythia`) **+ `raxml-ng`** (bioconda,
  a compiled binary on `$PATH`). Neither is in `envs/dev.yml`. Runs ~24 RAxML-NG inferences per OG →
  seconds-to-minutes each, dominating the DAG; RAxML-NG-on-PATH is a Batch/container portability hazard.
- **Design:** extend `lib/msa_complexity.py` with `score_one_with_pythia` (port cell 18; materialize
  S3 MSA → temp file via `bio_io`), **lazy-import** PyPythia so the module never hard-depends on it,
  gate behind a `--pythia` flag / `run_pythia` config key defaulting **OFF**. Emit `pythia_difficulty`
  into the per-OG CSV; the per-OG fragment's skip-if-exists already gives durable caching (no separate
  `pythia_cache.csv`). Give it its own resource profile and keep it out of default `TARGETS` unless the
  flag is set (or a separate `make` target).
- **Effort/risk:** ~1–2 days code + real compute/ops. Opt-in only.

**Done when:** Phase A ships the difficulty covariate by default (Pythia optional) →
`msa_complexity.ipynb` is fully captured → quarantine/delete it.

---

## Recommended sequencing

1. **Part 1 (`--verify`)** — smallest, self-contained; closes `afdb_download.ipynb`.
2. **Part 2 Phase A** — the MSA-difficulty covariate; real triage value, no new deps.
3. **Part 2 Phase B (Pythia)** — opt-in, heavy; only if the ML tree-difficulty signal earns its deps.

After (1) + (2A), both gap notebooks are fully captured → move them to `notebooks/legacy/` (or delete)
and update the ARCHITECTURE/README references, closing out the notebook legacy entirely.
