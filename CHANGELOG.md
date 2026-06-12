# Changelog

Historical record of pipeline-refactor delivery, captured as the checklists that drove each phase. Design rationale lives in `ARCHITECTURE.md`; this file is the "what got built when" log.

## 2026-06-12 — Outlier-detection feature subset

- New `OUTLIER_FEATURE_EXCLUDE = frozenset({"molecular_weight", "helix_fraction", "sheet_fraction"})` constant in `lib/domain_properties.py`.
- `run_outlier_analysis`'s default-feature selection now filters by `OUTLIER_FEATURE_EXCLUDE`. PCA + IsolationForest + Mahalanobis now run on 9 features instead of 12.
- The per-domain raw property TSV (`paths.domain_property_table`) is unchanged — all 12 properties are still computed and persisted, just not used for outlier detection.
- Both `lib/domain_properties.py` (per-domain) and `lib/properties_outliers.py` (whole-protein) inherit the new default. Callers can still override per-call via `run_outlier_analysis(df, feature_cols=[...])`.

## 2026-06-12 — Phase 5: Final report assembly

- `pipeline_refactor/notebooks/make_figures.ipynb` reads only the local summary CSVs (`paths.*_local()`) and renders six summary figures (pipeline status, domains/OG, outlier rate, patristic r², property outliers, TM-score success rate) plus per-OG plots (domain architecture, RF-per-domain, outlier PCA, domain trees).
- Mode-aware — the three whole-protein figures skip gracefully when run from a `domain_only` output set. Cells skip individually when their required summary CSV is missing, so the notebook executes cleanly even before a pipeline run.
- New `make figures` target executes the notebook in place via `conda run -n aspergillus-bioutility-env jupyter nbconvert`. `MAX_PER_OG` env var caps how many OGs get per-OG figures (default 50).

## 2026-06-12 — Phase 4: Orchestration (Snakemake)

- `pipeline_refactor/Snakefile` ships per-OG fan-out rules for all six steps + six aggregation rules that concatenate per-OG result fragments into the canonical `paths.*_local()` summary CSVs.
- Mode-aware target list in `rule all` prunes the whole-protein chain when `mode=domain_only`.
- Sentinel-files-are-summary-fragments pattern keeps Snakemake's DAG tracking on small local files while heavy artifacts continue flowing through `paths.*` to S3.
- New `make snakemake`, `make snakemake-dry`, `make snakemake-clean` targets.

## 2026-06-11 — Phase 3: Whole-protein steps

### 3.1 — `properties_outliers`

- `lib/properties_outliers.py` reuses `clean_sequence` / `_mad_z` / `_format_drivers` / `run_outlier_analysis` from `lib.domain_properties`.
- `process_orthogroup` runs outlier analysis twice (all proteins, complete-members only), writes per-OG outlier TSV + PCA plot to S3, returns a summary dict.
- `steps/properties_outliers.py` with `MODES = {"full"}`, CLI flags `--orthogroups --config --parallel --force`, writes the aggregated `paths.properties_outlier_index_local()` summary CSV.
- Tests + ≥1 OG validated.

### 3.2 — `patristic_distances`

- `lib/patristic_distances.py`: `process_one_og(og, tree_set)` pulls OG newick from `cfg.noveltree_tree_prefix + tree_set + "/"`, computes pairwise patristic distances via `ete3.Tree.get_distance`. `process_orthogroup` runs both tree sets and writes per-OG CSVs to `paths.patristic_csv(og, tree_set)`.
- `aggregate_discordance` joins original vs time-calibrated per (OG, pair), fits per-OG regressions, writes `paths.og_discordance_summary_local()` (one row per OG) and `paths.pair_discordance()` (per-pair, large).
- `steps/patristic_distances.py` with `MODES = {"full"}`, two sub-commands (per-OG fan-out + aggregation).
- Tests + ≥3 OGs validated against `data/pairwise_patristic_distances/patristic_distances/*.csv.gz`.

### 3.3 — `tm_scores`

- `lib/tm_scores.py`: `_three_seq_identity_metrics` (raw, ungapped, paired), `_pdb_pair_tm` shared with `domain_splitting`. `process_orthogroup` pulls PDBs + MSA from S3, runs all-vs-all TM-align in parallel, computes identity, writes `paths.tm_pairs(og)` and `paths.tm_plot(og)`, appends a row to the run summary.
- `steps/tm_scores.py` with `MODES = {"full"}`, CLI flags `--parallel` (OGs in parallel) + `--threads` (cores for TM-align inside one OG).
- Tests + ≥3 OGs validated against `data/tm_scores/results/*_pairs.csv`.

### 3.4 — `--mode full` integration smoke

- `tests/test_integration_full.py` chains all six steps on a small OG list and asserts every expected output exists.
- `make run-full` Makefile target.

## 2026-06-11 — Phase 2: Domain-only steps

### 2.1 — `domain_properties`

- `lib/domain_properties.py`: `clean_sequence`, `compute_properties` (12 physchem props via BioPython `ProteinAnalysis`), `_mad_z` (Iglewicz-Hoaglin), `run_outlier_analysis` (PCA + IsolationForest + Mahalanobis + driver analysis), `compute_physchem_peripherality` (per-protein z-rollup), `process_orthogroup`.
- `steps/domain_properties.py` with `MODES = {"full", "domain_only"}`, CLI flags `--orthogroups --config --parallel --force --fasta-dir`.
- Validated byte-identical against `data/domain_properties/OG0001778_domain*_properties.tsv` for deterministic fields; ε-tolerance for stochastic ML.

### 2.2 — `domain_rf`

- `lib/domain_rf.py`: `parse_fasta_name`, `header_to_gene`, `leaf_to_gene`, `relabel_fasta`, `run_mafft`, `run_iqtree`, `patristic_from_tree`, `rf_vs_og` (Robinson-Foulds on shared leaves with thresholding), `get_og_tree`, `process_one_domain`, `process_orthogroup`.
- `steps/domain_rf.py` with `MODES = {"full", "domain_only"}`, adds `--threads`.
- Cross-checked `rf` / `norm_rf` for ≥3 OGs against `data/domain_tree_analysis/domain_vs_og_rf/*.csv`.

### 2.3 — `domain_splitting` (three increments)

**2.3a (2026-06-11): TED-only path.** Reference-data loading from `ted_lookup.pkl`, `accession→UPID` map from legacy `present_genes`, TED domain extraction + overlap resolution + KDE clustering, per-cluster FASTA writers, sliced PDBs, per-OG `domain_manifest.tsv`. OG0001778 validation: identical 4 clusters, 100% agreement on cluster-membership labels for shared proteins.

**2.3b (2026-06-11): Pfam fallback + HMM projection.** `ensure_pfam_hmm`, `parse_domtblout`, `run_hmmscan`, `resolve_overlaps`, `assign_domain_labels` (Pfam path); `build_domain_hmm`, `search_hmm_against_candidates`, `filter_projection_hits`, `project_missing_members` (HMM projection with cross-cluster overlap resolution); wired both into `process_orthogroup` with `source` / `pfam_fallback` / `enable_projection` flags. OG0001778: identical 4 clusters, identical 90 parent accessions, identical 255 total domain rows, zero `legacy_only` and zero `new_only`.

**2.3c (2026-06-11): Fold-redundancy detection + canonical-label promotion.** `base_domain`, `_promote_findom_to_domain`, `_pairwise_tm`, `compute_cluster_fold_groups` (TM-align across cluster representatives with deterministic sampling, union-find merging, copy-aware label assignment), `resolve_within_member_base_domain_overlaps`, `write_combined_domain_fastas`. PDB uploads deferred until after fold-redundancy so per-(member, copy) PDBs land at canonical paths first time. `paths.domain_pdb(og, accession, domain)` accepts label strings (`"domain3_copy2"`) for copies. OG0001778 final-output validation: identical 4 canonical `domainN` labels, identical 90 parent accessions, identical 255 total rows, zero divergence.

### 2.4 — Integration smoke

- `tests/test_integration_domain_only.py`: runs `steps.domain_splitting → steps.domain_properties → steps.domain_rf` on 3 small OGs, marked `@pytest.mark.slow`.
- `make run-domain-only` Makefile target.

## 2026-06-10 — Phase 1: Foundations

### 1.1 — Package bootstrap

- `pipeline_refactor/pyproject.toml` (hatchling, `aspergillus-bioutility` v0.1.0, Python ≥3.12, deps: `boto3 s3fs fsspec pyyaml pandas joblib`; dev: `pytest moto[server] snakemake`).
- `aspergillus_bioutility/__init__.py`, `lib/__init__.py`, `steps/__init__.py`, `tests/__init__.py`.
- `pip install -e pipeline_refactor/` succeeds.

### 1.2 — Config

- `pipeline.yaml` shipped with canonical content.
- `config.py` with frozen `Config` dataclass, `load_config`, `_auto_run_id` (YYYY_MM + git short sha), mode validation (`full` / `domain_only`).
- Test coverage for shipped YAML loading, run-id regex, invalid-mode error.

### 1.3 — Path abstraction

- `paths.py` with one function per artifact, S3 vs local routing controlled by `Config`.
- S3 URIs for: `domain_fasta`, `domain_pdb`, `domain_manifest`, `complete_members`, `domain_property_table`, `domain_outlier_table`, `domain_alignment`, `domain_tree`, `domain_patristic_matrix`, `domain_patristic_long`, `domain_rf_summary` (per-OG), `tm_pairs`, `tm_plot`, `patristic_csv`, `patristic_combined`, `pair_discordance`, `properties_outlier_table`, `properties_pca_plot`.
- Local paths for: `domain_index_local`, `domain_consensus_outliers_local`, `domain_rf_combined_local`, `tm_run_summary_local`, `og_discordance_summary_local`, `properties_outlier_index_local`.
- Helpers: `is_s3`, `storage_class`. All functions take keyword-only `cfg=None` (lazy-loads singleton).

### 1.4 — I/O helpers

- `io.py`: `exists`, `open_for_read`, `open_for_write` (S3 writes via `.partial` rename), `localised` context manager (S3 download → temp local path → optional upload), `listdir`.
- moto[s3]-backed round-trip tests for both S3 and local paths.

### 1.5 — Orthogroup resolver

- `orthogroups.py`: `OG_RE`, `list_all_orthogroups` (with 24-hour cache at `cfg.local_cache_dir / "og_index.json"`), `resolve_orthogroups` (`all` → list_all; path → parse + validate + warn-on-missing).
- CLI `python -m aspergillus_bioutility.orthogroups --orthogroups SPEC --config PATH --refresh --out PATH`.
- moto-backed tests.

### 1.6 — Smoke test

- `tests/test_smoke.py` marked `@pytest.mark.s3`. Asserts the CLI writes a CSV with ≥1000 rows when AWS credentials are available.

## 2026-06-09 — Project naming + S3 layout decisions

| Date | Decision |
|---|---|
| 2026-06-11 | S3 location: `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/{run_id}/`. |
| 2026-06-11 | Run-id: `${YYYY_MM}_${git_short_sha}` (e.g. `2026_06_abc1234`). |
| 2026-06-11 | Mode is *not* in the S3 prefix — `full` and `domain_only` share keys for shared steps. |
| 2026-06-11 | Project layout: refactor under `pipeline_refactor/`; legacy `notebooks/` + `data/` untouched. |
| 2026-06-11 | Compute target: local for now (Snakemake against a developer box). |
| 2026-06-11 | Existing `data/` outputs: regenerate, do not promote. |
| 2026-06-11 | Domain-RF granularity: per-OG fan-out (Option A) — matches notebook aggregation, ~16k jobs instead of ~48k. |
