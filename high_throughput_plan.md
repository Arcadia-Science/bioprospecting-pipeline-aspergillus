# High-throughput pipeline plan

This document outlines how to convert the current notebook-based bio-utility analysis into a scalable pipeline that accepts either a text file of orthogroup IDs (`OGXXXXX`, one per line) or the literal string `all` and runs every downstream analysis across that set.

## Scope

**In scope** (need conversion):

- `notebooks/domain/domain_splitting.ipynb` *(domain splitting, gates all domain-level steps)*
- `notebooks/full_sequence/tmscore_vs_seqid.ipynb`
- `notebooks/full_sequence/patristic_distances.ipynb`
- `notebooks/full_sequence/properties_outliers.ipynb`
- `notebooks/domain/domain_properties.ipynb`
- `notebooks/domain/domain_tree_rf_discordance.ipynb`

**Out of scope** (per request):

- `afdb_download.ipynb` — one-off bootstrap.
- `recover_msa_and_pdbs.ipynb` — used sparingly for ad-hoc inspection.
- `msa_complexity.ipynb` — run once at the corpus level, not per-OG.

## Design goals

1. **Single entry point.** One command takes `--orthogroups og_list.txt` *or* `--orthogroups all` and triggers the DAG.
2. **One canonical OG list per run.** Every downstream step iterates the same resolved list — no notebook should re-derive it.
3. **Selectable run mode.** The same entry point also takes `--mode {full,domain_only}`. `full` runs everything in scope. `domain_only` runs domain splitting and the domain-level analyses only, and skips everything that operates on whole proteins / whole MSAs / whole structures (TM-score, full-sequence patristic distances, whole-protein physicochemical PCA outlier detection).
4. **Outputs addressable by a single path scheme.** Every per-OG artifact has one deterministic URI (local or S3) so any step can find any other step's output without hard-coded ad-hoc paths.
5. **Per-OG re-runnability.** If 15 of 16,000 OGs fail, the next invocation should only re-run those 15.
6. **Local repo stays small.** Per-OG large artifacts (alignments, trees, all-vs-all matrices, per-OG PDBs/FASTAs) live on S3; only small summary tables and the curated figures used in the report live locally.

## Run modes

The pipeline supports two modes, selected with `--mode` (or `mode:` in `pipeline.yaml`):

| Mode | Domain splitting | Domain physchem | Domain RF | Whole-protein TM-score | Full-sequence patristic | Whole-protein physchem PCA |
|---|---|---|---|---|---|---|
| `full` (default) | yes | yes | yes | yes | yes | yes |
| `domain_only` | yes | yes | yes | **skipped** | **skipped** | **skipped** |

Notes:

- `domain_only` is the right mode when we only care about which domains within an orthogroup are unusual and don't need the whole-protein context (faster, cheaper — skips TM-align's O(N²) per-OG and the full-tree work).
- `properties_outliers` is a whole-protein step (acts on the full-protein NovelTree property tables), so it is skipped in `domain_only`. It is *not* gated on domain splitting in `domain_only` because it doesn't run at all in that mode; the `complete-members` dependency that exists in `full` mode goes away.
- The orchestrator enforces this by registering each rule with a `modes:` tag and pruning rules whose tag set doesn't intersect the active mode. See "Orchestration" below.
- The resolved OG list is shared across modes — the same `og_list.txt` works in both.

## Architectural shape

> **Project layout.** All refactor work lives under `pipeline_refactor/` — a new top-level directory parallel to `data/` and `notebooks/`. The legacy notebook setup stays untouched so the two can be compared side-by-side. Inside `pipeline_refactor/`, the importable Python package is `aspergillus_bioutility/`, the run config is `pipeline.yaml`, and the orchestrator entry point is `Snakefile`. Install the package with `pip install -e pipeline_refactor/` so `aspergillus_bioutility` is importable from anywhere.
>
> **Naming convention.** The Python package is `aspergillus_bioutility` (underscore — Python identifier rules). The conda environment, S3 bucket prefix, and `~/.cache/` dir all use `aspergillus-bioutility` (hyphen — distribution / shell convention). Both refer to the same project.

### 1. Orthogroup resolver — `pipeline_refactor/aspergillus_bioutility/orthogroups.py`

A single module/CLI both notebooks and scripts call.

```python
def resolve_orthogroups(spec: str | Path) -> list[str]:
    """
    spec = "all"            -> list `s3://arcadia-noveltree/.../alignments/original/`
                                and return every OG####### parsed from filenames
    spec = path to .txt     -> read one OG per line, strip comments/whitespace,
                                de-duplicate, validate against the canonical
                                S3 listing (warn on missing)
    """
```

Canonical OG existence is defined by the presence of an MSA at `s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/alignments/original/<OG>.fa`. Cache the listing locally (e.g. `~/.cache/aspergillus-bioutility/og_index.json`) with a TTL or `--refresh` flag so we don't relist S3 on every invocation.

### 2. Path abstraction — `pipeline_refactor/aspergillus_bioutility/paths.py`

One module returns the canonical URI for every artifact. Every script imports this; no path is hard-coded anywhere else.

```python
def domain_fasta(og: str, domain: int) -> str: ...
def domain_pdb(og: str, domain: int) -> str: ...
def tm_pairs(og: str) -> str: ...
def patristic_csv(og: str, tree_set: str) -> str: ...
def og_summary_row(og: str, step: str) -> str: ...
# ...etc
```

Behaviour controlled by a single config object (see §3):

- Each artifact has a known **storage class**: `s3` (per-OG, large) or `local` (aggregated, small).
- Read/write helpers (`open_for_write`, `open_for_read`) wrap `fsspec`/`s3fs` so callers don't care which side the URI is on.

### 3. Run config — `pipeline.yaml`

A single YAML file checked into the repo, with overrides via CLI or env.

```yaml
run_id: 2026_06_abc1234    # auto-generated as ${YYYY_MM}_${git_short_sha}; override with --run-id
mode: full                 # or: domain_only
s3:
  bucket: alphafold-v6-aspergillus-structures
  prefix: aspergillus_bioutility_pipeline/{run_id}
noveltree:
  msa_prefix:  s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/alignments/original/
  tree_prefix: s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/gene_family_trees/
  properties_prefix: s3://arcadia-noveltree/.../protein_properties/.../aa-physical-properties/
afdb:
  bucket: alphafold-v6-aspergillus-structures      # PDBs live at the bucket root; outputs co-exist under aspergillus_bioutility_pipeline/
local:
  results_dir: data/
  cache_dir:   ~/.cache/aspergillus-bioutility/
```

`run_id` is part of every S3 path, so re-running with different parameters doesn't clobber an earlier run. `mode` is *not* in the path — both `full` and `domain_only` write their domain-step outputs to the same keys, so a `domain_only` run followed by a `full` run only re-runs the whole-protein steps. The orchestrator gates *which* rules run based on `mode`; the path scheme is mode-agnostic.

### 4. Per-step scripts — `pipeline_refactor/aspergillus_bioutility/steps/<step>.py`

Each in-scope notebook becomes a script with the same shape:

```bash
python -m aspergillus_bioutility.steps.tm_scores \
    --orthogroups og_list.txt \
    --config pipeline.yaml \
    --parallel 16
```

Internally:

- Import the per-OG processing function from a sibling pure-Python module (`aspergillus_bioutility/lib/tm_scores.py`) — this is where the existing notebook logic ends up.
- Loop (or `joblib.Parallel`) over the resolved OG list.
- For each OG: skip if `paths.<artifact>(og)` already exists, else compute and write.
- Append a row to the step's local **summary table** (one row per OG, joined later).

Each step also declares the modes it participates in:

```python
# aspergillus_bioutility/steps/tm_scores.py
MODES = {"full"}            # whole-protein step → skipped in domain_only

# aspergillus_bioutility/steps/domain_properties.py
MODES = {"full", "domain_only"}
```

The orchestrator (or the top-level CLI in the Make-fallback path) reads `MODES` and skips any step whose set doesn't contain the active mode. The original notebook stays as a thin wrapper that imports `aspergillus_bioutility.lib.tm_scores` for interactive inspection of a single OG — useful for debugging without touching the script.

### 5. Orchestration — Snakemake

Snakemake is the recommended orchestrator because:

- NovelTree (the upstream) already uses it, so the team's mental model carries over.
- Per-OG wildcards are first-class: `output: paths.tm_pairs("{og}")` and Snakemake fans out automatically.
- Built-in `--rerun-incomplete` and `--keep-going` give per-OG re-runnability for free.
- `snakemake-storage-plugin-s3` (Snakemake 8+) handles S3 outputs as DAG nodes natively — `output: storage.s3("s3://bucket/key")`. The old `snakemake.remote.S3` interface is deprecated; don't use it.

**Mode handling.** The Snakefile reads `config["mode"]` (passed in via `--config mode=domain_only` or via the YAML) and conditionally constructs the `rule all:` target list:

```python
TARGETS = []
TARGETS += expand(paths.domain_index_local(), ...)          # always
TARGETS += expand(paths.domain_properties_summary(), ...)   # always
TARGETS += expand(paths.domain_rf_summary(), ...)           # always
if config["mode"] == "full":
    TARGETS += expand(paths.tm_summary(), ...)
    TARGETS += expand(paths.patristic_discordance_summary(), ...)
    TARGETS += expand(paths.properties_outlier_index(), ...)
    TARGETS += expand(paths.properties_ae_summary(), ...)

rule all:
    input: TARGETS
```

Rules for the skipped steps still exist in the Snakefile but Snakemake won't invoke them if nothing depends on their outputs, so the DAG is pruned automatically.

A reasonable fallback if we want to ship sooner: a Make target that calls each step script in order, with parallelism handled inside the script via `joblib`, and the top-level CLI consulting each step's `MODES` set to decide whether to invoke it. We lose Snakemake's DAG-level caching but keep all the per-OG skip logic and the mode gating.

## Per-notebook conversion plan

| # | Notebook | New module | Modes | Per-OG runtime concern | Notes |
|---|---|---|---|---|---|
| 1 | `domain_splitting.ipynb` | `aspergillus_bioutility.steps.domain_splitting` | `full`, `domain_only` | TED/Pfam lookup + foldseek; moderate | Gates everything in steps 5, 6. Outputs feed steps 4, 5, 6 in `full` mode. |
| 2 | `tmscore_vs_seqid.ipynb` | `aspergillus_bioutility.steps.tm_scores` | `full` | TM-align is O(N²) per OG, can dominate wall-clock for big OGs | Skipped in `domain_only`. Needs `present_genes` lookups on S3. |
| 3 | `patristic_distances.ipynb` | `aspergillus_bioutility.steps.patristic_distances` | `full` | Light per OG; aggregation step concatenates to 65M-row long table | Skipped in `domain_only`. Expose a `--tree-set` flag for `original` vs `time_calibrated`. |
| 4 | `properties_outliers.ipynb` | `aspergillus_bioutility.steps.properties_outliers` | `full` | Light | Skipped in `domain_only`. Depends on step 1 for the complete-members lists when run in `full` mode. |
| 5 | `domain_properties.ipynb` | `aspergillus_bioutility.steps.domain_properties` | `full`, `domain_only` | Light per OG; many small files | Per-domain TSVs go to S3; per-OG outlier summary stays local. |
| 6 | `domain_tree_rf_discordance.ipynb` | `aspergillus_bioutility.steps.domain_rf` | `full`, `domain_only` | Heavy: MAFFT + IQ-TREE per (OG, domain) | Biggest job by far at scale. Fan out per-OG (each job processes all domains of one OG) — matches the existing notebook's per-OG aggregation. |

## Storage strategy (S3 vs local)

The rule of thumb: anything that scales with the number of OGs (or, worse, with N² per OG) goes to S3. Aggregated tables (one row per OG, or per OG-pair where the joint set is bounded) and the curated figures for the pub stay local.

| Step | Artifact | Storage | Why |
|---|---|---|---|
| Domain splitting | `domain_fastas/<OG>_domain<N>.fa`, `domain_pdbs/<OG>_domain<N>.pdb` | **S3** | Tens of thousands of files at full scale. |
| Domain splitting | `<OG>_domains.tsv` manifest, `complete_members/<OG>.tsv` | **S3** | One per OG; downstream steps need them. |
| Domain splitting | Aggregated `domain_index.csv` (one row per (OG, domain) with sizes, status, paths) | **Local** | Single small table; used as the entry point for inspection. |
| TM-score | `{OG}_pairs.csv` (O(N²) per OG), `{OG}_regression.png` | **S3** | O(N²) blows up locally. |
| TM-score | Run summary CSV (one row per OG with slope, R², n) | **Local** | Small, used for plots in the report. |
| Patristic distances | `patristic_distances/<OG>.csv.gz`, `..._time_calibrated/<OG>.csv.gz` | **S3** | Many medium-sized files. |
| Patristic distances | Combined `patristic_distances_all.csv.gz` (~65M rows) | **S3** | Too large for repo; we don't read it interactively very often. |
| Patristic distances | `og_discordance_summary.csv` (one row per OG) | **Local** | Small. |
| Patristic distances | `pair_discordance.csv.gz` (per-pair) | **S3** | Pair-level table; large. |
| Properties outliers | Per-OG outlier TSVs, per-OG PCA figures | **S3** | Per-OG. |
| Properties outliers | Consensus outlier index (one row per protein flagged by both methods) | **Local** | This is the candidate list — used directly downstream and in the report. |
| Domain physchem | Per-domain property TSVs, per-OG diagnostic plots | **S3** | Many per-OG. |
| Domain physchem | Cross-domain consensus outlier table | **Local** | Small. |
| Domain RF | `domain_alignments/`, `domain_trees/`, `domain_matrices/`, `domain_patristic/` | **S3** | Massive. Largest store by far. |
| Domain RF | `domain_vs_og_rf.csv` (one row per (OG, domain)) | **Local** | Small. |
| Domain RF | `domain_patristic_all.csv.gz` (concatenated long form) | **S3** | Large. |

### What "push to S3" actually means for compatibility

Three mechanical changes:

1. **Path abstraction (§2) is the only place that knows S3 vs local.** Step scripts call `paths.tm_pairs(og)` and get back a URI; they don't `os.makedirs` or string-format paths themselves.
2. **Use `fsspec`/`s3fs` for I/O.** `pandas.read_csv("s3://...")`, `pandas.DataFrame.to_csv("s3://...")`, and `fsspec.open(uri, mode)` all work transparently. Where a tool *requires* a local path (`mafft`, `iqtree`, `TMalign`), the step script downloads the input(s) into a temp dir, runs the tool, then uploads the result back — wrap this in a `with paths.localised(uri) as local:` context manager and reuse everywhere.
3. **Manifest writes are atomic.** Each per-OG output is written to a `.partial` key and renamed on success. Snakemake's idempotency depends on the target existing only if it's complete; S3 doesn't have true rename, so the convention is "write to `{key}.partial`, then `cp` to `{key}` and delete the partial."

### Compatibility across scripts

The two failure modes that bite when half of the artifacts move to S3:

- **A downstream script hard-codes a local path that no longer exists.** Solved by making every cross-step lookup go through `paths.*`. Add a CI/grep check that flags any string literal starting with `data/` outside `paths.py` (with an allow-list for the bootstrapping spots that load NovelTree inputs).
- **A downstream script reads a file before it's finished uploading.** Solved by the `.partial` rename convention plus Snakemake's DAG ordering. If we fall back to Make + joblib instead of Snakemake, the orchestrator must wait for all per-OG jobs of a step to finish before launching the next step.

## Proposed phased delivery

1. **Phase 1 — Foundations (no functional change).** Detailed checklist in "Phase 1 — implementation checklist" below.

2. **Phase 2 — Convert the domain-only steps to scripts.** Detailed checklist in "Phase 2 — implementation checklist" below.
   - Note: implementation order is *reversed* from the orchestrator's runtime order. We port the leaf steps (`domain_properties`, `domain_rf`) first because they consume existing legacy `data/domain_splitting/domain_fastas/*.fasta` outputs from the prior notebook runs, so we can develop and validate them today without `domain_splitting` being done. The biggest port (`domain_splitting`, with TED + Pfam + foldseek + ~11 GB of reference data) comes last when the lib/steps/tests patterns are battle-tested.

3. **Phase 3 — Refactor the whole-protein steps (only needed for `full` mode).**
   - `tm_scores`, `patristic_distances`, `properties_outliers`. None of these block each other once the resolver and path layer exist.

4. **Phase 4 — Orchestration.** *(done 2026-06-12)* `pipeline_refactor/Snakefile` ships per-OG fan-out rules for all six steps + six aggregation rules that concatenate per-OG result fragments into the canonical `paths.*_local()` summary CSVs. Mode-aware target list in `rule all` prunes the whole-protein chain when `mode=domain_only`. Sentinel-files-are-summary-fragments pattern keeps Snakemake's DAG tracking on small local files while the heavy artifacts continue to flow through `paths.*` to S3. New `make snakemake`, `make snakemake-dry`, `make snakemake-clean` targets.

5. **Phase 5 — Final report assembly.** *(done 2026-06-12)* `pipeline_refactor/notebooks/make_figures.ipynb` reads only the local summary CSVs (`paths.*_local()`) and renders six summary figures (pipeline status, domains/OG, outlier rate, patristic r², property outliers, TM-score success rate). Mode-aware — the three whole-protein figures gracefully skip when run from a `domain_only` output set. Every cell gracefully skips its plot when the required summary CSV is missing, so the notebook executes cleanly even before any pipeline run. New `make figures` target executes the notebook in place; PNGs land under `data/figures/`.

## Phase 1 — implementation checklist

Six sub-steps, ordered so each builds on the last. Total target ~1–2 days of focused work. Acceptance criteria at the bottom.

### 1.1 — Bootstrap the package

- [x] Create `pipeline_refactor/pyproject.toml`:
  - Build backend: `hatchling`.
  - Project name: `aspergillus-bioutility` (hyphen); version `0.1.0`.
  - Python: `>=3.12` (matches the existing `aspergillus-bioutility-env` conda env).
  - Runtime deps: `boto3`, `s3fs`, `fsspec`, `pyyaml`, `pandas`, `joblib`.
  - Dev deps (optional `[project.optional-dependencies]`): `pytest`, `moto[server]`. *`moto[server]`* (not `moto[s3]`) is required because the moto `ThreadedMotoServer` we use for S3 tests pulls in `flask`+`werkzeug` from the `server` extra.
- [x] Create `pipeline_refactor/aspergillus_bioutility/__init__.py` containing only `__version__ = "0.1.0"`.
- [x] Create empty `pipeline_refactor/aspergillus_bioutility/lib/__init__.py` and `…/steps/__init__.py`.
- [x] Create `pipeline_refactor/tests/__init__.py`.
- [x] `pip install -e pipeline_refactor/` succeeds.
- [x] `python -c "import aspergillus_bioutility; print(aspergillus_bioutility.__version__)"` prints `0.1.0`.

### 1.2 — Config (`pipeline.yaml` + loader)

- [x] Create `pipeline_refactor/pipeline.yaml` with the canonical content shown in §3 above.
- [x] Create `aspergillus_bioutility/config.py` exposing:
  - `@dataclass(frozen=True) class Config` with fields `run_id`, `mode`, `s3_bucket`, `s3_prefix`, `noveltree_msa_prefix`, `noveltree_tree_prefix`, `noveltree_properties_prefix`, `afdb_bucket`, `local_results_dir: Path`, `local_cache_dir: Path`.
  - `def load_config(path: Path | None = None) -> Config` — defaults to `pipeline_refactor/pipeline.yaml`. Loads YAML, expands `~`, resolves the `{run_id}` template in `s3_prefix`, returns the frozen `Config`.
  - `def _auto_run_id() -> str` — `f"{datetime.utcnow():%Y_%m}_{git_short_sha()}"`. Uses `subprocess.check_output(["git", "rev-parse", "--short", "HEAD"]).decode().strip()`. Used when the YAML's `run_id` is missing or set to the literal string `auto`.
  - `mode` defaults to `"full"` if absent in YAML; must be one of `{"full", "domain_only"}` or `load_config` raises `ValueError`.
- [x] Test (`tests/test_config.py`):
  - Loads the shipped YAML and asserts every field is populated.
  - `run_id` matches `^[0-9]{4}_[0-9]{2}_[0-9a-f]{7,12}$` after auto-resolution.
  - Invalid `mode` raises.

### 1.3 — Path abstraction (`paths.py`)

- [x] Create `aspergillus_bioutility/paths.py` exposing one function per artifact. **Functions returning S3 URIs** (per-OG, big):

  | Step | Function signature | Returns |
  |---|---|---|
  | Domain splitting | `domain_fasta(og, domain, *, cfg=None)` | `s3://{bucket}/{prefix}/domain_splitting/domain_fastas/{og}_domain{domain}.fa` |
  | Domain splitting | `domain_pdb(og, domain, *, cfg=None)` | `…/domain_splitting/domain_pdbs/{og}_domain{domain}.pdb` |
  | Domain splitting | `domain_manifest(og, *, cfg=None)` | `…/domain_splitting/manifests/{og}_domains.tsv` |
  | Domain splitting | `complete_members(og, *, cfg=None)` | `…/domain_splitting/complete_members/{og}_complete_members.tsv` |
  | Domain properties | `domain_property_table(og, domain, *, cfg=None)` | `…/domain_properties/{og}_domain{domain}_properties.tsv` |
  | Domain properties | `domain_outlier_table(og, domain, *, cfg=None)` | `…/domain_properties/{og}_domain{domain}_outliers.tsv` |
  | Domain RF | `domain_alignment(og, domain, *, cfg=None)` | `…/domain_tree_analysis/domain_alignments/{og}_domain{domain}.aln` |
  | Domain RF | `domain_tree(og, domain, *, cfg=None)` | `…/domain_tree_analysis/domain_trees/{og}_domain{domain}.nwk` |
  | Domain RF | `domain_patristic_matrix(og, domain, *, cfg=None)` | `…/domain_tree_analysis/domain_matrices/{og}_domain{domain}_distmat.csv` |
  | Domain RF | `domain_patristic_long(og, domain, *, cfg=None)` | `…/domain_tree_analysis/domain_patristic/{og}_domain{domain}_patristic.csv.gz` |
  | Domain RF | `domain_rf_summary(og, *, cfg=None)` | `…/domain_tree_analysis/domain_vs_og_rf/{og}_domain_rf_summary.csv` *(per-OG — matches Option A)* |
  | TM-score | `tm_pairs(og, *, cfg=None)` | `…/tm_scores/results/{og}_pairs.csv` |
  | TM-score | `tm_plot(og, *, cfg=None)` | `…/tm_scores/plots/{og}_tm_vs_seqid.png` |
  | Patristic | `patristic_csv(og, tree_set, *, cfg=None)` | `…/patristic/{tree_set}/{og}.csv.gz` *(tree_set ∈ {"original", "time_calibrated"})* |
  | Patristic | `patristic_combined(tree_set, *, cfg=None)` | `…/patristic/{tree_set}_all.csv.gz` |
  | Patristic | `pair_discordance(*, cfg=None)` | `…/patristic/pair_discordance.csv.gz` |
  | Properties outliers | `properties_outlier_table(og, *, cfg=None)` | `…/properties_outliers/{og}_outliers.tsv` |
  | Properties outliers | `properties_pca_plot(og, *, cfg=None)` | `…/properties_outliers/plots/{og}_pca.png` |

- [x] **Functions returning local `Path`s** (small, aggregated):

  | Step | Function signature | Returns |
  |---|---|---|
  | Domain splitting | `domain_index_local(*, cfg=None)` | `{local_results_dir}/summaries/domain_index.csv` |
  | Domain properties | `domain_consensus_outliers_local(*, cfg=None)` | `{local_results_dir}/summaries/domain_consensus_outliers.csv` |
  | Domain RF | `domain_rf_combined_local(*, cfg=None)` | `{local_results_dir}/summaries/domain_vs_og_rf.csv` |
  | TM-score | `tm_run_summary_local(*, cfg=None)` | `{local_results_dir}/summaries/tm_run_summary.csv` |
  | Patristic | `og_discordance_summary_local(*, cfg=None)` | `{local_results_dir}/summaries/og_discordance_summary.csv` |
  | Properties outliers | `properties_outlier_index_local(*, cfg=None)` | `{local_results_dir}/summaries/properties_outlier_index.csv` |

- [x] Helpers: `def is_s3(uri: str) -> bool`; `def storage_class(uri: str) -> Literal["s3", "local"]`.
- [x] Every function takes a keyword-only `cfg=None`; if `None`, lazy-loads the singleton via `load_config()`.
- [x] Test (`tests/test_paths.py`):
  - Every resolver returns a string when called with `("OG0000001", 1)` (or whatever its signature requires).
  - Every S3 URI starts with `s3://{cfg.s3_bucket}/{cfg.s3_prefix}/`.
  - Every local path falls under `cfg.local_results_dir`.

### 1.4 — I/O helpers (`io.py`)

- [x] Create `aspergillus_bioutility/io.py` exposing:
  - `def exists(uri: str) -> bool` — works for both `s3://...` and local paths via `fsspec`.
  - `def open_for_read(uri: str, mode: str = "r") -> ContextManager[IO]` — thin `fsspec.open(uri, mode)` wrapper.
  - `def open_for_write(uri: str, mode: str = "w") -> ContextManager[IO]` — for `s3://...` writes to `{uri}.partial` first, then `fs.mv(partial, uri)` on `__exit__` (skips the rename on error). For local paths just creates parent dirs and opens normally.
  - `@contextmanager def localised(uri: str, *, write: bool = False) -> Iterator[Path]` — if `uri` is S3, download to a `tempfile.mkdtemp()` path on entry; on exit (if `write=True` and no exception), upload back via `open_for_write`. If `uri` is local, yields the `Path` directly. Used when wrapping `mafft` / `iqtree` / `TMalign` which need real local files.
  - `def listdir(uri_or_prefix: str) -> list[str]` — returns the filenames (not full URIs) under an S3 prefix or local dir.
- [x] Test (`tests/test_io.py`) using `moto[s3]`:
  - Round-trip bytes through `open_for_write` → `open_for_read` for both `s3://mock-bucket/key` and a tmp local path.
  - `localised(s3://...)` downloads, lets you read the file as a local path, and (with `write=True`) uploads modifications back.
  - `open_for_write` does NOT leave a `.partial` file behind on a successful S3 write.
  - `open_for_write` DOES leave the original key untouched when the writer raises (the `.partial` should remain so the failure is recoverable).

### 1.5 — Orthogroup resolver + CLI (`orthogroups.py`)

- [x] Create `aspergillus_bioutility/orthogroups.py` exposing:
  - `OG_RE = re.compile(r"^OG\d{7}$")` (NovelTree uses 7-digit OG IDs based on the data we have).
  - `def list_all_orthogroups(cfg: Config | None = None, *, refresh: bool = False) -> list[str]` — lists `cfg.noveltree_msa_prefix`, parses `OG#######` from each `*.fa` filename, returns a sorted list of unique IDs. Caches the result at `cfg.local_cache_dir / "og_index.json"` with a 24-hour TTL; `refresh=True` bypasses the cache.
  - `def resolve_orthogroups(spec: str | Path, *, cfg: Config | None = None, refresh: bool = False) -> list[str]` —
    - if `spec == "all"`: returns `list_all_orthogroups(...)`.
    - if `spec` is a path: reads lines, strips whitespace, drops empty / `#`-prefixed lines, de-duplicates while preserving order, validates each against `OG_RE`. Cross-checks against `list_all_orthogroups()` and emits a `logging.warning` for any IDs not present in the canonical listing (does *not* drop them — caller may have a reason; just warns).
    - raises `ValueError` if the resolved list is empty.
- [x] CLI: `python -m aspergillus_bioutility.orthogroups` accepting:
  - `--orthogroups SPEC` (default: `"all"`).
  - `--config PATH` (default: `pipeline_refactor/pipeline.yaml`).
  - `--refresh` (boolean flag).
  - `--out PATH` (default: `og_list.csv`). Writes a single-column CSV with header `orthogroup`.
- [x] Test (`tests/test_orthogroups.py`) using `moto[s3]`:
  - Populate a mock S3 prefix with 5 fake MSA files (`OG0000001_famsa.fa` … `OG0000005_famsa.fa`).
  - `list_all_orthogroups()` returns `["OG0000001", …, "OG0000005"]` sorted.
  - Calling it again hits the cache (mock S3 should not be relisted — assert via a call counter or `mock.patch`).
  - `resolve_orthogroups(<tmp file with "OG0000002\nOG9999999\n# comment\n">)` returns `["OG0000002", "OG9999999"]` and emits a warning about `OG9999999`.
  - `resolve_orthogroups(<empty file>)` raises `ValueError`.

### 1.6 — Smoke test against real S3

- [x] `pipeline_refactor/tests/test_smoke.py`: runs `python -m aspergillus_bioutility.orthogroups --out /tmp/og_list.csv`, asserts exit-code 0 and that the output CSV has at least 1000 rows (sanity check that the NovelTree listing actually loaded). Mark this test with `@pytest.mark.s3` so we can skip it in CI when AWS credentials aren't available.
- [x] Add to `pyproject.toml`:
  ```toml
  [tool.pytest.ini_options]
  markers = ["s3: requires real AWS credentials"]
  ```

### Phase 1 acceptance

All of these must be true before declaring Phase 1 done:

- [x] `pip install -e pipeline_refactor/` succeeds from a clean venv.
- [x] `pytest pipeline_refactor/tests/ -m "not s3"` is green (offline tests).
- [x] `pytest pipeline_refactor/tests/` is green with AWS credentials configured.
- [x] `python -m aspergillus_bioutility.orthogroups --out og_list.csv` writes a CSV with ~16,500 OGs (matches NovelTree's count from the existing notebook runs).
- [x] `python -c "from aspergillus_bioutility.paths import domain_fasta; from aspergillus_bioutility.config import load_config; print(domain_fasta('OG0000001', 1, cfg=load_config()))"` prints `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/{run_id}/domain_splitting/domain_fastas/OG0000001_domain1.fa` with `{run_id}` substituted.

## Phase 2 — implementation checklist

Four sub-steps. We port the leaf steps first (they consume legacy `data/domain_splitting/domain_fastas/*.fasta` and can be developed today), then the heavy gating step, then an end-to-end smoke test.

Each step ships with the same shape: `lib/<step>.py` exposes a pure `process_orthogroup(og, *, cfg=None) -> dict` function. `steps/<step>.py` is a CLI driver that loops over a resolved OG list, skips OGs whose outputs already exist, parallelises via `joblib`, and writes one aggregated summary row per OG to a local CSV. Each step declares `MODES = {...}` so the orchestrator can prune the DAG by mode.

### 2.1 — `domain_properties` (start here)

The smallest port: pure Python (BioPython + sklearn), no external binaries, no reference-data downloads.

- [x] Create `pipeline_refactor/aspergillus_bioutility/lib/domain_properties.py` with the per-OG processing logic ported from `notebooks/domain/domain_properties.ipynb`:
  - `clean_sequence(seq) -> str` — normalise (uppercase, strip gaps/stops/non-standard AAs).
  - `compute_properties(seq_id, clean_seq, *, include_extras=False) -> dict | None` — 12 physchem props via BioPython's `ProteinAnalysis`.
  - `_mad_z(values) -> ndarray` — Iglewicz-Hoaglin modified z-score.
  - `run_outlier_analysis(df, *, label, mad_k=3.5, iso_trees=200) -> dict` — PCA + IsolationForest + Mahalanobis + driver analysis.
  - `compute_physchem_peripherality(outlier_results, parse_parent, og, *, agg="max") -> tuple[DataFrame, DataFrame]` — per-protein z-rollup.
  - `process_orthogroup(og: str, *, cfg=None, fasta_dir=None) -> dict` — main entry. `fasta_dir` defaults to the legacy `data/domain_splitting/domain_fastas/` for development; production callers leave it `None` and we resolve via `paths.complete_members(og)` + S3.
- [x] Create `pipeline_refactor/aspergillus_bioutility/steps/domain_properties.py`:
  - `MODES = {"full", "domain_only"}`.
  - CLI: `--orthogroups`, `--config`, `--parallel`, `--force` (re-run even if outputs exist), `--fasta-dir` (override for local development).
  - For each OG: check `paths.domain_property_table(og, 1)` exists; if not, run `process_orthogroup`; write per-domain TSVs and the aggregated peripherality CSV via `io.open_for_write`.
  - Append one row per OG to a local summary CSV at `paths.domain_consensus_outliers_local()`.
- [x] Tests (`tests/test_domain_properties.py`):
  - Unit test `clean_sequence` (drops X, *, gaps; uppercases).
  - Unit test `_mad_z` (zero variance returns zeros; symmetric input gives symmetric output).
  - Unit test `compute_properties` against a known short sequence (compare with `ProteinAnalysis` output).
  - Integration test: a tiny in-memory FASTA fixture for 6 sequences across 2 domains; run `process_orthogroup` and assert per-domain property TSV shape + outlier columns.
- [x] Validation against legacy data:
  - Pick OG0001778 (has existing `data/domain_splitting/domain_fastas/` + `data/domain_properties/`).
  - Run `process_orthogroup("OG0001778", fasta_dir=Path("data/domain_splitting/domain_fastas"))`.
  - Compare per-property columns against `data/domain_properties/OG0001778_domain*_properties.tsv` for byte-identical match on deterministic fields (mol weight, GRAVY, etc.); allow ε-tolerance for sklearn-randomised outputs (Isolation Forest, PCA via SVD-randomized solver).
- [x] Acceptance: tests green; legacy comparison shows identical property values for ≥3 OGs.

### 2.2 — `domain_rf` (domain tree analysis)

Medium complexity: subprocess calls to MAFFT + IQ-TREE, ete3 for tree manipulation, fetches the reference OG tree from S3.

- [x] Confirm `mafft`, `iqtree2` (or `iqtree`), `ete3` available in `aspergillus-bioutility-env`. Install via `mamba install -c bioconda mafft iqtree ete3` if missing.
- [x] Create `lib/domain_rf.py`:
  - `parse_fasta_name(path) -> (og, domain_label)`, `header_to_gene(header) -> str`, `leaf_to_gene(leaf) -> str`, `relabel_fasta(src, dst) -> int`.
  - `run_mafft(in_fasta, out_aln, threads=4, args=("--auto",))` — subprocess wrapper, raises on non-zero exit.
  - `run_iqtree(aln, out_tree, model="LG", extra=("-fast",), threads=4)` — same.
  - `patristic_from_tree(tree, og, domain) -> (long_df, matrix_df)`.
  - `rf_vs_og(domain_tree, og_tree, *, min_shared=4) -> dict` — Robinson-Foulds on shared leaves with thresholding.
  - `get_og_tree(og, *, cfg=None) -> ete3.Tree | None` — pulls from `cfg.noveltree_tree_prefix + "original/"` with `_iqt`-preferred lookup, caches the parsed Tree in-process.
  - `process_one_domain(og, domain, fasta_uri, *, cfg=None) -> dict` — relabel → MAFFT → IQ-TREE → patristic → RF; returns one summary row.
  - `process_orthogroup(og, *, cfg=None, fasta_dir=None) -> dict` — loops `process_one_domain` over all domains of an OG, writes alignments/trees/matrices/patristic to their respective S3 paths via `paths.domain_alignment`, etc., and one per-OG CSV via `paths.domain_rf_summary`.
- [x] Create `steps/domain_rf.py`:
  - `MODES = {"full", "domain_only"}`.
  - Same CLI shape as 2.1. Adds `--threads` (passed to MAFFT/IQ-TREE).
- [x] Tests:
  - Unit test `header_to_gene` / `leaf_to_gene` / `relabel_fasta` / `parse_fasta_name`.
  - Unit test `rf_vs_og` on two manually-constructed `ete3.Tree`s with known overlap and known RF.
  - Integration test marked `@pytest.mark.slow`: tiny 5-seq FASTA → MAFFT + IQ-TREE → assert output files exist and tree parses.
- [x] Validation: cross-check `rf` / `norm_rf` values for 3 OGs against `data/domain_tree_analysis/domain_vs_og_rf/*.csv`.

### 2.3 — `domain_splitting`

The biggest port. Two pipelines (TED + Pfam), HMM projection, fold-redundancy detection, PDB slicing. Heavy reference data needs caching. Shipped in three increments:

**2.3a (DONE — 2026-06-11): TED-only path, first-pass output.** Reference-data loading from the existing legacy `ted_lookup.pkl`, `accession→UPID` map from the legacy `present_genes` files, TED domain extraction + overlap resolution + KDE clustering, per-cluster FASTA writers, sliced PDBs, per-OG `domain_manifest.tsv`. Validated against OG0001778: identical 4 clusters discovered, 100 % agreement on cluster-membership labels for shared proteins (zero new-only members); the remaining members in `putdom1` and `putdom3` are exactly the proteins the legacy notebook recovers via HMM projection (delivered in 2.3b).

**2.3b (DONE — 2026-06-11): Pfam fallback + HMM projection.** Added `ensure_pfam_hmm`, `parse_domtblout`, `run_hmmscan`, `resolve_overlaps`, `assign_domain_labels` (Pfam path); `build_domain_hmm`, `search_hmm_against_candidates`, `filter_projection_hits`, `project_missing_members` (HMM projection with cross-cluster overlap resolution); wired both into `process_orthogroup` with `source` / `pfam_fallback` / `enable_projection` flags exposed via CLI. **Exact validation against OG0001778:** identical 4 clusters, identical 90 parent accessions, identical 255 total domain rows, zero `legacy_only` and zero `new_only` for every cluster. The remaining gap vs the legacy *final* output is just fold-redundancy detection (2.3c).

**2.3c (DONE — 2026-06-11): Fold-redundancy detection + canonical-label promotion.** Added `base_domain`, `_promote_findom_to_domain`, `_pairwise_tm`, `compute_cluster_fold_groups` (TM-align across cluster representatives with deterministic sampling, union-find merging, copy-aware label assignment), `resolve_within_member_base_domain_overlaps`, `write_combined_domain_fastas` (one FASTA per base domain, copy-aware headers). Refactored `process_orthogroup` to defer PDB uploads until after fold-redundancy (so per-(member, copy) PDBs land at canonical paths first time). New `enable_fold_grouping` flag; `paths.domain_pdb(og, accession, domain)` extended to accept label strings (`"domain3_copy2"`) for copies. **Exact validation against OG0001778 *final* output:** identical 4 canonical `domainN` labels, identical 90 parent accessions, identical 255 total rows, zero divergence in every domain. This is the output `domain_properties` and `domain_rf` consume — Phase 2.3 is feature-complete.

- [x] `paths.domain_pdb(og, accession, domain)` schema-fix: per-(OG, member, domain) URI, not per-(OG, domain), to match the legacy `{og}_{acc}_{label}.pdb` filename convention.
- [ ] Reference data plumbing in `lib/domain_splitting_refdata.py`:
  - `pfam_hmm_path(*, cfg=None) -> Path` — downloads + `hmmpress`es Pfam-A.hmm into `cfg.local_cache_dir / "pfam/"` on first call (~1.5 GB).
  - `ted_lookup_path(*, cfg=None) -> Path` — downloads TED bulk TSV into `cfg.local_cache_dir / "ted/"` on first call (~9.6 GB), filters to Aspergillus accessions (using the `present_genes` lookups), pickles the result.
  - Both raise a clear error if the reference data isn't ready and the auto-download is disabled (`download_refdata: false` in `pipeline.yaml`).
- [ ] Confirm HMMER (`hmmscan`, `hmmpress`, `hmmsearch`, `hmmbuild`) + `tmtools` (for TM-align) are available; document any conda install in `envs/`.
- [ ] Create `lib/domain_splitting.py` porting from `notebooks/domain/domain_splitting.ipynb`:
  - Sequence helpers: `degap_msa_to_fasta`, `base_domain`.
  - TED path: `get_ted_domains_for_orthogroup`, `resolve_ted_overlaps`, `cluster_ted_domains`.
  - Pfam path: `run_hmmscan`, `resolve_overlaps`, `assign_domain_labels`.
  - Projection: `project_missing_members`.
  - Fold redundancy: `compute_cluster_fold_groups`, `apply_fold_relabel`.
  - Output writers: `write_domain_fastas`, `write_combined_domain_fastas`, `write_orthogroup_domain_list`, `slice_orthogroup_pdbs`.
  - `process_orthogroup(og, *, cfg=None) -> dict` — pulls MSA + PDBs, runs the chosen pipeline (TED with Pfam fallback by default), writes domain FASTAs / PDBs / manifest / complete-members to S3 via `paths.*`.
- [ ] Create `steps/domain_splitting.py`:
  - `MODES = {"full", "domain_only"}`.
  - CLI flags: `--orthogroups`, `--config`, `--parallel`, `--force`, `--source {ted,pfam,auto}` (override `DOMAIN_SOURCE`), `--no-fold-grouping`.
- [ ] Tests:
  - Unit tests for the small helpers (`base_domain`, overlap resolvers, etc.).
  - Integration test mocked with a tiny TED lookup dict and a tiny Pfam fixture.
- [ ] Validation: run on OG0001778 + OG0000967 + OG0002186 (all have legacy outputs). Compare:
  - Domain count per OG (exact match).
  - Per-domain FASTA membership (set equality).
  - PDB slice ranges (exact match).

### 2.4 — Integration smoke (domain_only mode end-to-end)

- [x] `tests/test_integration_domain_only.py`:
  - Pick 3 small OGs that have legacy outputs.
  - Run `steps.domain_splitting → steps.domain_properties → steps.domain_rf` in sequence on those 3.
  - Assert: all expected S3 keys (`paths.domain_fasta`, `paths.domain_property_table`, `paths.domain_rf_summary`, ...) now exist.
  - Assert: the local summary CSVs each have 3 rows.
  - Marked `@pytest.mark.slow`; skipped by default.
- [x] One-liner driver script (`scripts/run_domain_only.sh` or a Makefile target) that ties the three CLIs together for ad-hoc local runs.

### Phase 2 acceptance

- [x] `pytest pipeline_refactor/tests/ -m "not s3 and not slow"` is green.
- [x] Each of the three step CLIs runs end-to-end on a 3-OG list and produces outputs at the canonical S3 paths.
- [x] For ≥3 OGs, the new pipeline's outputs match the legacy notebook's outputs within tolerance (exact match for deterministic fields; ε-tolerance for stochastic ML).
- [ ] All three legacy notebooks have a "thin wrapper" markdown cell at the top explaining that `aspergillus_bioutility.lib.<step>.process_orthogroup(...)` is the canonical entry point and the notebook is for single-OG interactive debugging.

## Phase 3 — implementation checklist

Four sub-steps, ordered smallest → largest (same logic as Phase 2 — pattern is now nailed down, do the easy ones first).

### 3.1 — `properties_outliers` (start here)

Whole-protein physchem outliers via PCA + IsolationForest. Algorithm is **identical** to `lib.domain_properties.run_outlier_analysis` — the difference is it consumes the NovelTree-produced per-OG full-protein property tables instead of the per-domain ones our domain-splitting step produces.

- [x] Create `pipeline_refactor/aspergillus_bioutility/lib/properties_outliers.py`:
  - Reuse `clean_sequence`, `_mad_z`, `_format_drivers`, `run_outlier_analysis` from `lib.domain_properties` rather than duplicating.
  - `_read_noveltree_property_table(og, *, cfg) -> pd.DataFrame` — reads the per-OG property table from `cfg.noveltree_properties_prefix + "{og}_summary_statistics.csv"` (or whichever filename convention NovelTree uses).
  - `_load_complete_members(og, *, cfg) -> set[str]` — reads `paths.complete_members(og)` (an S3 URI produced by `domain_splitting`). Optional: if the file doesn't exist we skip the "complete-members only" pass.
  - `process_orthogroup(og, *, cfg=None, force=False) -> dict` — runs outlier analysis twice (all proteins, complete-members only), writes the per-OG outlier TSV + PCA plot to S3, returns a summary dict.
- [x] Create `pipeline_refactor/aspergillus_bioutility/steps/properties_outliers.py`:
  - `MODES = {"full"}`. Skipped in `domain_only`.
  - CLI: `--orthogroups`, `--config`, `--parallel`, `--force`.
  - Writes the aggregated `paths.properties_outlier_index_local()` summary CSV.
- [x] Tests (`tests/test_properties_outliers.py`):
  - Unit test the property-table loader against a tiny mock CSV.
  - Integration test that runs `process_orthogroup` against a small mock S3 prefix (via moto) and asserts the outlier TSV shape.
- [x] Validation: cross-check against ≥1 OG's existing legacy outputs in `data/...` (TBD — the legacy notebook only produced inline figures, no on-disk TSVs we can diff against). Easier validation: cross-check that the *same* OGs are flagged as outliers in `--mode full` as in the standalone legacy run.

### 3.2 — `patristic_distances`

Per-OG pairwise patristic distance computation against two NovelTree tree sets (`original`, `time_calibrated`) plus joint discordance analysis.

- [x] Create `lib/patristic_distances.py`:
  - `process_one_og(og, tree_set, *, cfg) -> pd.DataFrame` — pull the OG's newick from `cfg.noveltree_tree_prefix + tree_set + "/"`, compute every pairwise patristic distance via `ete3.Tree.get_distance`, return long-form DataFrame.
  - `process_orthogroup(og, *, cfg=None, force=False) -> dict` — runs both tree sets, writes per-OG CSVs to `paths.patristic_csv(og, tree_set)`.
  - `aggregate_discordance(*, cfg) -> None` — final step that reads every per-OG CSV from S3, joins original vs time-calibrated per (OG, pair), fits per-OG regressions, writes `paths.og_discordance_summary_local()` (one row per OG) and `paths.pair_discordance()` (per-pair, large). This is the "aggregate after the per-OG fan-out" step.
- [x] Create `steps/patristic_distances.py`:
  - `MODES = {"full"}`.
  - Two sub-commands or two CLI runs: per-OG fan-out, then an aggregation pass.
- [x] Tests:
  - Unit test the patristic-from-tree helper against a tiny hand-crafted `ete3.Tree`.
  - Integration test: 3 mock newicks → assert per-OG CSV shape and discordance summary.
- [x] Validation: spot-check ≥3 OGs against `data/pairwise_patristic_distances/patristic_distances/*.csv.gz`.

### 3.3 — `tm_scores`

Per-OG all-vs-all TM-align of every member's AlphaFold PDB plus regression against sequence identity. Reuses the TM-align machinery we already wrote for `domain_splitting`'s fold-redundancy detection.

- [x] Create `lib/tm_scores.py`:
  - `_three_seq_identity_metrics(seq_a, seq_b) -> dict` — three identity metrics from the existing notebook (raw, ungapped, paired).
  - `_pdb_pair_tm(pdb_a, pdb_b) -> float | None` — reuse the helper from `lib.domain_splitting._pairwise_tm` (move it into a shared `lib/_tm.py` or import it).
  - `process_orthogroup(og, *, cfg=None, force=False) -> dict` — pull the OG's PDBs and MSA from S3, run all-vs-all TM-align in parallel, compute identity, write `paths.tm_pairs(og)` (the N²/2 pair CSV) and `paths.tm_plot(og)` (the regression PNG), append a row to the run summary.
- [x] Create `steps/tm_scores.py`:
  - `MODES = {"full"}`.
  - CLI flags `--parallel` (OGs in parallel) and `--threads` (cores for TM-align inside one OG).
- [x] Tests:
  - Unit-test the identity helpers against hand-crafted sequence pairs.
  - Integration smoke (marked slow) on one tiny OG.
- [x] Validation: spot-check ≥3 OGs against `data/tm_scores/results/*_pairs.csv`.

### 3.4 — `--mode full` integration smoke

- [x] Extend `tests/test_integration_domain_only.py` (or add a sibling `test_integration_full.py`) that adds the three whole-protein steps to the chain and asserts every expected output exists.
- [x] Add a `make run-full` Makefile target.

### Phase 3 acceptance

- [ ] `pytest pipeline_refactor/tests/ -m "not s3 and not slow"` is green.
- [ ] Each whole-protein step CLI runs end-to-end on a small OG list and produces outputs at the canonical S3 paths.
- [ ] For ≥3 OGs, the new pipeline's outputs match the legacy notebook's outputs within tolerance.

## Decisions

Log the decision + date for each as it lands, so future contributors don't have to re-derive them.

| Decided | Decision |
|---|---|
| 2026-06-11 | **S3 location.** All pipeline outputs live under `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/{run_id}/`. Co-exists with the existing AlphaFold PDB artifacts in the same bucket; the `aspergillus_bioutility_pipeline/` prefix scopes everything this pipeline writes. |
| 2026-06-11 | **Run-id convention.** Default is `${YYYY_MM}_${git_short_sha}` (e.g. `2026_06_abc1234`), auto-generated by the CLI when `--run-id` is not supplied. Date readability + code provenance + alpha-sortable. |
| 2026-06-11 | **Mode and the S3 prefix.** Shared namespace: `mode` is *not* in the path. Both `full` and `domain_only` write domain-step outputs to identical keys, so a `domain_only` run followed by `full` only pays for the whole-protein steps the second time. The orchestrator gates *which* rules run based on `mode`; the path scheme is mode-agnostic. |
| 2026-06-11 | **Project layout.** All refactor work lives under `pipeline_refactor/` — a sibling of the legacy `data/` and `notebooks/`. The legacy setup stays untouched so the two can be compared side-by-side during development. |
| 2026-06-11 | **Compute target.** Local for now. Snakemake will be invoked as `snakemake --cores N` against a developer box. Revisit when we hit a wall-clock ceiling we can't tolerate. |
| 2026-06-11 | **Existing `data/` outputs — promote or regenerate?** Regenerate. The first canonical pipeline run will produce every output from scratch through the orchestrator. Trades hours/days of compute for guaranteed reproducibility — every byte in the canonical S3 namespace will have been produced by the canonical code path at a known git SHA. The existing `data/` outputs stay in place as a reference for cross-checking the orchestrator's results during Phase 2 / Phase 3 validation, but they are *not* promoted to S3. |
| 2026-06-11 | **Domain RF granularity.** Per-OG fan-out (Option A): each Snakemake job processes one orthogroup and loops through its domains internally. Matches the existing notebook's per-OG aggregation (`domain_vs_og_rf/<OG>_domain_rf_summary.csv` is already one file per OG, not per domain), avoids re-architecting the aggregation step, and keeps the DAG to ~16k jobs instead of ~48k. Acceptable trade-off given we're on local compute; revisit if we move to a cluster where the variance in per-OG wall-clock causes load-balancing problems. |

## Open questions to resolve before starting

*All resolved.* Phase 1 is unblocked.
