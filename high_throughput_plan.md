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

### 1. Orthogroup resolver — `bioutility/orthogroups.py`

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

### 2. Path abstraction — `bioutility/paths.py`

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
run_id: 2026_06_v1
mode: full          # or: domain_only
s3:
  bucket: arcadia-aspergillus-bioutility
  prefix: pipeline_outputs/{run_id}/{mode}
noveltree:
  msa_prefix:  s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/alignments/original/
  tree_prefix: s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/gene_family_trees/
  properties_prefix: s3://arcadia-noveltree/.../protein_properties/.../aa-physical-properties/
afdb:
  bucket: alphafold-v6-aspergillus-structures
local:
  results_dir: data/
  cache_dir:   ~/.cache/aspergillus-bioutility/
```

`run_id` is part of every S3 path, so re-running with different parameters doesn't clobber an earlier run.

### 4. Per-step scripts — `bioutility/steps/<step>.py`

Each in-scope notebook becomes a script with the same shape:

```bash
python -m bioutility.steps.tm_scores \
    --orthogroups og_list.txt \
    --config pipeline.yaml \
    --parallel 16
```

Internally:

- Import the per-OG processing function from a sibling pure-Python module (`bioutility/lib/tm_scores.py`) — this is where the existing notebook logic ends up.
- Loop (or `joblib.Parallel`) over the resolved OG list.
- For each OG: skip if `paths.<artifact>(og)` already exists, else compute and write.
- Append a row to the step's local **summary table** (one row per OG, joined later).

Each step also declares the modes it participates in:

```python
# bioutility/steps/tm_scores.py
MODES = {"full"}            # whole-protein step → skipped in domain_only

# bioutility/steps/domain_properties.py
MODES = {"full", "domain_only"}
```

The orchestrator (or the top-level CLI in the Make-fallback path) reads `MODES` and skips any step whose set doesn't contain the active mode. The original notebook stays as a thin wrapper that imports `bioutility.lib.tm_scores` for interactive inspection of a single OG — useful for debugging without touching the script.

### 5. Orchestration — Snakemake

Snakemake is the recommended orchestrator because:

- NovelTree (the upstream) already uses it, so the team's mental model carries over.
- Per-OG wildcards are first-class: `output: paths.tm_pairs("{og}")` and Snakemake fans out automatically.
- Built-in `--rerun-incomplete` and `--keep-going` give per-OG re-runnability for free.
- `snakemake.remote.S3` (or fsspec-flavored `storage`) handles S3 outputs as DAG nodes.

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
| 1 | `domain_splitting.ipynb` | `bioutility.steps.domain_splitting` | `full`, `domain_only` | TED/Pfam lookup + foldseek; moderate | Gates everything in steps 5, 6. Outputs feed steps 4, 5, 6 in `full` mode. |
| 2 | `tmscore_vs_seqid.ipynb` | `bioutility.steps.tm_scores` | `full` | TM-align is O(N²) per OG, can dominate wall-clock for big OGs | Skipped in `domain_only`. Needs `present_genes` lookups on S3. |
| 3 | `patristic_distances.ipynb` | `bioutility.steps.patristic_distances` | `full` | Light per OG; aggregation step concatenates to 65M-row long table | Skipped in `domain_only`. Expose a `--tree-set` flag for `original` vs `time_calibrated`. |
| 4 | `properties_outliers.ipynb` | `bioutility.steps.properties_outliers` | `full` | Light | Skipped in `domain_only`. Depends on step 1 for the complete-members lists when run in `full` mode. |
| 5 | `domain_properties.ipynb` | `bioutility.steps.domain_properties` | `full`, `domain_only` | Light per OG; many small files | Per-domain TSVs go to S3; per-OG outlier summary stays local. |
| 6 | `domain_tree_rf_discordance.ipynb` | `bioutility.steps.domain_rf` | `full`, `domain_only` | Heavy: MAFFT + IQ-TREE per (OG, domain) | Biggest job by far at scale; consider per-domain instead of per-OG fan-out. |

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

- **A downstream script hard-codes a local path that no longer exists.** Solved by making every cross-step lookup go through `paths.*`. Add a CI/grep check that flags any string starting with `data/orthogroup_` outside `paths.py`.
- **A downstream script reads a file before it's finished uploading.** Solved by the `.partial` rename convention plus Snakemake's DAG ordering. If we fall back to Make + joblib instead of Snakemake, the orchestrator must wait for all per-OG jobs of a step to finish before launching the next step.

## Proposed phased delivery

1. **Phase 1 — Foundations (no functional change).**
   - `bioutility/orthogroups.py` (resolver + CLI).
   - `bioutility/paths.py` and `pipeline.yaml`.
   - `bioutility/io.py` (localised + atomic S3 write helpers).
   - One smoke test: a script that resolves `--orthogroups all` and writes the OG list to a local CSV.

2. **Phase 2 — Refactor the gating step and the domain-only path.**
   - Convert `domain_splitting.ipynb` to `bioutility.steps.domain_splitting`.
   - Then `domain_properties` and `domain_rf`. This trio already supports the `domain_only` mode end-to-end, so we can ship and validate `--mode domain_only` before any whole-protein work lands.
   - Push outputs to S3 under the new path scheme. Update each notebook to be a thin wrapper for single-OG debugging.

3. **Phase 3 — Refactor the whole-protein steps (only needed for `full` mode).**
   - `tm_scores`, `patristic_distances`, `properties_outliers`. None of these block each other once the resolver and path layer exist.

4. **Phase 4 — Orchestration.**
   - Add a `Snakefile` (or Make + joblib fallback) that wires the steps together, reads `mode` from config, and prunes the DAG as described above.
   - Add an aggregation rule per step that pulls the per-OG summary rows into the local combined table.

5. **Phase 5 — Final report assembly.**
   - A small notebook (`pub/make_figures.ipynb`) that reads only the local summary tables and renders the curated figures. This is the only notebook a reader needs to re-run to reproduce the paper figures. It should branch on `mode` to omit whole-protein panels when run from a `domain_only` output set.

## Open questions to resolve before starting

- **Bucket name and prefix convention.** Do we have an `arcadia-aspergillus-bioutility` bucket, or should outputs go into an existing bucket under a dedicated prefix?
- **Compute target.** Local box, AWS Batch, Nextflow Tower, or an existing Arcadia HPC environment? This decides whether Snakemake submits via a profile or just `--cores N`.
- **Run-id convention.** Date-stamped (`2026_06_v1`) or git-SHA-stamped? Affects S3 lifecycle rules.
- **What to do with the existing `data/` outputs** from the current notebook runs — promote to the first canonical run, or wipe and re-generate from scratch under the new layout?
- **Domain RF granularity.** Fan out per `(OG, domain)` rather than per `OG`? Most OGs have ≤ 3 domains; a few have many. Per-domain jobs balance more evenly on a cluster.
- **`mode` and the S3 prefix.** The current draft puts `{mode}` in the S3 prefix so `full` and `domain_only` runs of the same OG list don't share output keys. The alternative is a single shared output namespace where both modes write to the same paths and `full` simply produces a superset — cheaper on storage and avoids redoing the domain steps when re-running in `full` mode after a `domain_only` run. Decide which behaviour we want before locking in the path scheme.
