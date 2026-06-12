# Architecture

How the high-throughput pipeline is built and why. Operational instructions live in `README.md`; what got built when lives in `CHANGELOG.md`; this document is the design rationale for someone reading the codebase cold.

## Scope

The pipeline converts six original notebooks into a single orchestrated DAG over the ~16,500-orthogroup NovelTree Aspergillus corpus:

| Original notebook | New module |
|---|---|
| `notebooks/domain/domain_splitting.ipynb` | `aspergillus_bioutility.steps.domain_splitting` |
| `notebooks/domain/domain_properties.ipynb` | `aspergillus_bioutility.steps.domain_properties` |
| `notebooks/domain/domain_tree_rf_discordance.ipynb` | `aspergillus_bioutility.steps.domain_rf` |
| `notebooks/full_sequence/tmscore_vs_seqid.ipynb` | `aspergillus_bioutility.steps.tm_scores` |
| `notebooks/full_sequence/patristic_distances.ipynb` | `aspergillus_bioutility.steps.patristic_distances` |
| `notebooks/full_sequence/properties_outliers.ipynb` | `aspergillus_bioutility.steps.properties_outliers` |

Explicitly out of scope: `afdb_download.ipynb` (one-off bootstrap), `recover_msa_and_pdbs.ipynb` (ad-hoc inspection), `msa_complexity.ipynb` (run once corpus-wide, not per-OG).

## Design goals

1. **Single entry point.** One command takes `--orthogroups og_list.txt` *or* `--orthogroups all` and triggers the DAG.
2. **One canonical OG list per run.** Every downstream step iterates the same resolved list — no step re-derives it.
3. **Selectable run mode.** `--mode {full,domain_only}` gates which rules run. `full` runs everything in scope. `domain_only` skips TM-score, full-sequence patristic distances, and whole-protein physchem PCA.
4. **Outputs addressable by a single path scheme.** Every per-OG artifact has one deterministic URI (local or S3) so any step can find any other step's output without hard-coded ad-hoc paths.
5. **Per-OG re-runnability.** If 15 of 16,000 OGs fail, the next invocation should only re-run those 15.
6. **Local repo stays small.** Per-OG large artifacts (alignments, trees, all-vs-all matrices, per-OG PDBs/FASTAs) live on S3; only small summary tables and the curated figures used in the report live locally.

## Run modes

`--mode` (or `mode:` in `pipeline.yaml`) selects between two DAG shapes:

| Mode | Domain splitting | Domain physchem | Domain RF | TM-score | Full-seq patristic | Whole-protein physchem PCA |
|---|---|---|---|---|---|---|
| `full` (default) | yes | yes | yes | yes | yes | yes |
| `domain_only` | yes | yes | yes | **skipped** | **skipped** | **skipped** |

Mode is enforced two ways: each step library exports a `MODES = {...}` set so the CLI driver can skip a step in the wrong mode, and the Snakefile's `rule all` builds its target list conditionally. Rules for skipped steps still exist in the Snakefile — Snakemake just doesn't invoke them because nothing depends on their outputs, so the DAG is pruned automatically.

**Mode is not in the S3 prefix.** Both `full` and `domain_only` write their shared (domain-step) outputs to identical keys, so a `domain_only` run followed by a `full` run only re-runs the whole-protein steps.

## Architectural shape

### Project layout

All refactor code lives under `pipeline_refactor/` — a sibling of the legacy `notebooks/` and `data/`. The importable Python package is `aspergillus_bioutility/` (underscore, Python identifier rules). The conda environment, S3 bucket prefix, and `~/.cache/` dir all use `aspergillus-bioutility` (hyphen, distribution / shell convention). Both refer to the same project.

### 1. Orthogroup resolver — `aspergillus_bioutility/orthogroups.py`

One module/CLI both notebooks and scripts call:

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

Canonical OG existence is defined by the presence of an MSA at `s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/alignments/original/<OG>.fa`. The listing is cached locally at `~/.cache/aspergillus-bioutility/og_index.json` with a 24-hour TTL; writes are atomic (PID + uuid tmp suffix + `os.replace`) so concurrent workers don't corrupt the file.

### 2. Path abstraction — `aspergillus_bioutility/paths.py`

One module returns the canonical URI for every artifact. Every script imports this; no path is hard-coded anywhere else.

```python
def domain_fasta(og: str, domain: int) -> str: ...
def domain_pdb(og: str, domain: int) -> str: ...
def tm_pairs(og: str) -> str: ...
def patristic_csv(og: str, tree_set: str) -> str: ...
# ...etc
```

Behaviour is controlled by a single `Config` object (§3). Each artifact has a known **storage class**: `s3` (per-OG, large) or `local` (aggregated, small). Read/write helpers in `aspergillus_bioutility/io.py` wrap `fsspec`/`s3fs` so callers don't care which side the URI is on.

### 3. Run config — `pipeline.yaml`

A single YAML file checked into the repo, with overrides via CLI or env:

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
  bucket: alphafold-v6-aspergillus-structures   # PDBs at bucket root; outputs co-exist under aspergillus_bioutility_pipeline/
local:
  results_dir: data/
  cache_dir:   ~/.cache/aspergillus-bioutility/
```

`run_id` is part of every S3 path, so re-running with different parameters doesn't clobber an earlier run. `Config.fingerprint()` returns a deterministic 12-char hash of the run-affecting fields (excluding `run_id` and local paths); the Snakefile writes a `pipeline.lock` JSON containing the hash on each run, and both the Snakefile and the figures notebook warn if a subsequent invocation sees a different hash. That detects "the summaries on disk were produced under a different config than the one I just loaded."

### 4. Per-step scripts — `aspergillus_bioutility/steps/<step>.py`

Each step has the same shape:

```bash
python -m aspergillus_bioutility.steps.tm_scores \
    --orthogroups og_list.txt \
    --config pipeline.yaml \
    --parallel 16
```

Internally:

- Import the per-OG processing function from a sibling pure-Python module (`aspergillus_bioutility/lib/tm_scores.py`).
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

The original notebook stays as a thin wrapper that imports `aspergillus_bioutility.lib.<step>` for interactive inspection of a single OG — useful for debugging without touching the script.

### 5. Orchestration — Snakemake

Snakemake is the orchestrator because:

- NovelTree (the upstream) already uses it, so the team's mental model carries over.
- Per-OG wildcards are first-class: `output: paths.tm_pairs("{og}")` and Snakemake fans out automatically.
- Built-in `--rerun-incomplete` and `--keep-going` give per-OG re-runnability for free.

**Sentinel-file pattern.** Snakemake's idempotency depends on small local files it can stat. The heavy per-OG artifacts (alignments, PDBs, trees) live on S3 via `paths.*`. To bridge: every per-OG rule's output is `data/summaries/_fragments/<step>/<og>.csv` — a single-row CSV containing whatever the step's `process_orthogroup` returned. An aggregate rule concatenates all fragments into the canonical `paths.*_local()` summary CSV, so the final local output is identical to a sequential `make run-full` run. Fragment writes are atomic (tmp + rename) so a SIGKILL leaves the sentinel either absent or fully present — never corrupt.

**Mode handling.** The Snakefile reads `config["mode"]` (passed in via `--config mode=domain_only` or via the YAML) and conditionally constructs the `rule all:` target list. Rules for skipped steps still exist but Snakemake won't invoke them.

**Error handling.** Aggregation rules fail loudly (RuntimeError) when zero fragments exist but the OG list is non-empty, and warn when some fragments are missing — silently emitting empty aggregations was a stealth-failure-mode in earlier versions.

## Storage strategy (S3 vs local)

Rule of thumb: anything that scales with the number of OGs (or O(N²) per OG) goes to S3. Aggregated tables (one row per OG, or per OG-pair where the joint set is bounded) and the curated figures for the report stay local.

| Step | Artifact | Storage | Why |
|---|---|---|---|
| Domain splitting | `domain_fastas/<OG>_domain<N>.fa`, `domain_pdbs/<OG>_domain<N>.pdb` | **S3** | Tens of thousands of files at full scale. |
| Domain splitting | `<OG>_domains.tsv` manifest, `complete_members/<OG>.tsv` | **S3** | One per OG; downstream steps need them. |
| Domain splitting | Aggregated `domain_index.csv` (one row per (OG, domain)) | **Local** | Single small table; entry point for inspection. |
| TM-score | `{OG}_pairs.csv` (O(N²) per OG), `{OG}_regression.png` | **S3** | O(N²) blows up locally. |
| TM-score | Run summary CSV (one row per OG with slope, R², n) | **Local** | Small, used for plots in the report. |
| Patristic distances | `patristic_distances/<OG>.csv.gz`, `..._time_calibrated/<OG>.csv.gz` | **S3** | Many medium-sized files. |
| Patristic distances | Combined `patristic_distances_all.csv.gz` (~65M rows) | **S3** | Too large for repo; rarely read interactively. |
| Patristic distances | `og_discordance_summary.csv` (one row per OG) | **Local** | Small. |
| Patristic distances | `pair_discordance.csv.gz` (per-pair) | **S3** | Pair-level table; large. |
| Properties outliers | Per-OG outlier TSVs, per-OG PCA figures | **S3** | Per-OG. |
| Properties outliers | Consensus outlier index (one row per protein flagged by both methods) | **Local** | The candidate list — used directly downstream and in the report. |
| Domain physchem | Per-domain property TSVs, per-OG diagnostic plots | **S3** | Many per-OG. |
| Domain physchem | Cross-domain consensus outlier table | **Local** | Small. |
| Domain RF | `domain_alignments/`, `domain_trees/`, `domain_matrices/`, `domain_patristic/` | **S3** | Massive — largest store by far. |
| Domain RF | `domain_vs_og_rf.csv` (one row per (OG, domain)) | **Local** | Small. |
| Domain RF | `domain_patristic_all.csv.gz` (concatenated long form) | **S3** | Large. |

### What "push to S3" actually means for compatibility

Three mechanical conventions:

1. **Path abstraction (§2) is the only place that knows S3 vs local.** Step scripts call `paths.tm_pairs(og)` and get back a URI; they don't `os.makedirs` or string-format paths themselves.
2. **Use `fsspec`/`s3fs` for I/O.** `pandas.read_csv("s3://...")`, `pandas.DataFrame.to_csv("s3://...")`, and `fsspec.open(uri, mode)` all work transparently. Where a tool *requires* a local path (`mafft`, `iqtree`, `TMalign`), the step script downloads the input(s) into a temp dir, runs the tool, then uploads the result back — wrapped in a `with paths.localised(uri) as local:` context manager.
3. **Manifest writes are atomic.** Each per-OG output is written to a `.partial` key and renamed on success. Snakemake's idempotency depends on the target existing only if it's complete; S3 doesn't have true rename, so the convention is "write to `{key}.partial`, then `cp` to `{key}` and delete the partial."

### Compatibility across scripts

Two failure modes that bite when artifacts move to S3:

- **A downstream script hard-codes a local path that no longer exists.** Solved by making every cross-step lookup go through `paths.*`. A grep check could flag any string literal starting with `data/` outside `paths.py` (with an allow-list for the bootstrapping spots that load NovelTree inputs).
- **A downstream script reads a file before it's finished uploading.** Solved by the `.partial` rename convention plus Snakemake's DAG ordering.

## Decisions

Log of design decisions and when they were made, so future contributors don't have to re-derive them.

| Decided | Decision |
|---|---|
| 2026-06-11 | **S3 location.** All pipeline outputs live under `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/{run_id}/`. Co-exists with the existing AlphaFold PDB artifacts in the same bucket; the `aspergillus_bioutility_pipeline/` prefix scopes everything this pipeline writes. |
| 2026-06-11 | **Run-id convention.** Default is `${YYYY_MM}_${git_short_sha}` (e.g. `2026_06_abc1234`), auto-generated by the CLI when `--run-id` is not supplied. Date readability + code provenance + alpha-sortable. |
| 2026-06-11 | **Mode and the S3 prefix.** Shared namespace: `mode` is *not* in the path. Both `full` and `domain_only` write domain-step outputs to identical keys, so a `domain_only` run followed by `full` only pays for the whole-protein steps the second time. The orchestrator gates *which* rules run based on `mode`; the path scheme is mode-agnostic. |
| 2026-06-11 | **Project layout.** All refactor work lives under `pipeline_refactor/` — a sibling of the legacy `data/` and `notebooks/`. The legacy setup stays untouched so the two can be compared side-by-side during development. |
| 2026-06-11 | **Compute target.** Local for now. Snakemake will be invoked as `snakemake --cores N` against a developer box. Revisit when we hit a wall-clock ceiling we can't tolerate. |
| 2026-06-11 | **Existing `data/` outputs — promote or regenerate?** Regenerate. The first canonical pipeline run will produce every output from scratch through the orchestrator. Trades hours/days of compute for guaranteed reproducibility — every byte in the canonical S3 namespace will have been produced by the canonical code path at a known git SHA. The existing `data/` outputs stay in place as a reference for cross-checking the orchestrator's results during validation, but they are *not* promoted to S3. |
| 2026-06-11 | **Domain RF granularity.** Per-OG fan-out (Option A): each Snakemake job processes one orthogroup and loops through its domains internally. Matches the existing notebook's per-OG aggregation (`domain_vs_og_rf/<OG>_domain_rf_summary.csv` is already one file per OG, not per domain), avoids re-architecting the aggregation step, and keeps the DAG to ~16k jobs instead of ~48k. Acceptable trade-off given we're on local compute; revisit if we move to a cluster where the variance in per-OG wall-clock causes load-balancing problems. |
| 2026-06-12 | **Outlier-detection feature subset.** PCA + IsolationForest + Mahalanobis use 9 of the 12 BioPython physchem properties (excludes `molecular_weight`, `helix_fraction`, `sheet_fraction` — see `OUTLIER_FEATURE_EXCLUDE` in `lib/domain_properties.py`). All 12 are still computed and persisted to the per-domain property TSV for future analyses; only the outlier-detection step subsets. Rationale: molecular weight is dominated by length and adds little independent signal; helix/sheet fractions are sequence-derived predictions, noisy on short domains. |
