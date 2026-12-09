# Architecture

How the high-throughput pipeline is built and why. Operational instructions live in `README.md`; what got built when lives in `CHANGELOG.md`; this document is the design rationale for someone reading the codebase cold.

## Scope

The pipeline converts the original notebooks into a single orchestrated DAG over the ~16,500-orthogroup NovelTree Aspergillus corpus — plus several derived per-OG steps that have no notebook precursor — then layers two post-pipeline analysis steps on top:

| Layer | Module | Source |
|---|---|---|
| Per-OG | `aspergillus_bioutility.steps.domain_splitting` | from `notebooks/legacy/domain_splitting.ipynb` |
| Per-OG | `aspergillus_bioutility.steps.domain_properties` | from `notebooks/legacy/domain_properties.ipynb` |
| Per-OG | `aspergillus_bioutility.steps.domain_rf` | from `notebooks/legacy/domain_tree_rf_discordance.ipynb` |
| Per-OG | `aspergillus_bioutility.steps.domain_scoping` | derived — per-(OG, domain) conservation + divergent-position tables (no notebook precursor) |
| Per-OG | `aspergillus_bioutility.steps.patristic_peripherality` | derived — per-(domain, leaf) MAD-z from the `domain_rf` trees (no notebook precursor) |
| Per-OG | `aspergillus_bioutility.steps.structural_peripherality` | derived — per-(domain, member) all-vs-all TM MAD-z (no notebook precursor) |
| Per-OG | `aspergillus_bioutility.steps.og_structural_alignment` | whole-protein + focal-domain superposition; drives the brief's 3D viewer (no notebook precursor) |
| Per-OG | `aspergillus_bioutility.steps.msa_complexity` | from `notebooks/legacy/msa_complexity.ipynb` (metrics only; optional Pythia section intentionally not ported) |
| Per-OG | `aspergillus_bioutility.steps.tm_scores` | from `notebooks/legacy/tmscore_vs_seqid.ipynb` |
| Per-OG | `aspergillus_bioutility.steps.patristic_distances` | from `notebooks/legacy/patristic_distances.ipynb` |
| Per-OG | `aspergillus_bioutility.steps.properties_outliers` | from `notebooks/legacy/properties_outliers.ipynb` |
| Post-pipeline | `pipeline/notebooks/make_figures.ipynb` (via `make figures`) | renders figures → S3 + local HTML gallery |
| Post-pipeline | `aspergillus_bioutility.steps.triage_outliers` | aggregates per-modality outliers, flags cross-modality candidates |

`msa_complexity` is a per-OG step (from `msa_complexity.ipynb`), but its **composite** difficulty score is corpus-relative (min-max + z-score across the whole run) so it is computed at **aggregate** time; triage consumes it as a covariate, not a modality. The notebook's optional Pythia phylogenetic-difficulty section (needs `pypythia` + `raxml-ng`) was intentionally **not** ported — out of scope. One-OG MSA+PDB recovery is now the `scripts/recover_og.py` CLI (was `notebooks/prep/recover_msa_and_pdbs.ipynb`). The reference/structure acquisition notebooks (`afdb_download.ipynb`, the structure + CATH prep) are a once-per-species-set **bootstrap**, not part of the analysis DAG — they are now ported to the Nextflow `acquire.nf` workflow (`steps/acquire/*`); see §5. All of the original notebooks now live under `notebooks/legacy/` as provenance only.

## Design goals

1. **Single entry point.** One command takes `--orthogroups og_list.txt` *or* `--orthogroups all` and triggers the DAG.
2. **One canonical OG list per run.** Every downstream step iterates the same resolved list — no step re-derives it.
3. **Selectable run mode.** `--mode {full,domain_only}` gates which rules run. `full` runs everything in scope. `domain_only` skips TM-score, full-sequence patristic distances, and whole-protein physchem PCA.
4. **Outputs addressable by a single path scheme.** Every per-OG artifact has one deterministic URI (local or S3) so any step can find any other step's output without hard-coded ad-hoc paths.
5. **Per-OG re-runnability.** If 15 of 16,000 OGs fail, the next invocation should only re-run those 15.
6. **Local repo stays small.** Per-OG large artifacts (alignments, trees, all-vs-all matrices, per-OG PDBs/FASTAs) live on S3; only small summary tables and the curated figures used in the report live locally.

## Run modes

`--mode` (or `mode:` in `pipeline.yaml`) selects between two DAG shapes. **`full` is a strict superset of `domain_only`:**

| Mode | Runs |
|---|---|
| `full` (default) | all eleven per-OG steps |
| `domain_only` | the eight domain-tier steps (`domain_splitting`, `domain_properties`, `domain_rf`, `domain_scoping`, `patristic_peripherality`, `structural_peripherality`, `og_structural_alignment`, `msa_complexity`); **skips** the three whole-protein steps `tm_scores`, `patristic_distances`, `properties_outliers` |

(See the per-step checkbox table in `README.md` → "Run modes" for what each step does. Note `og_structural_alignment` runs in both modes but takes its medoid reference from `tm_scores` in `full` and the median-length member in `domain_only`.)

Mode is enforced two ways: each step library exports a `MODES = {...}` set so the CLI driver can skip a step in the wrong mode, and the Nextflow workflow (`main.nf`) builds its target set conditionally on `--mode`. Whole-protein steps simply aren't emitted in `domain_only` mode, so the DAG is pruned automatically.

**Mode is not in the S3 prefix.** Both `full` and `domain_only` write their shared (domain-step) outputs to identical keys, so a `domain_only` run followed by a `full` run only re-runs the whole-protein steps.

## Architectural shape

### Project layout

All refactor code lives under `pipeline/` — a sibling of the legacy `notebooks/` and `data/`. The importable Python package is `aspergillus_bioutility/` (underscore, Python identifier rules). The conda environment, S3 bucket prefix, and `~/.cache/` dir all use `aspergillus-bioutility` (hyphen, distribution / shell convention). Both refer to the same project.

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

Canonical OG existence is defined by the presence of an MSA under the configured `noveltree.msa_prefix`. The listing is cached under `local.cache_dir/og_indexes/` by alignment source for 24 hours. Atomic writes protect the cache from partial writes.

### 2. Path abstraction — `aspergillus_bioutility/paths.py`

One module returns the canonical URI for every artifact. Every script imports this; no path is hard-coded anywhere else.

```python
def domain_fasta(og: str, domain: int) -> str: ...
def domain_pdb(og: str, accession: str, domain: int | str) -> str: ...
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
  msa_prefix:  s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/alignments/original/  # upstream NovelTree only; NOT used for slicing (see ARCHITECTURE.md §"Sequence source for slicing")
  tree_prefix: s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/gene_family_trees/
  properties_prefix: s3://arcadia-noveltree/.../protein_properties/.../aa-physical-properties/
  # OrthoFinder per-OG FASTAs — the canonical full (unaligned, untrimmed)
  # sequence source for domain slicing. Two parallel directories; we check
  # both in order. See ARCHITECTURE.md §"Sequence source for slicing" for the legacy WITCH coord-mismatch
  # this replaces.
  og_fasta_prefixes:
    - s3://arcadia-noveltree/.../orthofinder/mcl/species_tree_og_fas/
    - s3://arcadia-noveltree/.../orthofinder/mcl/gene_tree_og_fas/
  # Time-calibrated species tree (NovelTree). Consumed by the figures
  # notebook to render the species-tree-aligned architecture plot.
  species_tree_uri: s3://arcadia-noveltree/.../species_trees/time_calibrated/time_calibrated_species_tree.newick
afdb:
  bucket: alphafold-v6-aspergillus-structures   # PDBs at bucket root; outputs co-exist under aspergillus_bioutility_pipeline/
local:
  results_dir: data/
  cache_dir:   ~/.cache/aspergillus-bioutility/
```

`run_id` is part of every S3 path, so re-running with different parameters doesn't clobber an earlier run. `Config.fingerprint()` returns a deterministic 12-char hash of the run-affecting fields (excluding `run_id` and local paths); the pipeline writes a `pipeline.lock` JSON containing the hash on each run, and both the run and the figures notebook warn if a subsequent invocation sees a different hash. That detects "the summaries on disk were produced under a different config than the one I just loaded."

### 4. Per-step scripts — `aspergillus_bioutility/steps/<step>.py`

Each step has the same shape:

```bash
python -m aspergillus_bioutility.steps.tm_scores \
    --orthogroups og_list.txt \
    --config pipeline.yaml \
    --parallel 16
```

Triage uses `analysis.thresholds.peripherality_z` for both score scales. The retired `fdr_alpha` key has no effect.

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

### 5. Orchestration (Nextflow, local)

The DAG runs under **Nextflow, locally via `-profile local`** — every task calls the
`lib.*.process_orthogroup` layer directly. Nextflow was chosen because:

- Per-OG parallelism is first-class: the workflow fans each step out over the resolved OG list automatically.
- Per-OG re-runnability comes for free via `-resume` — a failed or stale (step, OG) task re-runs while the rest are cached.

**Sentinel-file pattern.** Idempotency depends on small local files the workflow can stat. The heavy per-OG artifacts (alignments, PDBs, trees) live on S3 via `paths.*`. To bridge: every per-OG task's tracked output is `data/summaries/_fragments/<run_id>/<step>/<og>.csv` — a single-row CSV containing whatever the step's `process_orthogroup` returned. An aggregate step concatenates all fragments into the canonical `paths.*_local()` summary CSV, so the final local output is identical to a sequential run. Fragment writes are atomic (tmp + rename) so a SIGKILL leaves the sentinel either absent or fully present — never corrupt. The sentinel/aggregate logic lives in `lib/aggregate.py` (`write_fragment` / `concatenate_fragments`); the per-OG dispatch is in `steps/run_step.py`.

**Mode handling.** The workflow reads `--mode` (or `mode:` in the YAML) and conditionally builds its target list. Steps for the wrong mode are simply not scheduled.

**Error handling.** Aggregation steps fail loudly (RuntimeError) when zero fragments exist but the OG list is non-empty, and warn when some fragments are missing — silently emitting empty aggregations was a stealth-failure-mode in earlier versions.

**Acquisition bootstrap — `acquire.nf`.** The reference/structure bootstrap (once per species set) is the separate `acquire.nf` workflow, porting the `notebooks/prep` + `notebooks/domain` acquisition steps. Its `acquire_structures` step also exposes a read-only `--verify` mode (a post-acquisition S3 integrity audit — UniProt-TSV accessions vs S3 PDBs vs S3 FASTA per proteome; makes S3 reads, downloads nothing; non-zero exit on missing structures / dups / overlap). Design detail lives in `pipeline/nextflow/README.md`.

## Sequence source for slicing — OG FASTA, not the WITCH MSA

**Guardrail:** `domain_splitting` slices every per-domain FASTA from
`noveltree.og_fasta_prefixes` — the OrthoFinder per-OG FASTAs (full, untrimmed
UniProt chains) — and **never** from `noveltree.msa_prefix` (the WITCH MSA). WITCH discards
insertion-only columns, so its residue indices don't line up with the full-chain domain-boundary
coordinates; slicing the MSA would silently return truncated or empty domains. Keep slicing on the
OG FASTA. (The WITCH MSA remains the correct input to the upstream NovelTree tree-building /
whole-protein steps.)

`og_fasta_prefixes` is a list to support OrthoFinder's two parallel outputs (`species_tree_og_fas/`, `gene_tree_og_fas/`) — neither is a strict superset of the other; the resolver tries each in order and returns the first hit.

## Domain splitting

Domain splitting has a single implementation: the structural fold-CATH path in
`lib/cath_domain_splitting.py::process_orthogroup_cath` (foldseek vs CATH50 → tiling →
structural subtyping), with shared helpers in `lib/domain_common.py`. It covers **structured
members only** and requires the CATH50 DB + domain list under `data/reference/` (config `cath.*`;
see `data/reference/README.md`) and `foldseek` on PATH.

The `run.supersplit` setting in `pipeline.yaml` is enabled by default.
With it enabled, when a `struct_subtype` recurs within one protein, it is
split into separate positional/structural slots (each its own `domainN`, no `_copy` pooling) with
segments assigned by TM to slot references; a segment spanning >1 slot is flagged `ambiguous` —
recorded in the manifest but excluded from every scored artifact (so it never enters an outlier
baseline). `structural_peripherality` skips `ambiguous` rows the same way it skips
`has_structure=False`.

The splitter emits the manifest / per-domain FASTAs / sliced PDBs via the shared downstream
writers (`slice_pdb_local`, `write_combined_domain_fastas`, `write_complete_members`,
`write_domain_manifest`) — plus `cath` / `struct_subtype` provenance columns and
`source=foldseek_cath`. So every downstream modality (physchem, structural, patristic,
`domain_rf`, scoping, figures, MCP, triage) reads one artifact schema and needs no
splitter-specific handling. The port/validation record is in `CHANGELOG.md`
(2026-07-03 / 2026-07-04 / 2026-07-06).

The **raw foldseek-vs-CATH50 hit table** (CATH-resolved, plus an `accession` column that joins to
the manifest's `query_name`) is kept at `paths.domain_hits(og)` —
`domain_splitting/hits/<OG>_cath50_hits.tsv.gz`. Nothing downstream reads it; it exists so a domain
call can be audited against the tiler's actual input, which otherwise dies with the search tempdir.
It is written *before* tiling, so it also lands for OGs that report `no_clusters` (but not for
`no_hits`, where there is nothing to write).

**Scaling note (future work).** fold-CATH runs one foldseek search *per OG*, reloading the
CATH50 DB each time — fine at hundreds of OGs, but the dominant overhead at thousands. For a
corpus-wide run, prefer a single foldseek search of all structures vs CATH50, then partition the
hits by OG. The per-OG form is the shipped v1; the one-swoop search is the optimization to reach for.

## Per-OG structural alignment (`og_structural_alignment`)

A per-OG DAG step that superposes every structured member into a common frame, feeding the
candidate brief's interactive 3D viewer. It runs in **both** modes (it only needs structures,
like `structural_peripherality`) and writes two artifacts:

- **Artifact A** (`paths.og_structural_alignment`, a JSON) — the machine-readable record: the
  reference accession, and per member a 4×4 transform, TM-to-reference, mean pLDDT, and the
  member's domain spans (from the manifest). It is the single file the viewer reads.
- **Artifact B** (`paths.og_superposed_bundle`, a tar.gz) — the pre-superposed PDBs + a
  `view.pml`, so the whole aligned set opens in PyMOL with no client-side maths.

Two superpositions are stored. The **whole-protein** fit lands each full chain on the OG
**medoid** (max mean whole-protein TM read from the `tm_scores` table when present; else the
median-length member — never a length outlier). Because that is a global optimum over the whole
chain, members with different domain content only align by compromise and the domain of interest
drifts. So for every base domain carried by **> 3 members** the step also computes a
**focal-domain-centred** transform: fit each carrier's focal-domain Cα onto a domain-specific
reference (the median-length carrier) and apply the result to the whole chain, so that domain
co-aligns across members regardless of the rest of the protein.

The per-domain transforms live **inside Artifact A** (`member.domain_transforms` /
`domain_tm`, plus a top-level `domains_precomputed`), not a separate artifact — so the brief
reads exactly one file, old artifacts without the field degrade gracefully to the whole-protein
frame, and the two frames stay coupled to one reference selection. The `process_orthogroup`
existence-skip means an artifact predating this feature is **not** rewritten by a normal run;
regenerating the per-domain transforms requires `force=True` (see the step CLI `--force`).

## Storage strategy (S3 vs local)

Rule of thumb: anything that scales with the number of OGs (or O(N²) per OG) goes to S3. Aggregated tables (one row per OG, or per OG-pair where the joint set is bounded) and the curated figures for the report stay local.

**One definition of the layout.** The key shapes below live in `asp_core.layout` (one builder
per artifact, plus `run_root(run_id)`); `paths.py` resolves them against the config-driven root
(`cfg.s3_bucket` / `cfg.s3_prefix`), so `pipeline.yaml` stays authoritative for the pipeline. The
MCP server and the brief/verify scripts read `asp_core.layout` directly — they run in a separate
conda env and cannot import the pipeline package — which is why the layout is shared vocabulary
rather than a pipeline-private detail. `pipeline/tests/test_paths.py` asserts every resolver equals
its layout key (and fails if a new resolver is added without a parity assertion), plus that
layout's defaults match `pipeline.yaml`.

| Step | Artifact | Storage | Why |
|---|---|---|---|
| Domain splitting | `domain_fastas/<OG>_domain<N>.fa`, `domain_pdbs/<OG>_domain<N>.pdb` | **S3** | Tens of thousands of files at full scale. |
| Domain splitting | `<OG>_domains.tsv` manifest, `complete_members/<OG>.tsv` | **S3** | One per OG; downstream steps need them. |
| Domain splitting | `hits/<OG>_cath50_hits.tsv.gz` (raw CATH-resolved foldseek hits) | **S3** | One per OG; audit trail for the tiler's input. |
| Domain splitting | Aggregated `domain_index.csv` (one row per (OG, domain)) | **Local** | Single small table; entry point for inspection. |
| Structural alignment | `structural_alignment/results/<OG>_alignment.json` (Artifact A: transforms + per-domain transforms) | **S3** | One per OG; read by the brief's 3D viewer. |
| Structural alignment | `structural_alignment/bundles/<OG>_superposed.tar.gz` (Artifact B: PyMOL bundle) | **S3** | Per-OG bundle of superposed PDBs. |
| Structural alignment | Aggregated `og_structural_alignment_index.csv` (one row per OG) | **Local** | Small status table. |
| TM-score | `tm_scores/results/{OG}_pairs.csv` (O(N²) per OG), `tm_scores/plots/{OG}_tm_vs_seqid.png` | **S3** | O(N²) blows up locally. |
| TM-score | Run summary CSV (one row per OG with slope, R², n) | **Local** | Small, used for plots in the report. |
| Patristic distances | `patristic/original/<OG>.csv.gz`, `patristic/time_calibrated/<OG>.csv.gz` | **S3** | Many medium-sized files. |
| Patristic distances | Combined `patristic/<tree_set>_all.csv.gz` (~65M rows) | **S3** | Too large for repo; rarely read interactively. |
| Patristic distances | `og_discordance_summary.csv` (one row per OG) | **Local** | Small. |
| Patristic distances | `pair_discordance.csv.gz` (per-pair) | **S3** | Pair-level table; large. |
| Properties outliers | Per-OG outlier TSVs, per-OG PCA figures | **S3** | Per-OG. |
| Properties outliers | Consensus outlier index (one row per protein flagged by both methods) | **Local** | The candidate list — used directly downstream and in the report. |
| Domain physchem | Per-domain property TSVs, per-OG diagnostic plots | **S3** | Many per-OG. |
| Domain physchem | Cross-domain consensus outlier table | **Local** | Small. |
| Domain RF | `domain_alignments/`, `domain_trees/`, `domain_matrices/`, `domain_patristic/` | **S3** | Massive — largest store by far. |
| Domain RF | `domain_vs_og_rf.csv` (one row per (OG, domain)) | **Local** | Small. |
| Domain scoping | `domain_scoping/<OG>_domain<N>_{conservation,divergent,struct_conservation,struct_divergent}.csv` | **S3** | Per-(OG, domain) lookup tables. |
| Domain scoping | Aggregated `domain_scoping_index.csv` (one row per OG) | **Local** | Small status table. |
| Patristic peripherality | `patristic_peripherality/<OG>_patristic_peripherality.csv` (per-(domain, leaf)) | **S3** | Per-OG. |
| Patristic peripherality | Aggregated `patristic_peripherality_index.csv` (one row per OG) | **Local** | Small. |
| Structural peripherality | `structural_peripherality/<OG>_structural_peripherality.csv` (per-(domain, member)), `structural_peripherality/pairs/<OG>_domain<N>_pairs.csv` | **S3** | Per-OG + O(N²) pair CSVs. |
| Structural peripherality | Aggregated `structural_peripherality_index.csv` (one row per OG) | **Local** | Small. |
| MSA complexity | `msa_complexity/<OG>_msa_complexity.csv` (raw components; one row per OG) | **S3** | Per-OG. |
| MSA complexity | Aggregated `msa_complexity_index.csv` (one row per OG + corpus-relative composite) | **Local** | Small; composite computed at aggregate time. |

### What "push to S3" actually means for compatibility

Three mechanical conventions:

1. **Path abstraction (§2) is the only place that knows S3 vs local.** Step scripts call `paths.tm_pairs(og)` and get back a URI; they don't `os.makedirs` or string-format paths themselves.
2. **Use `fsspec`/`s3fs` for I/O.** `pandas.read_csv("s3://...")`, `pandas.DataFrame.to_csv("s3://...")`, and `fsspec.open(uri, mode)` all work transparently. Where a tool *requires* a local path (`mafft`, `iqtree`, `TMalign`), the step script downloads the input(s) into a temp dir, runs the tool, then uploads the result back — wrapped in a `with paths.localised(uri) as local:` context manager.
3. **Manifest writes are atomic.** Each per-OG output is written to a `.partial` key and renamed on success. Idempotency depends on the target existing only if it's complete; S3 doesn't have true rename, so the convention is "write to `{key}.partial`, then `cp` to `{key}` and delete the partial."

### Compatibility across scripts

Two failure modes that bite when artifacts move to S3:

- **A downstream script hard-codes a local path that no longer exists.** Solved by making every cross-step lookup go through `paths.*`. A grep check could flag any string literal starting with `data/` outside `paths.py` (with an allow-list for the bootstrapping spots that load NovelTree inputs).
- **A downstream script reads a file before it's finished uploading.** Solved by the `.partial` rename convention plus the Nextflow DAG ordering.

## Post-pipeline analysis layer

Two post-pipeline steps turn the summary CSVs (+ per-OG S3 artifacts) into actionable views. In the Nextflow workflow they are wired as reduce steps (`TRIAGE` → `FIGURES`) after the aggregates; both also have their own Makefile target (`make triage` / `make figures`) for standalone use.

### `make figures` — per-OG plots on disk (mirrored to S3) + local HTML gallery

`pipeline/notebooks/make_figures.ipynb` reads the local summary CSVs and per-OG artifacts on S3, renders matplotlib figures, and writes each one to `data/figures/` (the gallery's source), then mirrors it to the run's S3 figures prefix via `aspergillus_bioutility.lib.figures.mirror_figure_to_s3(local_path, uri)`:

| Figure | Local (gallery source) | S3 mirror (durable copy) |
|---|---|---|
| Aggregate | `data/figures/aggregate/<name>.png` | `s3://.../figures/aggregate/<name>.png` |
| Per-OG | `data/figures/per_og/<OG>/<OG>_<name>.png` | `s3://.../figures/per_og/<OG>/<OG>_<name>.png` |

`aspergillus_bioutility.lib.figures.generate_gallery(...)` produces `data/figures/index.html` — one entry-point file the user opens in a browser. It links the on-disk PNGs via plain relative paths (no credentials, nothing expires), with `loading="lazy"` so a ~2,000-image gallery doesn't blow up on open. An anchor-link index across the top lets the reader jump to any OG without scrolling. To browse a run whose figures are only on S3, `scripts/build_gallery_for_run.py <run_id>` downloads them locally and renders the same gallery.

**Per-OG architecture views** — three coordinated variants, all writing through `_save_per_og(og, "<suffix>.png")`:

| Filename | What's on the y-axis | When to use it |
|---|---|---|
| `<OG>_architecture.png` | Member accessions in z-score order | The default — quick read of which proteins are outliers in which modalities, in a compact stack. |
| `<OG>_species_architecture.png` | Time-calibrated species tree (pruned to OG taxa) on the left; member proteins as stacked rows on the right. Multi-protein species span multiple rows with the leaf y-coord centered on them. | See whether outlier proteins cluster phylogenetically across species. |
| `<OG>_gene_tree_architecture.png` | OG gene family tree ("original" IQ-Tree, midpoint-rooted) on the left; one protein per leaf. | See whether outliers form a clade *within* the gene family — paralogs naturally separate. |

All three share `_color_for_labels` / `_draw_protein_row` / the outlier-suffix logic so colours and red labels are consistent across views.

This split keeps the heavy artifacts on S3 (so the local repo doesn't carry ~200 MB of PNGs per run) while still giving the researcher a single local URL to browse everything.

Set `analysis.presentation.figure_style` in `pipeline.yaml` for Nextflow and
`make figures`. It defaults to `arcadia`. The figures notebook and gallery code
in `lib/figures/` fall back to the default style when the Arcadia styling
package or fonts are unavailable. The standalone `build_figures_for_run.py`
script accepts `--style`. The HTML candidate brief uses a separate CSS palette
and embedded fonts in `scripts/brief_style.py`, selected with `--style` in the
brief rendering scripts.

### `make triage` — outlier ranking + cross-modality shortlist

`aspergillus_bioutility.lib.triage` aggregates each modality's outlier scores into a ranked candidate list. The three primary modalities are per-`(OG, domain, accession)` and share a uniform one-sided `z ≥ 3.5` outlier threshold (`DEFAULT_{PHYSCHEM,PATRISTIC,STRUCTURAL}_Z_THRESHOLD` in `lib/triage.py`):

- **Physchem peripherality** — per-`(OG, domain, parent_protein)` at `paths.physchem_peripherality(og, by_domain=True)`; the source CSV stores the raw `iso_score` alongside the `physchem_peripherality_z` derived from it (the raw statistic is what lets triage compute `physchem_effect`), and `is_physchem_outlier` is synthesized at read-time inside triage. The composite is built from features drawn from two **domain-level** data sources (see METHODS.md §1 for the full inventory): the **domain sequence** (BioPython ProtParam descriptors + `acid_charge_shift`, `cys_fraction`, `glyc_sequon_density`) and the **domain structure** (`surface_charge_at_pH7`, `surface_gravy`, `frac_charged_surface`, `n_salt_bridges_per100` — SASA computed on the member's *whole-protein* AlphaFold model in full-protein context, then restricted to the domain's residue range so inter-domain interfaces aren't mis-counted as surface; present only when the model was available). Whole-protein structure is *not* used here; that is the separate `full`-mode whole-protein physchem modality.
- **Patristic peripherality** — per-`(OG, domain, leaf)` at `paths.patristic_peripherality(og)`. MAD-z of mean patristic distance over the domain tree built by `domain_rf`.
- **Structural peripherality** — per-`(OG, domain, accession)` at `paths.structural_peripherality(og)`. MAD-z of mean TM-score from a full all-vs-all alignment of the sliced domain PDBs, computed against a **length-matched baseline**: members whose ungapped domain length sits outside `mean ± (2·SD + 5 aa)` are excluded from both the baseline and from receiving a z-score (TM-align is strongly length-sensitive), and carry `length_filtered=True` in the per-OG CSV — `cross_modality.csv` propagates this flag so consumers can see why a structural z came back NaN. Per-pair detail (TM + MSA-derived sequence identity + length-outlier flags) lives in `paths.domain_tm_pairs(og, domain)`; the figures notebook reads it to render the per-`(OG, domain)` TM-vs-sequence-divergence scatter that ports the legacy `domain_splitting` notebook's `plot_domain`.
- **Robinson-Foulds discordance** is per-`(OG, domain)` in `paths.domain_rf_combined_local()`; kept as a side table (`rf_top.csv`) for drill-down rather than joined into the per-protein cross-modality view.

The cross-modality join (`cross_modality.csv`) carries original and rescaled
scores and matching cutoff flags, raw effects, within-modality effect percentiles,
and scale-quality diagnostics. It computes no p/q values or FDR flags.

`z` ranks by original flag count and maximum score; `z_rescaled` (the default for new runs) uses rescaled
flags and maximum score; `effect` ranks directly by effect percentile and retains
original flags as context. Each row records `score_basis` and `sort_by`.
`asp_core.selection` supplies the shared selection/ranking rules for gallery,
MCP, plots and briefs. Missing scores never flag. CSV export schema 2 retains
both scales. Legacy p/q fields are ignored when reading older exports.

Set `analysis.thresholds.peripherality_z` (default 3.5) to change the screening
cutoff and rerun triage; the matching flags are refreshed without recomputing
scores. Regenerate figures to update static plots. No cutoff supplies calibrated
error-rate control. UniProt annotations are cached locally as before.

The step works in both run modes — it just skips modalities whose summary CSV doesn't exist (so a `domain_only` triage uses physchem + patristic + structural + RF; a `full` triage will also pick up whole-protein property outliers, TM-score deviations, and patristic discordance once the full pipeline runs).

Triage also emits **`data/figures/outlier_summary.csv`** (+ `.meta.json`) via `lib.figures.export_outlier_summary` — the flat, structured data handoff the MCP server reads. Producing it in triage (rather than only in the figures step) **decouples the MCP's data from the optional per-OG figure rendering**: at corpus scale you triage all OGs but plot only the shortlist, and the MCP still has every domain. The figures step re-emits the identical file (idempotent) so a standalone `make figures` stays self-sufficient.

### `outlier-scope` MCP server — interactive scoping

`mcp/server.py` (FastMCP, stdio) serves the triage outputs as MCP tools so an agent can scope candidates conversationally. Its Tier-1 data source is the triage-produced `outlier_summary.csv` (+ `.meta.json`), auto-detected as a sibling of `OUTLIER_HTML_PATH` (explicit `OUTLIER_CSV_PATH`/`OUTLIER_JSON_PATH` override it; the gallery `index.html` is only a last-resort fallback). Tier-1 tools read the loaded run (`get_outlier_summary`, `query_outlier_domains`, `list_functional_novelty_candidates`, `get_domain_detail`, `get_orthogroup_context`, `list_orthogroup_members`); Tier-2 tools lazily fetch per-OG S3 artifacts (`analyze_domain_divergence`, `analyze_structural_divergence`) or call UniProt (`get_uniprot_features`). A `get_literature` / `save_literature` pair reads and writes a run-scoped `literature.json` sidecar so an agent's concordance pass persists (and later reuses) curated references; `reload` forces a re-read. The tools' docstrings are the canonical reference — they self-document.

One tool reaches *outside* the loaded run: **`find_orthogroups_by_function`** bridges a functional name (a protein-name keyword or EC number) to OG ids across the **full OrthoFinder universe**, not just the run's triaged OGs. It resolves the query to UniProt seed accessions (scoped to a taxon), maps them to OGs via the OrthoFinder master `Orthogroups.txt` (downloaded once from `OUTLIER_ORTHOGROUPS_URI` and cached under `~/.cache/aspergillus-bioutility/`, then a fast local scan), and returns OGs ranked by seed-match count with size, species composition, and an `is_in_run` flag. Seed overlap is partial (the dataset uses specific proteome versions) so it returns a *ranked list* to confirm, not a single answer, and real families legitimately split across several OGs (paralogs / distinct CAZy families). This is the entry point when you start from "I care about enzyme X" rather than an OG id — e.g. wiring a literature-documented positive control into a future run.

## Decisions

Log of design decisions and when they were made, so future contributors don't have to re-derive them.

| Decided | Decision |
|---|---|
| 2026-06-11 | **S3 location.** All pipeline outputs live under `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/{run_id}/`. Co-exists with the existing AlphaFold PDB artifacts in the same bucket; the `aspergillus_bioutility_pipeline/` prefix scopes everything this pipeline writes. |
| 2026-06-11 | **Run-id convention.** Default is `${YYYY_MM}_${git_short_sha}` (e.g. `2026_06_abc1234`), auto-generated by the CLI when `--run-id` is not supplied. Date readability + code provenance + alpha-sortable. |
| 2026-06-11 | **Mode and the S3 prefix.** Shared namespace: `mode` is *not* in the path. Both `full` and `domain_only` write domain-step outputs to identical keys, so a `domain_only` run followed by `full` only pays for the whole-protein steps the second time. The orchestrator gates *which* rules run based on `mode`; the path scheme is mode-agnostic. |
| 2026-06-11 | **Project layout.** All refactor work lives under `pipeline/` — a sibling of the legacy `data/` and `notebooks/`. The legacy setup stays untouched so the two can be compared side-by-side during development. |
| 2026-06-11 | **Compute target.** Local for now. Snakemake will be invoked as `snakemake --cores N` against a developer box. Revisit when we hit a wall-clock ceiling we can't tolerate. |
| 2026-06-11 | **Existing `data/` outputs — promote or regenerate?** Regenerate. The first canonical pipeline run will produce every output from scratch through the orchestrator. Trades hours/days of compute for guaranteed reproducibility — every byte in the canonical S3 namespace will have been produced by the canonical code path at a known git SHA. The existing `data/` outputs stay in place as a reference for cross-checking the orchestrator's results during validation, but they are *not* promoted to S3. |
| 2026-06-11 | **Domain RF granularity.** Per-OG fan-out (Option A): each Snakemake job processes one orthogroup and loops through its domains internally. Matches the existing notebook's per-OG aggregation (`domain_vs_og_rf/<OG>_domain_rf_summary.csv` is already one file per OG, not per domain), avoids re-architecting the aggregation step, and keeps the DAG to ~16k jobs instead of ~48k. Acceptable trade-off given we're on local compute; revisit if we move to a cluster where the variance in per-OG wall-clock causes load-balancing problems. |
| 2026-06-12 | **Outlier-detection feature subset.** PCA + IsolationForest + Mahalanobis use 7 of the 10 BioPython physchem properties (excludes `molecular_weight`, `helix_fraction`, `sheet_fraction` — see `OUTLIER_FEATURE_EXCLUDE` in `lib/domain_properties.py`). All 10 are still computed and persisted to the per-domain property TSV for future analyses; only the outlier-detection step subsets. Rationale: molecular weight is dominated by length and adds little independent signal; helix/sheet fractions are sequence-derived predictions, noisy on short domains. |
| 2026-06-15 | **`MIN_N_FOR_OUTLIER` raised from 4 to 10.** At N=4 the PCA returns ~2 PCs and IsolationForest's trees have depth ≤2, so the scores are noise. N=10 is the practical floor where the methods discriminate reliably. OGs below the floor get `None` from `run_outlier_analysis` and are skipped downstream (logged at INFO). |
| 2026-06-15 | **`mode` excluded from `Config.fingerprint()`.** The Snakefile lets the operator override `mode` at invocation time via `--config mode=...`; that override doesn't round-trip into `Config`. Including `mode` in the fingerprint made `pipeline.lock`'s `config_hash` disagree with its recorded `mode`. Output paths are mode-agnostic anyway (full and domain_only share keys for shared steps), so the fingerprint shouldn't track mode. |
| 2026-06-15 | **End-of-OG sentinels in `domain_splitting` + `domain_properties`.** Cross-output atomicity gap: each step writes multiple per-OG outputs but `bio_io.open_for_write` only guarantees per-key atomicity. Skip-if-done at the top of `process_orthogroup` now checks the artifact written *last* (manifest in splitting; presence CSV in properties), so a crash anywhere between Phase 1 and Phase N leaves the sentinel absent → the next run picks up the OG from scratch. |
| 2026-06-15 | **Faster pairwise patristic distances.** Replaced ete3's per-pair `get_distance` (O(N²·h) with the constant of ete3's Python traversal) with `lib/patristic_distances.pairwise_patristic_matrix` — a single tree traversal builds per-leaf ancestor chains; each pair's LCA is then a dict lookup. ~5-10× faster on hundreds-of-leaves trees and used by both `domain_rf` and the whole-protein patristic step. |
| 2026-06-15 | **Triage step is post-pipeline, not orchestrated.** `make triage` runs *after* the per-modality steps finish. It's not in the Snakemake DAG because it reads only summary CSVs + per-OG artifacts (no heavy per-OG compute), runs in seconds-to-minutes for the whole corpus, and is what a human will iterate on (different thresholds, different gene-name lookups). Keeping it out of Snakemake means re-running it is a single command instead of a DAG invalidation. |
| 2026-06-15 | **Gene-name annotation via UniProt REST, cached.** Triage joins `gene_primary`, `protein_name`, `organism` from `rest.uniprot.org/uniprotkb/search` in a single batched query. Misses (accessions UniProt couldn't resolve) are cached as empty so we don't keep retrying. Cache location: `~/.cache/aspergillus-bioutility/uniprot_genes.json`. Rationale: identifier mapping is a presentation concern, not a pipeline concern; doing it once at triage time keeps the pipeline self-contained and the gene-name lookup re-runnable in seconds. |
| 2026-06-15 | **Figures to S3 by default; HTML gallery with presigned URLs.** `make figures` no longer caps at `MAX_PER_OG=50` and no longer drops thousands of PNGs into the repo. Default destination is S3 (`s3://.../figures/aggregate/`, `s3://.../figures/per_og/<OG>/`) and the only thing local is `data/figures/index.html` — a static HTML page that links every figure via a 7-day presigned URL with `loading="lazy"`. `FIGURES_DEST=local` falls back to the previous on-disk layout. Rationale: a corpus-scale run produces ~2,000 PNGs; keeping them on S3 mirrors the storage policy for every other per-OG artifact (alignments, trees, matrices) and still gives the user a single local entry point to browse everything. |
| 2026-06-16 | **`run_id: auto` is sticky.** Originally the auto-derivation re-evaluated `${YYYY_MM}_${git_short_sha}` on every `load_config` call, which meant any analysis spanning multiple commits scattered its S3 outputs across one prefix per HEAD. `load_config` now checks `data/summaries/pipeline.lock` first and reuses the recorded `run_id`; the auto-derivation only fires on the very first invocation. `make snakemake-clean` removes `pipeline.lock` to explicitly start fresh. The `RUN_ID_RE` was also relaxed from `[0-9a-f]{7,40}` (git SHA only) to `[A-Za-z0-9_\-]+` so operator-pinned labels (e.g. `2026_06_consolidated`) are first-class. |
| 2026-06-16 | **Snakefile `pipeline.lock` write is atomic.** Snakemake's `run:` directives re-evaluate the Snakefile in each worker process; with `--cores 8`, concurrent module-loads raced on truncate-then-write of the lock file, and one worker would observe an empty file and raise `JSONDecodeError`, killing whichever rule was scheduled at that moment. Now writes via tmp + `os.replace` with a PID + uuid suffix (same pattern as `orthogroups._write_cache`), and a corrupt-read is tolerated as "no prior lock". |
| 2026-07-07 | **Per-OG structural alignment + focal-domain superposition (`og_structural_alignment`).** Superposes an OG's structured members into a common frame for the brief's 3D viewer. Runs in **both** modes (structures-only, like `structural_peripherality`); the standalone step CLI's earlier `domain_only` skip was removed to match the Snakefile, whose rule + target were never mode-gated. Emits **Artifact A** (transforms JSON, read by the viewer) + **Artifact B** (PyMOL bundle of pre-superposed PDBs) — both per-OG, both S3. A **whole-protein** fit onto the OG medoid (max mean TM from `tm_scores`, else median-length member) scatters members of differing domain content because a rigid global fit can only compromise; so for each base domain carried by **> 3 members** (`MIN_DOMAIN_ABUNDANCE`) a **focal-domain-centred** transform is also computed — fit the focal domain's Cα onto the domain's median-length carrier, apply to the whole chain — so that domain co-aligns across members regardless of the rest of the protein (option B: chains kept, accessory domains fan out; the viewer's "domain only" toggle collapses to the focal domain). Per-domain transforms live **inside Artifact A** (`domain_transforms`/`domain_tm` + top-level `domains_precomputed`), not a separate file: the brief reads one artifact, pre-feature artifacts degrade gracefully to the whole-protein frame, and both frames stay tied to one reference choice. Regenerating an existing artifact with the per-domain fields requires `force=True` (the `process_orthogroup` existence-skip won't rewrite it otherwise). |
| 2026-06-25 | **Consensus-architecture reconciliation in `domain_splitting`.** TED parses each AlphaFold model independently and sometimes over-splits one bilobed/discontiguous domain into two interleaved domains in a low-confidence minority of an OG's members, while the high-confidence majority keeps it single — inconsistent domain counts across structurally identical members (OG0004809: 11/77, structurally ≈0.99 TM to the single-domain members). `reconcile_consensus_architecture` runs after clustering+projection, before slicing, and collapses a secondary cluster into the domain that contains it iff it is **minority** (`<0.5` of members) **and envelope-nested** (`≥0.8` containment in `≥0.8` of its members) **and low-confidence** (`≥0.5` TED `med`). Members with the containing domain have the nested hit dropped; mis-clustered orphans are relabelled to it. The three guards are required because an over-split and a real inserted domain are *geometrically* identical (both nested) — only the conjunction (a real family isn't a minority; real adjacent domains aren't nested; a confident real insertion isn't low-confidence) separates them. Considered and rejected a resolver-stage geometry fix (the over-split's segments interleave with — don't overlap — the host's, so segment/envelope containment can't see it) and a structural TM check (the envelope slices are nested by construction, so within-member TM is ~circular). Thresholds are module constants (`RECONCILE_*`); not in `Config.fingerprint()`, so a behavior change requires a fresh `run_id` to bypass the manifest-existence skip in `process_orthogroup` — the fingerprint only *warns* on mismatch, it does not invalidate per-OG outputs. |
| 2026-07-15 | **`outlier_summary.csv` handoff moved to triage (MCP decoupled from figures).** The flat CSV (+ `.meta.json`) the MCP server reads was previously written only by the figures/gallery step, so the MCP's data rode on the optional, expensive per-OG figure rendering. Extracted `lib.figures.export_outlier_summary` (sharing `_assemble_triage_rows` with `generate_gallery`, so the HTML blob and the CSV can't drift) and called it from `steps/triage_outliers.py`. Now triage produces the handoff; figures re-emits it idempotently for standalone `make figures`. Rationale: at the 16,500-OG scale we triage every OG but plot only the shortlist — the MCP must still see every domain. `effective_mode` is inferred from summary presence (matches the notebook). Verified: triage-produced CSV is a byte-equivalent frame to the figures-produced one (2338×63) and the 34 figures+triage tests pass. |
| 2026-07-22 | **Cross-domain (sibling) outlier context, 3-state.** A domain rarely stands alone — knowing that *other* domains of the same protein are also flagged (same modality = a repeated signal; different = a complementary one) materially changes how a candidate reads. `lib.triage.annotate_sibling_domains` groups the cross-modality frame by (orthogroup, accession) and writes per-row context columns (`sibling_flagged`, `sibling_same_modalities`, `sibling_diff_modalities`, counts) plus a canonical `protein_domain_signature` into `cross_modality.csv` — computed **once in triage** so gallery/MCP/brief all read it rather than recompute (or have the model narrate it per candidate). **The signature is 3-state** (`o` outlier / `-` tested-clean / `·` not-scored, order patristic/physchem/structural): a `-` must never conflate "tested-clean" with "no data". Per-modality state is `o` if flagged, `-` if the row has a z for that modality, else `·`. Crucially, a domain a protein *has* but that **no** modality scored would otherwise vanish from the join entirely — so `_load_domain_presence_inventory` recovers the full per-protein domain set from each OG's `domain_presence.csv` (`domains_present`) and those domains appear as all-`·`. The signature string is the single carrier: `build_sibling_context`/`parse_protein_signature` are shared; the brief imports them, MCP parses the string inline (it is intentionally dependency-free, no `aspergillus_bioutility` import) with a 2-state boolean fallback for pre-signature runs. Cost: one extra per-OG `domain_presence.csv` read at triage, proportionate to the per-OG modality reads triage already does; best-effort (a missing presence file just drops Case-1 recovery for that OG, Case-2 `·`/`-` still works from z-presence). Rejected the per-OG manifest as the inventory source (same cost, but `domain_presence.csv` already aggregates per-protein domain sets). |
| 2026-07-22 | Physchem explanations expose univariate standardized shifts and SHAP model attribution. Correction (2026-09-24): the forest uses unweighted standardized features; fixed weights apply only to PCA reference outputs. SHAP explains signed isolation path length, not additive anomaly-score units or biochemical causation. Positive attribution shares are explanatory only; unavailable SHAP does not affect flags. |
| 2026-07-28 | **Figures are local-first, S3-mirrored; gallery links local files (no presigned URLs).** Reversed the 2026-06-15 "figures to S3 by default, gallery via 7-day presigned URLs" decision. `make figures` now always writes every PNG to `data/figures/` (the gallery's source) AND mirrors it to the run's S3 figures prefix via `lib.figures.mirror_figure_to_s3`; there is no `FIGURES_DEST` toggle. `generate_gallery` links the on-disk PNGs by relative path, so opening `data/figures/index.html` needs no AWS credentials and nothing expires. Rationale: this is a private project, so the presigned-URL mechanism (mandatory TTL, 7-day AWS max, capability-link exposure) was the wrong posture — it made the browsable artifact ephemeral for no benefit. Local is the browse path; S3 is the durable/shareable copy. Removed `presigned_url`/`_s3_client`/`PRESIGNED_TTL_SECONDS`/`upload_pyplot_figure` and the gallery expiry note; `build_gallery_for_run.py` now downloads a non-active run's S3 figures locally and renders the same relative-path gallery. Disk cost is ~3 MB/OG. `MAX_PER_OG` caps corpus-scale figure generation. |
| 2026-07-28 | **All scientific tunables surfaced into `pipeline.yaml` (`run:` / `analysis:`); tunable CLI flags removed.** Every hardcoded scientific constant + tunable CLI flag / Nextflow param moved into two new `pipeline.yaml` blocks, read through nested typed sub-configs on `Config` (`cfg.run`, `cfg.analysis` — frozen dataclasses in `config.py`). One source of truth; `fingerprint()` now covers the `analysis` tunables + `run.supersplit`/`gating`, so retuning registers as config drift. Access is drill-free: `cfg` already reaches every `process_orthogroup`, so values are read at that boundary and concrete scalars pass into pure helpers (never `cfg` threaded through unrelated layers) — via the existing seams (`Params` built from cfg for domain_splitting, whole-`cfg` into `run_outlier_analysis`, reads inside `process_one_domain`). Single-sourced the values that were duplicated or applied twice: peripherality `z=3.5` (the two compute-time bake sites + triage), `length_sd`/`length_pad_aa`, `MIN_RESIDUES_FOR_TM`, `MIN_MEMBERS_WITH_STRUCTURE`. Removed `--supersplit`, the triage `--top-n`/`--*-z-threshold`/`--rf-threshold`/`--fdr-alpha`, figures `--style`/`--max-per-og`, the Nextflow `supersplit`/`figure_style`/`max_per_og` params, and the Makefile passthroughs; kept dispatch/resource/operational flags. **Kept hardcoded on purpose:** `asp_core/thresholds.py` (DRIVER_*/VMAX — a dependency-free contract the MCP server + brief renderer read out-of-band; moving it to run config would desync them), fixed RNG seeds + the sha1-derived IQ-TREE seed (reproducibility), mathematical constants (`_MAD_SCALE`, MAD/Iglewicz factors), and `MIN_RESIDUES_FOR_TM` (a method floor, single-sourced in `structure_comparison`). Deferred (still hardcoded, low value): `min_length`, `feature_weights`, `few_domain_min_missing`, foldseek `--max-seqs`, `subtype_method`. Verified: 331 fast tests + a one-OG `domain_only` end-to-end run fully cfg-driven. |
| 2026-09-23 | **Triage ordering is a presentation setting.** `analysis.presentation.triage_sort_by` defaults to `z` and is read by the shared local/Batch triage entry point. `--sort-by` provides a one-invocation override without changing scores or thresholds. Family statistics are computed before copy collapse; raw/effect follow the original-z winner and the scale diagnostic follows the independent rescaled-z winner, falling back to the original winner when older inputs lack rescaled scores. |
| 2026-09-24 | **One config and current-run drivers.** All Nextflow analysis stages use `params.config`; the retired split-config override is rejected. Reductions read the run-scoped S3 summaries after aggregate uploads finish, avoiding asynchronous local publication. Copy provenance follows original/rescaled score winners into presentation; unknown or differing copies have no shared span. Normal-tail/BH flags remain heuristic, with no calibrated FDR guarantee. Sole complete supersplit seeds retain positional slots but are unscored without independent references; execution failures and limited acquisition runs cannot establish completion. |
| 2026-12-06 | **Explicit orthogroup selection for Make runs.** `make nextflow` takes an `OG_SPEC` for each run. The [full-cohort selection commands](docs/aws-cohorts.md) record all families within the member limit and the families above it. The publication replays its pinned submission list from the archived run. |
| 2026-12-06 | **One threshold for the domain gate.** Fresh splits and results reconstructed from saved manifests both use `run.gating.min_domain_members`. The saved gate records the same threshold that determines whether an orthogroup proceeds. |
| 2026-12-08 | **Scope cached work to its inputs and destination.** Orthogroup listings are keyed by the alignment prefix. Acquisition checkpoints are keyed by the structure destination, and inventory completion records verify the structure and sequence destinations and both local lists. Nextflow records a config fingerprint and effective mode in the S3 run marker and checks them on resume. Legacy runs resume with a warning. |
| 2026-12-08 | **Use the worker configuration for run mode and figure dispatch.** Nextflow resolves the YAML mode and orthogroup figure cap during run preflight. An explicit CLI mode takes precedence. Domain splitting forwards the allocated CPU count to Foldseek, with four threads locally and eight on Batch. Whole-protein superposition reserves one CPU. The discordance reducer writes its tracked Nextflow output directly to the task directory. |

## Consumer integration sequence

The post-run tools are being integrated in four independently reviewable steps:

1. **Shared foundations (implemented):** stdlib-only run and exact domain/copy
   identities, shared property definitions, explicit score-basis provenance,
   consistent published-run discovery, saved brief pinning and run-isolated
   caches. Existing score interpretation and cohort eligibility remain intact.
2. **Artifact access (implemented):** shared verified retrieval for exports,
   selective explorer inputs, brief S3 artifacts and MCP Tier-2 evidence;
   revision-aware object caching, session inventory indexes, reusable sequence
   calculations and full-model SASA/contact data. Replaces the explorer's initial
   full-bundle download. Tier-1 session refresh and brief full-model acquisition
   now use this layer too (completed with step 4).
3. **Portable cohorts and exports (implemented):** versioned cohort JSON retains
   exact run/OG/domain datasets, background comparisons, selected references,
   avoid flags, provenance and sequence checksums. Browser imports, standalone
   HTML, property CSV and sequence FASTA use this representation. A stdlib-only
   Python reader/exporter enables later MCP/report consumers. Browser/Python
   parity tests protect the two runtime implementations; no scientific
   recalculation occurs on import.
4. **MCP and report handoffs (implemented):** stdlib evidence packets and offline
   Markdown read the saved cohort; paged MCP tools expose exact saved contexts
   without current-run joins. Candidate briefs can include that evidence, with
   span/sequence/model checks and a pinned cohort reference. S3 Tier-1 snapshots
   refresh through the shared revision cache on `reload()`; reports locate full
   models and species FASTAs from the selected run's saved configuration. See the
   [handoff workflow](docs/validation-og-explorer.md#use-a-saved-cohort-in-mcp-and-reports).

These boundaries apply to full NovelTree OG cohorts as well as selected subsets.
Human-ortholog mappings and any meeting annotations are optional context; neither
belongs in core identity, eligibility, artifact access or property calculation.

PRs are stacked in this order: each branch targets the preceding integration
branch, with foundations targeting `main`. Review each diff against its immediate
base and merge from the bottom up. After a parent merge, retarget/rebase the next
PR onto `main` as needed (especially after a squash merge), preserving only its
own commits. Do not merge a child before its dependencies.
