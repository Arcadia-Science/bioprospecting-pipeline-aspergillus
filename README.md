# 2026-aspergillus-bioutility

A high-throughput pipeline for identifying proteins with putative **bio-utility** across the Aspergillus tree of life. The pipeline takes the ~16,500 orthogroups from a NovelTree Aspergillus run and produces, per orthogroup, a set of structural, phylogenetic, and physicochemical outlier scores. A post-pipeline triage step (`make triage`) fuses those modality-specific scores into a single cross-modality candidate list — proteins flagged by ≥2 independent modalities, annotated with UniProt gene names — with implications for *in silico* bioprospecting and the study of fungal diversity.

---

## Repository structure

```
.
├── pipeline/              # The active high-throughput pipeline
│   ├── aspergillus_bioutility/     # Installable Python package
│   │   ├── lib/                    # Processing logic (per-OG + post-pipeline)
│   │   │   ├── domain_common.py        # per-OG, in DAG (shared domain-splitting helpers)
│   │   │   ├── cath_domain_splitting.py # per-OG, in DAG (fold-CATH domain-splitting method, structural)
│   │   │   ├── domain_properties.py    # per-OG, in DAG
│   │   │   ├── domain_rf.py            # per-OG, in DAG
│   │   │   ├── msa_complexity.py       # per-OG, in DAG (alignment-difficulty metrics + composite)
│   │   │   ├── tm_scores.py            # per-OG, in DAG (full mode)
│   │   │   ├── patristic_distances.py  # per-OG, in DAG (full mode)
│   │   │   ├── properties_outliers.py  # per-OG, in DAG (full mode)
│   │   │   ├── figures.py              # post-pipeline: PNG → S3 + HTML gallery
│   │   │   └── triage.py               # post-pipeline: ranked outliers + UniProt
│   │   ├── steps/                  # CLI drivers (11 per-OG step CLIs + triage; run_step/aggregate_step/make_figures for Nextflow)
│   │   ├── orthogroups.py          # OG resolver (`all` or a text file)
│   │   ├── paths.py                # Canonical S3/local URI scheme
│   │   ├── io.py                   # fsspec + atomic-write + listdir_cached
│   │   └── config.py               # `pipeline.yaml` loader + fingerprint
│   ├── notebooks/
│   │   └── make_figures.ipynb      # `make figures` runs this in-place
│   ├── pipeline.yaml               # Canonical run config (run_id, mode, S3 paths, …)
│   ├── pyproject.toml              # `pip install -e pipeline/` to install
│   ├── nextflow/                   # Nextflow orchestrator (local) — main.nf, acquire.nf,
│   │                               # modules/, nextflow.config; see its README.md
│   └── tests/                      # ~280 offline + 2 slow integration tests
│
├── notebooks/                      # Legacy/reference single-OG notebooks
│   └── legacy/                     # all fully captured by lib/steps — provenance only (see notebooks/legacy/README.md)
│
├── data/                           # Inputs (gitignored except for tracked indices)
│   ├── protein_structures/alphafold/pdb_accessions/   # *_present_genes.txt per proteome
│   ├── reference/                                       # CATH50 foldseek DB + domain list (fold-CATH method; see reference/README.md)
│   ├── summaries/                                       # ⬅ Pipeline writes here (aggregated CSVs)
│   ├── figures/                                         # `make figures` — local HTML gallery
│   └── triage/                                          # `make triage` — ranked candidates
│
├── envs/dev.yml                    # Conda environment specification
├── Makefile                        # Common targets (lint, nextflow, figures, triage, …)
├── ARCHITECTURE.md                 # How the pipeline is built and why
├── Methods.md                      # Scientific methods + tool/version provenance
└── CHANGELOG.md                    # What got built when
```

---

## What the pipeline does

Per orthogroup, the pipeline runs **eleven** steps (which fall naturally into two groups):

### Domain steps — run in both modes

| # | Step | What it does |
|---|---|---|
| 1 | `domain_splitting` | Annotates each member with domain boundaries; emits per-OG domain FASTAs, sliced PDBs, and a manifest — the **root gate** every other step depends on. Uses the structural **fold-CATH** method (foldseek vs CATH50) plus the `SUPERSPLIT` modifier — see **Domain splitting** below. |
| 2 | `domain_properties` | Per-domain physicochemical analysis. Computes ~13 sequence-derived BioPython properties per length-filtered sequence (all persisted in the per-domain property TSV) and runs PCA + IsolationForest + Mahalanobis outlier detection on a 10-feature sequence subset (excludes `molecular_weight`, `helix_fraction`, `sheet_fraction` — see `OUTLIER_FEATURE_EXCLUDE`), plus structure-aware surface features when a sliced PDB is available. Rolls per-domain iForest scores up to a per-protein "physchem peripherality" z-score. Reports per-feature **drivers in two signals**: the univariate z (how unusual a property is on its own) and a **SHAP IsolationForest attribution** (how much the fitted model actually used that property to flag the domain) — both surfaced side-by-side in the gallery and briefs (see `Methods.md`). |
| 3 | `domain_rf` | For each (OG, domain): align with MAFFT → build tree with IQ-TREE → compute pairwise patristic distances → compute Robinson-Foulds distance vs the parent OG's full-protein tree. Surfaces domains whose phylogeny disagrees with the protein's. |
| 4 | `domain_scoping` | Per-(OG, domain) precompute: per-column sequence conservation + per-member divergent-conserved positions (and their structural equivalents). Reads the per-domain MSA from `domain_rf`, so it depends on both `domain_splitting` and `domain_rf`. Produces cheap lookup tables the MCP scoping server + the alignment-figure renderer read without re-parsing the MSA. |
| 5 | `patristic_peripherality` | Per-(OG, domain, leaf) MAD-z of mean patristic distance over the domain tree from step 3. High `z` = leaf sits on a long, lonely branch. Outlier flag at `z ≥ 3.5` (`DEFAULT_PATRISTIC_Z_THRESHOLD`). |
| 6 | `structural_peripherality` | Full all-vs-all TM-align over the sliced domain PDBs → per-`(OG, domain, accession)` MAD-z of mean TM-score vs the length-matched bulk (length outliers excluded from the baseline — see `Methods.md`). Outlier flag at `z ≥ 3.5`. Also writes a per-pair TM/identity CSV. |
| 7 | `og_structural_alignment` | Per-OG whole-protein superposition: TM-aligns every structured member onto the OG **reference** (the `tm_scores` medoid in `full`, the median-length member in `domain_only`) + focal-domain-centred transforms, emitting a transforms JSON (drives the brief's 3D viewer) + a PyMOL bundle. Runs in both modes; details in `ARCHITECTURE.md`. |
| 8 | `msa_complexity` | Per-OG alignment-difficulty metrics from the whole-OG NovelTree MSA (column entropy, gap fraction, length CV, sampled pairwise identity) → a **composite difficulty** score. No upstream dep (reads only the MSA, runs parallel to `domain_splitting`). The composite is **corpus-relative** (min-max + z-score across the whole run) so it is computed at aggregate time, not per-OG. Triage consumes it as a **covariate** (`in_high_difficulty_alignment`), NOT as a modality. |

### Whole-protein steps — only in `--mode full`

| # | Step | What it does |
|---|---|---|
| 9 | `tm_scores` | All-vs-all TM-align of every member's AlphaFold structure, joined with three sequence-similarity metrics (column identity, shorter-sequence identity, BLOSUM62-normalised) read from the MSA columns. |
| 10 | `patristic_distances` | Per-OG pairwise patristic distances against two NovelTree tree sets (`original` sequence-divergence, `time_calibrated` reconciled) plus per-OG regression forced through the origin → per-pair residual z-scores flag rate departures. |
| 11 | `properties_outliers` | Whole-protein PCA + IsolationForest + Mahalanobis on NovelTree's pre-computed per-OG physicochemical property tables. |

### Domain splitting — the root gate

Step 1 (`domain_splitting`) defines domains **purely by structural search against CATH**, and
its boundaries/labels flow into every downstream per-domain result:

| How domains are defined | Members covered | Needs |
|---|---|---|
| foldseek `easy-search` of each AlphaFold structure vs **CATH50** → greedy trim-or-reject tiling → structural subtyping within each CATH superfamily | **Structured members only** (no AlphaFold model ⇒ skipped) | foldseek + CATH50 DB (local) |

**`SUPERSPLIT` (critical — ON by default).** A structural subtype that
recurs *within a single protein* (e.g. a helicase's two RecA-like lobes) gets its **own**
`domainN` slot rather than being pooled into `_copy1` / `_copy2` slots of one domain — which
shapes the domain inventory, the per-domain alignments/trees, and therefore every outlier score.
Segments that span more than one slot are flagged `ambiguous` and excluded from outlier
detection. To pool copies into one domain instead, set `SUPERSPLIT=false`. Run commands: see
**Running domain splitting** below.

### Post-pipeline analysis — run after the DAG finishes

Under Nextflow these two steps are wired as reduce steps after the aggregates, and each also has a standalone `make` target. Both read the pipeline's outputs, turn them into actionable views, and can be re-run independently.

| Step | What it does |
|---|---|
| `make figures` | Re-executes `pipeline/notebooks/make_figures.ipynb`. Renders 6 aggregate plots + per-OG plots: **three architecture variants** (linear `<OG>_architecture.png`, species-tree-aligned `<OG>_species_architecture.png`, gene-tree-aligned `<OG>_gene_tree_architecture.png`), RF-per-domain, outlier PCA, multi-modality domain trees with 3 dots per tip, TM-vs-sequence-divergence per `(OG, domain)`. Default destination is S3 (`s3://.../figures/`); a local HTML gallery at `data/figures/index.html` embeds 7-day presigned URLs so you can browse every figure in a browser without downloading anything. `FIGURES_DEST=local` reverts to on-disk only. **Styling:** figures now default to the Arcadia Science style guide (`STYLE=arcadia` — colours + Atkinson fonts via `arcadia_pycolor`, plus the branded gallery chrome); it falls back to the legacy style automatically if `arcadia_pycolor`/the Atkinson fonts aren't installed. Use `STYLE=default` for the legacy look or `STYLE=arcadia_accessible` for the WCAG 2.1 AA variant. |
| `make triage` | Aggregates per-modality outlier scores into a ranked candidate list. Joins `physchem_top.csv` · `patristic_top.csv` · `structural_top.csv` (all per-`(OG, domain, accession)` at `|z| ≥ 3.5`) into `cross_modality.csv` — proteins flagged by ≥2 modalities sort to the top, three-of-three sit at the very top. `rf_top.csv` (per-`(OG, domain)` tree discordance) is kept as a side table for drill-down. UniProt gene names + species are pulled from `rest.uniprot.org` (cached locally so re-runs are free) so the shortlist isn't just opaque accessions. |

An optional MCP server in `mcp/` exposes the gallery's triage data + S3 artifacts to
Claude Code for outlier scoping — see `mcp/README.md` for setup and
`.claude/skills/outlier-scoping/SKILL.md` for the methodology (loaded on-demand, so it
stays out of the way during pipeline work).

---

## Run modes

Two modes, selectable via `pipeline.yaml` or `--mode` (Nextflow). **`full` is a strict
superset of `domain_only`** — it runs every domain step and adds the three whole-protein
metrics on top. `domain_splitting` is the mandatory root gate; everything depends on it,
so you always get it.

| Step | What it does | `domain_only` | `full` |
|---|---|:---:|:---:|
| `domain_splitting` | Annotate domain boundaries; emit per-OG domain FASTAs, sliced PDBs + manifest (**root gate** — all other steps depend on it). | ✅ | ✅ |
| `domain_properties` | Per-domain physicochemical outlier detection (BioPython props → PCA + IsolationForest + Mahalanobis). | ✅ | ✅ |
| `domain_rf` | Per-domain MAFFT + IQ-TREE tree, then Robinson-Foulds distance vs the parent OG's protein tree. | ✅ | ✅ |
| `domain_scoping` | Per-(OG, domain) per-column conservation + divergent-position tables (fast lookups for scoping + figures). | ✅ | ✅ |
| `patristic_peripherality` | Per-(domain, leaf) MAD-z of mean patristic distance — flags long, lonely branches. | ✅ | ✅ |
| `structural_peripherality` | Per-(domain, member) all-vs-all TM-align MAD-z — structural outliers within a domain family. | ✅ | ✅ |
| `og_structural_alignment` | Whole-protein superposition onto the OG reference → transforms JSON + PyMOL bundle.¹ | ✅ | ✅ |
| `msa_complexity` | Per-OG alignment-difficulty metrics + corpus-relative composite (triage **covariate**, not a modality). | ✅ | ✅ |
| `tm_scores` | Whole-protein all-vs-all TM-align + sequence-similarity regression (**O(N²)** — the wall-clock driver). | ❌ | ✅ |
| `patristic_distances` | Whole-protein patristic distances vs two NovelTree tree sets + cross-tree-set discordance. | ❌ | ✅ |
| `properties_outliers` | Whole-protein PCA + IsolationForest on NovelTree's per-OG property tables. | ❌ | ✅ |

¹ `og_structural_alignment` runs in both modes, but the reference differs: the deterministic
`tm_scores` medoid in `full`, the median-length member in `domain_only`.

**Typical wall-clock (6 OGs on 4 cores):** `domain_only` ~30 min · `full` ~24 h (TM-align dominates).

The S3 namespace is **shared** across modes — running `domain_only` first and then `full` only re-runs the three whole-protein steps; the domain outputs are reused.

---

## Installation

The pipeline expects a conda environment named `aspergillus-bioutility-env`. The shipped
`envs/dev.yml` is self-contained — it pulls the full scientific stack **and** every external
binary the pipeline shells out to (MAFFT, IQ-TREE, **foldseek**; plus HMMER, retained for future
use), plus the pip-only deps (`tmtools`). No separate bio-tools install is needed.

```bash
# 1. Clone
git clone https://github.com/Arcadia-Science/2026-aspergillus-bioutility
cd 2026-aspergillus-bioutility

# 2. Conda env — installs the scientific stack + all external binaries + pip deps
mamba env create -n aspergillus-bioutility-env --file envs/dev.yml
conda activate aspergillus-bioutility-env

# 3. Install the shared-vocabulary + pipeline packages (editable). These two
#    local packages are NOT installed by the conda env above — conda runs its
#    pip step from a temp dir where a relative editable path fails — so install
#    them here, from the repo root. asp-core first (the pipeline imports it).
#    Add the optional `figures` extra for Arcadia figure styling:
#      pip install -e 'pipeline/[dev,figures]'
pip install -e asp-core/
pip install -e 'pipeline/[dev]'

# 4. Verify — the four external binaries + both packages + the test suite
which mafft iqtree hmmscan foldseek
python -c "import asp_core, aspergillus_bioutility; print(aspergillus_bioutility.__version__)"
pytest pipeline/tests/ asp-core/tests/ -m "not s3 and not slow and not legacy_data"
```

> **foldseek** is exercised by the `foldseek_cath` domain-splitting method (pinned
> `foldseek=9.427df8a` in `envs/dev.yml`) and needs the CATH50 reference data — both are always
> required. See "Domain splitting" and `data/reference/README.md`.

---

## Prerequisites for a real run

| What | Where | Notes |
|---|---|---|
| S3 data store | `s3://arcadia-noveltree/` (inputs) · `s3://alphafold-v6-aspergillus-structures/` (structures + outputs) | The pipeline reads its inputs from and streams its artifacts to these buckets |
| AlphaFold PDBs | `s3://alphafold-v6-aspergillus-structures/alphafoldv6_structures/<UPID>/<accession>.pdb` | Produced once by the acquisition bootstrap (`make nextflow-acquire`, i.e. `acquire.nf` / `steps/acquire/acquire_structures.py`; original notebook kept as reference at `notebooks/legacy/afdb_download.ipynb`) |
| `<UPID>_present_genes.txt` files | `data/protein_structures/alphafold/pdb_accessions/` | Reference lookup that maps accession → UPID |
| CATH50 foldseek DB + domain list | `data/reference/cath50*`, `data/reference/cath-domain-list.txt` | **Required for domain splitting.** Built from source — see `data/reference/README.md`. |

If any reference data is missing, the per-step lib functions raise a clear error with the expected path.

---

## Configuring inputs & outputs (running on a different NovelTree output)

Every S3 location is defined in **`pipeline/pipeline.yaml`** — the single config Nextflow reads
via the `--config` param (default `pipeline/pipeline.yaml`). Nothing is hard-coded in the step
code, and **no credentials live in the config or code** — S3 access uses the ambient AWS
credential chain (`~/.aws` / env vars).

| Config key | Controls | Change it when… |
|---|---|---|
| `noveltree.{msa_prefix, tree_prefix, properties_prefix, og_fasta_prefixes, species_tree_uri}` | **Inputs** — where the NovelTree run's MSAs, trees, properties, OG FASTAs, and species tree are read from | You point at a **different NovelTree output** (swap the `output_<date>` path in all five keys) |
| `afdb.{bucket, structures_prefix}` | **Structure inputs** — where member AlphaFold PDBs are read from (and where the acquisition bootstrap writes them) | The new species set's structures live in a different bucket/prefix |
| `s3.{bucket, prefix}` | **Outputs** — all analysis artifacts go to `s3://<bucket>/<prefix>/`, where `prefix` is `aspergillus_bioutility_pipeline/{run_id}` | You want outputs in a different bucket/base path |
| `run_id` | **Output scoping only** — templated into `s3.prefix` so each run has its own output namespace | Every distinct run (a new NovelTree run needs a new `run_id`) |
| `afdb.present_genes_dir`, `cath.*` | Reference data (local + S3 source) | `present_genes` is **species-specific** — regenerate it for a new species set; `cath.*` (CATH50) is species-independent |

**`run_id` scopes outputs only — it does not repoint the inputs.** To run on a different NovelTree
output you must edit the `noveltree:` block *and* pick a new `run_id`.

> **Note:** `supersplit` is **not** a `pipeline.yaml` key — it's read only from the CLI/env
> (`SUPERSPLIT=` for Make, `--supersplit` for Nextflow). Its default (true) lives in the
> orchestrator layer; setting it in `pipeline.yaml` has no effect.

### Recipe: adapt to a different NovelTree output

```bash
# 1. Copy the canonical config so the shipped one stays put, then edit the copy's
#    `noveltree:` block (swap output_<date>) and, if needed, `afdb.*` / `s3.*`.
cp pipeline/pipeline.yaml pipeline/pipeline.mydataset.yaml

# 2. Re-acquire the species-specific reference data (structures + present_genes).
#    CATH is species-independent and can be reused.
make nextflow-acquire SAMPLESHEET=data/noveltree_inputs/<new_sheet>.csv \
  NFFLAGS="--config $PWD/pipeline/pipeline.mydataset.yaml"

# 3. Run the analysis against the new config + a fresh run_id.
nextflow run pipeline/nextflow/main.nf -profile local \
  --config $PWD/pipeline/pipeline.mydataset.yaml \
  --run_id 2026_09_mydataset --orthogroups all --mode full
```

> Pass the config to Nextflow as the **`--config`** param (double dash → `params.config`), **not**
> `-c` (single dash, which is Nextflow's own config-file mechanism). Safety net: `config.py`
> fingerprints the input URIs, so reusing an old `run_id`'s local summaries under a new NovelTree
> source triggers a config-drift warning instead of silently mixing runs.

---

## Running the pipeline

The pipeline runs under **Nextflow** (the local orchestrator) — every per-OG task calls the
step library directly. Needs Nextflow + JDK 17+. See `pipeline/nextflow/README.md` for setup
and profiles. Quick start:
`make nextflow RUN_ID=2026_07_x OG_SPEC=ogs_functionaltest.txt MODE=domain_only`.

The once-per-species-set reference/structure bootstrap (previously the
`notebooks/prep` + `notebooks/domain` notebooks) is the Nextflow
`acquire.nf` workflow: `make nextflow-acquire SAMPLESHEET=... ACQUIRE_TEST=--acquire_test`.
To audit an existing acquisition, `python -m aspergillus_bioutility.steps.acquire.acquire_structures
--verify --samplesheet <sheet>` runs a read-only S3 integrity check (per completed proteome,
UniProt-TSV accessions vs S3 PDBs vs S3 FASTA → `v6_verification.csv`); it makes S3 list/get
calls but downloads nothing, and exits non-zero on missing structures / dups / overlap.

Via `make`:

```bash
# Resolve the full ~16,500-OG list once (caches under ~/.cache/aspergillus-bioutility/)
python -m aspergillus_bioutility.orthogroups --orthogroups all --out og_list.csv

# Or work on a small subset
cat > ogs.txt <<EOF
OG0000967
OG0000742
OG0002186
OG0001778
OG0002624
OG0002469
EOF

# Execute
make nextflow RUN_ID=2026_07_x OG_SPEC=ogs.txt MODE=domain_only

# Generate summary figures
make figures

# Rank outliers + annotate with UniProt gene names → data/triage/cross_modality.csv
make triage
```

If a run dies partway through (transient S3 glitch, etc.), re-invoke the same `make nextflow` line with `NFFLAGS=-resume` — Nextflow picks up exactly the (step, OG) tasks that are missing or stale.

### Less-common knobs

The "Running the pipeline" snippet above covers the day-to-day path. The flags below cover things you don't normally need:

```bash
# Tune TM-align parallelism per OG (use when a few large OGs dominate wall-clock).
python -m aspergillus_bioutility.steps.tm_scores --orthogroups ogs.txt --parallel 1 --threads 8

# Inspect a per-OG output URI without running anything.
python -c "from aspergillus_bioutility import paths; from aspergillus_bioutility.config import load_config; print(paths.domain_manifest('OG0001778', cfg=load_config()))"
```

### Available Makefile targets

| Target | What |
|---|---|
| `make nextflow` | Execute the DAG (local Nextflow). Set `RUN_ID`; override `OG_SPEC`, `MODE`, `SUPERSPLIT`. Pass `NFFLAGS=-resume` to pick up a partial run. |
| `make nextflow-acquire` | Run the once-per-species-set reference/structure bootstrap (`acquire.nf`). Set `SAMPLESHEET`; `ACQUIRE_TEST=--acquire_test` for a smoke test. |
| `make figures` | Re-execute the summary-figures notebook in place. Arcadia styling is the default (`STYLE=arcadia`; use `STYLE=default` for legacy); `FIGURES_DEST`, `MAX_PER_OG` override behaviour. |
| `make triage` | Rank per-modality outliers, flag cross-modality candidates, annotate with UniProt gene names (`data/triage/`). Override knobs via `TOP_N`, `PHYSCHEM_Z`, `RF_THRESHOLD`, `TRIAGE_FLAGS`. |
| `make lint` / `make format` / `make pre-commit` | Standard housekeeping |

### Switching to `--mode full`

```bash
make nextflow RUN_ID=2026_07_x OG_SPEC=ogs.txt MODE=full
```

Outputs already in place are reused. Only the three additional whole-protein steps (`tm_scores`, `patristic_distances`, `properties_outliers`) execute.

### Running domain splitting

Fold-CATH splitting with `SUPERSPLIT` is the default — `make nextflow` needs no extra flags:

```bash
# default: fold-CATH splitting + supersplit (structured members only)
make nextflow RUN_ID=2026_07_x OG_SPEC=ogs.txt MODE=domain_only

# opt out of supersplit (pool within-protein-recurrent subtypes as _copy1/_copy2)
make nextflow RUN_ID=2026_07_x OG_SPEC=ogs.txt MODE=domain_only SUPERSPLIT=false
```

See **Domain splitting** above for what the method does and covers. (CATH50 lives under
`data/reference/`, built from source — see `data/reference/README.md`.)

### Pinning the `run_id`

`run_id: auto` resolves to `${YYYY_MM}_${git_short_sha}` on the **first** invocation, then becomes **sticky** — subsequent invocations reuse the value recorded in `data/summaries/pipeline.lock` so a multi-commit analysis doesn't scatter outputs across multiple S3 prefixes. To explicitly start fresh, remove `data/summaries/pipeline.lock`.

To pin a deliberate label for a single invocation, pass `RUN_ID` on the command line — this wins over the YAML value and resolves the S3 prefix accordingly:

```bash
make nextflow OG_SPEC=ogs.txt MODE=domain_only RUN_ID=2026_06_full473
```

To pin permanently, edit `pipeline/pipeline.yaml`:

```yaml
run_id: 2026_06_my_run     # any string matching ^[0-9]{4}_[0-9]{2}_[A-Za-z0-9_\-]+$
```

---

## Outputs

Two destinations, by design:

### Per-OG heavy artifacts → S3

Under `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/<run_id>/`:

```
domain_splitting/
  domain_fastas/OG#######_domain<N>.fa
  domain_pdbs/OG#######_<accession>_domain<N>.pdb
  manifests/OG#######_domains.tsv
domain_properties/
  OG#######_domain<N>_properties.tsv
  OG#######_domain<N>_outliers.tsv
  OG#######_domain_presence.csv
  OG#######_cross_domain_outliers.tsv
  OG#######_physchem_peripherality.csv
  OG#######_physchem_peripherality_by_domain.csv
domain_tree_analysis/
  domain_alignments/OG#######_domain<N>.aln
  domain_trees/OG#######_domain<N>.nwk
  domain_matrices/OG#######_domain<N>_distmat.csv
  domain_patristic/OG#######_domain<N>_patristic.csv.gz
  domain_vs_og_rf/OG#######_domain_rf_summary.csv
domain_scoping/
  OG#######_domain<N>_conservation.csv         # per-column sequence conservation
  OG#######_domain<N>_divergent.csv            # per-member divergent-conserved positions
  OG#######_domain<N>_struct_conservation.csv  # per-column structural conservation (RMSF + pLDDT)
  OG#######_domain<N>_struct_divergent.csv     # per-member structurally-divergent positions
patristic_peripherality/
  OG#######_patristic_peripherality.csv     # per-(OG, domain, leaf) MAD-z
structural_peripherality/
  OG#######_structural_peripherality.csv    # per-(OG, domain, accession) MAD-z
  pairs/OG#######_domain<N>_pairs.csv       # per-pair TM + seqid + length flags
msa_complexity/
  OG#######_msa_complexity.csv              # per-OG raw difficulty metrics (composite added at aggregate)
structural_alignment/                       # from og_structural_alignment (both modes)
  results/OG#######_alignment.json          # Artifact A: per-member 4x4 transforms
  bundles/OG#######_superposed.tar.gz       # Artifact B: pre-superposed PDBs + view.pml
tm_scores/
  results/OG#######_pairs.csv
  plots/OG#######_tm_vs_seqid.png
patristic/
  original/OG#######.csv.gz
  time_calibrated/OG#######.csv.gz
  pair_discordance.csv.gz
properties_outliers/
  OG#######_outliers.tsv
```

### Aggregated summary tables → local

Under `data/summaries/`, one row per OG:

```
data/summaries/
  domain_index.csv                       # from domain_splitting
  domain_consensus_outliers.csv          # from domain_properties
  domain_vs_og_rf.csv                    # from domain_rf
  domain_scoping_index.csv               # from domain_scoping
  patristic_peripherality_index.csv      # from patristic_peripherality
  structural_peripherality_index.csv     # from structural_peripherality
  msa_complexity_index.csv               # from msa_complexity (+ corpus-relative composite)
  og_structural_alignment_index.csv      # from og_structural_alignment
  tm_run_summary.csv                     # from tm_scores             (full mode only)
  og_discordance_summary.csv             # from patristic_distances   (full mode only)
  properties_outlier_index.csv           # from properties_outliers   (full mode only)
```

Sentinel/sidecar files that may also appear under `data/summaries/`:

```
pipeline.lock                            # config_hash + run_id + mode of last run
*.s3_pair.ok                             # touched after a successful S3 sidecar write
*.incomplete                             # written when fewer fragments aggregated than expected
                                          # (one missing OG per line; see _concatenate_fragments)
```

### Figures → S3 (browse from a local HTML gallery)

Run `make figures` after a pipeline invocation. By default, **every figure (aggregate + per-OG) is streamed to S3** under the run's prefix; a static HTML gallery is dropped locally at `data/figures/index.html`. Open that file in a browser — each `<img>` tag fetches its PNG directly from S3 via a 7-day presigned URL, with `loading="lazy"` so a 2000-image gallery doesn't melt the browser.

The gallery embeds a sortable DataTables-powered candidate table built from `cross_modality.csv`. Per-row sparkline shows `(patristic_z, physchem_z, structural_z)` with three outline colours that encode which test flagged the cell:

- 🔴 red outline — z-only (z ≥ 3.5 but q > 0.05)
- 🔵 blue outline — q-only (q ≤ 0.05 but z < 3.5)
- 🟣 purple outline — both (the **gold-tier** signal)

A filter chip row at the top of the page subsets rows by `n_modalities_flagging_fdr` (3-of-3 / 2-of-3 / 1-of-3 / 0). Default sort is `fdr-sig-mod desc`, then `z-sig-mod desc`, then `max_z desc`. Both `z-sig-mod` (count of modalities at the z ≥ 3.5 effect-size threshold) and `fdr-sig-mod` (count at BH q ≤ 0.05) plus `min_q` are exposed as table columns. These map to the `n_modalities_flagging` / `n_modalities_flagging_fdr` columns in `cross_modality.csv`.

```bash
make figures                  # all OGs → S3 + data/figures/index.html (presigned URLs)
open data/figures/index.html  # browse without downloading anything

make figures MAX_PER_OG=10    # quick spot-check on 10 OGs
make figures FIGURES_DEST=local   # legacy on-disk-only layout under data/figures/
```

The aggregate figures (6 corpus-level summaries) land at `s3://.../figures/aggregate/`:

```
01_pipeline_status.png        # bar chart: ok / skipped / failed per step
02_domains_per_og.png         # histogram of n_clusters per OG
03_outlier_rate_per_og.png    # % parent proteins flagged per OG
04_patristic_r2.png           # full mode only
05_properties_outliers.png    # full mode only
06_tm_success_rate.png        # full mode only
```

Per-OG plots land at `s3://.../figures/per_og/<OG>/<OG>_<plot>.png`. The gallery's anchor-link index across the top jumps to any OG without scrolling.

To refresh expired presigned URLs (re-signs without re-rendering — fast): `make figures` again.

### Triage → local

Run `make triage` after `make figures` to turn the per-modality outlier scores into a ranked shortlist annotated with UniProt gene names:

```
data/triage/
  physchem_top.csv          # per-(OG, domain, accession), |z| >= 3.5 on physchem
  patristic_top.csv         # per-(OG, domain, accession), |z| >= 3.5 on patristic
  structural_top.csv        # per-(OG, domain, accession), |z| >= 3.5 on structural
  rf_top.csv                # per-(OG, domain), ranked by norm_rf (side table)
  cross_modality.csv        # ⬅ outer-joined; n_modalities_flagging ∈ {0,1,2,3}
  summary.txt               # counts + thresholds used
```

Gene names + species are joined in from UniProt's REST API in a single batched call. Results are cached at `~/.cache/aspergillus-bioutility/uniprot_genes.json` so re-running the triage step is free. Override knobs via `make triage TOP_N=500 PHYSCHEM_Z=3.0` or pass extra flags via `TRIAGE_FLAGS="--skip-gene-lookup"` for offline runs.

`cross_modality.csv` is per-`(orthogroup, domain, accession)` and carries two parallel signals:

| Column family | Columns | What |
|---|---|---|
| Raw z + z-threshold flags | `physchem_z`, `patristic_z`, `structural_z`, `is_physchem_outlier`, `is_patristic_outlier`, `is_structural_outlier`, `n_modalities_flagging` (0–3), `max_z` | One-sided z ≥ 3.5 (the per-modality `DEFAULT_*_Z_THRESHOLD`). `n_modalities_flagging` is the count of modalities flagging at this threshold. |
| FDR-controlled flags | `physchem_p`, `patristic_p`, `structural_p`, `physchem_q`, `patristic_q`, `structural_q`, `is_physchem_outlier_fdr`, `is_patristic_outlier_fdr`, `is_structural_outlier_fdr`, `n_modalities_flagging_fdr` (0–3), `min_q` | One-sided p (standard-normal upper tail), Benjamini–Hochberg adjusted within each modality. `q ≤ DEFAULT_FDR_ALPHA = 0.05` sets the `*_fdr` flag. Override via `make triage TRIAGE_FLAGS="--fdr-alpha 0.01"`. |
| Cross-domain context | `n_protein_domains`, `n_sibling_domains_flagged`, `sibling_flagged`, `sibling_same_modalities`, `sibling_diff_modalities`, `protein_domain_signature` | Per-protein: whether OTHER domains of the same protein are also flagged, and for the **same** or a **different** modality (`annotate_sibling_domains`). `protein_domain_signature` is a compact **3-state** glyph, `domain1:-o·\|domain2:···` (order: patristic, physchem, structural; `o` = outlier, `-` = tested-clean, `·` = **not scored** by that modality). Domains a protein has but that no modality scored appear as all-`·` (recovered from `domain_presence.csv`), so a `-` never conflates "tested-clean" with "no data". Surfaced in the gallery detail panel, MCP `get_domain_detail` (`sibling_summary`), and the brief's cross-domain section. |
| Annotations | `gene_primary`, `gene_names`, `protein_name`, `organism` | Joined from UniProt (skipped under `--skip-uniprot` / `--skip-gene-lookup`). |

The two signals are complementary: a row that's both `n_modalities_flagging ≥ 2` AND `n_modalities_flagging_fdr ≥ 2` is the **gold tier** — strong absolute effect AND statistically defensible. Rows with `n_modalities_flagging_fdr == 3` (independently FDR-flagged by sequence properties, tree position, and structure) are the strongest candidates.

---

## Validation status

Each of the six notebook-derived steps has been validated against its legacy notebook on at least one orthogroup:

| Step | Test OG | Numerical agreement |
|---|---|---|
| `domain_splitting` | OG0001778 | Identical 4 `domainN` labels, identical 90 accessions, identical 255 rows |
| `domain_properties` | OG0001778 | Max abs diff `0.000e+00` on every deterministic physchem column |
| `domain_rf` | OG0002186 | Identical leaf counts; RF distance within ~1 % (IQ-TREE `-fast` is non-deterministic) |
| `tm_scores` | OG0003085 | Max abs diff `0.000e+00` on every TM-align + sequence-similarity column |
| `patristic_distances` | OG0001778 | Max abs diff `0.000e+00` over all 5,356 gene pairs |
| `properties_outliers` | OG0001778 | Top outliers match the legacy ranking (biologically sensible edge-of-tree species) |

The four derived steps (`domain_scoping`, `patristic_peripherality`, `structural_peripherality`, `og_structural_alignment`) have no legacy-notebook counterpart to diff against; they're covered by the unit-test suite and by the cross-orchestrator parity check below.

`msa_complexity` was ported from `notebooks/legacy/msa_complexity.ipynb` (the alignment-difficulty metrics, cells 6/10/12/16, ported verbatim). The notebook's optional Pythia phylogenetic-difficulty component (needs `pypythia` + `raxml-ng`) was evaluated and intentionally **not** ported — out of scope. It's covered by the unit-test suite.

End-to-end full-mode integration smoke ran in 484 s on OG0003085 (all steps chained through the canonical `paths.*` URIs; the 484 s figure predates the `msa_complexity` step).

**Nextflow parity validation (2026-07-14):** the Nextflow pipeline was validated to produce byte-identical scientific output to the earlier Snakemake reference implementation — an independent from-scratch recompute of the 11-OG functional-test set (`domain_only`, `foldseek_cath`, `supersplit`) matched all 8 summary CSVs on every scientific column (only the run-id-bearing `paths_written` differs), including `domain_rf` `norm_rf` within the ~1 % `-fast` tolerance.

---

## Single-OG debugging — the legacy notebooks

The notebooks under `notebooks/legacy/` are kept for **interactive single-OG inspection**. They have the same algorithms as the pipeline steps but with full plot output and exploratory cells. Use them when you need to look at one OG in depth.

| Notebook | Equivalent pipeline step |
|---|---|
| `notebooks/legacy/domain_splitting.ipynb` | `aspergillus_bioutility.lib.domain_splitting.process_orthogroup` |
| `notebooks/legacy/domain_properties.ipynb` | `aspergillus_bioutility.lib.domain_properties.process_orthogroup` |
| `notebooks/legacy/domain_tree_rf_discordance.ipynb` | `aspergillus_bioutility.lib.domain_rf.process_orthogroup` |
| `notebooks/legacy/tmscore_vs_seqid.ipynb` | `aspergillus_bioutility.lib.tm_scores.process_orthogroup` |
| `notebooks/legacy/patristic_distances.ipynb` | `aspergillus_bioutility.lib.patristic_distances.process_orthogroup` |
| `notebooks/legacy/properties_outliers.ipynb` | `aspergillus_bioutility.lib.properties_outliers.process_orthogroup` |

The orchestrator and CLI are the **canonical** entry points; the notebooks are reference / debug-only.

---

## Compute specifications

The pipeline was developed and validated on a single MacBook (8 cores, 16 GB RAM, ~300 GB SSD).

External binaries:
- MAFFT — alignment for `domain_rf`
- IQ-TREE — ML trees for `domain_rf`
- foldseek (`foldseek=9.427df8a`) — structural search vs CATH50 for the `foldseek_cath` domain-splitting method
- HMMER (`hmmscan`, `hmmpress`, `hmmbuild`, `hmmsearch`) — shipped in the env but **not used by the pipeline** (retained for future use)
- `tmtools` Python package — TM-align for `domain_splitting`'s fold-redundancy detection, `tm_scores`, and `og_structural_alignment` (member superposition)

---

## Contributing

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md).

Design rationale lives in `ARCHITECTURE.md` (how the pipeline is built, storage strategy, decisions log), the scientific methods + tool/version provenance in `Methods.md`, the delivery history in `CHANGELOG.md`, and the Nextflow orchestrator in `pipeline/nextflow/README.md`. When changing a knob or path, update the corresponding entry in the "Decisions" table at the bottom of `ARCHITECTURE.md` so future contributors don't have to re-derive the answer.
