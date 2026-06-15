# 2026-aspergillus-bioutility

A high-throughput pipeline for identifying proteins with putative **bio-utility** across the Aspergillus tree of life. The pipeline takes the ~16,500 orthogroups from a NovelTree Aspergillus run and produces, per orthogroup, a set of structural, phylogenetic, and physicochemical outlier scores. These layers are intended to be fused downstream into a single "biological novelty" ranking, with implications for *in silico* bioprospecting and the study of fungal diversity.

---

## Repository structure

```
.
├── pipeline_refactor/              # The active high-throughput pipeline
│   ├── aspergillus_bioutility/     # Installable Python package
│   │   ├── lib/                    # Per-OG processing logic (pure functions)
│   │   ├── steps/                  # CLI drivers for each step
│   │   ├── orthogroups.py          # OG resolver (`all` or a text file)
│   │   ├── paths.py                # Canonical S3/local URI scheme for every artifact
│   │   ├── io.py                   # fsspec wrappers + atomic-write helpers
│   │   └── config.py               # `pipeline.yaml` loader
│   ├── notebooks/
│   │   └── make_figures.ipynb      # Reads local summaries, renders pipeline-summary figures
│   ├── pipeline.yaml               # Canonical run config (run_id, mode, S3 paths, …)
│   ├── pyproject.toml              # `pip install -e pipeline_refactor/` to install
│   ├── Snakefile                   # Orchestrator — fans every step out per-OG
│   └── tests/                      # 132 offline + 2 slow integration tests
│
├── notebooks/                      # Legacy single-OG notebooks (debug + reference)
│   ├── prep/                       # afdb_download, recover_msa_and_pdbs
│   ├── full_sequence/              # msa_complexity, patristic_distances,
│   │                               # tmscore_vs_seqid, properties_outliers
│   └── domain/                     # domain_splitting, domain_properties,
│                                   # domain_tree_rf_discordance
│
├── data/                           # Inputs (gitignored except for tracked indices)
│   ├── protein_structures/alphafold/pdb_accessions/   # *_present_genes.txt per proteome
│   ├── protein_structures/alphafold/ted_lookup.pkl    # TED domain lookup
│   ├── domain_splitting/pfam_db/                       # Pfam-A.hmm + hmmpress indices
│   └── summaries/                                       # ⬅ Pipeline writes here (aggregated CSVs)
│
├── envs/dev.yml                    # Conda environment specification
├── Makefile                        # Common targets (lint, run-domain-only, snakemake, figures, …)
├── ARCHITECTURE.md                 # How the pipeline is built and why
└── CHANGELOG.md                    # What got built when
```

---

## What the pipeline does

Per orthogroup, the pipeline runs **six** steps (which fall naturally into two groups):

### Domain steps — run in both modes

| # | Step | What it does |
|---|---|---|
| 1 | `domain_splitting` | Annotates each member protein with domain boundaries (TED → KDE clustering → Pfam fallback → HMM projection → TM-align fold-redundancy → canonical `domainN[_copyM]` labels). Emits per-OG domain FASTAs, sliced PDBs, and a manifest. |
| 2 | `domain_properties` | Per-domain physicochemical analysis. Computes 12 BioPython properties per length-filtered sequence (all persisted in the per-domain property TSV for future analyses) and runs PCA + IsolationForest + Mahalanobis outlier detection on a curated 9-feature subset (excludes `molecular_weight`, `helix_fraction`, `sheet_fraction` — see `OUTLIER_FEATURE_EXCLUDE`). Rolls per-domain iForest scores up to a per-protein "physchem peripherality" z-score. |
| 3 | `domain_rf` | For each (OG, domain): align with MAFFT → build tree with IQ-TREE → compute pairwise patristic distances → compute Robinson-Foulds distance vs the parent OG's full-protein tree. Surfaces domains whose phylogeny disagrees with the protein's. |

### Whole-protein steps — only in `--mode full`

| # | Step | What it does |
|---|---|---|
| 4 | `tm_scores` | All-vs-all TM-align of every member's AlphaFold structure, joined with three sequence-similarity metrics (column identity, shorter-sequence identity, BLOSUM62-normalised) read from the MSA columns. |
| 5 | `patristic_distances` | Per-OG pairwise patristic distances against two NovelTree tree sets (`original` sequence-divergence, `time_calibrated` reconciled) plus per-OG regression forced through the origin → per-pair residual z-scores flag rate departures. |
| 6 | `properties_outliers` | Whole-protein PCA + IsolationForest + Mahalanobis on NovelTree's pre-computed per-OG physicochemical property tables. |

---

## Run modes

Two modes, selectable via `pipeline.yaml` or `--config mode=…`:

| Mode | Steps run | Typical wall-clock for 6 OGs at `CORES=4` |
|---|---|---|
| **`domain_only`** *(default for development)* | 1, 2, 3 | ~30 min |
| **`full`** | 1, 2, 3, 4, 5, 6 | ~24 hours (TM-align dominates) |

The S3 namespace is **shared** across modes — running `domain_only` first and then `full` only re-runs the three whole-protein steps; the domain outputs are reused.

---

## Installation

The pipeline expects a conda environment named `aspergillus-bioutility-env` with the bioinformatics tools available:

```bash
# 1. Clone
git clone https://github.com/Arcadia-Science/2026-aspergillus-bioutility
cd 2026-aspergillus-bioutility

# 2. Conda env (the shipped envs/dev.yml is minimal — see "Bio-tools" below for the full toolchain)
mamba env create -n aspergillus-bioutility-env --file envs/dev.yml
conda activate aspergillus-bioutility-env

# 3. Bio-tools (HMMER, MAFFT, IQ-TREE, ete3, tmtools)
mamba install -c bioconda -c conda-forge mafft iqtree hmmer ete3 biopython
pip install tmtools

# 4. Install the pipeline package (editable)
pip install -e 'pipeline_refactor/[dev]'

# 5. Verify
which mafft iqtree hmmscan
python -c "import aspergillus_bioutility; print(aspergillus_bioutility.__version__)"
pytest pipeline_refactor/tests/ -m "not s3 and not slow and not legacy_data"     # 153 tests
```

---

## Prerequisites for a real run

| What | Where | Notes |
|---|---|---|
| AWS credentials | `~/.aws/credentials` or env vars | Read access to `s3://arcadia-noveltree/` and read/write access to `s3://alphafold-v6-aspergillus-structures/` |
| AlphaFold PDBs | `s3://alphafold-v6-aspergillus-structures/alphafoldv6_structures/<UPID>/<accession>.pdb` | Produced once by the (out-of-scope) `notebooks/prep/afdb_download.ipynb` |
| `<UPID>_present_genes.txt` files | `data/protein_structures/alphafold/pdb_accessions/` | Reference lookup that maps accession → UPID |
| TED domain lookup | `data/protein_structures/alphafold/ted_lookup.pkl` | Built once from the TED bulk TSV |
| Pre-pressed Pfam-A.hmm | `data/domain_splitting/pfam_db/Pfam-A.hmm{,.h3?}` | `hmmpress` produces the four `.h3?` index files |

If any reference data is missing, the per-step lib functions raise a clear error with the expected path.

---

## Running the pipeline

The canonical entry point is **Snakemake**, invoked via `make`:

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

# Dry-run the DAG (recommended before any real run)
make snakemake-dry OG_SPEC=ogs.txt SNAKE_MODE=domain_only

# Execute
make snakemake OG_SPEC=ogs.txt CORES=4 SNAKE_MODE=domain_only

# Generate summary figures
make figures
```

If a run dies partway through (transient S3 glitch, etc.), just re-invoke the same `make snakemake` line. The Makefile target passes `--rerun-incomplete --keep-going`, so Snakemake picks up exactly the (step, OG) jobs that are missing or stale.

### Cheat sheet

Copy-paste commands for the most common day-to-day operations.

```bash
# --- Quick status ---
make snakemake-dry OG_SPEC=ogs.txt SNAKE_MODE=domain_only   # what would run?
ls data/summaries/_fragments/*/                              # which per-OG jobs are done?

# --- First-time run on a small subset ---
echo -e "OG0001778\nOG0000967\nOG0002186" > ogs.txt
make snakemake OG_SPEC=ogs.txt CORES=4 SNAKE_MODE=domain_only
make figures                                                  # render summary + per-OG plots

# --- Cap how many OGs get per-OG figures (default 50) ---
make figures MAX_PER_OG=10
make figures MAX_PER_OG=999    # render everything

# --- Resume a partial run (transient S3 fail, killed midway, etc.) ---
make snakemake OG_SPEC=ogs.txt CORES=4 SNAKE_MODE=domain_only
#   (Makefile target already passes --rerun-incomplete --keep-going)

# --- Promote a domain_only run to full mode ---
#   Domain outputs are reused as-is; only TM/patristic/property-outliers run.
make snakemake OG_SPEC=ogs.txt CORES=4 SNAKE_MODE=full

# --- Throw extra flags at snakemake (e.g. profile a slow job) ---
make snakemake OG_SPEC=ogs.txt SNAKEFLAGS="--profile=local --stats=run.json"

# --- Tune TM-align parallelism per OG (use when few large OGs dominate) ---
python -m aspergillus_bioutility.steps.tm_scores \
    --orthogroups ogs.txt --parallel 1 --threads 8

# --- Force-rebuild everything (nuclear) ---
make snakemake-clean                                          # wipe .snakemake + fragments
make figures-clean                                            # wipe data/figures/
make snakemake OG_SPEC=ogs.txt CORES=4 SNAKE_MODE=domain_only
make figures

# --- Run a single step manually (legacy / debugging) ---
python -m aspergillus_bioutility.steps.domain_splitting --orthogroups ogs.txt --parallel 4
python -m aspergillus_bioutility.steps.domain_properties --orthogroups ogs.txt --parallel 4
python -m aspergillus_bioutility.steps.domain_rf         --orthogroups ogs.txt --parallel 4 --threads 4

# --- Resolve the full canonical OG list (cached for 24 hours) ---
python -m aspergillus_bioutility.orthogroups --orthogroups all --out og_list.csv
python -m aspergillus_bioutility.orthogroups --orthogroups all --refresh --out og_list.csv  # bypass cache

# --- Inspect a per-OG output URI without running anything ---
python -c "from aspergillus_bioutility import paths; from aspergillus_bioutility.config import load_config; print(paths.domain_manifest('OG0001778', cfg=load_config()))"
```

### Available Makefile targets

| Target | What |
|---|---|
| `make snakemake-dry` | Dry-run the DAG, show what would execute |
| `make snakemake` | Execute the DAG. Override `OG_SPEC`, `CORES`, `SNAKE_MODE`. |
| `make snakemake-clean` | Wipe Snakemake state + per-OG result fragments (forces full re-run) |
| `make figures` | Re-execute the summary-figures notebook in place |
| `make run-domain-only` | Sequential (non-Snakemake) fallback — runs the three domain steps in order via the per-step CLIs |
| `make run-full` | Sequential fallback — all six steps |
| `make lint` / `make format` / `make pre-commit` | Standard housekeeping |

### Switching to `--mode full`

```bash
make snakemake OG_SPEC=ogs.txt CORES=4 SNAKE_MODE=full
```

Same Snakefile, same outputs already in place are reused. Only the three additional whole-protein steps execute.

### Pinning the `run_id`

By default the config auto-generates `run_id = ${YYYY_MM}_${git_short_sha}`. That's fine for a single working session — but if your git HEAD changes mid-pipeline, the resolved `run_id` changes too. To pin it, edit `pipeline_refactor/pipeline.yaml`:

```yaml
run_id: 2026_06_my_run     # any string matching ^[0-9]{4}_[0-9]{2}_[0-9a-f]{7,40}$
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
  domain_index.csv                   # from domain_splitting
  domain_consensus_outliers.csv      # from domain_properties
  domain_vs_og_rf.csv                # from domain_rf
  tm_run_summary.csv                 # from tm_scores         (full mode only)
  og_discordance_summary.csv         # from patristic_distances (full mode only)
  properties_outlier_index.csv       # from properties_outliers (full mode only)
```

### Figures → local

Run `make figures` after a pipeline invocation. PNGs land under `data/figures/`:

```
01_pipeline_status.png        # bar chart: ok / skipped / failed per step
02_domains_per_og.png         # histogram of n_clusters per OG
03_outlier_rate_per_og.png    # % parent proteins flagged per OG
04_patristic_r2.png           # full mode only
05_properties_outliers.png    # full mode only
06_tm_success_rate.png        # full mode only
```

---

## Validation status

Every step has been validated against the legacy notebooks on at least one orthogroup:

| Step | Test OG | Numerical agreement |
|---|---|---|
| `domain_splitting` | OG0001778 | Identical 4 `domainN` labels, identical 90 accessions, identical 255 rows |
| `domain_properties` | OG0001778 | Max abs diff `0.000e+00` on every deterministic physchem column |
| `domain_rf` | OG0002186 | Identical leaf counts; RF distance within ~1 % (IQ-TREE `-fast` is non-deterministic) |
| `tm_scores` | OG0003085 | Max abs diff `0.000e+00` on every TM-align + sequence-similarity column |
| `patristic_distances` | OG0001778 | Max abs diff `0.000e+00` over all 5,356 gene pairs |
| `properties_outliers` | OG0001778 | Top outliers match the legacy ranking (biologically sensible edge-of-tree species) |

End-to-end full-mode integration smoke ran in 484 s on OG0003085 (all six steps chained through the canonical `paths.*` URIs).

---

## Single-OG debugging — the legacy notebooks

The notebooks under `notebooks/` are kept for **interactive single-OG inspection**. They have the same algorithms as the Snakemake steps but with full plot output and exploratory cells. Use them when you need to look at one OG in depth.

| Notebook | Equivalent Snakemake step |
|---|---|
| `notebooks/domain/domain_splitting.ipynb` | `aspergillus_bioutility.lib.domain_splitting.process_orthogroup` |
| `notebooks/domain/domain_properties.ipynb` | `aspergillus_bioutility.lib.domain_properties.process_orthogroup` |
| `notebooks/domain/domain_tree_rf_discordance.ipynb` | `aspergillus_bioutility.lib.domain_rf.process_orthogroup` |
| `notebooks/full_sequence/tmscore_vs_seqid.ipynb` | `aspergillus_bioutility.lib.tm_scores.process_orthogroup` |
| `notebooks/full_sequence/patristic_distances.ipynb` | `aspergillus_bioutility.lib.patristic_distances.process_orthogroup` |
| `notebooks/full_sequence/properties_outliers.ipynb` | `aspergillus_bioutility.lib.properties_outliers.process_orthogroup` |

The orchestrator and CLI are the **canonical** entry points; the notebooks are reference / debug-only.

---

## Compute specifications

The pipeline was developed and validated on a single MacBook (8 cores, 16 GB RAM, ~300 GB SSD). At that scale:

- **`domain_only` on 6 OGs:** ~30 minutes
- **`full` on 6 OGs:** ~24 hours (TM-align all-vs-all dominates)
- **`full` on the corpus (~16,500 OGs):** days–weeks at 8 cores

For corpus-scale runs the Snakefile is cluster-ready — switching from `snakemake --cores N` to a SLURM / AWS Batch profile requires no code changes.

External binaries:
- HMMER (`hmmscan`, `hmmpress`, `hmmbuild`, `hmmsearch`) — Pfam path + HMM projection
- MAFFT — alignment for `domain_rf`
- IQ-TREE — ML trees for `domain_rf`
- `tmtools` Python package — TM-align for `domain_splitting`'s fold-redundancy detection and `tm_scores`

---

## Contributing

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md).

Design rationale lives in `ARCHITECTURE.md` (how the pipeline is built, storage strategy, decisions log) and the delivery history is in `CHANGELOG.md`. When changing a knob or path, update the corresponding entry in the "Decisions" table at the bottom of `ARCHITECTURE.md` so future contributors don't have to re-derive the answer.
