# 2026-aspergillus-bioutility

A high-throughput pipeline for identifying proteins with putative **bio-utility** across the Aspergillus tree of life. The pipeline takes the ~16,500 orthogroups from a NovelTree Aspergillus run and produces, per orthogroup, a set of structural, phylogenetic, and physicochemical outlier scores. A post-pipeline triage step (`make triage`) fuses those modality-specific scores into a single cross-modality candidate list — proteins flagged by ≥2 independent modalities, annotated with UniProt gene names — with implications for *in silico* bioprospecting and the study of fungal diversity.

---

## Repository structure

```
.
├── pipeline_refactor/              # The active high-throughput pipeline
│   ├── aspergillus_bioutility/     # Installable Python package
│   │   ├── lib/                    # Processing logic (per-OG + post-pipeline)
│   │   │   ├── domain_splitting.py     # per-OG, in DAG (TED / per-protein method)
│   │   │   ├── cath_domain_splitting.py # per-OG, in DAG (fold-CATH method, structural)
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
│   ├── pyproject.toml              # `pip install -e pipeline_refactor/` to install
│   ├── Snakefile                   # Orchestrator (local) — fans every per-OG step out
│   ├── nextflow/                   # Nextflow orchestrator (AWS-scale) — main.nf, acquire.nf,
│   │                               # modules/, nextflow.config, Dockerfile; see its README.md
│   └── tests/                      # ~280 offline + 2 slow integration tests
│
├── notebooks/                      # Legacy/reference single-OG notebooks
│   ├── legacy/                     # fully captured by lib/ — provenance only (see notebooks/legacy/README.md)
│   ├── full_sequence/              # msa_complexity.ipynb (ported → lib/msa_complexity.py; Pythia section deferred)
│   └── prep/                       # afdb_download (ported → acquire.nf); recovery → scripts/recover_og.py
│
├── data/                           # Inputs (gitignored except for tracked indices)
│   ├── protein_structures/alphafold/pdb_accessions/   # *_present_genes.txt per proteome
│   ├── protein_structures/alphafold/ted_lookup.pkl    # TED domain lookup
│   ├── domain_splitting/pfam_db/                       # Pfam-A.hmm + hmmpress indices
│   ├── reference/                                       # CATH50 foldseek DB + domain list (fold-CATH method; see reference/README.md)
│   ├── summaries/                                       # ⬅ Pipeline writes here (aggregated CSVs)
│   ├── figures/                                         # `make figures` — local HTML gallery
│   └── triage/                                          # `make triage` — ranked candidates
│
├── envs/dev.yml                    # Conda environment specification
├── Makefile                        # Common targets (lint, snakemake, nextflow, figures, triage, …)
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
| 1 | `domain_splitting` | Annotates each member with domain boundaries; emits per-OG domain FASTAs, sliced PDBs, and a manifest — the **root gate** every other step depends on. Two selectable methods (`foldseek_cath` default / `per_protein`) plus the `SUPERSPLIT` modifier — see **Domain-splitting methods** below. |
| 2 | `domain_properties` | Per-domain physicochemical analysis. Computes 10 BioPython properties per length-filtered sequence (all persisted in the per-domain property TSV for future analyses) and runs PCA + IsolationForest + Mahalanobis outlier detection on a curated 7-feature subset (excludes `molecular_weight`, `helix_fraction`, `sheet_fraction` — see `OUTLIER_FEATURE_EXCLUDE`). Rolls per-domain iForest scores up to a per-protein "physchem peripherality" z-score. |
| 3 | `domain_rf` | For each (OG, domain): align with MAFFT → build tree with IQ-TREE → compute pairwise patristic distances → compute Robinson-Foulds distance vs the parent OG's full-protein tree. Surfaces domains whose phylogeny disagrees with the protein's. |
| 4 | `domain_scoping` | Per-(OG, domain) precompute: per-column sequence conservation + per-member divergent-conserved positions (and their structural equivalents). Reads the per-domain MSA from `domain_rf`, so it depends on both `domain_splitting` and `domain_rf`. Produces cheap lookup tables the MCP scoping server + the alignment-figure renderer read without re-parsing the MSA. |
| 5 | `patristic_peripherality` | Per-(OG, domain, leaf) MAD-z of mean patristic distance over the domain tree from step 3. High `|z|` = leaf sits on a long, lonely branch. Outlier flag at `|z| > 3.5` (`DEFAULT_PATRISTIC_Z_THRESHOLD`). |
| 6 | `structural_peripherality` | Full all-vs-all TM-align over the sliced domain PDBs → per-`(OG, domain, accession)` MAD-z of mean TM-score vs the length-matched bulk (length outliers excluded from the baseline — see `Methods.md`). Outlier flag at `z ≥ 3.5`. Also writes a per-pair TM/identity CSV. |
| 7 | `og_structural_alignment` | Per-OG whole-protein superposition: TM-aligns every structured member onto the OG **medoid** (+ focal-domain-centred transforms), emitting a transforms JSON (drives the brief's 3D viewer) + a PyMOL bundle. Runs in both modes; details in `ARCHITECTURE.md`. |
| 8 | `msa_complexity` | Per-OG alignment-difficulty metrics from the whole-OG NovelTree MSA (column entropy, gap fraction, length CV, sampled pairwise identity) → a **composite difficulty** score. No upstream dep (reads only the MSA, runs parallel to `domain_splitting`). The composite is **corpus-relative** (min-max + z-score across the whole run) so it is computed at aggregate time, not per-OG. Triage consumes it as a **covariate** (`in_high_difficulty_alignment`), NOT as a modality. |

### Whole-protein steps — only in `--mode full`

| # | Step | What it does |
|---|---|---|
| 9 | `tm_scores` | All-vs-all TM-align of every member's AlphaFold structure, joined with three sequence-similarity metrics (column identity, shorter-sequence identity, BLOSUM62-normalised) read from the MSA columns. |
| 10 | `patristic_distances` | Per-OG pairwise patristic distances against two NovelTree tree sets (`original` sequence-divergence, `time_calibrated` reconciled) plus per-OG regression forced through the origin → per-pair residual z-scores flag rate departures. |
| 11 | `properties_outliers` | Whole-protein PCA + IsolationForest + Mahalanobis on NovelTree's pre-computed per-OG physicochemical property tables. |

### Domain-splitting methods (`DOMAIN_METHOD`) — a critical choice

Step 1 (`domain_splitting`) is the root gate, and **how** it defines domains is selectable.
This choice changes every downstream per-domain result, so pick it deliberately:

| `DOMAIN_METHOD` | How domains are defined | Members covered | Needs |
|---|---|---|---|
| **`foldseek_cath`** *(default)* | foldseek `easy-search` of each AlphaFold structure vs **CATH50** → greedy trim-or-reject tiling → structural subtyping within each CATH superfamily | **Structured members only** (no AlphaFold model ⇒ skipped) | foldseek + CATH50 DB (auto-fetched) |
| **`per_protein`** | TED chopping → KDE clustering → Pfam fallback → HMM projection → TM-align fold-redundancy → `domainN[_copyM]` labels | **All** members (structureless taxa placed via HMM projection) | TED lookup + Pfam-A |

**`SUPERSPLIT` (critical, `foldseek_cath` only — ON by default).** A structural subtype that
recurs *within a single protein* (e.g. a helicase's two RecA-like lobes) gets its **own**
`domainN` slot rather than being pooled into `_copy1` / `_copy2` slots of one domain — which
shapes the domain inventory, the per-domain alignments/trees, and therefore every outlier score.
Segments that span more than one slot are flagged `ambiguous` and excluded from outlier
detection. To pool copies into one domain instead, set `SUPERSPLIT=false`. It has **no effect** under
`per_protein`. Run commands: see "Running the fold-CATH method" below.

### Post-pipeline analysis — run after the DAG finishes

Under Snakemake these two steps run outside the DAG (their own `make` targets); under Nextflow they're wired as reduce steps after the aggregates. Both read the pipeline's outputs, turn them into actionable views, and can be re-run independently.

| Step | What it does |
|---|---|
| `make figures` | Re-executes `pipeline_refactor/notebooks/make_figures.ipynb`. Renders 6 aggregate plots + per-OG plots: **three architecture variants** (linear `<OG>_architecture.png`, species-tree-aligned `<OG>_species_architecture.png`, gene-tree-aligned `<OG>_gene_tree_architecture.png`), RF-per-domain, outlier PCA, multi-modality domain trees with 3 dots per tip, TM-vs-sequence-divergence per `(OG, domain)`. Default destination is S3 (`s3://.../figures/`); a local HTML gallery at `data/figures/index.html` embeds 7-day presigned URLs so you can browse every figure in a browser without downloading anything. `FIGURES_DEST=local` reverts to on-disk only. **Styling:** `make figures STYLE=arcadia` applies the Arcadia Science style guide (colours + Atkinson fonts via `arcadia_pycolor`, plus the branded gallery chrome); default styling is unchanged and is used automatically if `arcadia_pycolor`/the Atkinson fonts aren't installed. |
| `make triage` | Aggregates per-modality outlier scores into a ranked candidate list. Joins `physchem_top.csv` · `patristic_top.csv` · `structural_top.csv` (all per-`(OG, domain, accession)` at `|z| ≥ 3.5`) into `cross_modality.csv` — proteins flagged by ≥2 modalities sort to the top, three-of-three sit at the very top. `rf_top.csv` (per-`(OG, domain)` tree discordance) is kept as a side table for drill-down. UniProt gene names + species are pulled from `rest.uniprot.org` (cached locally so re-runs are free) so the shortlist isn't just opaque accessions. |

An optional MCP server in `mcp/` exposes the gallery's triage data + S3 artifacts to
Claude Code for outlier scoping — see `mcp/README.md` for setup and
`.claude/skills/outlier-scoping/SKILL.md` for the methodology (loaded on-demand, so it
stays out of the way during pipeline work).

---

## Run modes

Two modes, selectable via `pipeline.yaml` or `--config mode=…` (Snakemake) /
`--mode` (Nextflow). **`full` is a strict superset of `domain_only`** — it runs every
domain step and adds the three whole-protein metrics on top. `domain_splitting` is the
mandatory root gate; everything depends on it, so you always get it.

| Step | What it does | `domain_only` | `full` |
|---|---|:---:|:---:|
| `domain_splitting` | Annotate domain boundaries; emit per-OG domain FASTAs, sliced PDBs + manifest (**root gate** — all other steps depend on it). | ✅ | ✅ |
| `domain_properties` | Per-domain physicochemical outlier detection (BioPython props → PCA + IsolationForest + Mahalanobis). | ✅ | ✅ |
| `domain_rf` | Per-domain MAFFT + IQ-TREE tree, then Robinson-Foulds distance vs the parent OG's protein tree. | ✅ | ✅ |
| `domain_scoping` | Per-(OG, domain) per-column conservation + divergent-position tables (fast lookups for scoping + figures). | ✅ | ✅ |
| `patristic_peripherality` | Per-(domain, leaf) MAD-z of mean patristic distance — flags long, lonely branches. | ✅ | ✅ |
| `structural_peripherality` | Per-(domain, member) all-vs-all TM-align MAD-z — structural outliers within a domain family. | ✅ | ✅ |
| `og_structural_alignment` | Whole-protein superposition onto the OG medoid → transforms JSON + PyMOL bundle.¹ | ✅ | ✅ |
| `msa_complexity` | Per-OG alignment-difficulty metrics + corpus-relative composite (triage **covariate**, not a modality). | ✅ | ✅ |
| `tm_scores` | Whole-protein all-vs-all TM-align + sequence-similarity regression (**O(N²)** — the wall-clock driver). | ❌ | ✅ |
| `patristic_distances` | Whole-protein patristic distances vs two NovelTree tree sets + cross-tree-set discordance. | ❌ | ✅ |
| `properties_outliers` | Whole-protein PCA + IsolationForest on NovelTree's per-OG property tables. | ❌ | ✅ |

¹ `og_structural_alignment` runs in both modes, but the reference differs: the deterministic
`tm_scores` medoid in `full`, the median-length member in `domain_only`.

**Typical wall-clock (6 OGs at `CORES=4`):** `domain_only` ~30 min · `full` ~24 h (TM-align dominates).

The S3 namespace is **shared** across modes — running `domain_only` first and then `full` only re-runs the three whole-protein steps; the domain outputs are reused.

---

## Installation

The pipeline expects a conda environment named `aspergillus-bioutility-env`. The shipped
`envs/dev.yml` is self-contained — it pulls the full scientific stack **and** every external
binary the pipeline shells out to (MAFFT, IQ-TREE, HMMER, **foldseek**), plus the pip-only
deps (`tmtools`, `snakemake`). No separate bio-tools install is needed.

```bash
# 1. Clone
git clone https://github.com/Arcadia-Science/2026-aspergillus-bioutility
cd 2026-aspergillus-bioutility

# 2. Conda env — installs the scientific stack + all external binaries + pip deps
mamba env create -n aspergillus-bioutility-env --file envs/dev.yml
conda activate aspergillus-bioutility-env

# 3. Install the pipeline package (editable)
pip install -e 'pipeline_refactor/[dev]'

# 4. Verify — the four external binaries + the package + the test suite
which mafft iqtree hmmscan foldseek
python -c "import aspergillus_bioutility; print(aspergillus_bioutility.__version__)"
pytest pipeline_refactor/tests/ -m "not s3 and not slow and not legacy_data"     # ~280 tests
```

> **foldseek** is exercised by the **default** `foldseek_cath` domain-splitting method (pinned
> `foldseek=10.941cd33` in `envs/dev.yml`) and needs the CATH50 reference data. Only the opt-in
> `per_protein` (TED) method skips foldseek/CATH50. See "Domain-splitting method" and
> `data/reference/README.md`.

---

## Prerequisites for a real run

| What | Where | Notes |
|---|---|---|
| AWS credentials | `~/.aws/credentials` or env vars | Read access to `s3://arcadia-noveltree/` and read/write access to `s3://alphafold-v6-aspergillus-structures/` |
| AlphaFold PDBs | `s3://alphafold-v6-aspergillus-structures/alphafoldv6_structures/<UPID>/<accession>.pdb` | Produced once by the acquisition bootstrap (`make nextflow-acquire`, i.e. `acquire.nf` / `steps/acquire/acquire_structures.py`; formerly `notebooks/prep/afdb_download.ipynb`) |
| `<UPID>_present_genes.txt` files | `data/protein_structures/alphafold/pdb_accessions/` | Reference lookup that maps accession → UPID |
| TED domain lookup | `data/protein_structures/alphafold/ted_lookup.pkl` | For the `per_protein` method. Built once from the TED bulk TSV |
| Pre-pressed Pfam-A.hmm | `data/domain_splitting/pfam_db/Pfam-A.hmm{,.h3?}` | For the `per_protein` method. `hmmpress` produces the four `.h3?` index files |
| CATH50 foldseek DB + domain list | `data/reference/cath50*`, `data/reference/cath-domain-list.txt` | **Required for the default `foldseek_cath` method.** Auto-downloaded from S3 on first use if absent (`ensure_cath_reference`), or recreate from source — see `data/reference/README.md`. |

If any reference data is missing, the per-step lib functions raise a clear error with the expected path.

---

## Configuring inputs & outputs (running on a different NovelTree output)

Every S3 location is defined in **`pipeline_refactor/pipeline.yaml`** — the single config both
orchestrators read (Snakemake auto-loads it; Nextflow reads it via the `--config` param, default
`pipeline_refactor/pipeline.yaml`). Nothing is hard-coded in the step code, and **no credentials
live in the config or code** — S3 access uses the ambient AWS credential chain (`~/.aws` / env
vars / an EC2 instance or AWS Batch task role).

| Config key | Controls | Change it when… |
|---|---|---|
| `noveltree.{msa_prefix, tree_prefix, properties_prefix, og_fasta_prefixes, species_tree_uri}` | **Inputs** — where the NovelTree run's MSAs, trees, properties, OG FASTAs, and species tree are read from | You point at a **different NovelTree output** (swap the `output_<date>` path in all five keys) |
| `afdb.{bucket, structures_prefix}` | **Structure inputs** — where member AlphaFold PDBs are read from (and where the acquisition bootstrap writes them) | The new species set's structures live in a different bucket/prefix |
| `s3.{bucket, prefix}` | **Outputs** — all analysis artifacts go to `s3://<bucket>/<prefix>/`, where `prefix` is `aspergillus_bioutility_pipeline/{run_id}` | You want outputs in a different bucket/base path |
| `run_id` | **Output scoping only** — templated into `s3.prefix` so each run has its own output namespace | Every distinct run (a new NovelTree run needs a new `run_id`) |
| `afdb.{present_genes_dir, ted_lookup_pickle}`, `cath.*` | Reference data (local + S3 source) | `present_genes` + `ted_lookup` are **species-specific** — regenerate them for a new species set |

**`run_id` scopes outputs only — it does not repoint the inputs.** To run on a different NovelTree
output you must edit the `noveltree:` block *and* pick a new `run_id`.

> **Note:** `domain_method` and `supersplit` are **not** `pipeline.yaml` keys — they're read only
> from the CLI/env (`DOMAIN_METHOD=` / `SUPERSPLIT=` for Snakemake+Make, `--domain_method` /
> `--supersplit` for Nextflow). Their defaults (foldseek_cath / true) live in the orchestrator
> layers; setting them in `pipeline.yaml` has no effect.

### Recipe: adapt to a different NovelTree output

```bash
# 1. Copy the canonical config so the shipped one stays put, then edit the copy's
#    `noveltree:` block (swap output_<date>) and, if needed, `afdb.*` / `s3.*`.
cp pipeline_refactor/pipeline.yaml pipeline_refactor/pipeline.mydataset.yaml

# 2. Re-acquire the species-specific reference data (structures + present_genes + ted_lookup).
#    Pfam / CATH are species-independent and can be reused.
make nextflow-acquire SAMPLESHEET=data/noveltree_inputs/<new_sheet>.csv \
  NFFLAGS="--config $PWD/pipeline_refactor/pipeline.mydataset.yaml"

# 3. Run the analysis against the new config + a fresh run_id.
#    Nextflow:
nextflow run pipeline_refactor/nextflow/main.nf -profile local \
  --config $PWD/pipeline_refactor/pipeline.mydataset.yaml \
  --run_id 2026_09_mydataset --orthogroups all --mode full
#    Snakemake equivalent — the Snakefile reads its YAML from the `config=` key
#    (NOT Snakemake's --configfile), and every key must share ONE --config block:
snakemake --snakefile pipeline_refactor/Snakefile --cores 4 --config \
  config=pipeline_refactor/pipeline.mydataset.yaml \
  orthogroups=ogs.txt mode=full run_id=2026_09_mydataset
```

> Pass the config to Nextflow as the **`--config`** param (double dash → `params.config`), **not**
> `-c` (single dash, which is Nextflow's own config-file mechanism). Safety net: `config.py`
> fingerprints the input URIs, so reusing an old `run_id`'s local summaries under a new NovelTree
> source triggers a config-drift warning instead of silently mixing runs.

---

## Running the pipeline

The pipeline has two orchestrators that **call the same step library**, so they
produce identical outputs — pick by scale:

- **Snakemake** (below) — the canonical entry point for local / single-machine runs.
- **Nextflow** — for AWS-scale per-OG parallelization. Needs Nextflow + JDK 17+. See
  `pipeline_refactor/nextflow/README.md` for setup, profiles, and the AWS
  prerequisites checklist. Quick local parity check:
  `make nextflow RUN_ID=2026_07_x OG_SPEC=ogs_functionaltest.txt SNAKE_MODE=domain_only`.
  The once-per-species-set reference/structure bootstrap (previously the
  `notebooks/prep` + `notebooks/domain` notebooks) is now the Nextflow
  `acquire.nf` workflow: `make nextflow-acquire SAMPLESHEET=... ACQUIRE_TEST=--acquire_test`.
  To audit an existing acquisition, `python -m aspergillus_bioutility.steps.acquire.acquire_structures
  --verify --samplesheet <sheet>` runs a read-only S3 integrity check (per completed proteome,
  UniProt-TSV accessions vs S3 PDBs vs S3 FASTA → `v6_verification.csv`); it makes S3 list/get
  calls but downloads nothing, and exits non-zero on missing structures / dups / overlap.
  **Status:** the `local` profile is validated (byte-identical to Snakemake — see "Validation
  status"); the `awsbatch` profile is **work-in-progress** (reference-data staging + profile
  provisioning still needed — see the Nextflow README's "Known limitations"). Don't plan a
  cloud run against it yet.

Via `make` (Snakemake):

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

# Rank outliers + annotate with UniProt gene names → data/triage/cross_modality.csv
make triage
```

If a run dies partway through (transient S3 glitch, etc.), just re-invoke the same `make snakemake` line. The Makefile target passes `--rerun-incomplete --keep-going`, so Snakemake picks up exactly the (step, OG) jobs that are missing or stale.

### Less-common knobs

The "Running the pipeline" snippet above covers the day-to-day path. The flags below cover things you don't normally need:

```bash
# Disable KDE-based within-cluster sub-cluster splitting (it is ON by default; see ARCHITECTURE.md).
# Use ENABLE_SUBCLUSTERING=false — never via SNAKEFLAGS=--config ... (Snakemake's
# second --config silently overwrites the first; see the Makefile comment).
make snakemake OG_SPEC=ogs.txt CORES=4 ENABLE_SUBCLUSTERING=false

# Audit fold-redundancy decisions (cross-cluster contaminators, within-cluster multimodality).
python scripts/ab_fold_redundancy.py --out data/fold_redundancy_ab/_report/

# Tune TM-align parallelism per OG (use when a few large OGs dominate wall-clock).
python -m aspergillus_bioutility.steps.tm_scores --orthogroups ogs.txt --parallel 1 --threads 8

# Resolve the full canonical OG list (cached 24h).
python -m aspergillus_bioutility.orthogroups --orthogroups all --out og_list.csv

# Inspect a per-OG output URI without running anything.
python -c "from aspergillus_bioutility import paths; from aspergillus_bioutility.config import load_config; print(paths.domain_manifest('OG0001778', cfg=load_config()))"
```

### Available Makefile targets

| Target | What |
|---|---|
| `make snakemake-dry` | Dry-run the DAG, show what would execute |
| `make snakemake` | Execute the DAG. Override `OG_SPEC`, `CORES`, `SNAKE_MODE`, `RUN_ID`, `DOMAIN_METHOD` (`per_protein`\|`foldseek_cath`), `SUPERSPLIT`. |
| `make snakemake-clean` | Wipe Snakemake state, per-OG result fragments, atomic-write partials, S3-write sentinels, and `.incomplete` markers (forces full re-run) |
| `make figures` | Re-execute the summary-figures notebook in place. `STYLE=arcadia` applies Arcadia styling (default: legacy); `FIGURES_DEST`, `MAX_PER_OG` override behaviour. |
| `make triage` | Rank per-modality outliers, flag cross-modality candidates, annotate with UniProt gene names (`data/triage/`). Override knobs via `TOP_N`, `PHYSCHEM_Z`, `RF_THRESHOLD`, `TRIAGE_FLAGS`. |
| `make lint` / `make format` / `make pre-commit` | Standard housekeeping |

### Switching to `--mode full`

```bash
make snakemake OG_SPEC=ogs.txt CORES=4 SNAKE_MODE=full
```

Same Snakefile, same outputs already in place are reused. Only the three additional whole-protein steps (`tm_scores`, `patristic_distances`, `properties_outliers`) execute.

### Domain-splitting method (fold-CATH is the default)

`foldseek_cath` with `SUPERSPLIT` is the **default** — `make snakemake` needs no extra flags:

```bash
# default: fold-CATH splitting + supersplit (structured members only)
make snakemake OG_SPEC=ogs.txt CORES=4 SNAKE_MODE=domain_only

# opt out of supersplit (pool within-protein-recurrent subtypes as _copy1/_copy2)
make snakemake OG_SPEC=ogs.txt CORES=4 SNAKE_MODE=domain_only SUPERSPLIT=false

# use the TED `per_protein` method instead (covers structureless taxa too)
make snakemake OG_SPEC=ogs.txt CORES=4 DOMAIN_METHOD=per_protein
```

fold-CATH requires `foldseek` (in `envs/dev.yml`) and the CATH50 reference data (auto-downloaded
from S3 on first use, or recreate per `data/reference/README.md`). It processes **only members
with an AlphaFold structure**, so structureless taxa are dropped — use `DOMAIN_METHOD=per_protein`
if you need them covered (via HMM projection). Everything downstream (per-domain FASTAs,
physicochemical scoring, peripherality, figures, triage) is method-agnostic — the method only
swaps out how domain boundaries and labels are produced. A first run downloads the ~3 GB CATH50
DB from S3; subsequent runs reuse the local copy under `data/reference/`.

### Pinning the `run_id`

`run_id: auto` resolves to `${YYYY_MM}_${git_short_sha}` on the **first** invocation, then becomes **sticky** — subsequent invocations reuse the value recorded in `data/summaries/pipeline.lock` so a multi-commit analysis doesn't scatter outputs across multiple S3 prefixes. To explicitly start fresh, `make snakemake-clean` (which removes `pipeline.lock`).

To pin a deliberate label for a single invocation, pass `RUN_ID` on the command line — this wins over the YAML value and resolves the S3 prefix accordingly:

```bash
make snakemake OG_SPEC=ogs.txt CORES=8 SNAKE_MODE=domain_only RUN_ID=2026_06_full473
```

To pin permanently, edit `pipeline_refactor/pipeline.yaml`:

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
  OG#######_domain<N>_pairs.csv             # per-pair TM + seqid + length flags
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

`msa_complexity` was ported from `notebooks/full_sequence/msa_complexity.ipynb` (the Phase A alignment-difficulty metrics, cells 6/10/12/16, ported verbatim); its heavy Pythia phylogenetic-difficulty component (needs `pypythia` + `raxml-ng`) is deferred and still lives only in the notebook. It's covered by the unit-test suite.

End-to-end full-mode integration smoke ran in 484 s on OG0003085 (all steps chained through the canonical `paths.*` URIs; the 484 s figure predates the `msa_complexity` step).

**Snakemake ↔ Nextflow parity (2026-07-14):** the Nextflow port produces byte-identical scientific output to Snakemake — an independent from-scratch recompute of the 11-OG functional-test set (`domain_only`, `foldseek_cath`, `supersplit`) matched all 8 summary CSVs on every scientific column (only the run-id-bearing `paths_written` differs), including `domain_rf` `norm_rf` within the ~1 % `-fast` tolerance.

---

## Single-OG debugging — the legacy notebooks

The notebooks under `notebooks/` are kept for **interactive single-OG inspection**. They have the same algorithms as the Snakemake steps but with full plot output and exploratory cells. Use them when you need to look at one OG in depth.

| Notebook | Equivalent Snakemake step |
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

The pipeline was developed and validated on a single MacBook (8 cores, 16 GB RAM, ~300 GB SSD). At that scale:

- **`domain_only` on 6 OGs:** ~30 minutes
- **`full` on 6 OGs:** ~24 hours (TM-align all-vs-all dominates)
- **`full` on the corpus (~16,500 OGs):** days–weeks at 8 cores

For corpus-scale runs the Snakefile is cluster-ready — switching from `snakemake --cores N` to a SLURM / AWS Batch profile requires no code changes.

External binaries:
- HMMER (`hmmscan`, `hmmpress`, `hmmbuild`, `hmmsearch`) — Pfam path + HMM projection
- MAFFT — alignment for `domain_rf`
- IQ-TREE — ML trees for `domain_rf`
- foldseek (`foldseek=10.941cd33`) — structural search vs CATH50 for the `foldseek_cath` domain-splitting method
- `tmtools` Python package — TM-align for `domain_splitting`'s fold-redundancy detection, `tm_scores`, and `og_structural_alignment` (member superposition)

---

## Contributing

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md).

Design rationale lives in `ARCHITECTURE.md` (how the pipeline is built, storage strategy, decisions log), the scientific methods + tool/version provenance in `Methods.md`, the delivery history in `CHANGELOG.md`, and the Nextflow (AWS-scale) orchestrator in `pipeline_refactor/nextflow/README.md`. When changing a knob or path, update the corresponding entry in the "Decisions" table at the bottom of `ARCHITECTURE.md` so future contributors don't have to re-derive the answer.
