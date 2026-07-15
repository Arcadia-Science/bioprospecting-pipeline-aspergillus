.PHONY: lint
lint:
	ruff check .

.PHONY: format
format:
	ruff check --fix .
	ruff format .

.PHONY: pre-commit
pre-commit:
	pre-commit run --all-files


# -----------------------------------------------------------------------------
# Pipeline runs (Snakemake orchestrator — resumable, per-OG-parallelised,
# mode-aware). Override OG_SPEC, CORES, SNAKE_MODE, RUN_ID via the command line.
# `--rerun-incomplete` picks up partial runs.
#
#   make snakemake-dry OG_SPEC=ogs.txt                                 # show the DAG without running
#   make snakemake     OG_SPEC=ogs.txt CORES=8                         # full mode (the YAML default)
#   make snakemake     OG_SPEC=ogs.txt SNAKE_MODE=domain_only          # skip the whole-protein steps
#   make snakemake     OG_SPEC=ogs.txt RUN_ID=2026_06_full473          # pin a specific run_id
#   make snakemake     OG_SPEC=ogs.txt ENABLE_SUBCLUSTERING=false      # disable KDE subclustering (ON by default)
#
# IMPORTANT: every config key (orthogroups, mode, run_id, enable_subclustering)
# goes into a SINGLE `--config` invocation below. Splitting them across
# multiple `--config` flags (e.g. via SNAKEFLAGS="--config foo=bar")
# causes Snakemake to overwrite the earlier dict — which silently expands
# `orthogroups` back to "all" and runs every OG in the corpus. Always thread
# new config knobs through the dedicated Makefile variable, NEVER SNAKEFLAGS.
# -----------------------------------------------------------------------------

OG_SPEC ?= ogs.txt
CORES ?= 4
SNAKE_MODE ?= full
RUN_ID ?=
# KDE subclustering is ON by default (best resolves the correct domains).
# Override with `make snakemake ENABLE_SUBCLUSTERING=false` to disable.
ENABLE_SUBCLUSTERING ?= true
# Domain-definition method: foldseek_cath (default, structural CATH50) | per_protein (TED).
# Override with `make snakemake DOMAIN_METHOD=per_protein`.
DOMAIN_METHOD ?= foldseek_cath
# foldseek_cath only: split within-protein-recurrent subtypes into separate domains
# (e.g. two helicase lobes) instead of copy-pooling. ON by default; disable with SUPERSPLIT=false.
SUPERSPLIT ?= true
SNAKEFILE := pipeline_refactor/Snakefile

# A single --config block consolidating every key. Used by both `snakemake`
# and `snakemake-dry` so they stay in sync.
_SNAKEMAKE_CONFIG = --config orthogroups=$(OG_SPEC) mode=$(SNAKE_MODE) \
    $(if $(RUN_ID),run_id=$(RUN_ID),) \
    $(if $(DOMAIN_METHOD),domain_method=$(DOMAIN_METHOD),) \
    $(if $(SUPERSPLIT),supersplit=$(SUPERSPLIT),) \
    $(if $(ENABLE_SUBCLUSTERING),enable_subclustering=$(ENABLE_SUBCLUSTERING),)

.PHONY: snakemake snakemake-dry snakemake-clean
snakemake:
	snakemake --snakefile $(SNAKEFILE) --cores $(CORES) --rerun-incomplete --keep-going \
		$(_SNAKEMAKE_CONFIG) $(SNAKEFLAGS)

snakemake-dry:
	snakemake --snakefile $(SNAKEFILE) -n --quiet \
		$(_SNAKEMAKE_CONFIG) $(SNAKEFLAGS)

snakemake-clean:
	rm -rf .snakemake data/summaries/_fragments
	# Also drop the aggregated summary CSVs, pipeline.lock, and the S3-write
	# sentinel files (*.s3_pair.ok). They're the `rule all` targets, so
	# Snakemake would otherwise see the DAG as satisfied even with fragments
	# wiped (the "Nothing to be done / missing provenance" gotcha).
	rm -f data/summaries/*.csv data/summaries/pipeline.lock \
	      data/summaries/*.ok data/summaries/*.incomplete
	# Also clean any leftover atomic-write .partial files (PID + uuid suffixed).
	# A crash mid-write may leave these orphaned; the next run would skip
	# rewriting (Snakemake sees the canonical file as up-to-date) without
	# this glob clearing them out. Sweep the UniProt cache too — it lives
	# under ~/.cache/aspergillus-bioutility/ so the same crash class affects it.
	find data/summaries data/triage data/figures ~/.cache/aspergillus-bioutility \
	    -name '*.partial' -type f -delete 2>/dev/null || true

# -----------------------------------------------------------------------------
# Nextflow orchestrator (AWS-scale runs; coexists with Snakemake). See
# pipeline_refactor/nextflow/README.md. Requires Nextflow + JDK 17 and (for
# `python` inside the tasks) the aspergillus-bioutility-env on PATH.
#
#   make nextflow RUN_ID=2026_07_x OG_SPEC=ogs_functionaltest.txt SNAKE_MODE=domain_only
#   make nextflow-acquire SAMPLESHEET=data/noveltree_inputs/<sheet>.csv ACQUIRE_TEST=--acquire_test
# -----------------------------------------------------------------------------
NF_PROFILE ?= local
NF_MAIN    := pipeline_refactor/nextflow/main.nf
NF_ACQUIRE := pipeline_refactor/nextflow/acquire.nf
SAMPLESHEET ?=
ACQUIRE_TEST ?=

.PHONY: nextflow nextflow-acquire
nextflow:
	@test -n "$(RUN_ID)" || (echo "ERROR: set RUN_ID (no sticky lock on Nextflow tasks)"; exit 1)
	nextflow run $(NF_MAIN) -profile $(NF_PROFILE) \
		--run_id $(RUN_ID) --orthogroups $(OG_SPEC) --mode $(SNAKE_MODE) \
		$(if $(DOMAIN_METHOD),--domain_method $(DOMAIN_METHOD),) \
		$(if $(SUPERSPLIT),--supersplit $(SUPERSPLIT),) \
		$(if $(ENABLE_SUBCLUSTERING),--enable_subclustering $(ENABLE_SUBCLUSTERING),) \
		$(NFFLAGS)

nextflow-acquire:
	@test -n "$(SAMPLESHEET)" || (echo "ERROR: set SAMPLESHEET=path/to/noveltree_samplesheet.csv"; exit 1)
	nextflow run $(NF_ACQUIRE) -profile $(NF_PROFILE) \
		--samplesheet $(SAMPLESHEET) $(ACQUIRE_TEST) $(NFFLAGS)


# Wipe regenerated figures (aggregate + per-OG). Re-run `make figures` to rebuild.
.PHONY: figures-clean
figures-clean:
	rm -rf data/figures


# Re-execute the figures notebook in-place.
#
# Default behaviour streams figures to S3 (under the run's S3 prefix) and drops
# a local HTML gallery at data/figures/index.html — opening that file in a
# browser loads each image via a 7-day presigned URL. Set FIGURES_DEST=local
# to fall back to the legacy on-disk-only layout.
#
# By default every OG in `domain_index.csv` gets per-OG plots. Cap with
# MAX_PER_OG=N for a quick spot-check.
#
# Uses `conda run` to ensure the env's Python (not base conda's) executes the
# notebook — otherwise the kernel won't find the editable-installed package.
CONDA_ENV ?= aspergillus-bioutility-env

FIGURES_DEST ?= s3
MAX_PER_OG ?=
# Figure styling: `default` (legacy colours/fonts) or `arcadia` (Arcadia style
# guide via arcadia_pycolor). Override with `make figures STYLE=arcadia`.
STYLE ?= default

.PHONY: figures
figures:
	conda run -n $(CONDA_ENV) python -m ipykernel install --user \
		--name $(CONDA_ENV) --display-name "Python ($(CONDA_ENV))" > /dev/null 2>&1
	FIGURES_DEST=$(FIGURES_DEST) MAX_PER_OG=$(MAX_PER_OG) FIGURE_STYLE=$(STYLE) \
		conda run -n $(CONDA_ENV) jupyter nbconvert \
		--to notebook --execute --inplace \
		pipeline_refactor/notebooks/make_figures.ipynb
	@echo ""
	@echo "  Open this in a browser:"
	@echo "    open data/figures/index.html"
	@echo ""


# Triage step — turn per-modality outlier scores into a ranked candidate
# shortlist annotated with UniProt gene names. Reads local summaries + per-OG
# S3 artifacts. Writes data/triage/*.csv. Override knobs via env vars:
#
#   make triage TOP_N=500
#   make triage PHYSCHEM_Z=3.0 RF_THRESHOLD=0.6
#   make triage TRIAGE_FLAGS="--skip-uniprot"        # MSA species only, no UniProt fetch
#   make triage TRIAGE_FLAGS="--skip-gene-lookup"    # neither MSA nor UniProt — pure offline
#
# By default, the triage CLI uses the per-modality library defaults
# (`DEFAULT_{PHYSCHEM,PATRISTIC,STRUCTURAL}_Z_THRESHOLD = 3.5`,
# `DEFAULT_RF_THRESHOLD = 0.5`, `DEFAULT_TOP_N = 500`). Each Makefile knob
# below is GATED so it only fires when the user sets it explicitly; without
# that, a knob's default value here would shadow the lib default and prevent
# the lib from being the single source of truth.
TOP_N ?=
PHYSCHEM_Z ?=
RF_THRESHOLD ?=
TRIAGE_FLAGS ?=

.PHONY: triage
triage:
	conda run -n $(CONDA_ENV) python -m aspergillus_bioutility.steps.triage_outliers \
		$(if $(TOP_N),--top-n $(TOP_N),) \
		$(if $(PHYSCHEM_Z),--physchem-z-threshold $(PHYSCHEM_Z),) \
		$(if $(RF_THRESHOLD),--rf-threshold $(RF_THRESHOLD),) \
		$(TRIAGE_FLAGS)

.PHONY: triage-clean
triage-clean:
	rm -rf data/triage


# Candidate validation brief — one command gathers every mechanical input
# (per-domain MSA, precomputed divergence/structural tables, full-protein PDB)
# from the run's S3 outputs, derives the divergence/detail/structure JSONs,
# picks slice members, and renders the full brief (figure + 3D viewer +
# literature). The ONLY hand-authored input is the content BRIEF=...json (the
# verdict/evidence/literature/protocol judgment).
#
#   # Briefs live in a local, gitignored briefs/ dir (content JSON + HTML); never
#   # committed, so keep BRIEF=/OUT= under briefs/.
#   # 1. scaffold the judgment file (auto-fills stats/provenance):
#   make brief-init OG=OG0004809 DOMAIN=domain1 ACC=A0A3A2ZC54 BRIEF=briefs/content.json
#   # 2. fill the TODOs in briefs/content.json, then render:
#   make brief OG=OG0004809 DOMAIN=domain1 ACC=A0A3A2ZC54 BRIEF=briefs/content.json OUT=briefs/brief.html
#
# Visual style — set via BRIEF_FLAGS="--style <name>" (default | arcadia |
# arcadia_accessible). `arcadia_accessible` is the Arcadia brand look re-tuned to
# WCAG 2.1 AA (darkened text/marks, real heading structure, lang/scope/ARIA); use
# it for any brief shared on the web. Omit for the legacy `default` look. e.g.
#   make brief OG=… DOMAIN=… ACC=… BRIEF=briefs/content.json BRIEF_FLAGS="--style arcadia_accessible"
#
# RUN_ID defaults to data/figures/outlier_summary.meta.json; override if needed.
OG ?=
DOMAIN ?=
ACC ?=
BRIEF ?=
OUT ?= candidate_brief.html
BRIEF_FLAGS ?=

.PHONY: brief-init
brief-init:
	conda run -n $(CONDA_ENV) python scripts/build_candidate_brief.py \
		--og $(OG) --domain $(DOMAIN) --accession $(ACC) \
		$(if $(RUN_ID),--run-id $(RUN_ID),) --init-brief $(BRIEF)

.PHONY: brief
brief:
	conda run -n $(CONDA_ENV) python scripts/build_candidate_brief.py \
		--og $(OG) --domain $(DOMAIN) --accession $(ACC) \
		$(if $(RUN_ID),--run-id $(RUN_ID),) \
		--brief $(BRIEF) --out $(OUT) $(BRIEF_FLAGS)
