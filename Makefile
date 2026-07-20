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
# Pipeline runs (Nextflow orchestrator, local execution — resumable,
# per-OG-parallelised, mode-aware). See pipeline/nextflow/README.md. Requires
# Nextflow + JDK and the aspergillus-bioutility-env conda env on PATH (for
# `python` inside the tasks). Override the knobs below on the command line.
#
#   make nextflow RUN_ID=2026_07_x OG_SPEC=ogs_functionaltest.txt MODE=domain_only
#   make nextflow RUN_ID=2026_07_x OG_SPEC=ogs.txt                          # full mode (the YAML default)
#   make nextflow-acquire SAMPLESHEET=data/noveltree_inputs/<sheet>.csv ACQUIRE_TEST=--acquire_test
# -----------------------------------------------------------------------------
OG_SPEC ?= ogs.txt
MODE ?= full
RUN_ID ?=
# KDE subclustering is ON by default (best resolves the correct domains).
# Override with `make nextflow ENABLE_SUBCLUSTERING=false` to disable.
ENABLE_SUBCLUSTERING ?= true
# Domain-definition method: foldseek_cath (default, structural CATH50) | per_protein (TED).
# Override with `make nextflow DOMAIN_METHOD=per_protein`.
DOMAIN_METHOD ?= foldseek_cath
# foldseek_cath only: split within-protein-recurrent subtypes into separate domains
# (e.g. two helicase lobes) instead of copy-pooling. ON by default; disable with SUPERSPLIT=false.
SUPERSPLIT ?= true

NF_PROFILE ?= local
NF_MAIN    := pipeline/nextflow/main.nf
NF_ACQUIRE := pipeline/nextflow/acquire.nf
SAMPLESHEET ?=
ACQUIRE_TEST ?=

.PHONY: nextflow nextflow-acquire
nextflow:
	@test -n "$(RUN_ID)" || (echo "ERROR: set RUN_ID"; exit 1)
	nextflow run $(NF_MAIN) -profile $(NF_PROFILE) \
		--run_id $(RUN_ID) --orthogroups $(OG_SPEC) --mode $(MODE) \
		$(if $(DOMAIN_METHOD),--domain_method $(DOMAIN_METHOD),) \
		$(if $(SUPERSPLIT),--supersplit $(SUPERSPLIT),) \
		$(if $(ENABLE_SUBCLUSTERING),--enable_subclustering $(ENABLE_SUBCLUSTERING),) \
		$(NFFLAGS)

nextflow-acquire:
	@test -n "$(SAMPLESHEET)" || (echo "ERROR: set SAMPLESHEET=path/to/noveltree_samplesheet.csv"; exit 1)
	nextflow run $(NF_ACQUIRE) -profile $(NF_PROFILE) \
		--samplesheet $(SAMPLESHEET) $(ACQUIRE_TEST) $(NFFLAGS)


# Provision the CATH50 reference DB locally (once, up front) for the default
# foldseek_cath domain-splitting method: `foldseek databases CATH50` + a curl of
# the CATH domain list into data/reference/. The per-OG steps then read it and
# fail fast if it's absent. Add FORCE=--force to rebuild.
.PHONY: stage-cath
stage-cath:
	conda run -n $(CONDA_ENV) python -m aspergillus_bioutility.steps.acquire.acquire_cath $(FORCE)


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
		pipeline/notebooks/make_figures.ipynb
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
