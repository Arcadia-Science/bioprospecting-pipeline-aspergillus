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
#   make nextflow RUN_ID=2026_12_all_example OG_SPEC=$(HOME)/bioutility-all-ogs.txt
#   make nextflow-acquire SAMPLESHEET=data/noveltree_inputs/<sheet>.csv ACQUIRE_TEST=--acquire_test
# -----------------------------------------------------------------------------
OG_SPEC ?=
MODE ?= full
RUN_ID ?=
# supersplit (and all domain-splitting knobs) now live in pipeline.yaml
# (run.supersplit / analysis.domain_splitting) — edit there, no Make/CLI flag.

NF_PROFILE ?= local
NF_MAIN    := pipeline/nextflow/main.nf
NF_ACQUIRE := pipeline/nextflow/acquire.nf
SAMPLESHEET ?=
ACQUIRE_TEST ?=

.PHONY: nextflow nextflow-acquire
nextflow:
	@test -n "$(RUN_ID)" || (echo "ERROR: set RUN_ID"; exit 1)
	@test -n "$(OG_SPEC)" || (echo "ERROR: set OG_SPEC to the orthogroup list for this run"; exit 1)
	nextflow run $(NF_MAIN) -profile $(NF_PROFILE) \
		--run_id $(RUN_ID) --orthogroups "$(OG_SPEC)" --mode $(MODE) \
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
# Writes every figure to data/figures/ and drops a local HTML gallery at
# data/figures/index.html — open that file in a browser to browse the whole
# set (plain relative image paths, no credentials, nothing expires).
#
# Figure style + per-OG cap (analysis.presentation.figure_style / max_per_og) now
# live in pipeline.yaml — edit there, no Make/CLI flag. Runs via the make_figures
# step so it reads the config the same way the Nextflow FIGURES reduce does.
CONDA_ENV ?= aspergillus-bioutility-env

.PHONY: figures
figures:
	conda run -n $(CONDA_ENV) python -m aspergillus_bioutility.steps.make_figures \
		$(if $(RUN_ID),--run-id $(RUN_ID),)
	@echo ""
	@echo "  Open this in a browser:"
	@echo "    open data/figures/index.html"
	@echo ""


# Triage step — turn per-modality outlier scores into a ranked candidate
# shortlist annotated with UniProt gene names. Reads local summaries + per-OG
# S3 artifacts. Writes data/triage/*.csv AND mirrors them to <run_prefix>/triage/ —
# S3 is where a run's triage output lives (a Batch run leaves nothing on this machine).
# Consumers resolve it with paths.fetch_triage_table(); the local tree is just a cache,
# stamped with the run_id it belongs to.
#
# Thresholds (top_n, per-modality z, RF, FDR) live in pipeline.yaml
# (analysis.thresholds) — edit there, no Make/CLI flag. Ranking defaults to
# analysis.presentation.triage_sort_by; a one-off override and operational toggles
# stay available via TRIAGE_FLAGS:
#   make triage TRIAGE_FLAGS="--sort-by effect"    # rank by effect percentile
#   make triage TRIAGE_FLAGS="--skip-uniprot"        # MSA species only, no UniProt fetch
#   make triage TRIAGE_FLAGS="--skip-gene-lookup"    # neither MSA nor UniProt — pure offline
TRIAGE_FLAGS ?=

.PHONY: triage
triage:
	conda run -n $(CONDA_ENV) python -m aspergillus_bioutility.steps.triage_outliers \
		$(if $(RUN_ID),--run-id $(RUN_ID),) $(TRIAGE_FLAGS)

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
# RUN_ID resolution: RUN_ID=… wins, else the OUTLIER_RUN_ID env var (the same one that
# points the MCP server at a run, so scoping and reporting can't disagree), else the
# run recorded in data/figures/outlier_summary.meta.json, else data/summaries/pipeline.lock.
# The candidate's stats/spans come from THAT run's outlier_summary (fetched from S3 when
# the local copy belongs to a different run) — never mixed across runs.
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
