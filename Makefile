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
#   make snakemake-dry OG_SPEC=ogs.txt                            # show the DAG without running
#   make snakemake     OG_SPEC=ogs.txt CORES=8                    # full mode (the YAML default)
#   make snakemake     OG_SPEC=ogs.txt SNAKE_MODE=domain_only     # skip the whole-protein steps
#   make snakemake     OG_SPEC=ogs.txt RUN_ID=2026_06_full473     # pin a specific run_id
# -----------------------------------------------------------------------------

OG_SPEC ?= ogs.txt
CORES ?= 4
SNAKE_MODE ?= full
RUN_ID ?=
SNAKEFILE := pipeline_refactor/Snakefile

.PHONY: snakemake snakemake-dry snakemake-clean
snakemake:
	snakemake --snakefile $(SNAKEFILE) --cores $(CORES) --rerun-incomplete --keep-going \
		--config orthogroups=$(OG_SPEC) mode=$(SNAKE_MODE) \
		$(if $(RUN_ID),run_id=$(RUN_ID),) $(SNAKEFLAGS)

snakemake-dry:
	snakemake --snakefile $(SNAKEFILE) -n --quiet \
		--config orthogroups=$(OG_SPEC) mode=$(SNAKE_MODE) \
		$(if $(RUN_ID),run_id=$(RUN_ID),) $(SNAKEFLAGS)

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

.PHONY: figures
figures:
	conda run -n $(CONDA_ENV) python -m ipykernel install --user \
		--name $(CONDA_ENV) --display-name "Python ($(CONDA_ENV))" > /dev/null 2>&1
	FIGURES_DEST=$(FIGURES_DEST) MAX_PER_OG=$(MAX_PER_OG) \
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
# (`DEFAULT_{PHYSCHEM,PATRISTIC,STRUCTURAL}_Z_THRESHOLD = 3.5`). The Makefile
# only overrides when the user sets PHYSCHEM_Z explicitly on the command line —
# otherwise all three modalities track the lib default in lock-step.
# TOP_N tracks `lib/triage.py:DEFAULT_TOP_N`; keep these in sync.
TOP_N ?= 500
PHYSCHEM_Z ?=
RF_THRESHOLD ?= 0.5
TRIAGE_FLAGS ?=

.PHONY: triage
triage:
	conda run -n $(CONDA_ENV) python -m aspergillus_bioutility.steps.triage_outliers \
		--top-n $(TOP_N) \
		$(if $(PHYSCHEM_Z),--physchem-z-threshold $(PHYSCHEM_Z),) \
		--rf-threshold $(RF_THRESHOLD) \
		$(TRIAGE_FLAGS)

.PHONY: triage-clean
triage-clean:
	rm -rf data/triage
