.PHONY: lint
lint:
	ruff check --exit-zero .

.PHONY: format
format:
	ruff check --fix .
	ruff format .

.PHONY: pre-commit
pre-commit:
	pre-commit run --all-files


# -----------------------------------------------------------------------------
# Pipeline runs
# -----------------------------------------------------------------------------

# Default orthogroup spec — override on the command line:
#   make run-domain-only OG_SPEC=ogs.txt
#   make run-domain-only OG_SPEC=all
OG_SPEC ?= ogs.txt
PARALLEL ?= 1
THREADS ?= 4

# Run the three domain-only steps in sequence: splitting -> properties -> rf.
# This is the `--mode domain_only` pipeline; whole-protein steps are skipped.
.PHONY: run-domain-only
run-domain-only:
	python -m aspergillus_bioutility.steps.domain_splitting --orthogroups $(OG_SPEC) --parallel $(PARALLEL)
	python -m aspergillus_bioutility.steps.domain_properties --orthogroups $(OG_SPEC) --parallel $(PARALLEL)
	python -m aspergillus_bioutility.steps.domain_rf         --orthogroups $(OG_SPEC) --parallel $(PARALLEL) --threads $(THREADS)

# Run every step in sequence: domain_only chain + the three whole-protein steps
# (TM-score, patristic distances, properties_outliers). This is the `--mode full`
# pipeline. TM-align is the dominant cost (O(N^2) per OG); set --parallel high
# and expect hours of wall-clock per ~100 OGs.
.PHONY: run-full
run-full: run-domain-only
	python -m aspergillus_bioutility.steps.tm_scores            --orthogroups $(OG_SPEC) --parallel $(PARALLEL)
	python -m aspergillus_bioutility.steps.patristic_distances  per-og   --orthogroups $(OG_SPEC) --parallel $(PARALLEL)
	python -m aspergillus_bioutility.steps.patristic_distances  aggregate --orthogroups $(OG_SPEC)
	python -m aspergillus_bioutility.steps.properties_outliers  --orthogroups $(OG_SPEC) --parallel $(PARALLEL)


# Snakemake-based orchestrator (Phase 4). Resumable, per-OG-parallelised, mode-aware.
# Override OG_SPEC, CORES, SNAKE_MODE; --rerun-incomplete picks up partial runs.
#
#   make snakemake-dry OG_SPEC=ogs.txt            # show the DAG without running
#   make snakemake     OG_SPEC=ogs.txt CORES=8     # run full mode
#   make snakemake     SNAKE_MODE=domain_only      # skip the whole-protein steps
CORES ?= 4
SNAKE_MODE ?= full
SNAKEFILE := pipeline_refactor/Snakefile

.PHONY: snakemake snakemake-dry snakemake-clean
snakemake:
	snakemake --snakefile $(SNAKEFILE) --cores $(CORES) --rerun-incomplete --keep-going \
		--config orthogroups=$(OG_SPEC) mode=$(SNAKE_MODE) $(SNAKEFLAGS)

snakemake-dry:
	snakemake --snakefile $(SNAKEFILE) -n --quiet \
		--config orthogroups=$(OG_SPEC) mode=$(SNAKE_MODE) $(SNAKEFLAGS)

snakemake-clean:
	rm -rf .snakemake data/summaries/_fragments
	# Also drop the aggregated summary CSVs and pipeline.lock — they're the
	# `rule all` targets, so Snakemake would otherwise see the DAG as
	# satisfied even with fragments wiped (the "Nothing to be done /
	# missing provenance" gotcha).
	rm -f data/summaries/*.csv data/summaries/pipeline.lock

# Wipe regenerated figures (aggregate + per-OG). Re-run `make figures` to rebuild.
.PHONY: figures-clean
figures-clean:
	rm -rf data/figures


# Re-execute the figures notebook in-place. Reads local summary CSVs and writes
# PNGs under data/figures/. Re-run after every fresh pipeline invocation.
#
# Uses `conda run` to ensure the env's Python (not base conda's) executes the
# notebook — otherwise the kernel won't find the editable-installed package.
CONDA_ENV ?= aspergillus-bioutility-env

# Per-OG figure cap. Override with: make figures MAX_PER_OG=200
MAX_PER_OG ?= 50

.PHONY: figures
figures:
	conda run -n $(CONDA_ENV) python -m ipykernel install --user \
		--name $(CONDA_ENV) --display-name "Python ($(CONDA_ENV))" > /dev/null 2>&1
	MAX_PER_OG=$(MAX_PER_OG) conda run -n $(CONDA_ENV) jupyter nbconvert \
		--to notebook --execute --inplace \
		pipeline_refactor/notebooks/make_figures.ipynb
