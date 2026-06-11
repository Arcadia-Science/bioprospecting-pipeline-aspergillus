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
