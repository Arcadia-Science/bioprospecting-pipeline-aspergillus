# Container image for the Aspergillus bioutility Nextflow pipeline.
#
# Contains the full analysis + acquisition toolchain: the conda env
# (conda-forge + bioconda: MAFFT, IQ-TREE, HMMER, foldseek, the scientific
# stack, jupyter/nbconvert for figures) plus the editable-installed
# aspergillus_bioutility package.
#
# BUILD FROM THE REPO ROOT (build context must include envs/ + pipeline_refactor/):
#   docker build -f pipeline_refactor/nextflow/Dockerfile -t aspergillus-bioutility:latest .
# or use pipeline_refactor/nextflow/build_and_push.sh to tag + push to ECR.
#
# NOTE ON REFERENCE DATA: the large reference inputs (ted_lookup.pkl, pressed
# Pfam-A, CATH50) are produced by the acquisition bootstrap (acquire.nf) and are
# NOT baked in here. On AWS Batch, stage them to S3 / a shared mount (see README);
# the acquire.nf run only needs to happen once per species set.

FROM mambaorg/micromamba:1.5.8

# Build the environment first (cache-friendly: only rebuilds when the env file changes).
COPY --chown=$MAMBA_USER:$MAMBA_USER pipeline_refactor/nextflow/environment.container.yml /tmp/environment.yml
RUN micromamba install -y -n base -f /tmp/environment.yml && \
    micromamba clean --all --yes

# Activate the base env for all subsequent RUN/CMD layers.
ARG MAMBA_DOCKERFILE_ACTIVATE=1

# Install the pipeline package (editable is unnecessary in the image; regular install).
COPY --chown=$MAMBA_USER:$MAMBA_USER pipeline_refactor /opt/aspergillus-bioutility/pipeline_refactor
RUN python -m pip install --no-cache-dir /opt/aspergillus-bioutility/pipeline_refactor

# Sanity check: the package imports and the key CLIs resolve at build time.
RUN python -c "import aspergillus_bioutility, tmtools; from aspergillus_bioutility.steps import run_step, make_figures, aggregate_step" && \
    mafft --version && hmmsearch -h >/dev/null && foldseek version

# AWS Batch invokes the container with the job's command; no fixed ENTRYPOINT needed.
CMD ["python", "-c", "import aspergillus_bioutility; print('aspergillus-bioutility image OK')"]
