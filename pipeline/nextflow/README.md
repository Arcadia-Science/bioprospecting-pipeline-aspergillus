# Nextflow port — Aspergillus bioutility pipeline

For AWS Batch operation, use the [AWS run guide](../../AWS_RUNS.md), including
image preparation, monitoring, Spot retries, and resume.

A Nextflow implementation of the per-OG analysis pipeline (+ triage + figures) and
the once-per-species-set acquisition bootstrap. It is the pipeline's orchestrator and
runs locally via `-profile local`: every per-OG task calls the
`aspergillus_bioutility.lib.*.process_orthogroup` layer directly.

## Layout

```
nextflow/
  main.nf                     # analysis workflow (per-OG DAG + aggregates + triage + figures)
  acquire.nf                  # acquisition bootstrap (structures, CATH)
  nextflow.config             # params + local/conda profiles
  modules/analysis.nf         # RESOLVE_OGS, RUN_STEP, AGGREGATE(+DISCORDANCE), TRIAGE, FIGURES
  modules/acquire.nf          # ACQUIRE_STRUCTURES, ACQUIRE_CATH
```

## How the workflow is wired

- **Per-OG steps** (`RUN_STEP`, aliased per step) call
  `python -m aspergillus_bioutility.steps.run_step`, which dispatches to the exact
  `lib.*.process_orthogroup` layer — same `threads`
  threading, same `domain_splitting` supersplit branching,
  same full/domain_only gating. The DAG edges include the intentional anti-race
  **dual deps** on `domain_splitting`+`domain_rf`, and `og_structural_alignment`'s
  full-mode `tm_scores` dep.
- The tracked output of each per-OG task is the **fragment CSV** (the sentinel);
  heavy artifacts (FASTAs, PDBs, trees, matrices) stream to **S3** via `paths.py`.
- **Aggregates** concat the collected fragments with
  `lib.aggregate.concatenate_fragments` (including the
  `.incomplete` partial-run sentinel), mirror to the run's S3 prefix before
  finishing, and publish a local copy to `data/summaries/`.
- **Triage / figures** use the run's S3 driver tables in every profile. Local
  publication is asynchronous and may still contain another run's summaries;
  `--driver_source local` is rejected by this workflow. Standalone Python CLIs
  continue to support local driver tables.

Every stage uses the same `--config` YAML. The AWS profile defaults to the baked
`/opt/asp/pipeline/pipeline.yaml`; a custom path must be accessible inside each
worker. The old `--run_step_config` override is rejected: use `--config` instead.
The preflight reads `mode` in the worker. The `--mode` argument, or `MODE` through
Make, takes precedence when explicitly supplied. The same effective mode
controls execution and is recorded in the gallery, even if all OGs are gated.

Resume from the original launch directory with its `.nextflow` cache and the
same S3 run root, effective mode, cohort, and references. Preflight checks the
resolved OG list and the worker's reference checksums before any analysis
tasks run. The Batch worker image is part of this check. If a legacy run has
outputs and no run marker, verify its original destination and settings, then
pass `--allow_legacy_resume true` alongside `-resume`.

Preflight checks the orthogroup size limit before reserving a new run ID. You
can correct an oversized cohort and launch again with the same unused ID.
Successful tasks record the revisions of their published S3 outputs under
`_nextflow_outputs/` in the run root. Keep these records with the run. Resume
checks those outputs before reusing cached work. If an object is missing or
changed, restore the original or start a fresh run ID. Older runs have this
check only for outputs with recorded revisions.

During a task, `_nextflow_staging/` records every object the task may have
copied to its canonical S3 key. A successful retry records its retained outputs
and planned removals before deleting old files. Resume validates the retained
outputs and completes any interrupted cleanup before allowing downstream tasks
to start. Preserve staging files for interrupted tasks that you plan to retry.

Domain splitting passes the task's CPU allocation to Foldseek. It defaults to
four threads locally and eight on Batch. Adjust `params.step_cpus.domain_splitting`
in your Nextflow config to match the executor's capacity.

### Reference-data paths in task work directories

The science code reads repo-relative reference data (the CATH50 foldseek DB under
`data/reference/`) resolved against CWD, run from the repo
root. Because Nextflow isolates each task's CWD, the
per-OG and reduce tasks pass `run_step_base_dir` to their Python commands as
`--base-dir`. This lets them resolve repository-relative reference paths while
writing the tracked fragment in the task's work directory.

This is why the **`local` profile** runs on a shared filesystem where the repo (and
its reference data) is directly reachable from every task.

## Quick start (`-profile local`)

Activate the `aspergillus-bioutility-env` Conda environment and confirm
`nextflow -version` reports `24.10.4`. The environment supplies Java 21. If you
created it with an earlier version of `envs/dev.yml`, update it before launching.
The `conda` profile also uses the project environment for task dependencies.

```bash
# domain_only, 11-OG functional-test set, pinned run_id
nextflow run pipeline/nextflow/main.nf -profile local \
  --run_id 2026_07_parity01 --orthogroups ogs_functionaltest.txt --mode domain_only

# full mode
nextflow run pipeline/nextflow/main.nf -profile local \
  --run_id 2026_07_parity02 --orthogroups ogs_functionaltest.txt --mode full
```

### Example: supersplit + Arcadia figures

The [shipped YAML](../pipeline.yaml) sets `run.supersplit: true` and
`analysis.presentation.figure_style: arcadia`. To change either setting or
`analysis.presentation.max_per_og`, copy the YAML, edit the relevant keys, and
pass that file with `--config`.

Nextflow applies `max_per_og` to gate-passing orthogroups in ID order. Use
`null` for all eligible orthogroups or `0` to skip rendering new per-orthogroup
figures. The gallery can still include previously saved figures.

```bash
cp pipeline/pipeline.yaml pipeline/pipeline.example.yaml
nextflow run pipeline/nextflow/main.nf -profile local \
  --run_id 2026_07_functest11_cath_ss \
  --orthogroups ogs_functionaltest.txt \
  --mode domain_only \
  --config "$PWD/pipeline/pipeline.example.yaml"
```

To pass the same configuration through Make:

```bash
make nextflow \
  RUN_ID=2026_07_functest11_cath_ss OG_SPEC=ogs_functionaltest.txt \
  MODE=domain_only NFFLAGS="--config $PWD/pipeline/pipeline.example.yaml"
```

Domain splitting needs the [CATH50 Foldseek database](../../data/reference/README.md).
The Arcadia style uses `arcadia-pycolor` from `envs/dev.yml` and falls back to
the default style if that package is unavailable.

Key Nextflow parameters include `--run_id` (required), `--orthogroups`
(`all` or a file), `--mode`, `--config`, `--skip_triage`, and `--skip_figures`.
See [`nextflow.config`](nextflow.config) for the complete list.

## Acquisition bootstrap (run once per NovelTree species set)

```bash
# smoke test (smallest proteome; skips work whose artifact already exists — no large downloads)
nextflow run pipeline/nextflow/acquire.nf -profile local \
  --samplesheet data/noveltree_inputs/noveltree_samplesheet_aspergillus_2026_04_20.csv \
  --acquire_test

# full bootstrap
nextflow run pipeline/nextflow/acquire.nf -profile local \
  --samplesheet data/noveltree_inputs/noveltree_samplesheet_<date>.csv
```

Idempotent: re-run without `--acquire_force` and every step skips work whose artifact
already exists (this is how you verify wiring without re-downloading). `ACQUIRE_STRUCTURES`
downloads the AlphaFold PDBs (indexed by the `*_present_genes.txt` files); `ACQUIRE_CATH` is
species-independent and can run in parallel.

Smoke acquisition retains uploaded structures and accession checkpoints but does
not write full-proteome completion lists. A later full acquisition resumes the
remaining members. If a smoke run from an older version already wrote truncated
completion lists, rerun acquisition with `--acquire_force` once to repair them.

The RF reduction writes `domain_vs_og_rf.csv`, matching the aggregate status-plot reader.
