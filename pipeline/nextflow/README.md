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

### The `--project-root` / chdir model (why it's local-first)

The science code reads repo-relative reference data (the CATH50 foldseek DB under
`data/reference/`) resolved against CWD, run from the repo
root. Because Nextflow isolates each task's CWD, the
per-OG (and reduce) processes `chdir` to `--project-root` (the repo) so those paths
resolve identically — while the tracked fragment is written to the task's work dir.

This is why the **`local` profile** runs on a shared filesystem where the repo (and
its reference data) is directly reachable from every task.

## Quick start (`-profile local`)

Requires the `aspergillus-bioutility-env` conda env active (or use `-profile conda`),
plus Nextflow with JDK 17+.

```bash
# domain_only, 11-OG functional-test set, pinned run_id
nextflow run pipeline/nextflow/main.nf -profile local \
  --run_id 2026_07_parity01 --orthogroups ogs_functionaltest.txt --mode domain_only

# full mode
nextflow run pipeline/nextflow/main.nf -profile local \
  --run_id 2026_07_parity01 --orthogroups ogs_functionaltest.txt --mode full
```

### Example: supersplit + Arcadia figures

Run the 11-OG functional-test set in `domain_only` mode with `--supersplit` (split
within-protein-recurrent subtypes into separate domains), and render the figures in the Arcadia
style:

```bash
nextflow run pipeline/nextflow/main.nf -profile local \
  --run_id 2026_07_functest11_cath_ss \
  --orthogroups ogs_functionaltest.txt \
  --mode domain_only \
  --supersplit true \
  --figure_style arcadia
```

Or via `make` (forwards the same flags; `NFFLAGS` passes anything extra through):

```bash
make nextflow \
  RUN_ID=2026_07_functest11_cath_ss OG_SPEC=ogs_functionaltest.txt \
  MODE=domain_only SUPERSPLIT=true \
  NFFLAGS="--figure_style arcadia"
```

`--supersplit true` is the **default** (shown explicitly above for clarity — you can omit it).
Domain splitting needs the CATH50 foldseek DB under `data/reference/` (built from source — see
`data/reference/README.md`); `--figure_style arcadia` needs `arcadia-pycolor` (in `envs/dev.yml`)
and falls back to the default style if absent.

Key params (see `nextflow.config` for all): `--run_id` (**required**), `--orthogroups`
(`all` or a file), `--mode`, `--supersplit`, `--figures_dest`, `--figure_style`, `--max_per_og`,
`--skip_triage`, `--skip_figures`.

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
