# Nextflow port — Aspergillus bioutility pipeline

A Nextflow implementation of the per-OG analysis pipeline (+ triage + figures) and
the once-per-species-set acquisition bootstrap. It **coexists** with the Snakemake
`pipeline_refactor/Snakefile`: both orchestrators call the same
`aspergillus_bioutility.lib.*.process_orthogroup` layer, so they produce identical
outputs. Use Snakemake for local dev / A-B parity; use Nextflow for AWS-scale runs.

## Layout

```
nextflow/
  main.nf                     # analysis workflow (per-OG DAG + aggregates + triage + figures)
  acquire.nf                  # acquisition bootstrap (structures, TED, Pfam, CATH)
  nextflow.config             # params + local/conda/awsbatch/tower profiles
  modules/analysis.nf         # RESOLVE_OGS, RUN_STEP, AGGREGATE(+DISCORDANCE), TRIAGE, FIGURES
  modules/acquire.nf          # ACQUIRE_STRUCTURES/TED/PFAM/CATH
  Dockerfile                  # container image (conda env + package)
  environment.container.yml   # pinned conda env for the image
  build_and_push.sh           # build + push image to ECR
```

## How it maps to Snakemake

- **Per-OG steps** (`RUN_STEP`, aliased per step) call
  `python -m aspergillus_bioutility.steps.run_step`, which dispatches to the exact
  `lib.*.process_orthogroup` the Snakefile `run:` blocks use — same `threads`
  threading, same `domain_splitting` method/subclustering/supersplit branching,
  same full/domain_only gating. The DAG edges (including the intentional anti-race
  **dual deps** on `domain_splitting`+`domain_rf`, and `og_structural_alignment`'s
  full-mode `tm_scores` dep) mirror the Snakefile exactly.
- The tracked output of each per-OG task is the **fragment CSV** (the sentinel);
  heavy artifacts (FASTAs, PDBs, trees, matrices) stream to **S3** via `paths.py`,
  exactly as under Snakemake.
- **Aggregates** concat the collected fragments with the same
  `lib.aggregate.concatenate_fragments` the Snakefile uses (including the
  `.incomplete` partial-run sentinel) and publish to `data/summaries/`.
- **Triage / figures** reduces run the existing
  `steps.triage_outliers` / `steps.make_figures` (the latter drives the figures
  notebook), reading/writing the real `data/` tree.

### The `--project-root` / chdir model (why it's local-first)

The science code reads repo-relative reference data (`data/.../ted_lookup.pkl`,
`data/domain_splitting/pfam_db/Pfam-A.hmm`) resolved against CWD, the way the
Snakefile runs from the repo root. Because Nextflow isolates each task's CWD, the
per-OG (and reduce) processes `chdir` to `--project-root` (the repo) so those paths
resolve identically — while the tracked fragment is written to the task's work dir.

This makes the **`local` profile** a faithful, byte-for-byte parity target on a
shared filesystem. For **AWS Batch** the reference data must instead live on S3 / a
shared mount (see *Known limitations* below) — that refinement is deferred until the
AWS infra is chosen.

## Quick start (local parity vs Snakemake)

Requires the `aspergillus-bioutility-env` conda env active (or use `-profile conda`),
plus Nextflow with JDK 17+.

```bash
# domain_only, 11-OG functional-test set, pinned run_id
nextflow run pipeline_refactor/nextflow/main.nf -profile local \
  --run_id 2026_07_parity01 --orthogroups ogs_functionaltest.txt --mode domain_only

# full mode
nextflow run pipeline_refactor/nextflow/main.nf -profile local \
  --run_id 2026_07_parity01 --orthogroups ogs_functionaltest.txt --mode full
```

Then compare against the Snakemake outputs for the same OGs + run_id:

```bash
make snakemake OG_SPEC=ogs_functionaltest.txt SNAKE_MODE=domain_only RUN_ID=2026_07_snake01
# diff data/summaries/*.csv between the two run_ids
```

### Example: fold-CATH domain-splitting + supersplit + Arcadia figures

Run the 11-OG functional-test set in `domain_only` mode, using the structural
`foldseek_cath` domain method with `--supersplit` (split within-protein-recurrent
subtypes into separate domains), and render the figures in the Arcadia style:

```bash
nextflow run pipeline_refactor/nextflow/main.nf -profile local \
  --run_id 2026_07_functest11_cath_ss \
  --orthogroups ogs_functionaltest.txt \
  --mode domain_only \
  --domain_method foldseek_cath \
  --supersplit true \
  --figure_style arcadia
```

Or via `make` (forwards the same flags; `NFFLAGS` passes anything extra through):

```bash
make nextflow \
  RUN_ID=2026_07_functest11_cath_ss OG_SPEC=ogs_functionaltest.txt \
  SNAKE_MODE=domain_only DOMAIN_METHOD=foldseek_cath SUPERSPLIT=true \
  NFFLAGS="--figure_style arcadia"
```

`foldseek_cath` and `--supersplit true` are now the **defaults** (shown explicitly above for
clarity — you can omit them). `foldseek_cath` auto-fetches the CATH50 foldseek DB on first use
(`ensure_cath_reference`); `--supersplit` only applies to `foldseek_cath`; `--figure_style
arcadia` needs `arcadia-pycolor` (in `envs/dev.yml`) and falls back to the default style if absent.

Key params (see `nextflow.config` for all): `--run_id` (**required**), `--orthogroups`
(`all` or a file), `--mode`, `--domain_method`, `--enable_subclustering`,
`--supersplit`, `--figures_dest`, `--figure_style`, `--max_per_og`, `--skip_triage`,
`--skip_figures`.

## Acquisition bootstrap (run once per NovelTree species set)

```bash
# smoke test (smallest proteome; rebuilds TED pickle from cache — no 9.6 GB download)
nextflow run pipeline_refactor/nextflow/acquire.nf -profile local \
  --samplesheet data/noveltree_inputs/noveltree_samplesheet_aspergillus_2026_04_20.csv \
  --acquire_test

# full bootstrap
nextflow run pipeline_refactor/nextflow/acquire.nf -profile local \
  --samplesheet data/noveltree_inputs/noveltree_samplesheet_<date>.csv
```

Idempotent: re-run without `--acquire_force` and every step skips work whose artifact
already exists (this is how you verify wiring without re-downloading). The chain is
`ACQUIRE_STRUCTURES → ACQUIRE_TED` (TED consumes the `*_present_genes.txt` files);
`ACQUIRE_PFAM` and `ACQUIRE_CATH` are species-independent and run in parallel.

## Container

```bash
# build locally (context = repo root)
docker build -f pipeline_refactor/nextflow/Dockerfile -t aspergillus-bioutility:latest .

# build + push to ECR
AWS_ACCOUNT=123456789012 AWS_REGION=us-east-1 pipeline_refactor/nextflow/build_and_push.sh v1
```

## AWS prerequisites checklist (`-profile awsbatch`)

The pipeline code doesn't change when these appear — stand them up, then fill the
placeholders in `nextflow.config` (or pass `--queue`, `--container`, `--aws_region`,
`-work-dir`).

- [ ] **ECR** repository holding the pushed image (`build_and_push.sh`).
- [ ] **AWS Batch** compute environment + job queue (EC2 Spot or Fargate; the O(N²)
      steps — `domain_splitting`, `tm_scores`, `structural_peripherality` — want real
      vCPUs/RAM, sized via `params.step_cpus` / `params.step_mem`).
- [ ] **S3 work bucket** for the Nextflow work dir: `-work-dir s3://<bucket>/nextflow-work`.
- [ ] **IAM** Batch job/execution role granting **read** on `arcadia-noveltree` +
      `alphafold-v6-aspergillus-structures` and **write** on the output bucket/prefix.
      (No credentials are in code — S3 access uses ambient boto3/s3fs resolution, i.e.
      the task role.)
- [ ] **Explicit `--run_id`** on every run (there is no sticky `pipeline.lock` on
      ephemeral tasks).

## Known limitations / Batch refinements (deferred)

The `local` profile is the verified parity target. Before a production Batch run:

1. **Reference-data staging.** Per-OG tasks read `ted_lookup.pkl` + pressed Pfam-A
   (and CATH50 for `foldseek_cath`) from repo-relative paths via the chdir model.
   On ephemeral Batch tasks these must be baked into the image or pulled from S3 to
   task-local scratch. Recommended: the acquisition bootstrap writes them to the run's
   S3 reference prefix once; add a small stage-in step (or absolute/S3 config paths)
   for the analysis tasks. `ted_lookup.pkl` (55 MB) and pressed Pfam-A are small enough
   to bake; CATH50 (1.9 GB) only when `foldseek_cath` is used.
2. **Reduces on a shared filesystem.** `TRIAGE` / `FIGURES` and the acquisition
   processes chdir to the repo and read/write the real `data/` tree, which assumes a
   shared FS (local / single-node / EFS). For pure-S3 Batch they'd need input staging
   + `publishDir` to S3 instead of the chdir model.
