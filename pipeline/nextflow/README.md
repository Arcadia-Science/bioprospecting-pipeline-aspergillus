# Nextflow port — Aspergillus bioutility pipeline

A Nextflow implementation of the per-OG analysis pipeline (+ triage + figures) and
the once-per-species-set acquisition bootstrap. It is the pipeline's orchestrator and
runs locally via `-profile local`: every per-OG task calls the
`aspergillus_bioutility.lib.*.process_orthogroup` layer directly.

## Layout

```
nextflow/
  main.nf                     # analysis workflow (per-OG DAG + aggregates + triage + figures)
  acquire.nf                  # acquisition bootstrap (structures, TED, Pfam, CATH)
  nextflow.config             # params + local/conda profiles
  modules/analysis.nf         # RESOLVE_OGS, RUN_STEP, AGGREGATE(+DISCORDANCE), TRIAGE, FIGURES
  modules/acquire.nf          # ACQUIRE_STRUCTURES/TED/PFAM/CATH
```

## How the workflow is wired

- **Per-OG steps** (`RUN_STEP`, aliased per step) call
  `python -m aspergillus_bioutility.steps.run_step`, which dispatches to the exact
  `lib.*.process_orthogroup` layer — same `threads`
  threading, same `domain_splitting` method/subclustering/supersplit branching,
  same full/domain_only gating. The DAG edges include the intentional anti-race
  **dual deps** on `domain_splitting`+`domain_rf`, and `og_structural_alignment`'s
  full-mode `tm_scores` dep.
- The tracked output of each per-OG task is the **fragment CSV** (the sentinel);
  heavy artifacts (FASTAs, PDBs, trees, matrices) stream to **S3** via `paths.py`.
- **Aggregates** concat the collected fragments with
  `lib.aggregate.concatenate_fragments` (including the
  `.incomplete` partial-run sentinel) and publish to `data/summaries/`.
- **Triage / figures** reduces run the existing
  `steps.triage_outliers` / `steps.make_figures` (the latter drives the figures
  notebook), reading/writing the real `data/` tree.

### The `--project-root` / chdir model (why it's local-first)

The science code reads repo-relative reference data (`data/.../ted_lookup.pkl`,
`data/domain_splitting/pfam_db/Pfam-A.hmm`) resolved against CWD, run from the repo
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

### Example: fold-CATH domain-splitting + supersplit + Arcadia figures

Run the 11-OG functional-test set in `domain_only` mode, using the structural
`foldseek_cath` domain method with `--supersplit` (split within-protein-recurrent
subtypes into separate domains), and render the figures in the Arcadia style:

```bash
nextflow run pipeline/nextflow/main.nf -profile local \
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
  MODE=domain_only DOMAIN_METHOD=foldseek_cath SUPERSPLIT=true \
  NFFLAGS="--figure_style arcadia"
```

`foldseek_cath` and `--supersplit true` are now the **defaults** (shown explicitly above for
clarity — you can omit them). `foldseek_cath` needs the CATH50 foldseek DB under
`data/reference/` (built from source — see `data/reference/README.md`); `--supersplit` only
applies to `foldseek_cath`; `--figure_style
arcadia` needs `arcadia-pycolor` (in `envs/dev.yml`) and falls back to the default style if absent.

Key params (see `nextflow.config` for all): `--run_id` (**required**), `--orthogroups`
(`all` or a file), `--mode`, `--domain_method`, `--enable_subclustering`,
`--supersplit`, `--figures_dest`, `--figure_style`, `--max_per_og`, `--skip_triage`,
`--skip_figures`.

## Acquisition bootstrap (run once per NovelTree species set)

```bash
# smoke test (smallest proteome; rebuilds TED pickle from cache — no 9.6 GB download)
nextflow run pipeline/nextflow/acquire.nf -profile local \
  --samplesheet data/noveltree_inputs/noveltree_samplesheet_aspergillus_2026_04_20.csv \
  --acquire_test

# full bootstrap
nextflow run pipeline/nextflow/acquire.nf -profile local \
  --samplesheet data/noveltree_inputs/noveltree_samplesheet_<date>.csv
```

Idempotent: re-run without `--acquire_force` and every step skips work whose artifact
already exists (this is how you verify wiring without re-downloading). The chain is
`ACQUIRE_STRUCTURES → ACQUIRE_TED` (TED consumes the `*_present_genes.txt` files);
`ACQUIRE_PFAM` and `ACQUIRE_CATH` are species-independent and run in parallel.
