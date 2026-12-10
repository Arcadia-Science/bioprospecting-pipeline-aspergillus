# bioprospecting-pipeline-aspergillus

A high-throughput pipeline for finding proteins with putative **bio-utility** across the Aspergillus tree of life. It takes the ~16,500 orthogroups from a NovelTree Aspergillus run and produces, per orthogroup, a set of structural, phylogenetic, and physicochemical outlier scores. A post-pipeline triage step fuses those into a single cross-modality candidate list: proteins flagged by two or more complementary modalities, annotated with UniProt gene names, for *in silico* bioprospecting.

Scientific methods and tool/version provenance live in `METHODS.md`; design rationale, storage strategy, and the decisions log in `ARCHITECTURE.md`; delivery history in `CHANGELOG.md`.

Publication analysis code and audited statistics live in [`pub/`](pub/README.md).
The forthcoming *Aspergillus* case study has DOI [10.57844/arcadia-t13e-evyk](https://doi.org/10.57844/arcadia-t13e-evyk).
When the data deposit is published, download the reproduction inputs from
[Zenodo (DOI 10.5281/zenodo.24986248)](https://doi.org/10.5281/zenodo.24986248).
The publication statistics use bioprospecting run `2026_11_all16530_main_b311b1d`,
which submitted 16,530 orthogroups. See the [archived run configuration](pub/config/run.json)
and the [instructions to reproduce the publication from the Zenodo snapshot](pub/README.md#restore-the-zenodo-inputs-and-build-offline).

The HTML report and manuscript drafts are local-only, ignored by Git, and are
not published. Only explicitly selected figure files may be published.

## What it produces

Per orthogroup the pipeline runs eleven steps in one of two modes. `full` is a strict superset of `domain_only`: it runs every domain step and adds three whole-protein metrics on top. `domain_splitting` is the mandatory root gate that every other step depends on.

| Step | What it does | `domain_only` | `full` |
|---|---|:---:|:---:|
| `domain_splitting` | Annotate domain boundaries; emit per-OG domain FASTAs, sliced PDBs, manifest (root gate). | ✅ | ✅ |
| `domain_properties` | Per-domain physicochemical outlier detection (BioPython props → PCA + IsolationForest + Mahalanobis). | ✅ | ✅ |
| `domain_rf` | Per-domain MAFFT + IQ-TREE tree, then Robinson-Foulds distance vs the parent OG's protein tree. | ✅ | ✅ |
| `domain_scoping` | Per-column conservation + divergent-position tables (fast lookups for scoping + figures). | ✅ | ✅ |
| `patristic_peripherality` | Per-(domain, leaf) MAD-z of mean patristic distance; flags long, lonely branches. | ✅ | ✅ |
| `structural_peripherality` | Per-(domain, member) all-vs-all TM-align MAD-z; structural outliers within a domain family. | ✅ | ✅ |
| `og_structural_alignment` | Whole-protein superposition onto the OG reference → transforms JSON + PyMOL bundle. | ✅ | ✅ |
| `msa_complexity` | Per-OG alignment-difficulty metrics + corpus-relative composite (triage covariate, not a modality). | ✅ | ✅ |
| `tm_scores` | Whole-protein all-vs-all TM-align + sequence-similarity regression (O(N²); the wall-clock driver). | ❌ | ✅ |
| `patristic_distances` | Whole-protein patristic distances vs two NovelTree tree sets + cross-tree-set discordance. | ❌ | ✅ |
| `properties_outliers` | Whole-protein PCA + IsolationForest on NovelTree's per-OG property tables. | ❌ | ✅ |

Domains are defined **structurally**, by foldseek search of each AlphaFold model against CATH50 (structured members only). `run.supersplit` (on by default, in `pipeline.yaml`) gives a within-protein-recurrent subtype its own `domainN` slot instead of pooling copies into one domain; set it to `false` to pool. Boundaries flow into every downstream per-domain result. See `METHODS.md` for the method.

`og_structural_alignment` runs in both modes, but the reference differs: the `tm_scores` medoid in `full`, the median-length member in `domain_only`. The S3 namespace is shared across modes, so running `domain_only` then `full` re-runs only the three whole-protein steps.

Two post-pipeline steps read the DAG outputs and can be re-run independently:

- `make figures` renders aggregate + per-OG plots to `data/figures/` (and mirrors each to the run's S3 figures prefix) and drops a local HTML gallery at `data/figures/index.html` that browses them via plain relative paths. Style and the per-OG cap come from `analysis.presentation` in `pipeline.yaml` (Arcadia styling by default).
- `make triage` joins the per-modality outlier scores into a ranked `cross_modality.csv` at `<run_prefix>/triage/` on S3 (mirrored from a local `data/triage/` working copy); proteins flagged by two or more modalities sort to the top, annotated with UniProt gene names.

An optional MCP server (`mcp/`) exposes the triage data to Claude Code for outlier scoping; see `mcp/README.md`.

## Installation

The pipeline expects a conda environment named `aspergillus-bioutility-env`. The shipped `envs/dev.yml` is self-contained: the full scientific stack, every external binary the steps shell out to (MAFFT, IQ-TREE, foldseek; plus HMMER, retained for future use), and pinned pip deps including `tmtools` and `shap`.

The local pins were verified on Apple Silicon running Intel macOS packages
(`osx-64`) under Rosetta 2. AWS Batch runs the worker image built for
`linux/amd64` using the worker subset of the same pins. See
[`envs/dev.yml`](envs/dev.yml) and [`Dockerfile.aws`](Dockerfile.aws).

Two local packages install editable and separately from the env (conda runs its in-YAML pip step from a temp dir, so a relative `-e ./asp-core` fails there). Install from the repo root, `asp-core` first because the pipeline imports it.

```bash
git clone https://github.com/Arcadia-Science/bioprospecting-pipeline-aspergillus
cd bioprospecting-pipeline-aspergillus

mamba env create -n aspergillus-bioutility-env --file envs/dev.yml
conda activate aspergillus-bioutility-env

pip install -e asp-core/
pip install -e 'pipeline/[dev]'          # add ,figures for Arcadia styling

# Verify
nextflow -version
which mafft iqtree hmmscan foldseek
python -c "import asp_core, aspergillus_bioutility; print(aspergillus_bioutility.__version__)"
pytest pipeline/tests/ asp-core/tests/ -m "not s3 and not slow and not legacy_data"
```

The agent-driven triage server (`outlier-scope`) runs in a separate conda env; see `mcp/README.md`.

## Prerequisites for a real run

| What | Where | Notes |
|---|---|---|
| S3 data store | `s3://arcadia-noveltree/` (inputs) · `s3://alphafold-v6-aspergillus-structures/` (structures + outputs) | The pipeline reads inputs from and streams artifacts to these buckets. |
| AlphaFold PDBs | `s3://alphafold-v6-aspergillus-structures/alphafoldv6_structures/<UPID>/<accession>.pdb` | Produced once by the acquisition bootstrap (`make nextflow-acquire`). |
| `<UPID>_present_genes.txt` | `data/protein_structures/alphafold/pdb_accessions/` | Reference lookup: accession → UPID. |
| CATH50 foldseek DB + domain list | `data/reference/cath50*`, `data/reference/cath-domain-list.txt` | Required for domain splitting; built from source (see `data/reference/README.md`). |

Access uses the ambient AWS credential chain (`~/.aws` / env vars); no credentials live in config or code. Missing reference data raises a clear error with the expected path.

## Running locally

The pipeline uses **Nextflow 24.10.4 and Java 21**. Each per-OG task calls the
step library directly. See `pipeline/nextflow/README.md` for profiles.

For a complete run, use the [full-cohort selection commands](docs/aws-cohorts.md)
to generate the OG list within the pipeline's member limit. Then run:

```bash
make nextflow RUN_ID=2026_12_all_example OG_SPEC="$HOME/bioutility-all-ogs.txt" MODE=full
```

Nextflow runs triage and generates figures by default.

For a smoke run, write a short list with one OG ID per line and use its own run ID:

```bash
cat > smoke-ogs.txt <<EOF
OG0000967
OG0000742
OG0002186
EOF

make nextflow RUN_ID=2026_12_smoke_example OG_SPEC=smoke-ogs.txt MODE=domain_only
```

If a run stops partway through, repeat the command with `NFFLAGS=-resume` to resume missing or stale tasks.

| Target | What |
|---|---|
| `make nextflow` | Execute the DAG. Set `RUN_ID` and `OG_SPEC`. The YAML controls `mode` and `run.supersplit`. Use `MODE` to override the mode and `NFFLAGS=-resume` to resume. |
| `make nextflow-acquire` | Once-per-species-set reference/structure bootstrap (`acquire.nf`). Set `SAMPLESHEET`. |
| `make figures` | Re-execute the summary-figures notebook (style + per-OG cap from `analysis.presentation` in `pipeline.yaml`). |
| `make triage` | Rank outliers, flag cross-modality candidates, annotate with UniProt names. Thresholds from `analysis.thresholds` in `pipeline.yaml`; `TRIAGE_FLAGS` for operational toggles (`--skip-uniprot`, `--skip-gene-lookup`). |
| `make lint` / `make format` / `make pre-commit` | Housekeeping. |

**`run_id`.** `run_id: auto` resolves to `${YYYY_MM}_${git_short_sha}` on first invocation, then becomes sticky (recorded in `data/summaries/pipeline.lock`) so a multi-commit analysis doesn't scatter outputs. Pass `RUN_ID=` to override for one invocation, or edit `pipeline/pipeline.yaml` to pin permanently. Delete the lock to start fresh.

## Downloading saved orthogroup results

To retrieve existing results for an OG list, use the
[orthogroup bundle downloader](docs/og-bundles.md). It includes full-length
members, saved domain outputs, scoring status/reasons, and checksums for replay.

## Running on a different NovelTree output

Every S3 location lives in `pipeline/pipeline.yaml`, passed to Nextflow via the `--config` param (not `-c`, which is Nextflow's own mechanism). Nothing is hard-coded in step code.

| Config key | Controls |
|---|---|
| `noveltree.{msa_prefix, tree_prefix, properties_prefix, og_fasta_prefixes, species_tree_uri}` | Inputs: where the NovelTree run's MSAs, trees, properties, FASTAs, species tree are read. |
| `afdb.{bucket, structures_prefix}` | Structure inputs: where member AlphaFold PDBs are read (and where acquisition writes them). |
| `s3.{bucket, prefix}` | Outputs: all artifacts go to `s3://<bucket>/<prefix>/`, where `prefix` is `aspergillus_bioutility_pipeline/{run_id}`. |
| `run_id` | Output scoping only. It does **not** repoint inputs; to change dataset, edit `noveltree:` *and* pick a new `run_id`. |
| `afdb.present_genes_dir`, `cath.*` | Reference data. `present_genes` is species-specific (regenerate per species set); CATH50 is species-independent. |

Scientific and execution knobs (`supersplit`, outlier thresholds, model flags, gating) live in the same file under `run:` / `analysis:`. See [Tuning parameters](#tuning-parameters) below.

```bash
# 1. Copy the config and edit the copy's noveltree: block (+ afdb./s3. if needed).
cp pipeline/pipeline.yaml pipeline/pipeline.mydataset.yaml

# 2. Re-acquire species-specific reference data (CATH is reusable).
make nextflow-acquire SAMPLESHEET=data/noveltree_inputs/<new_sheet>.csv \
  NFFLAGS="--config $PWD/pipeline/pipeline.mydataset.yaml"

# 3. Run against the new config + a fresh run_id.
make nextflow RUN_ID=2026_09_mydataset OG_SPEC=all MODE=full \
  NFFLAGS="--config $PWD/pipeline/pipeline.mydataset.yaml"
```

The orthogroup-list cache is scoped to the NovelTree alignment source. Use a fresh run ID when changing inputs.

To query your completed run with MCP, set `OUTLIER_RUN_ID` to its full S3 output prefix.
[MCP setup for your own bucket](mcp/README.md#use-a-run-in-your-own-s3-bucket)

## Tuning parameters

Every scientific and per-run execution knob lives in `pipeline/pipeline.yaml` under two blocks, `run:` and `analysis:`. There are no threshold or knob CLI flags: `config.py` loads the blocks into a typed `Config`, and each step reads what it needs (e.g. `cfg.analysis.thresholds.peripherality_z`) at the point of use.

| Block | Controls |
|---|---|
| `run.supersplit` | Give a within-protein-recurrent subtype its own `domainN` slot instead of pooling copies. |
| `run.gating.{min_domain_members, max_og_members}` | Advance an OG if a base domain has at least `min_domain_members` distinct, unambiguously assigned proteins. Abort the run if any OG exceeds `max_og_members` (the O(N²) all-vs-all TM ceiling). |
| `analysis.domain_splitting.{..., foldseek}` | fold-CATH tiling and subtyping: overlap/coverage/pLDDT gates, the TM merge cut, and the foldseek e-value/sensitivity flags. |
| `analysis.thresholds.{...}` | Outlier and triage cutoffs: `peripherality_z` (shared by physchem/patristic/structural), `rf`, `top_n`, `min_shared_leaves`, `iforest_mad_k`, `maha_alpha`, `high_difficulty_z` (triage flag and summary), the surface/salt-bridge distances, and the `msa_complexity` / `domain_scoping` sub-blocks. |
| `analysis.models.{...}` | MAFFT args, IQ-TREE model + flags, PCA variance target, IsolationForest tree count. |
| `analysis.filters.{...}` | Length-outlier windows (`length_sd`, `length_pad_aa`), including the filter for complete domain members, and the per-modality `min_members` floors. |
| `analysis.presentation.{...}` | Figure style, `max_per_og` to cap the number of orthogroups rendered, and `triage_sort_by` (`z`, `z_rescaled`, or `effect`). |

To retune a run, edit `pipeline.yaml` in place (permanent) or copy it and pass the copy with `--config`, the same mechanism as the dataset recipe above:

```bash
cp pipeline/pipeline.yaml pipeline/pipeline.tuned.yaml
# edit e.g. analysis.thresholds.peripherality_z in the copy, then:
make nextflow RUN_ID=2026_09_z3 OG_SPEC=all MODE=full \
  NFFLAGS="--config $PWD/pipeline/pipeline.tuned.yaml"
```

Use a fresh run ID when retuning. Nextflow checks the destination, configuration, effective mode, resolved cohort, and worker references on resume. See the [Nextflow resume instructions](pipeline/nextflow/README.md#how-the-workflow-is-wired) for older runs. A few values stay out of the config on purpose, including fixed RNG seeds, mathematical constants, and the `asp_core` driver and colour settings shared with MCP and the brief renderer. See the decisions log in `ARCHITECTURE.md`.

## Running on AWS Batch

Follow the [AWS run guide](AWS_RUNS.md) to build an image locally, create your own
EC2 head node, and launch against your existing Batch queue. It includes
monitoring, completion checks, resume, and shutdown.

With `-profile aws`, Nextflow runs on the machine where you launch it and every
pipeline task runs on Batch, including triage and figures. The orchestrator must
stay running and connected; your laptop can disconnect when EC2 hosts Nextflow.
The infrastructure template provisions Batch workers; the guide explains how to
create an EC2 orchestrator separately.

Build workers with `build_push_aws_image.sh` and pin the image by digest. Use a
fresh run ID for a fresh analysis and an explicit S3-hosted OG list. Nextflow
refuses an existing run ID without `-resume`, before releasing analysis tasks. The AWS
profile retries host termination at the Batch layer, with up to five attempts,
separately from its container-exit-code retries. Resume from the same launch
directory with its `.nextflow` cache and the same inputs, image, and S3 work
path; the guide includes the commands and verification steps.

Summaries, triage, and figures are mirrored to the run's S3 prefix. Nextflow's
cache, logs, and reports remain on the orchestrator unless backed up separately.
The optional UniProt name lookup is skipped on Batch; outlier scoring is unaffected.

## Outputs

**Per-OG heavy artifacts stream to S3** under `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/<run_id>/`, one subtree per step (`domain_splitting/`, `domain_properties/`, `domain_tree_analysis/`, `domain_scoping/`, `patristic_peripherality/`, `structural_peripherality/`, `structural_alignment/`, `msa_complexity/`, and in full mode `tm_scores/`, `patristic/`, `properties_outliers/`). The canonical URI for any artifact comes from `aspergillus_bioutility.paths`; `ARCHITECTURE.md` documents the layout.

**Aggregated summary tables stay local** under `data/summaries/`, one row per OG:

```
domain_index.csv                       # domain_splitting
domain_consensus_outliers.csv          # domain_properties
domain_vs_og_rf.csv                    # domain_rf
domain_scoping_index.csv               # domain_scoping
patristic_peripherality_index.csv      # patristic_peripherality
structural_peripherality_index.csv     # structural_peripherality
msa_complexity_index.csv               # msa_complexity (+ corpus-relative composite)
og_structural_alignment_index.csv      # og_structural_alignment
tm_run_summary.csv                     # tm_scores            (full only)
og_discordance_summary.csv             # patristic_distances  (full only)
properties_outlier_index.csv           # properties_outliers  (full only)
```

Sidecars also appear here: `pipeline.lock` (config hash + run_id + mode), `*.s3_pair.ok` (successful S3 sidecar write), `*.incomplete` (fewer fragments aggregated than expected).

**Figures** are written to `data/figures/` and mirrored to the run's S3 `figures/` prefix for durable, shareable copies; the local `data/figures/index.html` gallery links the on-disk PNGs via relative paths (no credentials, nothing expires) and embeds a sortable candidate table built from `cross_modality.csv`. To browse a different run whose figures are only on S3, `scripts/build_gallery_for_run.py <run_id>` downloads them and renders a local gallery. **Triage** runs as a Nextflow reduce (on Batch for a Batch run), so its outputs live at `<run_prefix>/triage/` on S3 — `cross_modality.csv` plus per-modality `*_top.csv` and `summary.txt`. The local `data/triage/` tree holds the latest working copy and records the full S3 run root and file checksums. Use `paths.fetch_triage_table(...)` to resolve a run's shortlist. Gene names are cached at `~/.cache/aspergillus-bioutility/uniprot_genes.json`, so re-runs are free. Note the Batch profile sets `triage_skip_uniprot=true` (uncertain VPC egress), so gene/protein names are filled by a follow-up head-node `make triage RUN_ID=<id>`. Each row carries **two z-scores per modality** — the original `<m>_z` and an additive `<m>_z_rescaled` on a better-behaved scale — plus the raw statistic and an effect size (`<m>_effect`, in that statistic's own units) so a candidate can be read as "by how much" and not only "how unusual for its family". Ordering is selectable via `analysis.presentation.triage_sort_by` (`z_rescaled` by default, `z`, or `effect`) for both local and Batch runs. For a one-off override use `make triage TRIAGE_FLAGS="--sort-by effect"`. Every column is present whichever ordering you pick. See `METHODS.md` for the scoring columns (both z-scales, effect sizes, score-cutoff flags, cross-domain context).

**Statistical interpretation:** p/q values and FDR flags have been removed. Original and rescaled z-scores, effects and scale-quality indicators remain. Cutoffs are screening choices, not significance tests or false discovery guarantees. `z` ranks by original flag count then max z; `z_rescaled` uses matching rescaled flags/scores; `effect` ranks directly by within-modality effect percentile, with original flags as context. Re-run triage and regenerate figures to refresh saved outputs. See `METHODS.md` for schema and legacy-file handling.

## Validation OG explorer

The explorer, bundle downloader and report tools share run/domain identities and
property definitions in `asp-core`. They support any saved OG cohort, including
runs without human-ortholog annotations. See [consumer run handling](mcp/README.md#run-context-and-candidate-briefs)
for run selection, saved brief pinning and cache behavior.

Save selected proteins and avoid flags as portable cohort JSON to reopen their
comparison plots or export CSV/FASTA offline. MCP and report writers read the
same saved evidence, including background percentiles and provenance, without
recalculating properties. See the [handoff workflow](docs/validation-og-explorer.md#use-a-saved-cohort-in-mcp-and-reports).

Open a saved run by OG and domain, compare domain/full-protein properties, and
select proteins for CSV/FASTA export. Start the local browser app with
`python scripts/serve_validation_og_explorer.py --run-id <run_id>`.
See [the explorer guide](docs/validation-og-explorer.md) for offline bundles,
structure availability, flags and standalone HTML export.

## Contributing

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md). When changing a knob or path, update the corresponding entry in the "Decisions" table in `ARCHITECTURE.md`.

## Review fixes for existing runs

Acquisition distinguishes confirmed AlphaFold DB absence from unresolved transfers. Structure download/upload errors and transient sequence-fetch errors stop completion while preserving successful checkpoints. Inspect `<UPID>_download_log.csv` and retry. Older inventories that recorded transfer failures as absence need a forced acquisition rerun (`--acquire_force` in Nextflow).

Acquisition verifies checkpointed structures against their exact S3 keys and recorded ETags. It also checks the saved sequence file before treating an inventory as complete. Older inventories still work as analysis inputs. Acquisition can adopt a legacy inventory after verifying its accessions against the configured S3 destination. Use a separate `afdb.present_genes_dir` when acquiring multiple datasets or destinations concurrently.

For existing results, re-run physicochemical scoring to regenerate flags using the shared zero-MAD fallback and to record unscorable constant-feature families. Re-run structural peripherality with force where copy pair tables may have been overwritten. Re-run domain scoping to create generation-bound `.meta.csv` sidecars required by MCP and briefs; older tables without those sidecars are rejected. Regenerate downstream triage/figures after affected upstream outputs change. These code fixes do not automatically rewrite archived runs.
