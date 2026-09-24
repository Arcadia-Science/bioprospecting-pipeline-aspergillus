# 2026-aspergillus-bioutility

A high-throughput pipeline for finding proteins with putative **bio-utility** across the Aspergillus tree of life. It takes the ~16,500 orthogroups from a NovelTree Aspergillus run and produces, per orthogroup, a set of structural, phylogenetic, and physicochemical outlier scores. A post-pipeline triage step fuses those into a single cross-modality candidate list: proteins flagged by two or more complementary modalities, annotated with UniProt gene names, for *in silico* bioprospecting.

Scientific methods and tool/version provenance live in `METHODS.md`; design rationale, storage strategy, and the decisions log in `ARCHITECTURE.md`; delivery history in `CHANGELOG.md`.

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

Two local packages install editable and separately from the env (conda runs its in-YAML pip step from a temp dir, so a relative `-e ./asp-core` fails there). Install from the repo root, `asp-core` first because the pipeline imports it.

```bash
git clone https://github.com/Arcadia-Science/2026-aspergillus-bioutility
cd 2026-aspergillus-bioutility

mamba env create -n aspergillus-bioutility-env --file envs/dev.yml
conda activate aspergillus-bioutility-env

pip install -e asp-core/
pip install -e 'pipeline/[dev]'          # add ,figures for Arcadia styling

# Verify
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

The pipeline runs under **Nextflow** (needs Nextflow + JDK 17+); each per-OG task calls the step library directly. See `pipeline/nextflow/README.md` for profiles.

```bash
# Small subset: list OGs, one per line
cat > ogs.txt <<EOF
OG0000967
OG0000742
OG0002186
EOF

make nextflow RUN_ID=2026_07_x OG_SPEC=ogs.txt MODE=domain_only   # MODE=full adds the 3 whole-protein steps
make figures                                                       # aggregate + per-OG plots → S3 + local gallery
make triage                                                        # ranked candidates → <run_prefix>/triage/cross_modality.csv (+ local copy)
```

Resolve the full ~16,500-OG list once with `OG_SPEC=all` (or `python -m aspergillus_bioutility.orthogroups --orthogroups all --out og_list.csv`). If a run dies partway, re-invoke the same line with `NFFLAGS=-resume`; Nextflow picks up exactly the missing or stale (step, OG) tasks.

| Target | What |
|---|---|
| `make nextflow` | Execute the DAG. Set `RUN_ID`; override `OG_SPEC`, `MODE`, `SUPERSPLIT`. `NFFLAGS=-resume` to resume. |
| `make nextflow-acquire` | Once-per-species-set reference/structure bootstrap (`acquire.nf`). Set `SAMPLESHEET`. |
| `make figures` | Re-execute the summary-figures notebook (style + per-OG cap from `analysis.presentation` in `pipeline.yaml`). |
| `make triage` | Rank outliers, flag cross-modality candidates, annotate with UniProt names. Thresholds from `analysis.thresholds` in `pipeline.yaml`; `TRIAGE_FLAGS` for operational toggles (`--skip-uniprot`, `--skip-gene-lookup`). |
| `make lint` / `make format` / `make pre-commit` | Housekeeping. |

**`run_id`.** `run_id: auto` resolves to `${YYYY_MM}_${git_short_sha}` on first invocation, then becomes sticky (recorded in `data/summaries/pipeline.lock`) so a multi-commit analysis doesn't scatter outputs. Pass `RUN_ID=` to override for one invocation, or edit `pipeline/pipeline.yaml` to pin permanently. Delete the lock to start fresh.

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

`config.py` fingerprints the input URIs, so reusing an old `run_id` under a new source triggers a config-drift warning instead of silently mixing runs.

## Tuning parameters

Every scientific and per-run execution knob lives in `pipeline/pipeline.yaml` under two blocks, `run:` and `analysis:`. There are no threshold or knob CLI flags: `config.py` loads the blocks into a typed `Config`, and each step reads what it needs (e.g. `cfg.analysis.thresholds.peripherality_z`) at the point of use.

| Block | Controls |
|---|---|
| `run.supersplit` | Give a within-protein-recurrent subtype its own `domainN` slot instead of pooling copies. |
| `run.gating.{min_domain_members, max_og_members}` | Drop an OG whose largest domain has fewer than `min_domain_members` members; hard-stop the whole run if any OG exceeds `max_og_members` (the O(N²) all-vs-all TM ceiling). |
| `analysis.domain_splitting.{..., foldseek}` | fold-CATH tiling and subtyping: overlap/coverage/pLDDT gates, the TM merge cut, and the foldseek e-value/sensitivity flags. |
| `analysis.thresholds.{...}` | Outlier and triage cutoffs: `peripherality_z` (shared by physchem/patristic/structural), `rf`, `top_n`, `min_shared_leaves`, `iforest_mad_k`, `maha_alpha`, the surface/salt-bridge distances, and the `msa_complexity` / `domain_scoping` sub-blocks. |
| `analysis.models.{...}` | MAFFT args, IQ-TREE model + flags, PCA variance target, IsolationForest tree count. |
| `analysis.filters.{...}` | Length-outlier window (`length_sd`, `length_pad_aa`) and the per-modality `min_members` floors. |
| `analysis.presentation.{...}` | Figure style, the per-OG plot cap, and `triage_sort_by` (`z`, `z_rescaled`, or `effect`). |

To retune a run, edit `pipeline.yaml` in place (permanent) or copy it and pass the copy with `--config`, the same mechanism as the dataset recipe above:

```bash
cp pipeline/pipeline.yaml pipeline/pipeline.tuned.yaml
# edit e.g. analysis.thresholds.peripherality_z in the copy, then:
make nextflow RUN_ID=2026_09_z3 OG_SPEC=all MODE=full \
  NFFLAGS="--config $PWD/pipeline/pipeline.tuned.yaml"
```

A `run:` / `analysis:` change alters the config fingerprint, so reusing a prior `run_id` raises a config-drift warning: pick a fresh `run_id` when you retune. A few values stay out of the config on purpose (fixed RNG seeds, mathematical constants, and the `asp_core` driver/colour contract shared with the MCP server and brief renderer); see the decisions log in `ARCHITECTURE.md`.

## Running on AWS Batch

The `-profile aws` path runs the per-OG fan-out on AWS Batch for runs too large for one machine (the full ~16,500-OG corpus). Nextflow stays on your machine as the orchestrator; each per-OG task runs in a baked worker image on a spot instance against the same S3 buckets. Every process runs on Batch under an S3 work directory (Nextflow forbids mixing `local` and `awsbatch` executors under one S3 `workDir`) — **including the triage and figure reduces**, which are S3-native and run on Batch like every other step (no local `make` follow-up needed). The lone deliberate exception: the aws profile sets `triage_skip_uniprot=true`, so triage skips the external UniProt gene-name lookup (flaky from workers) — `organism` still resolves from the NovelTree MSA headers, and a local re-run is only needed if you want the UniProt `gene_primary`/`protein_name` columns (see the optional step below).

You need the ambient AWS credential chain, Docker with `buildx`, and the Batch infrastructure deployed once.

```bash
# 1. One-time: deploy the Batch infrastructure (review the change set before applying).
aws cloudformation deploy --template-file infra/cloudformation/asp-batch.yaml \
  --stack-name asp-bioutility-batch --capabilities CAPABILITY_NAMED_IAM --region us-west-1

# 2. Build + push the worker image; copy the digest it prints. Re-run whenever code,
#    envs/dev.yml, or the baked reference data changes.
./build_push_aws_image.sh

# 3. Run the FULL DAG on Batch — per-OG fan-out, aggregates, AND the triage +
#    figure reduces — pinning the digest. Every output mirrors to S3 (see below).
make nextflow NF_PROFILE=aws RUN_ID=2026_07_full OG_SPEC=all MODE=full \
  NFFLAGS="--batch_image <acct>.dkr.ecr.us-west-1.amazonaws.com/asp-bioutility@sha256:<digest>"

# 4. (Optional) Two things the aws profile intentionally omits, if you want them:
#    - triage's UniProt gene-name columns (gene_primary/protein_name): the lookup is
#      skipped on Batch (flaky from workers); `organism` is present either way.
#    - the full Arcadia *fonts* in figures: Batch renders the Arcadia palette only.
#    Re-run locally on the published summaries with the SAME run_id (a Batch run
#    writes no local pipeline.lock, so it can't otherwise be inferred):
make triage  RUN_ID=2026_07_full
make figures RUN_ID=2026_07_full
```

Every finishing output is also mirrored to the run's S3 prefix, so nothing important lives only on the (ephemeral) head node: summaries → `<prefix>/summaries/`, the triage shortlist → `<prefix>/triage/`, and figures (PNGs + `index.html`) → `<prefix>/figures/`. The local `data/` tree stays the working copy; the S3 copies are the durable record.

Resume with `NFFLAGS=-resume` like local. Spot-reclaim and OOM exit codes retry automatically (up to 3 times); other failures terminate.

Redirect the run to a log (`make nextflow ... > run.log 2>&1 &`) and watch the per-step `N of M` progress live (strips Nextflow's ANSI redraws to a stable frame):

```bash
watch -n 15 "perl -pe 's/\e\[[0-9;]*[a-zA-Z]//g' run.log | grep -E '\|' | tail -16"
```

The template provisions a single compute environment + `asp-bioutility-queue` (Batch bin-packs the 1- and 4-vCPU steps onto shared instances), matching the queue the `aws` profile submits to. This path has been validated end-to-end on that live queue: a full-mode 11-OG run matched the local baseline numerically (cross-platform float differences only, not byte-identical).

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

**Figures** are written to `data/figures/` and mirrored to the run's S3 `figures/` prefix for durable, shareable copies; the local `data/figures/index.html` gallery links the on-disk PNGs via relative paths (no credentials, nothing expires) and embeds a sortable candidate table built from `cross_modality.csv`. To browse a different run whose figures are only on S3, `scripts/build_gallery_for_run.py <run_id>` downloads them and renders a local gallery. **Triage** runs as a Nextflow reduce (on Batch for a Batch run), so its outputs live at `<run_prefix>/triage/` on S3 — `cross_modality.csv` plus per-modality `*_top.csv` and `summary.txt`. The local `data/triage/` tree is a working copy of whichever run last ran on *this* machine, stamped with that run's id; resolve a run's shortlist with `paths.fetch_triage_table(...)` rather than reading the local path, or a Batch run will serve an earlier local run's candidates. Gene names are cached at `~/.cache/aspergillus-bioutility/uniprot_genes.json`, so re-runs are free. Note the Batch profile sets `triage_skip_uniprot=true` (uncertain VPC egress), so gene/protein names are filled by a follow-up head-node `make triage RUN_ID=<id>`. Each row carries **two z-scores per modality** — the original `<m>_z` and an additive `<m>_z_rescaled` on a better-behaved scale — plus the raw statistic and an effect size (`<m>_effect`, in that statistic's own units) so a candidate can be read as "by how much" and not only "how unusual for its family". Ordering is selectable via `analysis.presentation.triage_sort_by` (`z_rescaled` by default, `z`, or `effect`) for both local and Batch runs. For a one-off override use `make triage TRIAGE_FLAGS="--sort-by effect"`. Every column is present whichever ordering you pick. See `METHODS.md` for the scoring columns (both z-scales, effect sizes, score-cutoff flags, cross-domain context).

**Statistical interpretation:** p/q values and FDR flags have been removed. Original and rescaled z-scores, effects and scale-quality indicators remain. Cutoffs are screening choices, not significance tests or false discovery guarantees. `z` ranks by original flag count then max z; `z_rescaled` uses matching rescaled flags/scores; `effect` ranks directly by within-modality effect percentile, with original flags as context. Re-run triage and regenerate figures to refresh saved outputs. See `METHODS.md` for schema and legacy-file handling.

## Contributing

See how we recognize [feedback and contributions to our code](https://github.com/Arcadia-Science/arcadia-software-handbook/blob/main/guides-and-standards/guide--credit-for-contributions.md). When changing a knob or path, update the corresponding entry in the "Decisions" table in `ARCHITECTURE.md`.

## Reproducing the scoring review comparison

The comparison replays existing measurements from `2026_08_human473` against the
pre-review implementation at commit `867cd5e`. It checks all 430 gate-passing OGs
from the 473 inputs and writes before/after CSVs and `comparison.json`, including
input hashes. Copy handling has synthetic regression coverage because this cohort
contains no copy rows. This does not rerun alignments, trees, or annotation lookups.

With the pipeline environment installed and read access to the run's S3 bucket:

```bash
python scripts/verify_triage_scoring.py --fetch \
  --cache-dir /tmp/triage-review-inputs --output-dir /tmp/triage-review-results
```

Omit `--fetch` to replay the downloaded cache offline. The fetch also recovers the
physchem raw measurements from the archived per-domain outlier TSVs, so a clean
checkout does not require the author's untracked testbed files. If the baseline
commit is absent from local history, first run
`git fetch origin 867cd5ee776e3ebbd06cbc343afa524865316440`.


### Review fixes: existing-run recovery

Acquisition distinguishes confirmed AlphaFold DB absence from unresolved transfers. Structure download/upload errors and transient sequence-fetch errors stop completion while preserving successful checkpoints. Inspect `<UPID>_download_log.csv` and retry. Older inventories that recorded transfer failures as absence need a forced acquisition rerun (`--acquire_force` in Nextflow).

For existing results, re-run physicochemical scoring to regenerate flags using the shared zero-MAD fallback and to record unscorable constant-feature families. Re-run structural peripherality with force where copy pair tables may have been overwritten. Re-run domain scoping to create generation-bound `.meta.csv` sidecars required by MCP and briefs; older tables without those sidecars are rejected. Regenerate downstream triage/figures after affected upstream outputs change. These code fixes do not automatically rewrite archived runs.
