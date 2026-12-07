# Download an orthogroup bundle

Download all available members and saved results for a list of orthogroups,
including proteins with no scores. This utility copies data; it does not rerun
domain assignment, scoring, or annotation.

## Usage

Use the pipeline environment, or Python 3.12+ with `boto3`, `PyYAML`, and the
shared local package installed (`pip install -e asp-core/` from this repository).
AWS credentials need read/list access to the run and its upstream input buckets;
replaying versioned objects also requires `s3:GetObjectVersion`.

Create `bundle-ogs.txt` with one ID per line:

```text
OG0001458
OG0002186
```

From the repository root:

```bash
python scripts/download_og_bundle.py download \
  --run-id 2026_11_all16530_main_b311b1d \
  --ogs bundle-ogs.txt \
  --out ~/Downloads/OG_bundle
```

Exports reuse verified downloaded objects from `.cache/post-run-artifacts` (shared
with the explorer and report readers). Use `--cache PATH` or `ASP_ARTIFACT_CACHE`
to change it. Each lookup still checks the current S3 identity; downloads pin a
version or ETag and cached bytes must match their SHA-256. Exported files are
copies, so editing a bundle does not modify the shared cache. `verify` and
`replay` retain their existing snapshot semantics.

The output directory must be new. Comments beginning with `#` and duplicate IDs
are accepted; the original list and normalized list are both saved. For another
bucket or prefix, supply `--run-root s3://bucket/path/to/run` instead of `--run-id`.
There is no implicit “latest” run. New manifests also include a versioned
`run_context` with the normalized run root and ID. Earlier version-1 manifests
remain readable. This works for any saved cohort; no human-ortholog mapping is
required.

Structure files are **omitted by default**. Add `--include-structures` to download
available full protein PDBs, saved domain coordinates and superposed structure
bundles. This requires listing the configured AlphaFold structure prefix once;
only matching members' PDBs are downloaded. The default skips that inventory
entirely. Omissions are recorded in the manifest, `missing.csv` and each OG README.
Saved structural scores, properties, comparisons and figures are included with
either setting.

## Contents

```text
OG_bundle/
  manifest.json                 Sources, versions, SHA-256 checksums and omissions
  requested_ogs.txt              Original input list
  ogs.txt                        Sorted, deduplicated IDs
  missing.csv                    Missing core outputs, inputs and membership discrepancies
  OG0001458/
    README.md                   Guide to this OG's contents, scores and shared files
    members.csv                 Every member of the full-length FASTA
    scoring_status.csv          Scored/unscored status, reason and evidence
    inputs/full_proteins.fa      Full-length sequences, with original headers
    inputs/{...}/               Upstream alignments, trees and property files
    run/{...}/                  Every saved file whose path identifies this OG
  shared/
    run/{...}/                  Saved provenance, summary/triage tables and annotation cache
    inputs/species_tree.newick  Species tree, when configured
    structures/{...}/           Full protein PDBs (only with --include-structures)
```

Each OG's `run/` includes available domain sequences, assignments,
CATH hits, gate decisions, physicochemical properties and feature attributions,
scores, alignments, trees, comparison matrices and figures. Domain structure
files and superposed structure bundles require `--include-structures`. Files retain their
paths relative to the run. Selection matches an exact OG token, so `OG0001458`
does not accidentally include `OG00014580`. Files not saved under an OG-specific
path or the shared locations above cannot be discovered automatically.

Each OG's `README.md` lists its actual downloaded data folders and file counts,
summarizes member scoring status, and explains the scoring and missing-data
tables. It points to shared files one level above the OG folder and is included
in checksum verification and replay.

Run-wide summary and triage tables are retained once under `shared/run/`, with
their original rows and columns; filter their `og` or `orthogroup` column to view
your selection. The complete run's gallery is not rebuilt or downloaded; its
links could refer to OGs outside your bundle. Saved per-OG figures are included.

The first available full-length FASTA in the **saved run configuration's**
`noveltree.og_fasta_prefixes` supplies membership, matching the pipeline's source
precedence. No membership filtering uses outlier flags, PCA availability, human
annotation, or domain assignment. Missing full-length FASTAs abort the download
because membership cannot then be established. A member need not have a saved
structure, domain assignment or score.

## Which proteins were unscored, and why?

Start with `members.csv`. Its `scoring_status` is `fully_unscored`,
`partially_scored`, or `fully_scored`, based on availability of original **and**
rescaled scores in the per-OG modality tables for the protein's recorded domain
labels. This
describes saved scores, not whether the entire protein sequence was covered by
domains. `unscored_reasons` summarizes the reasons; `scoring_details` points to
the detailed table. Structure paths are relative to the bundle root.

`scoring_status.csv` has one row per accession, recorded domain label, modality
and scale. It preserves the z-score and gives the status, reason and evidence
path. A finite score of zero is scored. A missing score is **not** evidence that
the protein is typical. Outlier calls and thresholds remain in the original
result tables. Physicochemical scores have a single scale: the pipeline uses
the same value in its original and rescaled views.

Reasons supported by saved evidence include:

- An ambiguous domain assignment excluded from scoring.
- A closed family-level domain-membership gate.
- A recorded structural length-filter exclusion.
- Too few tree leaves, structural members or valid structural comparisons,
  using saved counts and the saved configuration's minimum group size.
- No finite mean structural similarity recorded for that member.
- Too few physicochemical property rows for a member present in that table.
- The explicit `no_feature_variation` physicochemical status.
- A score column absent from an older output format.

Other absent rows or non-finite scores say **“reason not recorded.”** The
downloader cannot retrospectively distinguish all pipeline failures and filters.
In particular, it does not infer a historical missing-structure exclusion from
the structure inventory available today. Raw hits, gates and logs are included
when saved, to support further investigation.

Domain copies remain separate. A score recorded only under a base label is not
silently assigned to each copy. For example, patristic trees retain one sequence
per accession, and their score tables may not identify its original copy. In
that case the base-label score is retained and no copy-level score is invented.
Rows present in saved assignments/results but absent from the retrieved FASTA
remain in `scoring_status.csv` with `in_full_fasta=False`; the discrepancy also
appears in `missing.csv`.

## Verification and reproducibility

Verify every listed local file without AWS access:

```bash
python scripts/download_og_bundle.py verify ~/Downloads/OG_bundle
```

Recreate the recorded bundle in a new directory:

```bash
python scripts/download_og_bundle.py replay \
  --manifest ~/Downloads/OG_bundle/manifest.json \
  --out ~/Downloads/OG_bundle_replayed
```

The manifest records the explicit run root, OG list, options, download time,
downloader Git revision and script hash, plus each object's URI, available S3
version ID, ETag, modification time, size and SHA-256 checksum. Saved run
provenance includes the analysis revision/configuration when available. No AWS
credentials or environment-variable dump is added.

Replay uses recorded version IDs where available. Unversioned objects use an
ETag precondition, and every restored object's content must match its recorded
SHA-256 checksum. Small generated indexes are stored verbatim in the manifest;
replay does not regenerate them using possibly changed interpretation rules.
Replay does not discover newly added files. Verification detects missing or
changed listed files; it does not certify the manifest itself or reject extra
local files.

This reproduces a **download snapshot**, not the original analysis execution.
Upstream sequences, trees, annotations and structures are retrieved as they
exist when the bundle is created; the saved run configuration identifies their
locations but does not prove they still contain the bytes used during analysis.
The run prefix itself is also not an atomic snapshot if someone modifies it
during download. Keep a copy of the finished bundle: replay cannot recover a
deleted object/version, or an overwritten unversioned object.

Missing optional outputs are recorded. Permission failures, network failures,
changed objects during a conditional download, and integrity failures stop the
command rather than being described as missing biological data. Failed initial
downloads leave `complete: false` in the manifest. They must be retried into a
new directory; automatic resume is deliberately not implemented. A completed
bundle can contain documented missing outputs—`complete` means the requested
download finished, not that every pipeline stage succeeded.
