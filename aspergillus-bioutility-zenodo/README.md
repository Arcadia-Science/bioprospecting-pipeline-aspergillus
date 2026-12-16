# Data for reproducing the Aspergillus bioprospecting case study

The four archives contain copies of the pinned inputs used to rebuild the
publication analysis from the archived NovelTree and bioprospecting runs.
They contain 106,171 unique objects totaling 12,431,574,392 bytes before ZIP
compression. Objects shared by multiple analyses appear once across the set.

| Archive | Unique objects | Contents |
| --- | ---: | --- |
| `01-run-and-noveltree.zip` | 35 | Archived run configuration and summaries, proteome sample sheet, orthogroup membership and counts, original family-selection evidence, species tree, and rooting and quartet-support records |
| `02-domain-coverage-and-scores.zip` | 72,886 | Domain assignments, structure and eligibility records, per-family score tables, cross-screen triage, and physicochemical model tables |
| `03-domain-pair-comparisons.zip` | 25,451 | Exact-domain physicochemical property tables and saved sequence identity and structural similarity for domain pairs |
| `04-case-evidence-and-full-sequences.zip` | 7,799 | NovelTree full-protein FASTAs and the additional alignments, trees, distance tables, and structure models used to verify the worked example and checked pairs |

Submit all four ZIP files with this README, `DATA_DICTIONARY.md`, and
`SHA256SUMS`. The ZIPs total 5.28 GB, within Zenodo's standard limit of
100 files and 50 GB.
[Zenodo file preparation guidance](https://help.zenodo.org/docs/deposit/manage-files/)

## Navigating the archives

Each member is stored as `pub/cache/inputs/<sha256>`, where `<sha256>` is
the SHA-256 digest of that file's contents. The [pinned source manifests](https://github.com/Arcadia-Science/bioprospecting-pipeline-aspergillus/tree/89ca756aa52ba2555602ccf05681ff3d34dfd0d8/pub/manifests)
map orthogroup IDs, domain labels, and original filenames to those digests.
Search by orthogroup (for example, `OG0000015`) and choose the record for the
file you want. Its `sha256` gives the ZIP member name and its `uri` ends in
the original filename, including the format suffix. The URI serves as a
label for the archived copy. You can read the member without S3 access or a build.

| What to find | Manifest in `pub/manifests/` | ZIP |
| --- | --- | --- |
| Run metadata, orthogroup membership and counts, sample sheet, and species-tree evidence | `sources.json`, `noveltree_sources.json`, `species_tree_evidence_sources.json` | `01-run-and-noveltree.zip` |
| Per-orthogroup domain assignments, eligibility records, and the three screen score tables | `coverage_objects.jsonl.gz` by `og` and `kind` | `02-domain-coverage-and-scores.zip` |
| Per-domain physicochemical model and driver tables, and `cross_modality.csv` | `outlier_objects.jsonl.gz` by `key` such as `OG0000015_domain1` or `cross` | `02-domain-coverage-and-scores.zip` |
| Domain properties and pairwise similarities | `cohort_objects.jsonl.gz` by `og`, `domain`, and `kind`. Include `_copyN` in the domain label where present. | `03-domain-pair-comparisons.zip` |
| Full-protein FASTAs | `fullcontext_objects.jsonl.gz` by `og` | `04-case-evidence-and-full-sequences.zip` |
| Selected alignments, trees, distance tables, and structural models | `case_sources.json`, `pair_sources.json`, `context_sources.json` by original filename or key | `04-case-evidence-and-full-sequences.zip`. Case evidence that reuses a domain property table is in `03-domain-pair-comparisons.zip`. |

For example, from the pinned checkout, look up the patristic score table
for `OG0000015` in the compressed inventory. Copy its `sha256` and use
`unzip -p` to save just that member under its original name. Set `deposit_dir`
to the directory with the downloaded ZIP.

```sh
gzip -dc pub/manifests/coverage_objects.jsonl.gz \
  | grep -F '"og": "OG0000015"' | grep -F '"kind": "patristic"'

deposit_dir=/absolute/path/to/aspergillus-bioutility-zenodo
digest=17cc21928d024fa028ce131b39f821dae3b8d6da043be11936a9392aea48e2d2
unzip -p "$deposit_dir/02-domain-coverage-and-scores.zip" \
  "pub/cache/inputs/$digest" > OG0000015_patristic_peripherality.csv
```

See the [data dictionary](DATA_DICTIONARY.md) for column definitions, units,
and missing-value codes in the score, flag, and domain property tables.

## Rebuild the publication analysis offline

Clone the repository and check out the pinned reproduction commit. The report
records the revision from Git, so use a Git checkout for the build.

```sh
git clone https://github.com/Arcadia-Science/bioprospecting-pipeline-aspergillus.git
cd bioprospecting-pipeline-aspergillus
git checkout --detach 89ca756aa52ba2555602ccf05681ff3d34dfd0d8
```

From that checkout, follow the [environment setup instructions](https://github.com/Arcadia-Science/bioprospecting-pipeline-aspergillus/blob/89ca756aa52ba2555602ccf05681ff3d34dfd0d8/README.md#installation)
starting at `mamba env create`. With the environment active, run the following
from the repository root. Set `deposit_dir` to the folder containing the
downloaded files. Allow about 13 GB for the extracted inputs.

```sh
set -e
deposit_dir=/absolute/path/to/aspergillus-bioutility-zenodo
(cd "$deposit_dir" && shasum -a 256 -c SHA256SUMS)
for archive in "$deposit_dir"/0[1-4]-*.zip; do
  unzip -n -q "$archive" -d .
done
python -m pub.src build
```

The archives restore `pub/cache/inputs/` in the layout the builder expects.
The builder verifies the files against the source locks as it uses them.
With the archives extracted, it runs without S3 credentials.

The build writes the detailed data exports to `pub/exports/`, the analysis
figures and a generated workflow schematic to `pub/figures/`, and the generic
report to `pub/private/index.html`.
The [figure and table map](https://github.com/Arcadia-Science/bioprospecting-pipeline-aspergillus/blob/89ca756aa52ba2555602ccf05681ff3d34dfd0d8/pub/README.md#find-the-results)
points to the outputs for each result. Run `python -m pub.src export-figures`
for the figure-only archive.

This deposit starts at the saved analysis outputs. For a fresh run of
NovelTree and the bioprospecting pipeline, use the original input proteomes,
structural models, and reference resources described in the study. Table S1
and `pub/config/species_annotations.json` identify the input assemblies, and
`pub/config/run.json` identifies the archived run and pipeline commit.
