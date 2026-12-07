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

Submit all four ZIP files with this README and `SHA256SUMS`. The ZIPs total
5.28 GB, within Zenodo's standard limit of 100 files and 50 GB.
[Zenodo file preparation guidance](https://help.zenodo.org/docs/deposit/manage-files/)

## Rebuild the publication analysis offline

Use the [reproduction code at commit `add7b48`](https://github.com/Arcadia-Science/2026-aspergillus-bioutility/tree/add7b488433e260de63e0f73b3b86d644cb336c7)
and its [project environment instructions](https://github.com/Arcadia-Science/2026-aspergillus-bioutility/blob/add7b488433e260de63e0f73b3b86d644cb336c7/README.md#installation).
With that checkout and environment ready, run the following from the repository
root. Set `deposit_dir` to the folder containing the downloaded files.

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
Each filename is the object's SHA-256 digest. The repository's source locks
and inventories in `pub/manifests/` map the digests to the original S3
objects and record their sizes and checksums. The builder verifies the files
as it uses them. With the archives extracted, it runs without S3 credentials.

The build writes the workflow diagram and detailed data exports to
`pub/exports/`, the figure files to `pub/figures/`, and the generic report
to `pub/private/index.html`. The [figure and table map](https://github.com/Arcadia-Science/2026-aspergillus-bioutility/blob/add7b488433e260de63e0f73b3b86d644cb336c7/pub/README.md#find-the-results)
points to the outputs for each result. Run `python -m pub.src export-figures`
for the figure-only archive.

This deposit starts at the saved analysis outputs. For a fresh run of
NovelTree and the bioprospecting pipeline, use the original input proteomes,
structural models, and reference resources described in the study. Table S1
and `pub/config/species_annotations.json` identify the input assemblies, and
`pub/config/run.json` identifies the archived run and pipeline commit.
