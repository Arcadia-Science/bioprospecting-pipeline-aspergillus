# Reproduce the Aspergillus publication analysis

This directory rebuilds the case-study figures and statistics from the archived
NovelTree and bioprospecting outputs. The case study used the full eligible
cohort of 16,530 submitted orthogroups. The archived run IDs and pipeline commit
are in [`config/run.json`](config/run.json). For instructions on running the
pipeline on new inputs, see the [repository README](../README.md).

## Prepare the environment

Run either restore method from the repository root in the
[project Python environment](../README.md#installation). The analysis requires
the installed `asp-core` and pipeline packages, Matplotlib, FontTools, and
`arcadia-pycolor`, which is pinned in the project environment and the
`pipeline[figures]` extra. The figure manifests record the exact package versions
used for each export.

## Restore the Zenodo inputs and build offline

When the data deposit is published, download its README, `SHA256SUMS`, and all
four ZIPs from [Zenodo (DOI 10.5281/zenodo.24986248)](https://doi.org/10.5281/zenodo.24986248).
Use the Git revision listed in the deposit README. Set `deposit_dir` to the
folder containing the downloaded files, then run this block from the repository root.

```sh
(
  set -e
  deposit_dir=/absolute/path/to/aspergillus-bioutility-zenodo
  (cd "$deposit_dir" && shasum -a 256 -c SHA256SUMS)
  for archive in 01-run-and-noveltree.zip \
      02-domain-coverage-and-scores.zip \
      03-domain-pair-comparisons.zip \
      04-case-evidence-and-full-sequences.zip; do
    unzip -n -q "$deposit_dir/$archive" -d .
  done
  python -m pub.src build
)
```

The ZIPs restore `pub/cache/inputs/`. The build verifies the restored inputs
against the source locks in `pub/manifests/` and reproduces the publication
analysis from the local cache. Allow about 13 GB for the extracted inputs.

To open a table directly from a ZIP, see [Navigating the archives](../aspergillus-bioutility-zenodo/README.md#navigating-the-archives)
and the [data dictionary](../aspergillus-bioutility-zenodo/DATA_DICTIONARY.md).

## Fetch the archived inputs from S3

Use this route if you have read access to the original S3 objects listed in
`pub/manifests/`.

```sh
python -m pub.src fetch
python -m pub.src fetch-noveltree
python -m pub.src fetch-coverage
python -m pub.src fetch-outliers
python -m pub.src fetch-cases
python -m pub.src fetch-cohort
python -m pub.src fetch-pairs
python -m pub.src fetch-fullcontext
python -m pub.src build
```

These commands retrieve the pinned revisions and verify their checksums.
Rerun the fetch command to resume an interrupted download. On a fresh cache,
`fetch-pairs` also replays the candidate ranking to identify the needed models.
Once fetched, `build` runs offline and recomputes the publication analyses from
the saved alignments, trees, structures and scores.

## Find the results

| Publication item | Reproducible output |
| --- | --- |
| 1. Pipeline workflow | `figures/WORKFLOW.png`, drawn by `src/workflow_figure.py` |
| 2. Species tree and proteome coverage | `figures/PHYLOGENY.*`, `stats/noveltree.json` |
| 3. Orthogroup and domain coverage | `figures/COVERAGE.*`, `stats/coverage.json` |
| 4. Screen agreement | `figures/SCREENS.*`, `stats/outliers.json` |
| 5. Worked example | `figures/CANDIDATE.*`, `stats/cases.json` |
| 6. Domain and full-protein agreement | `figures/CONTEXT.*`, `stats/fullcontext.json`, `stats/pairs.json` and `stats/context.json` |
| 7. Pairwise property similarity | `figures/SIMILARITY.*`, `stats/similarity.json` and `stats/cohort.json` |
| 8. Repeated assemblies | `figures/AGREEMENT.*`, `stats/repeatedtaxa.json` |
| Table S1. Proteome identities | [Table S1 CSV](supplementary-files/TableS1-species-identities.csv). Source annotations are in `config/species_annotations.json`. |
| Table S2. Sensitivity to score scaling and cutoff | `stats/outliers.json`, under each modality's `scale_comparison` and `sensitivity` |

All eight figures are in `figures/` under their report names and are included
in the figure archive.
All have 72 DPI PNGs, and Figures 2–8 also have SVG and PDF versions.
The SIMILARITY PNG is 600 pixels wide. The other PNGs are 1000 pixels wide.
Multipanel plots have 20-pixel transparent gaps between parchment panels, with
panel letters inset from the top-left corners.
The matching `*_figures.json` records in `manifests/` give the figure checksums
and rendering provenance. Figures use `arcadia-pycolor` for named colours,
Matplotlib defaults, font loading and count gradients. The publication style
sets the parchment canvas and panel layout for the standalone exports.
`assets/fonts/` contains the bundled Atkinson fonts and their licenses.

Read the audit tables and download the analysis ledgers in
[`private/index.html`](private/index.html) after a build. A fresh checkout
builds a generic report. A local `private/report.html` template adds the draft
manuscript and can embed the generated workflow PNG with `{{WORKFLOW_PNG}}`
as the base64 payload. The report, template, source cache and bulk exports stay local.

## Reuse a completed build

```sh
python -m pub.src render
python -m pub.src render --figures cohort fullcontext
python -m pub.src export-figures
pytest pub/tests/ -q
```

`render` checks the saved artifacts and assembles the report. Use `--figures`
to redraw `noveltree`, `coverage`, `outliers`, `cases`, `cohort`, `fullcontext`
or `repeated_taxa` from saved analysis. Use `--figures all` to redraw all seven.
Use `build` after changing analysis code or inputs. `export-figures` writes
all eight figures and a checksum manifest to the local
`exports/publication-figures.zip`.

## Follow the evidence

- `config/` records the run, curated labels, thresholds and report bindings.
  `stats/report.json` maps each displayed statistic to its source and exact value.
- `manifests/*_sources.json` and the compressed object inventories identify the
  archived inputs. The NovelTree locks include the original family-selection
  command and species-tree evidence. The report uses the re-rooted tree for
  display. The species-tree-dependent regression and RF results are outside
  the reported analyses for this run.
- `manifests/pair_evidence.json` records the selection and quality checks for
  CONTEXT D and E. Those panels still need the frozen comparison cohorts and
  candidate rankings. `manifests/cohort_selection.json` preserves the original
  checksum used by those source locks.
- The repeated-assembly results include the gate replay, structural scoring
  pilot and length differences among the matched within-species pairs. Their
  denominators and checksums are in `stats/repeatedtaxa.json`.
