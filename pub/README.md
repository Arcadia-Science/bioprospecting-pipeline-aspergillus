# Reproduce the Aspergillus publication analysis

This directory rebuilds the case-study figures and statistics from the archived
NovelTree and bioprospecting outputs. The archived run IDs and pipeline commit
are in [`config/run.json`](config/run.json). For instructions on running the
pipeline on new inputs, see the [repository README](../README.md).

## Fetch the archived inputs and build

Run these commands from the repository root in the
[project Python environment](../README.md#installation). The analysis requires
the installed `asp-core` and pipeline packages, Matplotlib, and FontTools. The
figure manifests record the exact package versions used for each export.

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

Fetching requires read access to the S3 objects listed in `pub/manifests/`.
These commands retrieve the pinned revisions and verify their checksums.
Interruptions can be resumed by rerunning the fetch command. Allow about 13 GB
for the source cache, plus space for generated exports. On a fresh cache,
`fetch-pairs` also replays the candidate ranking to identify the needed models.
Once fetched, `build` runs offline and recomputes the publication analyses from
the saved alignments, trees, structures and scores.

## Find the results

| Publication item | Reproducible output |
| --- | --- |
| 1. Pipeline workflow | `exports/pipeline-overview.png`, drawn by `src/workflow_figure.py` |
| 2. Species tree and proteome coverage | `figures/noveltree-species-sampling.*`, `stats/noveltree.json` |
| 3. Orthogroup and domain coverage | `figures/dataset-overview.*`, `stats/coverage.json` |
| 4. Screen agreement | `figures/screens-overview.*`, `stats/outliers.json` |
| 5. Worked example | `figures/case-worked-example.*`, `stats/cases.json` |
| 6. Domain and full-protein agreement | `figures/domain-full-overview.*`, `stats/fullcontext.json`, `stats/pairs.json` and `stats/context.json` |
| 7. Pairwise property similarity | `figures/pair-decoupling.*`, `stats/similarity.json` and `stats/cohort.json` |
| 8. Repeated assemblies | `figures/repeated-taxa-agreement.*`, `stats/repeatedtaxa.json` |
| Table S1. Proteome identities | `config/species_annotations.json`, with a CSV download under Table S1 in the report |
| Table S2. Sensitivity to score scaling and cutoff | `stats/outliers.json`, under each modality's `scale_comparison` and `sensitivity` |

Figures 2–8 have SVG, PDF and 72 DPI PNG exports. The matching `*_figures.json`
records in `manifests/` give each figure's input and output checksums. The
bundled palette, font files and font licenses are in `assets/`.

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
the seven registered figure sets and a checksum manifest to the local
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
