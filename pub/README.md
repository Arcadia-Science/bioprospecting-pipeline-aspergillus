# Publication analysis

The repository tracks analysis code, pinned source identities, audited summary
statistics, and explicitly selected standalone figures. It does **not** track or
publish the HTML report, manuscript drafts, or the report build manifest.

From the repository root, using the project Python environment with `asp-core`,
the pipeline, PyYAML, Matplotlib, `arcadia_pycolor`, and Atkinson fonts installed:

```sh
python -m pub.src fetch
python -m pub.src fetch-noveltree
python -m pub.src fetch-coverage
python -m pub.src fetch-outliers
python -m pub.src fetch-cases
python -m pub.src build
pytest pub/tests/ -q
```

`fetch` needs S3 read access. It creates a source lock on first use; subsequent
fetches retrieve only the recorded revisions and verify checksums. `build` works
offline from the verified cache and writes the report to
`pub/private/index.html`, with its build record in `pub/private/build.json`.

`fetch-noveltree` pins additional membership tables, the count matrix, species
tree, and provenance under a separate lock linked to the original source lock.
Neither snapshot is silently refreshed. The build reconciles every membership
cell, unique sequence ID, species-tree tip and universal single-copy family
before making plots. Configured inputs cannot silently be skipped. Biopython
and NumPy are also required for the NovelTree overview.

The additional lock also pins the completed-task trace, expanded selection
command, task wrapper and historical filtering script. The build reconstructs
both core-family ID sets from the recovered thresholds: at least four proteins
from at least two species. This excludes 7,682 smaller families and 59 additional
single-species families from the 24,286 inferred OGs. Of the remaining 16,545,
15 oversized alignments were excluded before bioprospecting, leaving 16,530.
The species-tree/gene-tree split routes eligible families; both sets contribute
to the bioprospecting input cohort.

Three figure sets are written to `pub/figures/` in SVG, PDF and PNG formats:
paired family-size/species-count hexbins, occupancy/copy-number composition,
and the species tree with assigned/unassigned protein counts. Compact summaries
are in `pub/stats/noveltree.json`; source/code/output checksums and software
versions are in `pub/manifests/noveltree_figures.json`. Fixed SVG IDs and omitted
creation timestamps make figures reproducible in the recorded environment.
The generic and private-template HTML builds embed the same standalone figures.

The coverage stage reads domain manifests, gate decisions, complete-member
records, saved CATH hits and the three peripherality tables. `fetch-coverage`
freezes a listing before downloading and can resume an interrupted fetch.
Subsequent invocations replay that snapshot without re-listing S3. For this run,
69,788 objects total approximately 2.8 GB; a compressed, tracked object manifest
records their individual S3 identities and checksums. Raw tables remain ignored.
The base and NovelTree source locks are unchanged.

Three additional figure sets show cohort flow, domain organization and residue
coverage, and score availability by family size and species. Counts distinguish
exact domain instances from parent/base-domain memberships. Availability uses
finite saved scores, with unavailable and excluded states retained explicitly;
it does not imply outlier concordance on the same copy. Residue coverage uses
saved structure-chain query lengths, not whole-protein FASTA coordinates.
Full input/structure counts are reported only for summaries that preserve them;
early-stop zeros and reused-manifest summaries cannot establish whole-cohort
structure absence. Compact outputs are `pub/stats/coverage.json` and
`pub/manifests/coverage_figures.json`; the full OG ledger stays under ignored
`pub/exports/` and is downloadable from the local report.

The outlier stage pins the full cross-modality table and all per-domain outlier
model tables: 10,649 objects, approximately 1.03 GB, under a separate source lock.
It replays the saved per-OG score-to-triage reduction, checking every score,
effect, diagnostic and source-copy winner, and independently reproduces modified
z scores for 50 deterministic groups per screen. Source flags must match the
saved 3.5 threshold. Full score counts reconcile with domain coverage; driver
tables must account for every scored physicochemical slice exactly.

Four additional figure sets cover screening overlap, score/effect distributions,
original/rescaled and threshold sensitivity, and signed property deviations with
IsolationForest explanations. Overlap uses jointly scored memberships; partial
cases and unavailable states stay explicit. Low-dispersion groups are retained
and identified. Property deviations describe standardized domain model inputs
after median imputation, not raw full-protein values. Attribution shares explain
the detector and do not establish biochemical mechanisms. No top-N exports are
used as population totals. The analysis is descriptive, with no independence-
based significance tests across related proteins.

Compact results and provenance are `pub/stats/outliers.json` and
`pub/manifests/outlier_figures.json`; the complete membership flag ledger is an
ignored CSV.gz download embedded in the local HTML. Offline builds process the
full tables and may take several minutes. Raw inputs and bulk exports remain
local.

The worked-example stage adds four deterministically selected domain cohorts,
with exact screen patterns, raw-effect ranking and explicit quality criteria.
`fetch-cases` pins only the needed FASTAs, models, domain alignments, trees and
pair tables (167 objects, approximately 40 MB). Its separate immutable snapshot
links all prior locks; offline builds replay the selection and verify sequence,
domain-coordinate, saved-property and tree-distance parity. Families with 20–60
scored domain members and at most 100 original members are illustrative, not a
representative sample. No functional annotations enter selection.

Five figure sets show raw screening context, domain/full-protein comparisons,
all-property rank concordance with quality sensitivity, domain architectures,
and saved tree/structural-pair evidence. The paired property calculations and
CSV/FASTA exports reuse the validation explorer and shared cohort contract.
The member ledger distinguishes all three screen flags from length/confidence
warnings. Compact results are in `pub/stats/cases.json`; full cohort JSON,
properties, selected sequences and the candidate ranking remain under ignored
`pub/exports/`. These downloads are embedded only in the local HTML.

The case configuration records the earlier bio-utility search perspective as
a reference. The private narrative relates the screens to candidate-finding;
comparative patterns alone do not establish functional novelty or utility.

The downstream stage accounts for all original families in an exclusive-state
bar chart and an OG-level UpSet plot. Its fourth set requires a domain group
with a jointly scored member and no recorded flag in any member; it does not
count ordinary members inside an outlier-containing domain group as an
unflagged domain. Partial scores and families excluded from analysis remain
explicit. The full family-state ledger stays in ignored exports.

Within the four worked-example cohorts, the stage compares saved sequence
identity and structural similarity with the mean absolute difference in six
domain-property rank percentiles. Sequence identity is independently checked
against the frozen domain alignment. `config/downstream.json` declares the
exploratory thresholds, and the report shows raw property differences and a
TM-threshold sensitivity check. These descriptive pair rules address property
contrast and retention; they do not demonstrate functional novelty, conserved
function or convergence. Pairs sharing proteins are not independent samples.
Outputs are `stats/downstream.json`, `manifests/downstream_figures.json`, two
standalone figures and ignored CSV.gz downloads.

`config/report.json` assigns figure numbers and binds local template statistics
to JSON pointers in audited summaries. Use `{{STAT:claim_id}}` and
`{{FIG:figure-asset}}` in a private template. The build checks claim types and
declared cohort identities, figure checksums, complete figure registration,
offline image embedding and internal anchors. `stats/report.json` records the
values, source checksums and figure mapping; it contains no manuscript prose.

The downstream statistics also provide an observation summary: screen-specific
denominators, single-screen overlap among jointly scored flagged memberships,
pair counts alongside distinct member-domain endpoints, sequence/structure
eligibility denominators, and raw property-difference distributions. Pair
summaries remain descriptive and pair-weighted; related pairs are not independent
discoveries. These calculations support the private reader guide without storing
the manuscript in Git.

Private templates can define a plain-text opening sentence for every legend:

```html
<template data-figure-takehome="figure-asset">A result supported by {{STAT:claim_id}}.</template>
```

If any such definitions are supplied, every registered figure must have exactly
one nonempty definition. The builder puts each sentence in bold immediately
after its figure number and before the technical caption. These definitions stay
in the ignored private template and are absent from the public statistic ledger
and figure-only bundle. Generic audit builds do not require private takeaways.

After a successful build, create a local figure-only archive with:

```sh
python -m pub.src export-figures
```

This writes ignored `pub/exports/publication-figures.zip`. It contains only the
catalogued SVG/PDF/PNG files and a checksum/figure-number manifest. The command
does not traverse the private report or cache directories, include the HTML,
or upload anything. Each file must match its generating figure manifest;
unregistered files are excluded. Review the standalone figures before sharing.

A fresh checkout builds a generic audit report. If a private manuscript template
exists at `pub/private/report.html`, the builder uses it instead. That local
template must contain exactly one each of `{{ARCADIA_CSS}}`, `{{AUDIT_PANEL}}`,
and `{{SOURCE_PANEL}}`. Keep private-template backups in approved private storage;
Git does not back them up.

`pub/private/`, all HTML under `pub/`, the legacy report-manifest path, downloads,
caches, and bulk exports are ignored. A regression test also rejects tracked
files at those report paths. Build commands and CI do not publish anything.

Only explicitly reviewed figure files belong in `pub/figures/` for publication
(SVG, PDF, or PNG). Do not publish the private directory, its HTML/template, or a
bundle of the report's contents. Figure generation does not publish or upload files.
