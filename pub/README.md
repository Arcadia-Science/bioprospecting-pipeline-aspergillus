# Publication analysis

The repository tracks analysis code, pinned source identities, audited summary
statistics, and explicitly selected standalone figures. It does **not** track or
publish the HTML report, manuscript drafts, or the report build manifest.

From the repository root, using the project Python environment with `asp-core`,
the pipeline, PyYAML, Matplotlib, and FontTools installed (fonts are bundled):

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
pytest pub/tests/ -q
```

`fetch` needs S3 read access. It creates a source lock on first use; subsequent
fetches retrieve only the recorded revisions and verify checksums. `build` works
offline from the verified cache and writes the report to
`pub/private/index.html`, with its build record in `pub/private/build.json`.

### Edit text or figures using saved analysis

Run the full `build` when preparing the initial snapshot or changing analysis
inputs, thresholds, or analysis code. For day-to-day edits, use `render`:

```sh
python -m pub.src render
python -m pub.src render --figures cohort fullcontext
python -m pub.src render --figures all
```

`render` reads the private template, checked statistics, saved figure exports,
and the local analysis downloads to assemble the same offline HTML. It leaves
figure files alone. With `--figures`, it redraws only the named figure stages
before assembling the report. Stage names are `noveltree`, `coverage`, `outliers`,
`cases`, `downstream`, `cohort`, `pairs`, `contextsummary`, `fullcontext`, and
`repeated_taxa`.
`all` redraws every stage configured in the checkout. Common style changes may
affect all stages.

Keep the local `exports/`, `private/build.json`, and pinned cache from the full
build. Tree, outlier, and case figures use a few pinned local source files in
addition to saved statistics and exports. The renderer makes no network requests
and does not replay the run-wide analyses. It rejects missing or mismatched
saved artifacts so the previous analysis stays traceable. After changing only
figure code or labels, use `--figures` for the affected stage to refresh its
exports and provenance.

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

The NovelTree stage writes occupancy bars and the species tree with
assigned/unassigned protein counts in SVG, PDF and PNG formats. After domain
coverage is computed, the combined dataset overview adds matched family-size
hexbins, copy-number composition and domain-count distributions. Compact summaries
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

Five outlier figure sets cover a combined screening overview, score availability
and overlap, score/effect distributions, original/rescaled and threshold sensitivity,
and IsolationForest explanations. Overlap uses jointly scored memberships; partial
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

The run-wide comparison stage extends these exploratory pair rules to saved
exact-domain tables across the passed cohort. Fetch its immutable inputs once:

```sh
python -m pub.src fetch-cohort
python -m pub.src build
```

The current snapshot adds 25,451 files (7.90 GB) to the ignored content-addressed
cache. `manifests/cohort_sources.json` and its compressed object inventory pin
source versions/checksums, the configuration and upstream source locks. Interrupted
fetches resume the frozen inventory; offline builds never refresh S3 listings.

`config/cohort.json` declares eligibility and comparison thresholds. Joins preserve
exact domain copies and check property IDs/spans against assignment manifests.
Groups require at least ten eligible members, finite raw properties and saved
physicochemical/structural scores, unambiguous structured assignments, and no
structural length-filter flag. Missing tables, too few eligible members, missing
similarities and absent pairs stay explicit. Pair identities, ranges and TM
normalization arithmetic are validated; sequence identities are taken from saved
outputs, without the independent alignment replay used for the four examples.

This broader screen does **not** reproduce the worked examples' full-model or
confidence-restricted surface checks. It compares six saved raw properties with
a four-sequence-property sensitivity metric on the same members and pairs.
Relative distances use tied within-group ranks; constant features contribute zero,
and all-constant metrics cannot produce either pattern. Counts include pairs,
distinct member-domain endpoints, exact groups and OGs. Raw-effect distributions
weight each qualifying domain group once. These are descriptive comparisons,
not functional evidence or independent discoveries.

Outputs are `stats/cohort.json`, `manifests/cohort_figures.json` and two standalone
figure sets. The complete context/status ledger and one illustrative pair per
metric/pattern/group remain in ignored `exports/cohort-groups.jsonl.gz` and
`exports/cohort-examples.csv.gz`, embedded only in the local report.

A separate checked-pair stage selects three new examples from the identical
representative pairs exported under both cohort metrics, excluding the four
worked-example OGs. `config/pairs.json` fixes ranking and quality rules before
model inspection. The selection audit records every attempted pair and rejection;
the examples are illustrative and not an exhaustive optimization over all pairs.

Run `python -m pub.src fetch-pairs` after fetching the preceding snapshots. If the
ignored cohort example export is absent, this command reconstructs it from pinned
inputs and verifies its checksum against the committed cohort figure manifest.
It then freezes only the needed original FASTAs, alignments and endpoint models
in `manifests/pair_sources.json` (52 objects, about 9.2 MB in this run). Replays
cannot silently change the chosen pairs or request new objects.

Checks replay broad-screen eligibility/flags, domain slices and alignment identity,
full-model sequence/numbering, saved-property parity, full-length warnings,
alignment coverage and model confidence for both endpoints. Saved TM values are
not recalculated. Domain boundaries remain pipeline assignments; profiles expose
local confidence variation. The standalone figure compares domain/full-protein
GRAVY and pI on common property scales across examples, alongside domain pLDDT.
Compact results are in `stats/pairs.json`. Ignored downloads provide CSV properties,
full/domain FASTAs and JSON with alignment strings, profiles and the selection
audit. The private narrative and takeaways remain excluded from Git.

The same fetch/build commands also perform a bounded opposite-direction search
inside those three checked OG/domain cohorts (`config/context.json`). This uses
all observed eligible pairs in those contexts, requiring high sequence/TM
similarity and lower-quarter distances under both domain-property metrics, then
ranking the increase in absolute GRAVY difference from domain to full protein.
`manifests/context_sources.json` pins additional models while reusing the earlier
snapshot's sequences, alignments and recorded absences. The opposite example may
reuse an OG, and is not a new run-wide selection.

`stats/context.json` and a second figure report the opposite-direction case.
Outside-domain composition must reconstruct full GRAVY by residue weighting;
outside confidence is disclosed separately. A normal cohort length does not prove
annotation completeness. Context properties, sequences and detailed evidence
remain ignored downloads. A low-confidence outside segment supports a sequence
comparison but cannot establish a structural or functional difference.

The context-summary stage (`config/contextsummary.json`) then describes every
observed eligible pair in those same three frozen cohorts, with no additional
identity, TM or contrast/retention cutoff. It excludes full-length warnings and
requires finite domain/full GRAVY and pI for both endpoints, keeping the same
pair denominator for both properties. These values use all residues in the
assigned domain or full sequence, without surface/confidence restrictions.
No additional source download is needed.
`stats/contextsummary.json` records eligibility losses, per-family gap-size
changes, order reversals, ties and raw-effect quantiles. The figure uses bars
for direction counts and median/5th–95th percentile intervals for magnitudes.
These intervals describe related pairs, not sampling uncertainty. Counts are
conditional on the selected families, and model confidence is not rechecked
for every endpoint. The numerical tolerance (1e-9) is not a biochemical cutoff.
Full-length bounds are inherited from the explorer's finite-score cohort and
are not recalculated after exclusions. Ignored pair-value and observed-pair
status CSVs preserve the calculations; absent pairs are counted separately.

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

The report catalogue lists the figures included in the paper.
`omitted_figures` accounts for saved audit plots outside that catalogue.
The private template places selected supplementary figures with
`{{SUPPLEMENT_FIGURE:asset}}`. Their source tables remain in the audit.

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


Publication figure styling is centralized in `src/style.py` and `src/plot_export.py`.
`assets/` includes the supplied Evolutionary-signal reference guide/helper, their
source hashes, the recorded Arcadia palette, and licensed Next/Mono fonts. The
reference's project-specific color meanings are not imported. Screen colors are
consistent across figures; red/blue show directional contrasts, lime marks focal
proteins, and yellow outlines mark quality warnings. Background series use
neutral shades. GRAVY/pI use dark teal/pink, with line styles identifying proteins
in paired comparisons. Descriptive labels use Next at
15 pt; standalone values use Mono at 14.5 pt. Panel letters are separate
38 pt regular-weight Next labels in Chateau, aligned to the upper left of their
panels, following page 5 of the original Arcadia 2026 guide. Dense figures are reorganized rather
than shrinking text. The species tree uses two consecutive windows of the same
tree, with common scales and branches continuing across the split. Domain trees
are midpoint-rooted display copies: saved trees and tip-to-tip distances are
preserved, and the displayed root is not an inferred evolutionary origin.

Exports use an opaque Parchment canvas, 1000 points wide and below 1200 points
high, with PNG at 72 DPI and matching PDF/SVG dimensions. SVG text stays editable;
licensed font subsets are embedded so SVG images remain readable offline within
HTML as well as in standalone viewers. PDFs embed TrueType subsets. Standalone
SVG titles/descriptions, marker/line distinctions, and dark bar labels improve
accessibility. Narrow HTML layouts scroll figures rather than shrinking labels.
`pytest pub/tests/test_plot_style.py -q` checks assets and the export contract.

`manifests/cohort_selection.json` preserves the exact historical cohort manifest
pinned by the checked-pair/context source locks. Refreshing presentation changes
`cohort_figures.json`, but selection replay still verifies the historical manifest
hash, and requires its statistics, analytical input identities and candidate
export checksums to match the current cohort manifest. This allows style-only
rebuilds without changing source locks or silently selecting different proteins.

The run-wide full-protein stage (`config/fullcontext.json`) tests whether domain
properties describe the full protein. `fetch-fullcontext` pins the original
NovelTree full-sequence FASTA for every cohort OG (7,603 files, about 381 MB)
under `manifests/fullcontext_sources.json`, using the prefixes recorded in the
executed pipeline configuration. For each run-wide cohort member, the saved domain
span is sliced from the original sequence and must reproduce the saved domain
GRAVY and pI before full-protein values (pipeline cleaning rule, Biopython
ProteinAnalysis) are used. NovelTree's own whole-protein property tables are not used; both properties are
recomputed with the same implementation used for domain values. Full-length
warnings use the mean ± (two sample SD + five residues), rounded to one decimal,
within each exact-domain group after sequence/parity exclusions. Warning members
are excluded and at least ten members must remain. The stage reports
domain/full Spearman correlations by domain coverage, retention of 10% tails,
and gap changes for every member pair. Tails use average-rank percentiles
(rank−1)/(N−1), including boundaries; ties and finite group sizes mean tails
need not contain exactly 10% of members. Constant properties have no evaluable
rank correlation. Outputs are `stats/fullcontext.json`,
`manifests/fullcontext_figures.json` and ignored member/group exports.

The cohort stage also writes `stats/cohortbaseline.json`. It compares each
pair rule's raw property differences with every pair in the same group that
passes the rule's sequence and TM criteria (the matched background), and bins
every eligible pair into an identity × TM grid with mean six-property rank
distance. Selected pairs are included in the matched background; raw-effect
contrasts are conditioned on property-based selection, not independent validation.
Rank distance has no universal chance reference across group sizes and ties.
It is kept separate so `stats/cohort.json` and the group export, which
the checked-pair selection lock pins, stay byte-identical.

`config/report.json` marks main figures with `"main": true`; the private
template places each with one `{{MAIN_FIGURE:asset}}` token in Results, and all
other figures stay in their stage sections as supplementary material. Without
placement tokens, the generic local audit report keeps every figure in its stage
section and requires no private manuscript.

### Update the repeated-taxa audit

These commands use the pinned source cache and saved publication exports.

```sh
python -m pub.src repeated-taxa
python -m pub.src render
```

The first command rebuilds the audit and its two figures. It checks agreement
between assemblies, replays the saved family gate, and reruns structural scores
for selected groups using their saved model comparisons. The analysis treats
the unresolved assembly separately and holds family and domain assignments
fixed. To change only the audit figures, use
`python -m pub.src render --figures repeated_taxa`.
