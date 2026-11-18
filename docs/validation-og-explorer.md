# Validation OG explorer

A local browser app for exploring a saved bioprospecting run by orthogroup and
exact domain/copy. It preserves saved domain measurements and physicochemical
scores, adds full-protein and confidence-restricted properties, and exports a
manually selected cohort. It has no validation-meeting annotations or automatic
protein shortlist.

## Start

From the repository root, in the existing pipeline environment (which supplies
Biopython, NumPy, SciPy, scikit-learn, PyYAML, boto3 and Plotly):

For an environment created before the explorer was added, install its pinned
Plotly dependency with `python -m pip install plotly==6.9.0` first.

```bash
conda activate aspergillus-bioutility-env
python scripts/serve_validation_og_explorer.py \
  --run-id 2026_10_human473_main_2e5b6b8
```

Open **http://127.0.0.1:8765**, enter an OG such as `OG0001443`, then choose a
domain. The run field accepts another explicit run ID or a complete `s3://` run
prefix. No implicit “latest” run is used. The shared `asp_core.context` validator
normalizes these inputs, including custom S3 roots. Property payloads record the
run context, property vocabulary version, and the exact pipeline score field
(`physchem_peripherality_z`, basis `z`). These metadata do not change eligibility,
property values, or flags. The shared property definitions are included in the
calculation cache fingerprint.

The app uses the normal boto3 credential chain on your machine. It only reads
S3; it does not upload results or change the run. First use of an OG downloads a
bundle through `scripts/download_og_bundle.py`, including available structures.
This can take time: the current downloader inventories the run and configured
upstream prefixes and retrieves the OG's saved artifacts, not only plot inputs.
The status box reports download/preparation progress. Subsequent visits reuse
the downloaded bundle and content-keyed property cache.

`--no-structures` skips structure downloads. Saved domain structural measurements
remain visible; new whole-protein and confidence-restricted structural values
are unavailable unless local models are supplied.

For an already downloaded bundle, with no AWS requests:

```bash
python scripts/serve_validation_og_explorer.py \
  --bundle /path/to/OG_bundle
```

Optionally supply `--models-dir /path/to/full_models` with files named
`ACCESSION.pdb`. Models recorded in the bundle take precedence. Ambiguous multiple
model paths are not resolved automatically. The local-bundle session is limited
to that bundle's run and OGs.

The default theme is `--style arcadia_accessible`, using the shared Arcadia
report palette and embedded Atkinson fonts when installed. `--style arcadia`
and `--style default` are also available. The same theme applies to plots and
saved offline HTML. Orange marks additional outliers; lime marks selection.

Other options: `--port 8766`, `--cache /path/to/cache`. Stop with Ctrl-C.
The server listens only on loopback and rejects cross-origin browser requests;
AWS credentials remain in Python. This is a local tool, not a shared deployment.

## Use

- Choose the property for the paired domain/full-protein distributions.
- Choose X and Y properties and scopes independently in the comparison plot.
  Domain hydrophobicity can be compared directly with any full-protein property.
- The domain/full-protein rank panel follows the Property selector. It reports
  low/high tail retention, opposite-tail flips and tail-weighted Kendall τ, plus
  up to five largest percentile shifts among proteins in either tail. Choose
  bottom/top 10% or 20%. **Flag to avoid** marks a protein Dragon red without
  adding it to the core set. The flag applies across domains within that run/OG,
  removes any existing core selections for that protein and prevents accidental
  core selection/export until cleared. Plots and statistics still include it.
- The square two-property plot includes an ordinary least-squares fit of Y on X
  with an intercept, R² and paired n. All plotted proteins contribute, independent
  of cohort selection. A constant X or fewer than two values has no fit; a
  constant Y has a horizontal fit and undefined R². No significance test is added.
- Hover over a circle or symbol to see its values and matching symbol in the box
  below the plot. Tooltips do not obscure points.
- Right-click a point, or use **Add protein**, to select it. Lime outlines indicate
  core selection. A selection belongs to an exact run/OG/domain context.
- **Clear selection** clears only the current run and OG, including its selected
  domain contexts. Other OGs/runs remain selected, and avoid flags are retained.
- Export properties as CSV: one row per selected domain context, scale and
  property, including scores, flags, missing values and a data fingerprint.
- Export full-protein FASTA (deduplicated within each run/OG) or focal-domain
  FASTA (keeps domain copies and exact 1-based inclusive coordinates).
- **Avoid flags CSV** saves all manual avoid flags, including the property, domain
  and percentile shift reviewed when each flag was set.
- **Save this view as HTML** embeds the current domain dataset, Plotly, controls
  and current-domain selections, plus the current OG’s avoid flags. The resulting file works offline; it cannot
  look up additional OGs. CSV/FASTA exports still work. Save other domain views
  separately.

Selections and avoid flags stay in this browser page until reload. They are not saved to the
server; export them before closing or refreshing.

## Share a standalone collection

Build one HTML containing multiple OGs from an existing bundle:

```bash
python scripts/build_validation_og_explorer.py \
  --bundle /path/to/OG_bundle \
  --ogs OG0001443 OG0001713 OG0003178 --domain domain1 \
  --models-dir /path/to/full_models \
  --out ../share_with_validation/three_families_explorer.html
```

The family dropdown switches between embedded datasets without Python, AWS,
network access or a local server. The file embeds Plotly, available Atkinson
fonts, property values and sequences. It starts with empty core/avoid sets.
Omit `--domain` to include all saved domains for each requested OG. The build
shares the local app's content-verified calculation cache and provenance checks.

Send the HTML itself, or zip it for transfer. The recipient should download it
and open it in a browser rather than an email attachment preview. **Save this
explorer as HTML** preserves every included family along with core selections,
avoid flags and the active view. CSV/FASTA exports remain available offline.

## Scientific definitions and input checks

The comparison cohort contains only proteins with a finite saved physicochemical
peripherality score for the selected exact domain/copy. No new outlier analysis
or domain-length filtering is performed. Whole-protein values use this same
cohort. Saved base-domain scores are never assigned to unscored copies.
Domains with no finite scores produce an explicit empty view.

- **Square:** saved domain physicochemical score exceeds the saved run's
  `peripherality_z` cutoff. This is an overall domain call, not a full-protein call.
- **Orange diamond:** at least one displayed property has `abs(z) >= 2`, and the
  protein has no pipeline domain flag. Z uses population SD, separately within
  each selected domain cohort and property scope. Constant properties have no z.
- **Triangle:** full length lies outside cohort mean ± (`length_sd` × sample SD
  + `length_pad_aa`), using saved settings and bounds rounded to one decimal.
  This is annotation only; the protein remains included.
- **Dragon red:** manually flagged to avoid the core set. Pipeline/length symbols
  remain visible; an additional-outlier diamond retains its orange fill inside
  the Dragon-red outline. Clear the avoid flag before selecting the protein.
- **Lime outline:** manual core selection. Multiple flags are boxed together as one
  point, with matching symbols in its below-plot description.

Domain values are read from the saved property table. Sequence, domain-coordinate
and saved sequence-property agreement are checked before pairing them with
full-protein values. Unsupported identifiers, conflicting assignments,
nonstandard sequence residues or sequence/property disagreements fail explicitly
rather than silently selecting a different sequence or cleaning residues.

Full-protein sequence descriptors use the pipeline's `compute_properties`.
Model-derived values use intact-protein SASA, the saved relative-SASA threshold
and salt-bridge cutoff. Confident surface values retain exposed residues with
pLDDT ≥70. Domain salt bridges include contacts crossing the domain boundary.
New empty surface means are undefined; saved pipeline zero values are preserved.

Models must match the full sequence and residue numbering and reproduce available
saved domain structural measurements. A failed match leaves saved measurements
intact but disables new model-derived values for that protein. Missing values
are not imputed, and each plot reports its usable count. Percentiles use tied
midranks; these screens are descriptive, not significance tests.

Every used bundle file is checked against its recorded SHA-256. Cache keys include
input and model hashes, run/OG/domain, calculation code and package versions.
The cache is a pinned local snapshot: restart with a fresh `--cache` to retrieve
changed remote artifacts. There is no automatic remote refresh. Recorded upstream
bytes are those retrieved for the bundle, not proof of byte identity with an old
run; the provenance box makes this distinction explicit.

Rank comparisons recompute tied midrank percentiles using only proteins with
finite values on both scales. A low/high tail consists of percentiles ≤10/≥90
(or ≤20/≥80); exact ties can change the number of proteins in a tail. Retention
is the fraction of each domain tail remaining in the same full-protein tail.
An opposite-tail flip goes directly from low to high or high to low. The weighted
Kendall statistic assigns weight 5 to proteins in either tail on either scale,
weight 1 to others, and adds the two protein weights for each compared pair.
Tie corrections follow weighted τ-b; constant rankings can make it undefined.
These are descriptive comparisons: near-equal but unequal values retain distinct
ranks, and rank shifts need not imply biologically meaningful value differences.

## Implementation and checks

- `scripts/serve_validation_og_explorer.py`: launcher.
- `scripts/validation_og_explorer/data.py`: bundle adapter, exact cohorts, property
  preparation, model parity, statistics and cache.
- `scripts/validation_og_explorer/server.py`: local HTTP API and background jobs.
- `scripts/validation_og_explorer/assets/`: browser UI and standalone HTML export.
- `scripts/validation_og_explorer/features.py`: descriptor labels and definitions.

```bash
python -m pytest pipeline/tests/test_validation_og_explorer.py \
  pipeline/tests/test_download_og_bundle.py \
  pipeline/tests/test_validation_og_comparisons.py -q
ruff check scripts/validation_og_explorer scripts/serve_validation_og_explorer.py \
  pipeline/tests/test_validation_og_explorer.py
node --check scripts/validation_og_explorer/assets/app.js
```

Generated shareable HTML files are local artifacts; the standalone builder and
browser app use the same implementation.
