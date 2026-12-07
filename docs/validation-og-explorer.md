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
  --run-id 2026_11_all16530_main_b311b1d
```

Open **http://127.0.0.1:8765**, enter an OG such as `OG0001443`, then choose a
domain. The run field accepts another explicit run ID or a complete `s3://` run
prefix. No implicit “latest” run is used. The shared `asp_core.context` validator
normalizes these inputs, including custom S3 roots. Property payloads record the
run context, property vocabulary version, and the exact pipeline score field
(`physchem_peripherality_z`, basis `z`). These metadata do not change eligibility,
property values, or flags. The shared property definitions are included in the
calculation cache fingerprint.

The app uses the normal boto3 credential chain and only reads S3. Opening an OG
reads its saved configuration, assignments, physicochemical scores and full
sequences, plus a listing of that OG's property-table names. Selecting a domain
fetches its required property tables and models for eligible scored members.
It does not download reports, trees, alignments or models for unrelated/unscored
proteins. Structure names are inventoried and indexed once per configured prefix
per session; no structure listing is needed for the domain menu or with
`--no-structures`.

Downloaded object revisions are shared with bundle exports, brief S3 reads and
MCP Tier-2 reads through `.cache/post-run-artifacts` by default. Set
`ASP_ARTIFACT_CACHE` to share a different directory, or pass `--artifact-cache`
to this app. The existing `--cache` controls calculated property results.
The status box reports retrieval/preparation progress.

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
- **Save cohort JSON** preserves selected/avoid proteins and the full comparison
  datasets for their exact run/OG/domain contexts. It follows the export scope.
- **Open cohort JSON** restores those plots and selections without AWS or
  recalculation, replacing the page's current selection after validation. Reload
  to return to live-run browsing. Different runs containing the same OG remain
  separate entries in the family menu.
- Export properties as CSV: one row per selected domain context, scale and
  property, including units, score basis, flags, missing values, sequence hashes
  and a data fingerprint. Missing values are empty cells; zero remains zero.
- Export full-protein FASTA (deduplicated within each run/OG) or focal-domain
  FASTA (keeps domain copies and exact 1-based inclusive coordinates).
- **Avoid flags CSV** follows the export scope and includes the property, domain
  and percentile shift reviewed when each flag was set.
- **Save this view as HTML** embeds the current view and all selected/avoid
  contexts. In an offline collection it retains every included family. The same
  cohort representation supplies JSON, HTML, CSV and FASTA; selected proteins
  are never used to recalculate the background distributions.

Selections live in this browser page until reload. Save cohort JSON or HTML
before closing. Import rejects conflicting sequences, stale references, missing
comparison data, duplicate selections, and proteins marked both selected and
avoided. If live data change for a context already selected, save or clear its
selections and avoid flags before opening the new revision.

### Export or rebuild a saved cohort

CSV and both FASTA scopes can also be generated using only `asp-core`, without
AWS, the pipeline environment, or a browser:

```bash
python -m asp_core.cohort validation_cohort.json --out /path/to/new_export_directory
```

This writes `selected_properties.csv`, `selected_full_proteins.fasta`,
`selected_domains.fasta` and `avoid_flags.csv`. The destination must be new.
FASTA identifiers include the accession, OG, full/domain label and percent-encoded
run root, so matching accessions from distinct runs are not mistaken for one
sequence. Headers also record sequence checksums and domain coordinates. Full
sequences deduplicate within a run/OG; exact domain copies stay separate.

To rebuild the interactive HTML from JSON in the explorer environment:

```bash
python scripts/build_validation_og_explorer.py \
  --cohort validation_cohort.json --out /path/to/explorer.html
```

This reads the saved values; it does not retrieve inputs or recompute properties.
The JSON includes all eligible background proteins in each saved comparison
context, so it can be larger than the selected-protein CSV/FASTA. Provenance and
sequence checksums establish internal consistency; they are not a signature or
independent verification of the original scientific results.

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

Every used bundle file is checked against its recorded SHA-256. Live reads use
HEAD to identify the current S3 revision, pin GETs by version or ETag, and verify
cached bytes before reuse. An overwritten existing object is read again on the
next request; access errors are not interpreted as missing data. Name listings
are retained for the session: restart the server to discover newly added property
table or model names. Offline bundles remain pinned snapshots and need no AWS.

Calculation keys include source/model hashes, settings, code and package versions.
Sequence calculations are reused for identical sequences. Full-model SASA and
salt-contact pairs are calculated once per model/sequence/contact-cutoff key,
then reused for each domain's exact span. Threshold changes still produce new
exposure summaries; domain salt bridges retain contacts crossing the boundary.
These caches preserve the existing cohort and scientific calculations.

Retrieved upstream bytes are not proof of byte identity with an old run. Live
retrieval is not an atomic snapshot of the whole run; use an exported bundle to
retain a reproducible download snapshot.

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

## Use a saved cohort in MCP and reports

Save the cohort JSON in the explorer, then keep that file with the resulting
reports. It contains the selected domain members, protein-level avoid flags,
background comparisons, sequences and source provenance. CSV/FASTA, standalone
HTML, MCP and report evidence all read this saved representation.

For an offline evidence document containing every selected member's domain and
full-protein properties:

```bash
python -m asp_core.handoff cohort.json --out validation-evidence.md
```

This needs only `asp-core` and the Python standard library. It preserves exact
run roots and domain copies, reports missing values as unavailable, and includes
background ranges, ranks, flags and checksums. It writes a new file and does
not author biological conclusions. Use `python -m asp_core.cohort cohort.json
--out exports` for the matching CSV/FASTA exports.

For interactive investigation, give the MCP the local cohort path and use
`get_validation_cohort`, `list_validation_members`, then
`get_validation_candidate`. The tools return bounded evidence without AWS
access or changing the MCP's current triage run. Avoid status applies across
domains for a protein within the same run and OG.

To add saved property evidence to a full candidate brief:

```bash
python scripts/build_candidate_brief.py --cohort cohort.json \
  --og OG0001458 --domain domain1 --accession ACCESSION \
  --init-brief briefs/content.json
# Fill in the scaffold's evidence and interpretation, then render:
python scripts/build_candidate_brief.py --cohort cohort.json \
  --og OG0001458 --domain domain1 --accession ACCESSION \
  --brief briefs/content.json --out briefs/brief.html
```

The cohort pins the run; if the same candidate occurs in several saved runs,
add `--run-id`. Conflicting explicit/environment runs are rejected. Full briefs
still require the pipeline environment, AWS access and their existing triage,
alignment and scoping artifacts. Models and species labels use the run's saved
configuration, not the current local configuration.

Both report entry points enforce a scaffold's saved-cohort reference, including
identity, sequence hashes and dataset fingerprint. Reports reject changed
original physchem scores or source-copy identities; a different rescaled display
score is allowed when the original score matches. The builder also checks span,
aligned domain sequence, recorded full-model checksum, and non-model comparison
source hashes when the cohort records their remote URIs (including background
score/property inputs). Older/local-only cohorts may lack those source records;
the identity and original-score checks still apply. A copied domain absent from the triage summary is not
replaced by the base-domain row: use the offline evidence document, which
supports every saved copy. Keep the original JSON for complete source-artifact metadata.

### Build a candidate brief from your own bucket

Pass the full S3 run prefix with `--run-id`, or as `RUN_ID` with Make.
A bare run ID uses the default pipeline bucket. A saved brief or cohort can
carry the full URI into later commands.

```bash
make brief-init RUN_ID=s3://my-bucket/project/my-run \
  OG=OG0001458 DOMAIN=domain1 ACC=ACCESSION BRIEF=briefs/content.json

# Fill in the scaffold. Rendering uses its saved run URI.
make brief OG=OG0001458 DOMAIN=domain1 ACC=ACCESSION \
  BRIEF=briefs/content.json OUT=briefs/brief.html
```

Use AWS credentials that can read the run prefix and the input objects referenced
by its saved `provenance/pipeline.yaml`. The run needs the triage summary and the
domain alignment and scoping outputs. The brief reuses a local summary when
its sidecar records the same run URI and the checksum matches. For older local
summaries with ID-only metadata, it reads the summary from the requested S3 run.

## Implementation and checks

- `scripts/serve_validation_og_explorer.py`: launcher.
- `scripts/validation_og_explorer/data.py`: bundle adapter, exact cohorts, property
  preparation, model parity, statistics and cache.
- `scripts/validation_og_explorer/server.py`: local HTTP API and background jobs.
- `scripts/validation_og_explorer/assets/`: browser UI and standalone HTML export.
- `scripts/validation_og_explorer/source.py`: selective live-run adapter.
- `asp-core/asp_core/artifacts.py`: verified retrieval and revision cache.
- `asp-core/asp_core/cohort.py`: portable cohort validation and offline exports.
- `asp-core/asp_core/handoff.py`: offline evidence shared by MCP and reports.
- `asp-core/asp_core/inputs.py`: saved-run model locations and ambiguity checks.
- `scripts/validation_og_explorer/assets/cohort.js`: browser contract and exports,
  checked against the Python implementation.
- `asp-core/asp_core/properties.py`: shared descriptor definitions.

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
