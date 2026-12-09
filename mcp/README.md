# outlier-scope

An MCP server that exposes your domain-level comparative-proteomics outlier triage set
to an agent (Claude Code), so it can scope candidate study areas by combining the
outlier signal with literature/knowledge lookups.

It serves ONE run's triage set as a compact Tier-1 table, and reaches into S3 on demand
for Tier-2 detail (structures, MSAs, trees, figure images), so the agent never pulls the
whole table into its context.

**Run output is read from S3, not from your machine.** The pipeline's triage/figures reduces
run on Batch, so a local `data/` tree holds whatever run last executed *here* — a different
OG set, hence different effect percentiles and candidates. Serving that silently is the failure
this order prevents:

1. `OUTLIER_JSON_PATH` / `OUTLIER_CSV_PATH` — explicit human overrides, the only way to point
   at a local file. An explicit CSV loses to an explicitly named run when the two disagree.
2. The run: `OUTLIER_RUN_ID`, or **the newest run in the default S3 bucket** (one delimited
   listing and a HEAD per run against its Tier-1 object). The server reads the run's
   `figures/outlier_summary.csv` and caches it by full S3 run prefix.
3. `OUTLIER_HTML_PATH`, if explicitly set — a legacy local escape hatch, last.

Because the CSV is produced by triage (not the figures renderer), the MCP has every domain's
data even when per-OG figures are skipped: the corpus-scale case where you triage all OGs but
plot only the shortlist. Curated `literature.json` is the exception to all of the above: it is
authored, not run output, so it stays local (`data/figures/literature.json` by default).

## Files

- `server.py` — the FastMCP stdio server (17 tools).
- `test_server.py` — unit tests for the server helpers (run in this server's env, which
  has `fastmcp` + `boto3`; also needs `pytest`): `python -m pytest mcp/test_server.py -q`.
  Covers the structure-confidence artifact path (must match the pipeline's `paths.domain_pdb`)
  and pLDDT parsing.
- `requirements.txt` — Python deps for the server's own conda env.
- `../.mcp.json` — project-scoped Claude Code registration (this server + PubMed + bioRxiv).
- `../.claude/skills/outlier-scoping/SKILL.md` — the methodology, loaded on demand as
  a Claude Code skill (NOT a root `CLAUDE.md`, so it doesn't pollute pipeline-debugging context).

## Set up the outlier-scope env

The server's deps live in their own conda env so they don't bleed into the pipeline's
`envs/dev.yml` (the pipeline itself is set up separately: see the root `README.md`). Run
this once, from the repo root, because `mcp/requirements.txt` installs `asp-core` as a
relative editable (`-e ./asp-core`) that resolves only when the current directory is the
repo root:

```bash
conda create -n outlier-scope python=3.12 -y
conda run -n outlier-scope pip install --only-binary=cryptography -r mcp/requirements.txt
```

The `.mcp.json` at the repo root launches `mcp/server.py` in the `outlier-scope`
environment and inherits the run selection from your shell. `conda` must be on `PATH`
when Claude Code launches the server.

Sanity check the server against the local gallery without going through Claude Code:

```bash
OUTLIER_HTML_PATH=data/figures/index.html \
  conda run --no-capture-output -n outlier-scope python mcp/server.py --selftest
```

Claude Code picks up the `.mcp.json` automatically when you open the repo (project-scoped,
git-committable, so your team gets the same setup). The `outlier-scoping` skill activates
on demand — the agent loads its methodology when you're scoping candidates, not when
you're working on the pipeline.

## Pointing the server at a run

Set `OUTLIER_RUN_ID` in the shell you launch Claude Code from. The server and the
brief builder accept either a run name in the default bucket or a full S3 run URI.
With no explicit run or local source, discovery selects the newest published run in
the default bucket.

```bash
OUTLIER_RUN_ID=2026_08_trial40 \
  conda run --no-capture-output -n outlier-scope python mcp/server.py --selftest
```

### Use a run in your own S3 bucket

```bash
export OUTLIER_RUN_ID=s3://my-bucket/project/my-run
conda run --no-capture-output -n outlier-scope python mcp/server.py --selftest
```

Use the full prefix that contains `figures/`, `domain_splitting/`, and
`domain_scoping/`. When the export records its full S3 root, the server takes
the run ID from that export, even when the prefix ends in a subfolder.
The server uses the normal AWS credential chain. The credentials
need read access to the relevant objects. The summary comes from
`figures/outlier_summary.csv` or the older `figures/index.html`. Domain structures
and residue evidence are fetched on demand from the same run prefix.

To use `find_orthogroups_by_function`, also set `OUTLIER_ORTHOGROUPS_URI` to the
`Orthogroups.txt` from the input NovelTree run. It accepts an S3 URI or local file.
The server checks that matched groups present in the triage summary contain their
scored accessions. Other MCP tools can access the run without this file.

If you select a local summary alongside a custom S3 run, its metadata must record
both the run ID and the matching `run_root`. For an older summary fetched directly
from S3, its source prefix supplies the run root when the metadata lacks it.

Two things worth knowing:

- A session pins the summary by full run URI. If triage rewrites the summary, call
  `reload()` to check for a new revision and reuse any verified, unchanged bytes.
- Literature is **no longer run-scoped**: papers do not change when a pipeline re-runs, so
  curated work survives a new `run_id` (the old scoping meant a fresh run opened with an empty
  cache). Staleness is per-finding instead, via each assessment's `packet_hash`. Switching runs
  therefore hides notes saved against a different run — they are not lost. The
  `literature.json` target itself stays anchored to your local `data/figures/`, not the cache.

For a read-only look at a run without changing what the server serves, `scripts/build_gallery_for_run.py --run-id <id>` rebuilds a browsable gallery from S3 into `/tmp`.

## Tools

- `get_outlier_summary()` — run metadata + counts by modality signature and by OG. Start here.
- `list_functional_novelty_candidates()` — the priority class: physchem-only domains
  (all modalities scored; physicochemical flag with no structural or patristic flag) with their top driver features.
- `query_outlier_domains(signature, og, organism, min_max_z, has_human_ortholog, fdr, limit, offset)`
  — filtered, paginated, compact rows.
- `get_domain_detail(accession, og?, domain?)` — full evidence for one domain: all three
  both score scales + original-copy effects, signature + interpretation, full physicochemical driver breakdown,
  human ortholog, and a `structure_confidence` slot for the artifact check.
- `get_orthogroup_context(og)` — all flagged domains in an OG with signatures; surfaces
  recurrence across species.
- `list_orthogroup_members(og)` — every member of an OG so confirmation references stay
  WITHIN your tree; pick a characterized member as the annotation reference.
- `analyze_domain_divergence(accession, og, domain?, ...)` — prefers the pre-aligned
  per-domain MSA (FAMSA-aligns the full chains only as fallback) and reports the conserved
  columns where the outlier breaks the pattern, each with an `alignment_col` (overlap frame)
  and an anchored `chain_residue`. The species-agnostic confirmation core; pairs with
  `get_uniprot_features` on an OG member for residue-level overlap, no cross-species mapping.
- `get_human_ortholog(og)` — human ortholog as a *labelled last-resort* reference (report
  it with its identity, not as the default anchor).
- `get_uniprot_features(accession, types?)` — curated active/binding sites, regions,
  modified residues, and variants (with residue positions) for any UniProt accession —
  works on OG members, not just human. Powers the literature-**confirmation** pass.
- `analyze_structural_divergence(accession, og, domain?, min_deviation, max_positions)` —
  the structural counterpart to `analyze_domain_divergence`: per-residue Cα deviation of the
  outlier vs the domain consensus (superposed), surfacing where the fold moves.
- `find_orthogroups_by_function(query, organism_scope?, reviewed_only?, seed_size?, limit?)` —
  seed a functional keyword against UniProt, then find OGs enriched for it (functional entry point).
- `build_literature_packet(og, domain, accession)` — **stage 1** of the literature pass: the
  finding in searchable form (taxon, family identity, region, drivers, residue changes with
  Grantham, recurrence) plus `suggested_queries` and a `packet_hash`. Deterministic; it is what
  the grades and verdicts are defined against, and the cache key.
- `grade_paper(packet_hash, text, og, domain, accession)` — **stage 2**, mechanical half:
  proposes which packet fields a paper matched (family, genus, species, residue in several
  notations) *with the sentence justifying each*, and flags `region`/`property_class` as
  judgement. It proposes; the agent decides — residue numbering is not portable between papers.
- `get_literature(og?, accession?, packet_hash?, min_specificity?)` — assessments joined to
  their papers, with `specificity` (1-5), `concordance`, evidence, `notes`, `searched`, and a
  derived `novelty` line. Pass `packet_hash` to mark verdicts made against an older version of
  the finding as `stale`.
- `save_literature(papers, assessments, replace_packet?)` — persist **stages 2/3**. Papers
  (bibliography, keyed by DOI/PMID) are stored once and reused across candidates in the same
  family; assessments (judgement) hang off them per finding. A verdict declares its
  `claim_scope`: `finding` needs specificity ≥3 (this taxon, this region), `family` needs only
  `family` in `matched_on` — so a model-organism paper establishing the family's function, or
  contradicting the premise, is recordable at grade 2 instead of being discarded. An invalid
  batch is rejected whole with reasons rather than half-written.
- `record_search(packet_hash, source, query, n_hits, max_grade)` — record that a query ran, so
  "nothing published" is auditable rather than assumed. Date is stamped server-side.
- `reload()` — re-read the `outlier_summary` export without restarting the server.

## Scaling from this test run to the full sweep

The server reads the same `gallery-data` schema your HTML embeds, so it scales from a
functional-test subset to the full 90-proteome run with no code change — just point it at the
larger export. Things to wire when you're ready:

1. **S3 Tier-2: structures.** The server reads the sliced domain PDB under the selected run
   prefix and summarizes Cα pLDDT and coverage. A confirmed missing model yields no structure
   confidence result. Permission and transport errors surface to the caller.
2. **S3 Tier-2: precomputed divergence — read-only.** `analyze_domain_divergence` and
   `analyze_structural_divergence` READ the precomputed `domain_scoping/*_divergent.csv` /
   `*_struct_divergent.csv` tables the pipeline writes — there is no on-the-fly recompute
   (no in-process MSA / FAMSA). If the table is absent (or predates the `grantham` /
   `driver_divergence` columns) the tool HARD-STOPS with a "run / re-run the domain_scoping
   stage" error. Each divergent position carries two coordinates: `alignment_col` (the
   universal overlap frame — a feature from any member that maps to the same column overlaps)
   and `chain_residue` (the outlier's full-chain residue, matching `domain_start`/`domain_end`
   and UniProt positions); `coordinate_basis` reports how anchoring was resolved
   (`offset_validated` or `domain_local`). Each position also carries `grantham` +
   `driver_divergence` (Grantham 1974 and the charge-sensitive driver distance, from
   `asp_core.substitution`, persisted by the pipeline). Needs `boto3` + AWS credentials.
   Override the table path with `OUTLIER_DOMAIN_SCOPING_URI_TEMPLATE` (placeholders
   `{run_id} {og} {n} {kind}`).
3. **Domain coordinates — present.** Triage rows now carry `domain_start` / `domain_end`
   (1-based, inclusive). `analyze_domain_divergence` reads them automatically and restricts
   divergence analysis to the domain; they also appear in `get_domain_detail` and query
   results. (If a future run has discontiguous domains, switch these to a list of spans.)
4. **Knowledge wrappers (optional).** Add InterPro / KEGG tools if you want annotation
   grounding beyond UniProt features + literature; cache them locally.

### Interpreting outlier flags

New runs default to `z_rescaled`. Tools use the row's recorded `score_basis`
(`z` or `z_rescaled`), falling back to original scores for older files without it. Cutoffs are screening rules; modality agreement is
descriptive, and neither establishes a false discovery probability.

The `fdr` tool argument, `*_fdr` result keys, and p/q values have been removed.
Use `signature_counts`, `flagged_domains_per_og`, and reference-member
`is_outlier`. Details include both score scales and effects; `axes.*.z` and
`outlier_z` follow the selected basis. Lists follow the selected ranking, and
`min_max_z` tests the maximum score on that basis. Legacy p/q fields and stored
signatures/counts are ignored and recomputed when loading older files.
Regenerate the triage export and figures to refresh saved artifacts.

### Evidence contracts

- An explicit `OUTLIER_RUN_ID` must match the run identity of CSV, JSON and HTML inputs. When a CSV sidecar provides `csv_sha256`, the server verifies it before using the table.
- Functional-novelty candidates require three finite modality scores. Missing comparisons are incomplete evidence; an unflagged comparison does not prove conservation.
- SHAP values are signed isolation-path-length contributions. Displayed shares represent positive model attribution, not fractions of a biochemical effect or additive anomaly scores.
- Divergence queries require the table's `.meta.csv` generation bounds, including for empty tables. More inclusive thresholds are rejected. Older tables require a `domain_scoping` rerun; structural results also expose the fixed background RMSF ceiling.
- Literature packet hashes include driver direction and modality signature. Existing assessments with older hashes become stale; papers remain stored. Small score changes within a direction do not invalidate assessments.

## Run context and candidate briefs

`get_outlier_summary` includes the loaded `run_context` and property vocabulary
version. Existing metadata and scientific score fields are preserved. Without
an explicit local source or `OUTLIER_RUN_ID`, discovery selects the newest
published summary in the default bucket by its S3 modification time (run-ID ordering breaks ties).
Discovery is memoized until `reload()`. A failed access check does not select
from only the readable subset of runs.

The brief builder now uses `--run-id`, then `OUTLIER_RUN_ID`, then a saved brief's
context, then the same published-run discovery. It no longer silently selects
the local gallery's sidecar or pipeline lock. An explicit run that conflicts
with a saved context is rejected. Use the MCP summary's `run_context.run_root`
when starting a brief to keep both tools on the same S3 run:

```bash
python scripts/build_candidate_brief.py --run-id s3://my-bucket/project/my-run \
  --og OG0001458 --domain domain1 --accession ACCESSION \
  --init-brief briefs/content.json
```

New scaffold JSON records the run and exact OG/domain/accession; rendering rejects
a different candidate. Older JSON without these fields still works, but cannot
verify its original context: pass its original `--run-id` explicitly. Explorer
and bundle commands continue to require an explicit run or an existing bundle;
they do not discover a default run.

Brief caches and downloaded MCP summary caches are namespaced by the complete
run root. Legacy flat brief caches are left on disk but are no longer reused.
MCP Tier-2 scoping/structure reads and the brief builder's S3 artifact reads now
use the shared verified object cache (`ASP_ARTIFACT_CACHE`, default
`.cache/post-run-artifacts`). They revalidate object identity before reusing bytes.
MCP's explicit `OUTLIER_CACHE_DIR` overrides this location for its reads.
Permission and transport failures now surface as errors, not missing evidence.
Tier-1 S3 summaries are pinned for the MCP session. `reload()` revalidates remote
revisions; unchanged bytes reuse the cache. `refetch=True` remains compatible
and has the same refresh behavior. The membership lookup also uses the shared
cache, keyed by its source URI. Full models and species labels in candidate
briefs now come from the selected run's saved `provenance/pipeline.yaml`, using
the same verified cache and model inventory as the explorer. Missing saved
configuration is an error; local configuration is not substituted.

Domain keys preserve `domainN_copyK` exactly. Missing copy-specific scoping or
alignment artifacts are not replaced with a base-domain file. Custom
`OUTLIER_DOMAIN_SCOPING_URI_TEMPLATE` values must use `{label}` for copy requests
(e.g. `{og}_{label}_{kind}.csv`); legacy `domain{n}` templates still work for
base domains. Human-ortholog annotations remain optional context, not a
requirement for these consumers.

## Saved validation cohorts

The following tools read local cohort JSON without loading the current triage
run, fetching S3 data, or recalculating properties:

- `get_validation_cohort(path, offset=0, limit=20)` indexes saved run/OG/domain contexts.
- `list_validation_members(path, run, og, domain, offset=0, limit=50)` returns member
  identities and selected/avoid status.
- `get_validation_candidate(path, run, og, domain, accession)` returns one member's
  domain/full values, property-specific background counts, ranges, percentiles,
  z-scores, flags, sequence checksums and provenance.

Use the complete run root and exact domain label returned by the index. Pages
are capped at 100 items; sequences remain in the cohort and FASTA exports.
These tools preserve saved evidence, including nonselected background members;
they do not silently join it to a current or copy-collapsed triage row.
See the [report handoff commands](../docs/validation-og-explorer.md#use-a-saved-cohort-in-mcp-and-reports).

Candidate briefs with `validation_reference` require matching saved evidence in
both the builder and standalone renderer. Current original physchem scores and
source-copy identities must agree with that evidence, independently of any
rescaled display score. The builder verifies recorded non-model comparison input
hashes when remote source records are available, so rewritten background tables
cannot silently accompany an older selection.
