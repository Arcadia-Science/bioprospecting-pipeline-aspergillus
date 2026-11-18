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
2. The run: `OUTLIER_RUN_ID`, else **the newest run on S3** (one delimited listing + a HEAD
   per run against its Tier-1 object). Its `figures/outlier_summary.csv` is fetched and cached
   under `OUTLIER_CACHE_DIR`; a local copy is reused only when its `.meta.json` proves it is
   that run.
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

The `.mcp.json` at the repo root launches the server with
`conda run --no-capture-output -n outlier-scope python mcp/server.py` and uses
`data/figures/index.html` as the gallery source, so no further configuration is needed in
normal use. It resolves the env by name rather than an absolute interpreter path, so the
file is portable: any collaborator who runs the `conda create` above gets a working server.
`conda` must be on `PATH` when Claude Code launches the server.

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

The server serves the newest run on S3 unless told otherwise, so in normal use there is
nothing to configure. Pin a run when you want an older one, or when a newer run has finished
its reduces but you are still working against the previous one.

With nothing set the server already tracks the newest published run. Set `OUTLIER_RUN_ID` to
pin an older or specific one. Export it in the shell you launch Claude Code
from and the server inherits it — the same variable is read by `make brief` /
`build_candidate_brief.py`, so what you scope and what you report on cannot diverge:

```bash
OUTLIER_RUN_ID=2026_08_trial40 \
  conda run --no-capture-output -n outlier-scope python mcp/server.py --selftest
```

Tier-1 then resolves in this order: a local `outlier_summary.csv` whose `.meta.json` records
that run_id; otherwise `figures/outlier_summary.csv` fetched from the run's S3 prefix (falling
back to `figures/index.html`), cached under `OUTLIER_CACHE_DIR`
(`~/.cache/aspergillus-bioutility/runs/<run_id>/`). Every Tier-2 fetch then keys off that
run_id, so structures, MSAs and scoping tables all come from the same run.

The triage step mirrors the `.meta.json` sidecar alongside the CSV, but runs finished before
that fix have only the CSV. When the sidecar is absent the server writes one from the run_id you
asked for — otherwise the fetched table would load with no run_id and every Tier-2 tool would
hard-stop.

Two things worth knowing:

- The S3 copy is cached per run_id and never expires. If a run's figures/triage stage is
  re-run and rewrites those objects, call `reload(refetch=True)` to discard and re-download.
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

1. **S3 Tier-2: structures.** `_fetch_structure_confidence()` is already implemented (reads the
   sliced domain PDB, summarizes Cα-B-factor pLDDT + coverage) but is **unverified against a real
   bucket** — it returns `None` unless `OUTLIER_S3_URI` is set and S3 is reachable. To light up the
   artifact check (mean pLDDT / coverage next to the TM-score): set `OUTLIER_S3_URI` to your bucket
   layout, confirm the key template matches, and add a test. High value — the `structural_only`
   bucket is large and the most artifact-prone.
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

- An explicit `OUTLIER_RUN_ID` must match the metadata of CSV, JSON and HTML inputs. Mismatched or unidentified local fallbacks cannot satisfy that request.
- Functional-novelty candidates require three finite modality scores. Missing comparisons are incomplete evidence; an unflagged comparison does not prove conservation.
- SHAP values are signed isolation-path-length contributions. Displayed shares represent positive model attribution, not fractions of a biochemical effect or additive anomaly scores.
- Divergence queries require the table's `.meta.csv` generation bounds, including for empty tables. More inclusive thresholds are rejected. Older tables require a `domain_scoping` rerun; structural results also expose the fixed background RMSF ceiling.
- Literature packet hashes include driver direction and modality signature. Existing assessments with older hashes become stale; papers remain stored. Small score changes within a direction do not invalidate assessments.

## Run context and candidate briefs

`get_outlier_summary` includes the loaded `run_context` and property vocabulary
version. Existing metadata and scientific score fields are preserved. Without
an explicit local source or `OUTLIER_RUN_ID`, discovery selects the newest
published summary by its S3 modification time (run-ID ordering breaks ties).
Discovery is memoized until `reload()`. A failed access check does not select
from only the readable subset of runs.

The brief builder now uses `--run-id`, then `OUTLIER_RUN_ID`, then a saved brief's
context, then the same published-run discovery. It no longer silently selects
the local gallery's sidecar or pipeline lock. An explicit run that conflicts
with a saved context is rejected. Use the MCP summary's run ID when starting a
brief to keep both tools on the same run:

```bash
python scripts/build_candidate_brief.py --run-id RUN_ID \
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
