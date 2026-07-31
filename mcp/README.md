# outlier-scope

An MCP server that exposes your domain-level comparative-proteomics outlier triage set
to an agent (Claude Code), so it can scope candidate study areas by combining the
outlier signal with literature/knowledge lookups.

It reads a local structured export first (Tier 1: cheap, no credentials) and reaches
into S3 only on demand (Tier 2: structures, MSAs, trees, figure images), so the agent
never pulls the whole table into its context. The Tier-1 load order is: an explicit
`OUTLIER_JSON_PATH`, then `data/figures/outlier_summary.csv` (+ `.meta.json`), the flat
handoff produced by the triage step (`lib.figures.export_outlier_summary`); and only as a
last resort the `data/figures/index.html` gallery's embedded JSON. Because the CSV is
produced by triage (not the figures renderer), the MCP has every domain's data even when
per-OG figures are skipped: the corpus-scale case where you triage all OGs but plot only
the shortlist.

## Files

- `server.py` — the FastMCP stdio server (14 tools).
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
conda run -n outlier-scope pip install -r mcp/requirements.txt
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

## Tools

- `get_outlier_summary()` — run metadata + counts by modality signature and by OG. Start here.
- `list_functional_novelty_candidates()` — the priority class: physchem-only domains
  (conserved fold + tree position, shifted chemistry) with their top driver features.
- `query_outlier_domains(signature, og, organism, min_max_z, has_human_ortholog, fdr, limit, offset)`
  — filtered, paginated, compact rows.
- `get_domain_detail(accession, og?, domain?)` — full evidence for one domain: all three
  z-scores + q-values, signature + interpretation, full physicochemical driver breakdown,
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
- `get_literature(og?, accession?)` — literature pointers for a candidate OG / accession (reads the run's `literature.json` sidecar).
- `save_literature(entries, replace_scope?)` — persist agent-curated literature into the run's `literature.json` sidecar so a later `get_literature` (e.g. re-building the same brief on the same run) reuses it instead of re-scraping.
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
