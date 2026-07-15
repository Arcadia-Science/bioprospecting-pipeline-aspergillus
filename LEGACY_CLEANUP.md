# Legacy cleanup & gap-implementation plan

Pre-handoff tidy-up. Based on a three-agent audit of `notebooks/`, `scripts/`, and
`pipeline_refactor/aspergillus_bioutility/{steps,lib}/`, classifying every legacy artifact as
**DELETE** (fully captured by the refactor → redundant), **IMPLEMENT** (a real capability not yet
in the pipeline), or **KEEP** (active, or reference/QA tooling at the right altitude).

Headline: the refactor is thorough. **6 of 8 analysis notebooks are fully captured**; there are
**no dead lib modules and no true duplicate implementations**. The genuine work is a handful of
*gaps* (mostly QC/coverage layers) + a couple of consistency fixes from the recent default-flip.

### Done this pass (2026-07-15)
- **G7** — flipped `steps/domain_splitting.py` CLI defaults to `foldseek_cath` + `--supersplit`/
  `--enable-subclustering` ON (`BooleanOptionalAction`), matching the orchestrators; refreshed the
  stale "Phase 2.3a" docstring. Updated the two `test_steps.py` domain_splitting tests to pass
  `--domain-method per_protein` explicitly.
- **G1** — added the missing `steps/domain_scoping.py` joblib CLI (mirrors `steps/domain_rf.py`).
- **G3** — updated the stale `get_ted_lookup` comment/error (points to `acquire_ted`, not "2.3b/legacy notebook").
- **G4** — kept the drop-structureless behaviour but made it **loud**: `cath_domain_splitting`
  now `logger.warning`s the dropped count/%/taxa + points to `DOMAIN_METHOD=per_protein`.
- **AFDB size histogram** — implemented `acquire_structures --qc` (per-proteome size summary CSV +
  histogram PNG). GBIF check intentionally NOT ported.
- Verified: 281 tests pass; changed files lint-clean.

### Deferred (decided 2026-07-15 — document, don't implement now)
- **G5** — MCP `_fetch_structure_confidence` left as-is (code-complete, unverified). `mcp/README`
  now states accurately that it exists and just needs an `OUTLIER_S3_URI` + a test to light up the
  artifact check. Low interactive cost; verify when convenient.
- **G6** — AWS Batch enablement stays the colleague's task (it's gated on AWS-infra decisions —
  Batch vs Tower, region, work bucket). Tracked in `pipeline_refactor/nextflow/NEXT_STEPS.md` Phase 3.

- **6 captured notebooks — QUARANTINED** to `notebooks/legacy/` (2026-07-15), outputs stripped
  (15 MB → 0.5 MB), with a `notebooks/legacy/README.md` labelling them reference-only + mapping each
  to its `lib/` home. ARCHITECTURE "Source" column + README debugging table + repo tree repointed.
  (They stay lint-excluded via the existing `notebooks/` ruff exclude.)

- **3 untested joblib CLIs — SMOKE-TESTED** (added `patristic_peripherality`,
  `structural_peripherality`, `og_structural_alignment` + the new `domain_scoping` to
  `test_steps.ALL_STEPS` and the dispatch parametrize). All ten per-OG step CLIs now covered.
- **`consolidate_run_ids.py` — DELETED** (superseded by sticky `run_id`; removed its README
  usage block + the dangling ARCHITECTURE mention; CHANGELOG entries left as history).

- **`recover_msa_and_pdbs.ipynb` — CONVERTED** to `scripts/recover_og.py` (reuses
  `config`/`io`/`lib.domain_splitting`; downloads the OG's MSA + member PDBs + a manifest).
  Notebook deleted; ARCHITECTURE/README/legacy-README refs repointed.

### Still open
None — all tidy-up decisions are actioned. Remaining items are the *post-handoff backlog*:
- **Notebook feature integration** (AFDB download-verification + `msa_complexity` covariate/Pythia) —
  now has a detailed, agent-designed plan in **`NOTEBOOK_INTEGRATION_PLAN.md`**. Completing it fully
  captures the last two notebooks so they can join `notebooks/legacy/`.
- Part B leftovers: MCP structure-confidence verify (G5), Batch enablement (G6, → `nextflow/NEXT_STEPS.md`),
  the dispatch-convergence refactor. G4 stays as-is (drop structureless members, now warned loudly) by decision.

---

## Part A — DELETE / ARCHIVE (fully redundant)

| Item | Evidence it's captured | Action | Caveat |
|---|---|---|---|
| `notebooks/domain/domain_splitting.ipynb` | → `lib/domain_splitting.py` + `lib/cath_domain_splitting.py` + `steps/acquire/*` | delete or archive | cited as "Source" in ARCHITECTURE Scope table + README "single-OG debugging" |
| `notebooks/domain/domain_properties.ipynb` | → `lib/domain_properties.py` + `lib/domain_scoping.py` | delete or archive | same |
| `notebooks/domain/domain_tree_rf_discordance.ipynb` | → `lib/domain_rf.py` + `lib/patristic_peripherality.py` | delete or archive | same |
| `notebooks/full_sequence/patristic_distances.ipynb` | → `lib/patristic_distances.py` | delete or archive | same |
| `notebooks/full_sequence/properties_outliers.ipynb` | → `lib/properties_outliers.py` | delete or archive | same |
| `notebooks/full_sequence/tmscore_vs_seqid.ipynb` | → `lib/tm_scores.py` | delete or archive | same |
| `scripts/consolidate_run_ids.py` | root cause (scattered run_ids) fixed by sticky `pipeline.lock` | delete | recovery escape-hatch only; if deleted, drop its README + ARCHITECTURE mentions |
| `steps/patristic_peripherality.py`, `steps/structural_peripherality.py`, `steps/og_structural_alignment.py` | untested joblib CLIs, fully covered by `run_step.py` | **decide:** delete *or* add to `test_steps.ALL_STEPS` | the 6 *tested* joblib CLIs stay (see Keep) |

**Decision needed on the 6 captured notebooks.** Their *logic* is 100% redundant, but the repo
currently keeps them as (a) provenance (ARCHITECTURE's `notebook → step` "Source" table) and (b)
"single-OG debugging" aids (README section). Two coherent options:
- **Delete** (git is the archive) — then update ARCHITECTURE's Scope "Source" column and the README
  "Single-OG debugging" section so nothing dangles. Cleanest for handoff.
- **Keep as labelled reference** — move to `notebooks/legacy/`, `nbstripout` the ~19 MB of embedded
  outputs, and note "reference/precursor — logic lives in `lib/`; not run by the pipeline."

Recommendation: **delete** unless the team actually uses the notebooks for interactive single-OG
debugging. Either way, strip outputs first if any are kept.

---

## Part B — IMPLEMENT (genuine gaps not yet in the pipeline)

Ordered by value / cost. G-numbers are the audit's.

### Quick consistency fixes (do now — cheap, prevent silent divergence)
- **G7 — `steps/domain_splitting.py` CLI defaults drifted from the flip.** Its argparse defaults are
  still `--domain-method per_protein` and `--supersplit` off, while the orchestrators + Makefile now
  default to `foldseek_cath` + supersplit=true. Running the standalone CLI with defaults produces a
  *different pipeline* than `make snakemake`/`make nextflow`. **Fix: flip the CLI defaults to match.**
- **G1 — `steps/domain_scoping.py` is referenced but missing.** `ARCHITECTURE.md` lists a
  `steps.domain_scoping` CLI, but the file doesn't exist (every other per-OG lib has a sibling CLI).
  **Fix: add the one-file CLI (mirror `steps/domain_rf.py`) OR delete the ARCHITECTURE row.**

### Real capability gaps (schedule deliberately)
- **G4 — fold-CATH drops structureless members (now the *default* method).** `foldseek_cath` skips
  members without an AlphaFold model (no sequence projection). Since it's now the default, OGs with
  low structural coverage under-cover members vs the `per_protein` path. **Implement:** project CATH
  subtypes onto structureless members (the deferred "D2" work), **or** at minimum document the
  coverage difference prominently so it's a conscious choice.
- **`msa_complexity.ipynb` → new QC/covariate layer (biggest unported capability).** Per-column
  Shannon entropy + gap fraction, per-MSA composite difficulty score, and external Pythia 2.0
  phylogenetic-difficulty score. **Implement** as a small per-OG step (or standalone QC) if you want
  an alignment-difficulty covariate to contextualize outlier calls (e.g. flag outliers sitting in
  high-difficulty/hypervariable alignments); otherwise archive the notebook as self-contained QC.
- **AFDB acquisition QC — the `--qc` stub (G2).** `acquire_structures --qc` is currently a no-op.
  The notebook's dropped QC: **(a) download verification** (FASTA↔PDB↔TSV consistency, `_verification.txt`)
  — a genuine post-acquisition integrity check worth having; (b) GBIF taxonomy sanity check;
  (c) proteome-size histogram (minor). **Implement the `--qc` path**, prioritising (a).
- **G5 — MCP `_fetch_structure_confidence` is code-complete but unverified.** The pLDDT/coverage
  artifact-check exists (`mcp/server.py`) but returns `None` without `OUTLIER_S3_URI` and has never
  been validated against a real bucket. **Verify the S3 URI template + add a test.**

### Already handled / tracked elsewhere (not open legacy work)
- **G3 — TED lookup auto-builder** is now effectively **closed** by `steps/acquire/acquire_ted.py`
  (the acquisition port builds `ted_lookup.pkl` from the bulk TSV). Update the stale comment in
  `lib/domain_splitting.py:get_ted_lookup` that still says "deferred to 2.3b / use the legacy notebook".
- **G6 — AWS Batch enablement** is the forward handoff work, already tracked in
  `pipeline_refactor/nextflow/NEXT_STEPS.md` (Phase 3). Not legacy.
- **`notebooks/prep/recover_msa_and_pdbs.ipynb`** — an interactive one-OG (MSA+PDB) recovery utility,
  not captured anywhere. Low value to formalise. **Decide:** convert to a small standalone script if
  manual OG recovery is still useful, else archive/delete.

---

## Part C — KEEP (active or right-altitude reference/QA)

- **Active:** `pipeline_refactor/notebooks/make_figures.ipynb` (the figures step).
- **Brief system (all KEEP):** `scripts/{build_candidate_brief,render_candidate_brief,render_divergence_figure,render_structure_viewer,render_og_alignment_viewer,brief_style}.py` — one tightly-coupled import graph, the backbone of the candidate-brief skill (`make brief`).
- **Live operator/QA tooling (KEEP):** `scripts/ab_fold_redundancy.py` (fed by the pipeline every run), `scripts/build_figures_for_run.py` + `scripts/build_gallery_for_run.py` (isolated re-render / read-only S3 gallery — capabilities `make figures` lacks), `scripts/verify_divergence.py` (independent oracle for the MCP divergence logic).
- **lib/ (all KEEP):** no dead modules, no true duplicates. `cath_domain_splitting.py` is a distinct method that *reuses* `domain_splitting` primitives — not a duplicate. `structure_properties.py` / `peripherality_common.py` / `aggregate.py` are deliberate shared helpers.
- **The 6 tested joblib CLIs (KEEP):** `steps/{domain_splitting,domain_properties,domain_rf,tm_scores,patristic_distances,properties_outliers}.py` — the intended "run without an orchestrator" batch path (`run_step.py` documents them as the error-swallowing alternative to the fail-fast Nextflow task).

**Structural note (not delete, but the root of several findings):** the per-OG *dispatch* logic is
encoded **three times** — Snakefile `run:` blocks, `run_step.STEP_HANDLERS`, and the joblib
`steps/*.py` — kept in sync by hand (G7 is drift between them). Converging the Snakefile + joblib
CLIs onto `run_step`'s dispatch (a shared `dispatch()` in `lib/`) would remove the drift surface
entirely. Medium refactor; worth tracking.

---

## Recommended sequence

1. **Now (safe, cheap):** fix G7 (CLI default drift) + G1 (scoping CLI or doc) + the stale
   `get_ted_lookup` comment (G3). Decide + action the 3 untested CLIs (delete or test).
2. **Handoff decision:** the 6 captured notebooks — delete (+ update ARCHITECTURE/README) or
   quarantine+strip. And `consolidate_run_ids.py` / `recover_msa_and_pdbs.ipynb` keep-or-drop.
3. **Post-handoff backlog (real features):** G4 (structureless CATH coverage — matters *because*
   it's the default), `msa_complexity` covariate, AFDB `--qc` verification (G2), MCP confidence
   check (G5), and the dispatch-convergence refactor. G6 (Batch) proceeds on its own NEXT_STEPS track.
