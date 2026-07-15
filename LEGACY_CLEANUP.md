# Tech-debt backlog (post-handoff)

The pre-handoff legacy cleanup + notebook-porting effort is **complete**. This file now tracks only
the genuine remaining backlog. Provenance for the cleanup itself lives in git history and `CHANGELOG.md`.

## Done (no action needed)

- **All 8 analysis notebooks + the 2 bootstrap/QC notebooks are captured** by `lib/` + `steps/` and
  quarantined under `notebooks/legacy/` (reference-only, outputs stripped, lint-excluded). See
  `notebooks/legacy/README.md` for the notebook→module map.
- **`msa_complexity`** shipped as a per-OG step + triage `in_high_difficulty_alignment` covariate
  (the notebook's optional Pythia component was evaluated and intentionally **not** ported).
- **`acquire_structures --verify`** shipped (read-only S3 integrity audit; the afdb §7 QC).
- Every per-OG step has a tested joblib CLI (`test_steps.ALL_STEPS`) plus the unified
  `run_step`/Snakefile/Nextflow dispatch. `consolidate_run_ids.py` retired (sticky `run_id`);
  one-OG recovery is `scripts/recover_og.py`. CLI defaults match the orchestrators
  (`foldseek_cath` + supersplit). Snakemake↔Nextflow parity verified.

## Open backlog

- **G4 — `foldseek_cath` drops structureless members (this is the *default* method).** Members
  without an AlphaFold model are skipped (no sequence projection), so low-coverage OGs under-cover
  members vs the `per_protein` path. Currently made **loud** (`cath_domain_splitting` warns the
  dropped count/%/taxa). Optional future work: project CATH subtypes onto structureless members for
  `per_protein`-parity coverage.
- **G5 — MCP `_fetch_structure_confidence` is code-complete but unverified.** The pLDDT/coverage
  artifact check in `mcp/server.py` returns `None` without `OUTLIER_S3_URI` and has never been run
  against a real bucket. Verify the S3 URI template + add a test.
- **Dispatch convergence.** Per-OG dispatch logic is encoded three times — Snakefile `run:` blocks,
  `run_step.STEP_HANDLERS`, and the joblib `steps/*.py` — kept in sync by hand. Converging the
  Snakefile + joblib CLIs onto a shared `dispatch()` in `lib/` would remove the drift surface.
  Medium refactor.
- **AWS Batch / distributed Nextflow** — the forward handoff work; tracked separately in
  `pipeline_refactor/nextflow/NEXT_STEPS.md` (Phase 3), gated on AWS-infra decisions.
