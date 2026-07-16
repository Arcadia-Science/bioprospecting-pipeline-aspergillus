# Future work (post-handoff)

The pre-handoff cleanup + notebook porting is **complete** — the pipeline is not in a half-finished
state, and **nothing here blocks handover.** The items below are optional forward work; the history
of what was already done lives in git and `CHANGELOG.md`.

## Open items

- **`foldseek_cath` drops structureless members (the *default* method).** Members without an
  AlphaFold model are skipped (no sequence projection), so low-coverage OGs under-cover members vs
  the `per_protein` path. Currently made **loud** — `cath_domain_splitting` warns the dropped
  count / % / taxa. Optional future work: project CATH subtypes onto structureless members for
  `per_protein`-parity coverage.
- **AWS Batch / distributed Nextflow** — the forward handoff work; tracked in
  `pipeline/nextflow/NEXT_STEPS.md` (Phase 3), gated on AWS-infra decisions.
