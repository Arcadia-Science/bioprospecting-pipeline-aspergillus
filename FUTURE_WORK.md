# Future work 
## Open items

- **`foldseek_cath` drops structureless members (the *default* method).** Members without an
  AlphaFold model are skipped (no sequence projection), so low-coverage OGs under-cover members vs
  the `per_protein` path. Currently made **loud** — `cath_domain_splitting` warns the dropped
  count / % / taxa. Optional future work: project CATH subtypes onto structureless members for
  `per_protein`-parity coverage.
