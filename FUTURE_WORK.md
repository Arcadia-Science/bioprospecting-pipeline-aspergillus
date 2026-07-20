# Future work 
## Open items

- **Domain splitting drops structureless members.** The fold-CATH method is structure-only:
  members without an AlphaFold model are skipped, so low-coverage OGs under-cover their members.
  Currently made **loud** — `cath_domain_splitting` warns the dropped count / % / taxa. Optional
  future work: project CATH subtypes onto structureless members (via a sequence signal) to recover
  coverage for taxa lacking an AlphaFold model.
