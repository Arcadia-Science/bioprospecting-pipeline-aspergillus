# Future work

## Next time: lessons from the 2026-04-20 *Aspergillus* run

The pub reports this run as it was carried out, without re-running selected stages, and lists
these items under "What we would do differently next time". Apply them to the next NovelTree and
bioprospecting run.

- **Validate input proteome identities before NovelTree.** In the 2026-04-20 run, 15 of 90
  input proteome labels differ from the labels used in the re-rooted tree display. The changes
  include re-identifications from a phylogenomic study of 710 *Aspergillus* genomes (Steenwyk et
  al. 2024, doi:10.1128/spectrum.03980-23), synonyms, and uncertain or previously unnamed
  identities. Six species are confirmed to have two to four genomes in the sample, with one
  additional possible repeat identity depending on the resolution of a contaminated assembly.
  Starting from UniProt is still useful
  with a gate before the run: check each assembly against NCBI's similarity-based taxonomy check
  and curated phylogenomic sets, prefer type-strain assemblies, and compute pairwise proteome
  similarity (for example, identity across single-copy orthologs) to collapse genomes above a
  species-level threshold. The pub's Table S1 (`pub/config/species_annotations.json`) records
  the current identities and evidence.

- **Root the NovelTree species tree on an outgroup.** The run had no outgroup, so SpeciesRax
  inferred the root from reconciliations and placed it inside subgenus *Circumdati*.
  Outgroup-rooted phylogenomic trees root *Aspergillus* at section *Polypaecilum* (Steenwyk et
  al. 2024). treePL then dated that root, giving a 123-million-year root against a published
  crown age of about 82 million years (Steenwyk et al. 2019, doi:10.1128/mBio.00925-19). Add one
  to three outgroup proteomes (for example, *Penicillium rubens* and a *Talaromyces* species) and
  exclude them from bioprospecting. Alternatively, supply a fixed rooted species tree, after
  checking that the GeneRax/SpeciesRax version in use supports it. Unaffected: domain-vs-family
  RF distances (they use unrooted IQ-TREE gene trees) and patristic distances. Affected: treePL
  ages, the per-family species-tree drawings in `lib/figures/plots.py`, and NovelTree's
  reconciliation event counts.

- **Test sensitivity to genome sampling.** Recompute flags with one genome per species and with
  sections balanced, to show how much the flagged set depends on which genomes happen to be
  public. Section *Nigri* has 28 genomes but about 20 species in the 2026-04-20 run.

## Open items

- **Calibrate the outlier null before introducing statistical tests.** Uncalibrated
  normal-tail p/q values and FDR flags have been removed. Any future test must
  account for finite-family median/MAD estimation, skew, shared ancestry and copy
  selection, and validate its error rates. Changing the multiple-testing
  correction alone cannot calibrate its inputs.

- **Domain splitting drops structureless members.** The fold-CATH method is structure-only:
  members without an AlphaFold model are skipped, so low-coverage OGs under-cover their members.
  Currently made **loud** — `cath_domain_splitting` warns the dropped count / % / taxa. Optional
  future work: project CATH subtypes onto structureless members (via a sequence signal) to recover
  coverage for taxa lacking an AlphaFold model.

- **Batch runs ship without gene/protein names; the enrichment premise looks stale.** The `aws`
  profile sets `params.triage_skip_uniprot = true` (`pipeline/nextflow/nextflow.config`) with the
  rationale "uncertain egress — gene names are enriched later by the head-node `make triage`". A run
  therefore finishes looking complete while `gene` and `protein_name` are 0% populated (organism is
  fine, it comes from the MSA headers), and nothing surfaces the gap: observed on `2026_08_trial40`,
  0/3544 rows named, no `cache/` prefix on S3, and the follow-up pass never run.

  The egress premise appears not to hold. The compute environment is MANAGED/EC2-SPOT in the default
  VPC's **public** subnets (`infra/cloudformation/asp-batch.yaml`); both subnets have
  `MapPublicIpOnLaunch=true` and the VPC's main route table carries `0.0.0.0/0 -> igw-…`, so tasks
  have outbound internet (unverified link: the security group, a CFN parameter). The code was also
  built for this — `steps/triage_outliers.py` seeds the UniProt cache *from S3* before the lookup and
  mirrors it back after, precisely so a cold Batch task and the head node share one cache.

  Options, if picked up:
  1. Flip `triage_skip_uniprot` to `false` in the `aws` profile so enrichment runs in the Batch
     reduce and mirrors to S3 automatically. Low risk: triage is a *single* reduce task making
     ~N/75 batched queries (not a fan-out), and misses are cached as empty so retries don't storm.
     Worth one probe job to confirm the SG allows egress before trusting it.
  2. Have triage **warn** when `protein_name` comes back 0% populated, so an un-enriched run
     announces itself instead of being discovered weeks later during a brief.
  3. Either way keep the head-node `make triage RUN_ID=<id>` as the recovery path for runs that
     already finished (it re-runs with UniProt on and mirrors the enriched table + sidecar to S3).

- **Structural peripherality z can blow up to implausible values (observed 1224).** In
  `2026_08_trial40`, 85 of 3425 scored rows have `|structural_z| > 20`, 11 exceed 100, and the max is
  **1224.8**. For scale, the other two modalities top out at 24.8 (physchem, 2 rows > 20) and 36.7
  (patristic, 5 rows > 20). Worst-affected orthogroups: OG0004358 (16 rows), OG0004356 (8),
  OG0004853 (8), OG0002333 (6), OG0001759 (6). A z of 1224 is not a signal, and these rows enter the
  cross-modality shortlist: trial40 z-flags 466 structural rows against 101 physchem
  and 167 patristic, so the structural modality plausibly dominates the shortlist on the strength of
  a numerical artifact.

  **Likely cause: a divisor collapse in `_mad_z` (`lib/peripherality_common.py:27`).** Its fallback
  chain handles `MAD == 0` (falls back to SD) and `SD == 0` (returns zeros), but nothing guards a
  *tiny nonzero* MAD. Structural peripherality applies it to `-mean_tm`, and TM-scores across
  near-identical domains cluster extremely tightly, so `0.6745 * (x - median) / MAD` with a MAD of
  ~1e-4 yields z in the hundreds or thousands. The helper is shared, so patristic and physchem
  peripherality are exposed to the same failure mode; their maxima are elevated but not yet absurd.
  A contributing factor may be inconsistent domain tiling: in OG0004356 domain2 the member spans
  range from 4-84 to 28-116, which would make the length-matched baseline small and its TM spread
  degenerate.

  **SUBSTANTIALLY ADDRESSED (2026-09-22), but not closed.** The diagnosis above was right, and the
  cause was more specific than "tight clusters": TM is bounded above by 1 and conserved families
  crowd that bound, so the MAD collapses and the score reports how *uniform* a family is rather than
  how *unusual* a member is. 92% of families sat in the affected regime, so no threshold or filter
  could patch it. What landed, against the three options listed here:

  1. Not a floor — a **scale change**, which is the same idea applied to the divisor's cause rather
     than its symptom. `structural_peripherality_z_rescaled` is a second MAD-z on
     `log(1 - mean_tm)`, reported *alongside* the unchanged `structural_peripherality_z`. Corpus max
     z falls 1,807 → 443.9 and cross-family comparability 3.04 → 2.56 (physchem reference 1.40).
     Patristic gained the same treatment on `sqrt(mean_dist)`.
  2. Done, as option 2 describes — `<modality>_degenerate_scale` marks a family whose MAD is below
     1% of the corpus median, **marked and never dropped**, to retain their raw effects and quality context. Measured on the scale the rescaled z
     actually divides by, not on raw TM.
  3. Done — `test_degenerate_scale_marks_only_the_pathologically_tight_group` and
     `test_structural_degenerate_scale_is_judged_on_the_log_scale_not_raw_tm` are exactly that
     fixture, the second asserting the distinction would be *lost* if measured on raw TM.

  **What remains.** It is an improvement, not a repair. Structural still spreads ~1.8x wider than
  physchem and 70% of families remain skewed; the rescaled max is still 443.9, and the worst
  patristic family still scores 26,065 because it has 20 of 42 leaves at an identical distance and
  no monotone transform can create spread where there is none. The rescale also costs something
  real: candidate retention under clade-drop resampling falls 92% → 82%.

  New runs now default to rescaled flag count followed by `max_z_rescaled`;
  original z and effect-percentile ranking remain available. Cross-family scale
  differences still warrant scrutiny. The **inconsistent domain tiling** hypothesised above (OG0004356 domain2 spanning 4-84 to 28-116) was never
  investigated; it remains a plausible contributor.

  Revised advice: rather than treating `structural_z > 20` as suspect, check
  `structural_degenerate_scale` and read `structural_effect` — the TM gap in real units — alongside
  the z. With effects restricted to scored members, 32% of structural flags in
  `2026_08_human473` have a TM gap below 0.01; inspect these small differences alongside z.
