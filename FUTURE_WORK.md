# Future work 
## Open items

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
  BH pool and the cross-modality shortlist: trial40 z-flags 466 structural rows against 101 physchem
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

  Options, if picked up:
  1. Floor the scale estimate before dividing (e.g. relative to the data range or a TM-resolution
     epsilon) so a tight bulk cannot produce unbounded z.
  2. Flag the row instead of scoring it, in the spirit of the existing `length_filtered` column, so
     downstream consumers can exclude degenerate baselines rather than silently ranking on them.
  3. Add a regression fixture: a tight TM cluster plus one true outlier, asserting z stays within a
     sane bound. The existing tests never exercise a near-degenerate baseline.

  Until then, treat `structural_z` above roughly 20 as suspect and check the modality's baseline N
  before building on any `structural_only` or `*+structural` candidate.
