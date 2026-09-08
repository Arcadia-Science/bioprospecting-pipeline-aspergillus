# testbed — validating the peripherality z-scores

Working area for assessing whether the MAD-z standardisation used by the three
peripherality modalities is statistically appropriate, and for prototyping fixes.

Nothing here is part of the pipeline. Outputs under `data/` and `results/` are gitignored;
code and this plan are tracked.

---

## 0. Plain-language summary

**Read this first.** Everything below is the detailed version.

### Why we're doing this

The pipeline's job is to say "this protein is unusual for its family." It does that by scoring
every protein against its own family, then flagging anything that scores above **3.5**. That
one cutoff is used for every family in the run.

For that to be fair, a score of 3.5 has to mean the same thing everywhere — as unusual in a
family of rigidly conserved enzymes as in a sprawling, variable one. If it doesn't, the cutoff
quietly picks on some families and lets others off, and the candidate list we pull lab work
from is skewed. **That fairness is the only thing this testbed is checking.** Whether the
biology is interesting is a separate question we're not touching here.

### How we're checking it

Three checks, each on one link in the chain, each done separately for the three scoring
methods (never mixed together):

| | What it asks | Plain version |
|---|---|---|
| **A1** | Is the data the right shape to score this way? | Is it lopsided, or piled against a ceiling? |
| **A2** | Is the yardstick usable? | Is the "typical spread" we divide by big enough to mean anything? |
| **A3** | Do scores mean the same thing across families? | Does 3.5 pick out the top 1% everywhere, or the top 1% here and the top 10% there? |
| **A4** | Is the score→probability conversion right? | When we say "1 in 4,300", is it? |

### What we've found

- **Physicochemical scoring is broadly sound.** It's the reference for what "working" looks
  like. Keep it.
- **Structural scoring is broken, and we know exactly why.** Its raw measure (TM-score) is
  capped at 1, and conserved families all bunch above 0.98. The yardstick is the family's own
  typical spread — so in a tight family that yardstick is almost zero, and dividing by almost
  zero gives huge scores. **The result is a score that measures how uniform the family is, not
  how unusual the member is.** Proof: as scores climb from 3.5 to over 100, the actual
  structural difference barely moves (0.037 → 0.102, where anything above 0.5 is still the same
  fold), while the family's own average *rises*.
- **Patristic scoring is different — its ranking is real, its numbers are nonsense.** Unlike
  structural, the real differences do grow as the score grows. So the ordering can be trusted;
  the magnitudes (up to 49,092) cannot.
- **Rescaling structural helps but doesn't fix it.** Stretching out the squashed region near 1
  brings the worst score from 1,807 down to 444 and makes families more comparable, but
  structural is still about twice as unfair as physicochemical.
- **One thing rescaling can never fix.** Converting a score to a probability uses a formula
  that returns *exactly zero* above about 39. A probability of zero automatically passes the
  significance filter, no questions asked. **252 results currently pass that way.** No amount
  of rescaling helps, because the fault is in the conversion step, not the score.
- **A side effect worth knowing:** every method's data is somewhat lopsided, physicochemical
  included. So the fix for that last point applies to all three, not just as a rescue for
  structural.

### What this changes in practice

Adopting the structural rescale moves the top-confidence ("gold tier") count from **1,533 to
1,371**. All 162 that drop out are ones that only passed because of the zero-probability
loophole. **None of the candidates written up so far changes status.**

### The handful of terms worth knowing

| Term | What it means here |
|---|---|
| **z-score** | How far a member sits from its family's middle, measured in units of that family's typical spread. |
| **MAD** | The "typical spread" we divide by — the typical distance from the middle. Chosen over standard deviation because it isn't thrown off by the very outliers we're hunting. |
| **TM-score** | Structural similarity, 0 to 1. Above 0.5 means "same fold". |
| **FDR / BH** | The filter that controls how many flagged results are false alarms. It's what the broken probability conversion feeds. |
| **Skew** | How lopsided a distribution is — a long tail one way. |

---

## Ground rules

1. **Every analysis is per modality.** Three separate tables, three separate fits, three
   separate sets of plots, three separate verdicts.
2. **Modalities are never pooled.** No combined z, no stacked distributions, no shared null.
   A modality's diagnostics are computed only from that modality's own data.
3. **One exception, quarantined.** The gold-tier rule ("≥2 of 3 modalities agree") depends on
   the three axes being statistically independent. That assumption needs testing, and testing
   it necessarily looks at more than one modality at once. It lives in
   `diagnostics/assumption_independence.py`, is labelled an *assumption test*, and its output
   never feeds any per-modality conclusion. If even that is out of scope, delete the file —
   nothing else depends on it.

---

## 1. What we are actually testing

The pipeline makes one compound claim, in `lib/peripherality_common._mad_z` plus the triage
step:

```
z = 0.6745 · (x − median(x)) / MAD(x)          within each (orthogroup, domain) group
flag if z ≥ 3.5                                 one-sided
p = ½ · erfc(z / √2)  →  Benjamini–Hochberg     within each modality, across all groups
```

That is four separable assumptions. Conflating them is why "are the z-scores working" is hard
to answer as posed, so the diagnostics are organised one per assumption:

| | Assumption | Fails if |
|---|---|---|
| **A1** | The raw statistic is a location-scale family within a group, so centring and scaling is meaningful | The statistic is bounded, strongly skewed, multimodal, or discrete |
| **A2** | MAD is a usable scale estimate for that group | MAD is zero, near-zero, or dominated by ties |
| **A3** | z is comparable across groups — z = 3.5 is the same evidence in every group | The raw distribution's *shape* varies across groups, so equal z maps to unequal tail probability |
| **A4** | z is approximately standard normal under the null | The erfc p-value is miscalibrated, and BH-FDR inherits the error |

**A4 is the one with consequences already visible.** `p = ½erfc(z/√2)` underflows to exactly 0
above z ≈ 39, so BH-FDR rubber-stamps anything extreme. In the current run 162 of the 1,533
gold-tier rows rest on a structural z above 100.

---

## 2. Data

All three raw statistics are retrievable from the run's S3 outputs. Confirmed for
`2026_08_human473`:

| Modality | Artifact | Raw statistic | Group-size field |
|---|---|---|---|
| **physchem** | `domain_properties/{og}_domain{n}_outliers.tsv` | `iso_score` (IsolationForest anomaly score) | row count |
| **patristic** | `patristic_peripherality/{og}_patristic_peripherality.csv` | `mean_dist`, `median_dist` | `n_leaves` |
| **structural** | `structural_peripherality/{og}_structural_peripherality.csv` | `mean_tm`, `median_tm` | `n_members`, `n_valid_members`, `length_filtered` |

Two notes that shaped this plan:

- **`iso_score` is not in the physchem *peripherality* CSV** (which carries only the z). It is
  in the per-domain `_outliers.tsv`. Worth surfacing it in the peripherality output later so
  all three modalities expose their raw statistic in the same place — but not needed to start.
- The `_outliers.tsv` also carries `mahalanobis`, `pc1`, `pc2` and the per-feature z and
  attribution columns. Free extra diagnostics for physchem: we can compare the MAD-z of the
  forest score against the Mahalanobis reference the pipeline already computes but does not use.

**Row grain** is `(orthogroup, domain, member)` per modality. The three tables are written
separately and never joined, except inside the quarantined module.

**Recovering the divisor.** Because z is an affine function of the raw statistic within a
group, `MAD` and `median` can be recovered exactly from any two (raw, z) pairs — so we get the
scale estimate without the pipeline having to log it. Useful cross-check that our reimplemented
diagnostics match what the pipeline actually did.

---

## 3. Part A — diagnostics

### `extract/fetch_modality_tables.py`
Pull the three artifact families for all orthogroups in a run, normalise into three tidy
gzipped CSVs under `data/`, one per modality (pyarrow is not in the pipeline env and this
did not warrant adding a dependency). Columns: identifiers, raw statistic, pipeline z,
group size, plus per-modality extras (`length_filtered`, `n_valid_members`, `is_domain_poor`).
Idempotent and cached; a re-run should be a no-op. ~430 OGs × ~3 files.

### A1 — `diagnostics/shape.py`
**Question:** is the raw statistic the kind of thing you can standardise by location and scale?

Per `(orthogroup, domain)` group, on the **raw** statistic: n, min/max, quartiles, skewness,
excess kurtosis, a normality test on the central 80% (the part a null should describe), a
bimodality indicator, and the count of distinct values (a discreteness probe).

Note that within-group *shape* statistics can equally be computed on z, since an affine map
preserves them — so shape results are directly comparable across modalities even though the
raw units are not.

**Plots:** per modality, a grid of raw-statistic histograms for a stratified sample of groups
(smallest / median / largest N, and most / least skewed); plus a summary scatter of skewness
against excess kurtosis with one point per group.

**Expected finding, to be confirmed:** structural fails hardest. `mean_tm` is bounded above by
1 and for a conserved domain the entire group piles up above 0.99 — one observed group has
members at 0.9960 and 0.9961 receiving z of 1.35 and 1.16. A bounded, ceiling-compressed
statistic is not a location-scale family and should not be standardised as one.

### A2 — `diagnostics/divisor.py`
**Question:** is MAD a usable scale estimate, and how often is it not?

Per group: recovered `median` and `MAD`, the ratio `MAD / |median|` (a robust coefficient of
variation), the fraction of members exactly tied at the median (the `MAD = 0` trigger), and
which branch of `_mad_z` the group actually took — primary (MAD > 0), SD fallback (MAD = 0,
SD > 0), or all-zero (SD = 0).

**Plots:** per modality, `MAD/|median|` on a log axis against group N; and the achieved max z
per group against `MAD/|median|`, which should show the hyperbola that produces the blow-ups.

**Known targets to reproduce:** patristic z reaches **49,092** in `OG0001458 domain1` — 42
leaves, median `mean_dist` 0.0282, **MAD 2.58 × 10⁻⁶**, max `mean_dist` 0.216. Structural
reaches **1,807**, with 2,172 rows above z 10 and 195 above 100. Physchem tops out at **31.8**
with a 99th percentile of 5.12. The census should quantify how many groups sit in each regime
per modality, which is the number that justifies (or doesn't) any remediation.

**The two opposite pathologies must both be counted**, because they pull in opposite directions
and a fix for one can worsen the other:

- **MAD ≈ 0 but positive** → primary branch, divisor collapses, z explodes without bound.
- **MAD exactly 0** → SD fallback, and z is then geometrically *capped* at roughly √(N−1).
  Verified by simulation: a 100× outlier in a perfectly tied group of 5 reaches only z 2.50,
  and of 10 only z 3.33 — **both below the 3.5 threshold, so an unmistakable outlier is
  mathematically unflaggable.** Whether a group lands in the exploding or the capped regime is
  decided by whether ties are *exact* or merely close, which is not a scientifically meaningful
  distinction.

### A3 — `diagnostics/plot_z_spread.py`
**Question:** does z = 3.5 mean the same thing in every group? This is the assumption the
corpus-wide threshold and the pooled BH-FDR both rest on.

For each group, compute the empirical tail fraction at fixed z cut-offs (3.0, 3.5, 4.0, 5.0)
and, conversely, the z that corresponds to fixed empirical tail fractions. If the mapping from
z to tail probability is group-invariant, the threshold is transferable; if it varies by orders
of magnitude, it is not.

Complementary and more robust at these sample sizes: within each group convert the raw
statistic to a **rank / empirical quantile**, and examine the relationship between z and that
quantile across groups. A single tight monotone curve means comparability holds; a fan means it
does not.

**Plots:** per modality, z against within-group empirical quantile, one faint line per group,
overlaid — the fan (or its absence) is the whole answer, visible at a glance.

### A4 — `diagnostics/calibration.py`
**Question:** is the Gaussian null defensible, and if not, what is the right null?

- Per-modality QQ plot of z against the standard normal, restricted to the central bulk
  (outliers are expected and must not be treated as null violations). Also per-group QQ for a
  sample of groups.
- The observed distribution of `p = ½erfc(z/√2)`: under a correct null the bulk should be
  approximately uniform. A spike at 0 and a deficit elsewhere indicates the null is too narrow.
- Count exact underflows (`p == 0`) per modality, since those are automatic FDR passes.
- Fit an **empirical null** in the style of Efron's local-FDR — estimate the null's centre and
  width from the bulk of the observed z rather than assuming N(0,1) — and report how far the
  fitted null is from standard normal per modality. That fitted width is the single number that
  says how wrong the current p-values are.

### Supporting — `diagnostics/n_dependence.py`
Max z, and selected z quantiles, against group N per modality. Expect visible structure:
the SD-fallback ceiling at ~√(N−1), and a small-N regime where MAD is estimated from too few
points to be stable. This determines whether the existing `min_members` floors (10 for
physchem, 4 for patristic and structural) are set correctly, which is a separate question from
the transform.

### Modality-specific structure
- **structural** — `length_filtered` members receive no z but do have a `mean_tm`. Check
  whether the length filter is doing what it claims, and whether excluded members would have
  been outliers. Also compare `n_members` against `n_valid_members` to quantify the
  survivorship thinning the module warns about.
- **patristic** — relate the divisor to tree shape. A group of near-identical sequences produces
  near-zero branch lengths and hence a point mass in `mean_dist`. Correlate `MAD/|median|`
  against a simple tree-level statistic (total branch length, or the number of near-zero
  branches) from the per-domain distance matrices, to establish whether degeneracy is
  predictable in advance and therefore gateable.
- **physchem** — compare the MAD-z of the forest score against the `mahalanobis` column already
  computed but unused. Agreement would suggest the forest is doing something an elliptical
  distance already captures; disagreement supports keeping it.

### Quarantined — `diagnostics/assumption_independence.py`
Pairwise association between the three z's on the same `(orthogroup, domain, member)` row —
rank correlation overall and within group-size strata, plus the observed rate of ≥2-of-3
co-flagging against the rate expected if the axes were independent. The gold-tier claim is that
coincident flagging is improbable under the null; that is only true if the axes are
uncorrelated, and it has never been checked. Labelled an assumption test; feeds nothing.

---

## 4. Part B — remediation plan

To be prioritised by what Part A actually finds. Written now so the diagnostics are pointed at
decisions rather than at description.

### B1 — Variance-stabilising transform, chosen per modality
The most likely single fix, and it addresses A1 and A3 together.

- **structural.** `mean_tm` is bounded on (0, 1] and ceiling-compressed. Standardise on a
  transformed scale instead — candidates: `logit(TM)`, `−log(1 − TM)`, or MAD-z on
  `log(1 − TM)`. All three decompress the region near 1 where the entire group sits. This is
  the highest-expected-value change in the plan.
- **patristic.** `mean_dist` is positive and right-skewed with a group-dependent scale;
  `log(mean_dist)` is the obvious candidate. Note this does **not** fix a point mass — if
  branch lengths are all ~0 the transform cannot manufacture resolution, which is what B2 is
  for.
- **physchem.** Empirically the best-behaved axis; likely needs no transform. Test rather than
  assume.

Success criterion: after transformation, A1 shape statistics move toward symmetry and A3's fan
narrows. If a transform does not improve A3 comparability it is not worth adopting.

### B2 — Resolution gate and divisor floor
Transforms cannot rescue a group with no resolving power. Two complementary guards:

- **Resolution gate.** If a group's scale estimate is below a floor relative to its location
  (`MAD/|median|` under some threshold), the group cannot discriminate its members and should
  return `z = NaN` with a recorded reason — the same posture the pipeline already takes for
  `min_members` and the length window. **Refusing to score is a legitimate answer** and is
  already established practice in this codebase.
- **Divisor floor.** Where scoring proceeds, bound the divisor below so a single member cannot
  produce an unbounded z.

Both need a defensible threshold, which is exactly what A2's census provides.

**Explicitly not the fix: capping z.** Winsorising at, say, 20 would tidy the numbers while
leaving the p-values and the cross-group comparability just as wrong. It treats the symptom and
should be rejected if proposed.

### B3 — Replace the Gaussian null
Independent of B1 and B2, and necessary regardless, because the FDR step is where the
miscalibration turns into false confidence.

Preferred: **an empirical null estimated per modality** from the bulk of that modality's own z
distribution (Efron-style), then BH on p-values derived from it. This is the standard treatment
for large-scale simultaneous inference where the theoretical null is suspect, which is exactly
our situation at 45,816 tests.

Considered and rejected as a sole fix: **per-group permutation p-values.** With 40–80 members
per group the smallest achievable p is ~1/N, far too coarse for a corpus-wide FDR at α = 0.05.
Useful as a validity check on a handful of groups; not usable as the production null.

### B4 — Phylogenetic non-independence *(separate, larger)*
Members of a group are related by a tree and are not independent observations. A clade sharing a
shifted property presents as several independent outliers when it is one event. The proper
correction is PGLS at **domain** level, using the per-domain trees and patristic distance
matrices the pipeline already writes (a patristic distance matrix converts directly into the
phylogenetic variance-covariance matrix PGLS needs).

Flagged here for completeness and cross-referenced to the trypsin/Zoogle write-up, where the
same issue arises. **Out of scope for this testbed** — it changes what the score means, not
whether the standardisation is sound, and mixing the two would make both harder to evaluate.

### B5 — Validation protocol for any change
Non-negotiable, because these thresholds are load-bearing for conclusions already drawn:

1. Any change is prototyped here and evaluated on the existing run before touching
   `lib/peripherality_common`.
2. Report the **delta in conclusions**, not just the delta in numbers: how many rows change
   flag state, how many gold-tier rows are gained or lost, and which of the candidates already
   written up would change status. Several briefs cite specific z values; if those move, the
   briefs need revisiting and that must be visible rather than silent.
3. Preserve the property that the compute-time flag and the triage-time threshold cannot drift
   — currently guaranteed because `median + 3.5 · 1.4826 · MAD` and `z ≥ 3.5` are algebraically
   the same test. Any new scheme must keep a single source of truth.
4. Changing any of these constants changes output bytes, so it must be reflected in
   `Config.fingerprint()` and requires a fresh `run_id`. Re-tuning silently against an existing
   run would be indistinguishable from a bug.
5. Keep the three modalities' fixes independently revertible. If the structural transform works
   and the patristic one doesn't, we ship one.

---

## 5. Sequencing

| Step | Output | Blocking? |
|---|---|---|
| 1 | `extract/fetch_modality_tables.py` → three gzipped CSVs | yes, everything depends on it |
| 2 | A2 divisor census — the cheapest diagnostic with the clearest expected signal | no |
| 3 | A1 shape + A3 comparability — the pair that decides whether B1 is needed | no |
| 4 | A4 calibration + empirical-null fit — decides B3 | no |
| 5 | `n_dependence`, modality-specific checks, quarantined independence test | no |
| 6 | One results note per modality: verdict against A1–A4, with the plots | — |
| 7 | Prototype B1/B2/B3 for whichever modality fails worst; evaluate under B5 | — |

**Expected shape of the answer, stated in advance so we can be wrong about it:** physchem
largely passes, patristic and structural fail A2 and A4, structural additionally fails A1
because its statistic is bounded, and A3 comparability fails for all three but least for
physchem. Writing that prediction down now makes the diagnostics a test rather than an
illustration.

---

## 6. Results so far

### A2 (divisor) — done. `diagnostics/divisor.py`, run on `2026_08_human473`

**Correctness first:** recomputed z matches the pipeline's own z to 7×10⁻¹⁴ (physchem),
2×10⁻⁷ (patristic) and 2×10⁻⁹ (structural), with zero groups disagreeing above 1×10⁻⁶. The
reimplementation is faithful, so the rest of the numbers can be trusted.

| | physchem | patristic | structural |
|---|---|---|---|
| Groups | 623 | 627 | 623 |
| `MAD/|median|` median | 7.9×10⁻² | 1.1×10⁻¹ | **2.0×10⁻³** |
| 1st percentile | 3.8×10⁻² | 3.4×10⁻² | **6.3×10⁻⁵** |
| Groups with `MAD/|median|` < 10⁻² | 0 | 4 | **575 (92%)** |
| Groups reaching z ≥ 10 | 12 | 132 | **374 (60%)** |
| Groups reaching z ≥ 100 | 0 | 3 | 69 |
| Max z | 31.8 | 49,092 | 1,807 |
| corr(log `MAD/\|median\|`, log z_max) | −0.416 | −0.487 | **−0.688** |

**The prediction was right in outline and wrong in an important detail.** The two failing
modalities fail for *different reasons and at different scales*, which changes the remedy:

- **physchem passes A2.** Scale estimates sit in a tight band under one order of magnitude.
  No degeneracy. No fix needed here.
- **patristic fails only in a tiny tail.** 623 of 627 groups are healthy; the median
  `MAD/|median|` of 0.11 is the best of the three. But **4 groups** fall below 10⁻², and one
  (`OG0001458 domain1`, `MAD/|median|` = 9.1×10⁻⁵) produces z = 49,092. This is *incidental*
  degeneracy — a handful of groups of near-identical sequences.
- **structural fails A2 systemically.** The median group already sits at `MAD/|median|` =
  2.0×10⁻³, **two orders of magnitude tighter than the other two modalities**. 92% of groups
  are in the regime that produces inflated z, and the 374 groups reaching z ≥ 10 cover 27,699
  rows — **62% of all scored rows**. This is not an edge case; it is the normal state, because
  `mean_tm` is bounded above by 1 and a conserved domain piles the whole group above 0.98
  (corpus median `mean_tm` = 0.9803, max 0.9996).

**This directly assigns a different remedy per modality — which is the payoff for keeping
them unpooled:**

- **structural → B1 (transform).** A floor or gate is the wrong tool when 92% of groups are
  affected; disqualifying 92% of the corpus is absurd. The scale itself has to change.
- **patristic → B2 (gate/floor).** Proportionate: 4 groups out of 627.
- **physchem → nothing.**

Pooling the three would have averaged structural's systemic failure against physchem's clean
bill of health and produced a single mushy "add a floor everywhere" recommendation, which
would have been wrong for two modalities out of three.

**One prediction to retract.** I expected the SD-fallback ceiling (where a genuine outlier
cannot reach z = 3.5 at small N) to matter. It barely does: only 3 groups took that branch
across all three modalities, and none of them has a ceiling below 3.5. The pathology is
mathematically real — verified by simulation — but it does not bite in this run. Worth a
guard rather than a priority.

### A3 (comparability) — done. `diagnostics/plot_z_spread.py`

Four figures in `results/`. `z_vs_quantile.png` is the qualitative test (one faint line per
group, z against its own empirical quantile) and `z_exceedance_fraction.png` is the
quantitative one — and the only figure whose panels share axes, because "% of members
flagged" is dimensionless and therefore genuinely comparable across modalities.

**The threshold does not select what it claims to select.** `METHODS.md` and the
`_mad_z` docstring both state that z = 3.5 corresponds to roughly the **top 0.05%** per
modality (the exact one-sided normal tail is 0.023%, so the documented figure is already
generous). Observed:

| % of a group's members with z ≥ 3.5 | physchem | patristic | structural |
|---|---|---|---|
| median group | **1.3%** | **2.6%** | **9.3%** |
| 90th-percentile group | 6.8% | 15.5% | 25.3% |
| worst group | 36.4% | 47.6% | 43.8% |
| groups flagging nothing | 264/623 (42%) | 205/627 (33%) | **51/623 (8%)** |
| **vs the documented 0.05%** | **26×** | **52×** | **187×** |

So in a typical structural group roughly **1 member in 11** is called an outlier, and in
the 90th-percentile group 1 in 4. That is not a tail; it is a substantial minority of the
group. Only 8% of structural groups flag nothing at all, against 42% for physchem.

**And the selected share varies enormously between groups within each modality** — the
spread from median to worst is 1.3%→36% (physchem), 2.6%→48% (patristic), 9.3%→44%
(structural). A fixed corpus-wide cut-off cannot mean the same thing in a group where it
selects 1% and one where it selects 40%, which is A3 failing outright. Both the fixed
threshold and the pooled BH-FDR inherit that.

Per-group spread statistics, for reference:

| | physchem | patristic | structural |
|---|---|---|---|
| median per-group max z | 3.71 | 4.55 | **14.4** |
| median per-group IQR of z | 1.40 | 1.44 | 1.67 |
| per-group IQR span | 1.07 – 6.24 | **1.6×10⁻⁵ – 3.3×10³** | 0.96 – 365 |

The IQR *medians* are near-identical across modalities (1.40/1.44/1.67) — the bulk of every
group looks the same. It is the **spans** that differ by orders of magnitude, which is the
whole problem in one row: the modalities agree about their centres and disagree wildly
about their tails.

**Figure-reading caveat, stated on the figures themselves:** in `z_spread_by_group.png` and
`z_vs_quantile.png` each panel is auto-scaled to its own modality (maxima 32 / 49,092 /
1,807), so vertical position is *not* comparable between panels — read the shape and the
width of the bundle, not the height. Only `z_exceedance_fraction.png` is cross-comparable.

### What a *passing* figure looks like — and the simulated control

`diagnostics/null_reference.py` → `results/z_spread_null_vs_observed.png`, plus
`results/null_reference_stats.csv`.

Rather than assert what a sound standardisation should look like, this simulates it: same
group sizes per modality, members drawn from a null, pushed through **the pipeline's own
`_mad_z`**, plotted with identical code and ramps. Three rows — observed, pure null, and
null with 2% of members genuinely shifted by 4σ (the honest target, since the ideal is not a
sterile null but mostly-null with a sprinkling of real signal).

| | | observed | pure null | null + 2% signal |
|---|---|---|---|---|
| **physchem** | median max z | 3.71 | 2.36 | **3.89** |
| | groups with a flagged member | 58% | 5% | **59%** |
| | within-group skew | 1.01 | −0.01 | 0.66 |
| | max z | 32 | 5.5 | 21 |
| **patristic** | median max z | 4.55 | 2.35 | 3.86 |
| | groups with a flagged member | 67% | 5% | 60% |
| | within-group skew | 1.21 | 0.00 | 0.64 |
| | max z | **49,092** | 5.1 | **8.4** |
| **structural** | median max z | **14.44** | 2.35 | **3.85** |
| | groups with a flagged member | **92%** | 5% | 59% |
| | within-group skew | **2.49** | −0.00 | 0.62 |
| | max z | **1,807** | 6.6 | 8.3 |

**Correction to an earlier claim in this file.** I previously argued analytically that only
~1.6% of groups should contain a flagged member, from the N(0,1) tail at z = 3.5. The
simulation says **~5%**, consistently across all three columns. The reason is that MAD-z at
n ≈ 40–130 is *not* standard normal: the MAD scale estimate is itself noisy at these sample
sizes, which fattens the tails of the resulting z. So ~5% is the correct baseline, and a
portion of the observed excess is intrinsic to using MAD at realistic n rather than being a
data problem. The analytic figure was too strict.

**Three findings, and they separate the modalities cleanly:**

- **physchem is consistent with a sound standardisation.** 58% of groups flagged against 59%
  simulated; median max z 3.71 against 3.89. Its observed behaviour is what you would get
  from a well-behaved statistic plus roughly 2% genuine outliers. The only deviation is skew
  (1.01 vs 0.66). **Combined with passing A2, physchem needs no remediation.**
- **patristic is right in the bulk and broken only in the extreme tail.** Median max z 4.55
  against an ideal 3.86 — close. But its maximum is 49,092 against an ideal ceiling of ~8.4.
  That is consistent with the A2 census finding of exactly 4 pathological groups: a gate or
  divisor floor is the proportionate fix.
- **structural is broken in the bulk, not just the tail.** Median max z **14.44** against an
  ideal of 3.85 means the *typical* group is 3.7× too extreme — this is not an edge case.
  92% of groups flag something against 59% ideal, and within-group skew is 2.49 against 0.62,
  four times the target. **A tail guard cannot fix a distribution that is wrong in the
  middle; the transform (B1) is the necessary fix**, exactly as the A2 census implied.

Sanity check that the control is doing what it should: median max z under the pure null is
2.35–2.36 in all three columns, as it must be, since under the null it depends only on the
group sizes and those are matched to the observed data.

**Reading caveat, on the figure itself:** groups are sorted by their own max z in every row,
so a rising curve is automatic and carries no information. The diagnostic is the **vertical
range** the curve spans and the **thickness and symmetry** of the density ribbon. Each column
shares a y range across its three rows; columns do not share with each other.

### Is the control's 2% assumption doing the work? — `contamination_sweep.py`, `raw_scale_check.py`

The null-reference control above assumes a single global rate of genuinely-exceptional
members (2%) across all 623 groups. That is exactly the homogeneity assumption this testbed
exists to question: some protein families really are more varied than others, and their
exceptional members may also be more exceptional. Both checks below exist to find out how
much of the conclusion rests on that choice.

**Sweeping the rate and the effect size** (group sizes matched to structural):

| contamination | effect size | median max z | % groups flagged |
|---|---|---|---|
| 0% | — | 2.35 | 5.5% |
| 2% | 4σ | 3.79 | 58.9% |
| 5% | 4σ | 4.52 | 83.0% |
| 10% | 4σ | 4.44 | 87.6% |
| 20% | 4σ | 3.83 | 69.3% |
| 45% | 4σ | 1.69 | 1.1% |
| heterogeneous (per-group rate, mean ~10%) | 4σ | 3.87 | 57.9% |
| 5% | **16σ** | **15.81** | **94.5%** |
| | | *observed structural: 14.44* | *91.8%* |

Two results:

- **Raising the contamination rate cannot produce large z.** Median max z peaks near 4.5 at
  around 5% and then *declines*, because additional genuine outliers inflate the scale
  estimate, which shrinks every z. At 45% almost nothing is flaggable. Letting each group
  draw its own rate changes little (3.87).
- **Raising the effect size can.** 5% of members shifted 16σ reproduces structural's
  observed median max z and flagged fraction almost exactly.

**So the z distribution alone cannot distinguish a broken scale from genuinely enormous
biological effects.** That is an identifiability problem, and the null-reference conclusions
above are weaker than they look on their own.

**What breaks the tie is the raw measurement**, per `raw_scale_check.py` — for the highest-z
member of each group, its value against its group's median:

| structural, max z band | groups | median TM difference | its TM | group median TM |
|---|---|---|---|---|
| 3.5–10 | 198 | 0.037 | 0.930 | 0.971 |
| 10–50 | 255 | 0.049 | 0.934 | 0.984 |
| 50–100 | 50 | 0.057 | 0.929 | 0.992 |
| >100 | 69 | 0.102 | 0.886 | 0.993 |

z spans a 30-fold range while the actual TM difference spans 2.8-fold, and every one of
those members sits at TM 0.89–0.93 — all far above the 0.5 same-fold threshold. The z = 1,807
case is TM 0.896 against a group median of 0.998. Note also the last column: as z climbs, the
**group median rises**, so the wildest z values come from the *most tightly conserved* groups.
z is tracking group uniformity, not member deviation — and that argument depends only on what
TM values mean, not on any contamination assumption.

**Patristic behaves differently, which revises the earlier read.**

| patristic, max z band | median difference | its value | group median |
|---|---|---|---|
| 3.5–10 | 0.19 | 0.39 | 0.21 |
| 10–50 | 0.53 | 0.84 | 0.23 |
| 50–100 | 1.10 | 1.31 | 0.17 |

Here the real differences grow with z, and a member at branch-length 1.31 against a group
median of 0.17 is genuinely ~8× more distant. The 49,092 case is 0.216 against 0.0282, a 7.7×
real difference. So **patristic's extremes are real signals with uninterpretable magnitudes**,
whereas structural's are trivial differences with uninterpretable magnitudes. Same symptom,
different fault — and it changes the remedy: a gate that *excludes* patristic's extreme groups
would discard real signal, so rescale rather than drop.

physchem is proportionate throughout (top 0.74 against a median 0.30, on a statistic spanning
0.29–0.87).

**Standing lesson for the rest of this testbed:** the z distribution is not self-diagnosing.
Every claim about whether a z is trustworthy has to be checked against the raw statistic in
its own units.

### A1 (shape) — done. `diagnostics/shape.py`

MAD-z's constant 0.6745 makes MAD estimate the SD *of a normal*, and `p = ½erfc(z/√2)` then
reads z off a standard normal. Both steps assume a roughly symmetric, unimodal group. Two skew
measures, because at n = 40–130 they fail differently: **moment skew** is raised by the very
outliers we want to find, so a high value is not by itself a standardisation problem; **Bowley
skew** — `((q75−q50)−(q50−q25))/(q75−q25)`, bounded [−1,1] — describes the *bulk* and is blind
to the tails, so it is the one that bears on whether MAD (itself a bulk statistic) is estimating
what the z→p step assumes.

| scale | moment skew | Bowley | % groups \|Bowley\| > 0.2 | excess kurtosis |
|---|---|---|---|---|
| physchem | 1.01 | 0.176 | 50.6% | 0.67 |
| patristic | 1.21 | 0.236 | 64.4% | 1.14 |
| structural | 2.49 | 0.368 | 73.8% | 6.70 |
| structural `logit` | 1.65 | 0.306 | 70.3% | 2.59 |
| structural `log1m` | 1.61 | 0.302 | 70.1% | 2.46 |

**The advance prediction that A1 fails for all three is confirmed** — every modality's *bulk* is
right-skewed in at least half its groups, physchem included. That matters for B3: the z→p step
is not merely wrong for the two bad axes, it is somewhat wrong everywhere, so an empirical null
is warranted for physchem too, not just as a rescue for structural.

`log1m` improves structural on every shape statistic (kurtosis 6.70 → 2.46 is the biggest move)
but leaves it worse than physchem, with 70% of groups still asymmetric.

*Row-filter note:* the transformed scales must be computed on the same rows as the baseline
(`z.notna() & raw.notna()`). Filtering on `raw` alone admits 4 groups the pipeline never scored
and inflates the transformed skew — 1.61 becomes 2.04 — which would have understated the
transform. The 1.61 here independently reproduces `structural_transform.py`'s median skew.

### A3 re-plotted on the rescored structural — `plot_z_spread.py --structural-scale log1m`

The stated adopt/reject gate for B1. Group set is unchanged (623 → 623, none dropped), so the
comparison is not confounded by attrition. Fan metric = per-group IQR p90/p10 — how much the
within-group scale differs across groups:

| scale | A3 fan | median max z | max z | median % of group flagged | groups flagging nothing |
|---|---|---|---|---|---|
| **physchem (reference)** | **1.40** | 3.71 | 32 | 1.32% | 42% |
| structural current | 3.04 | 14.44 | 1,807 | 9.3% | 8% |
| structural `logit` | 2.57 | 6.86 | 460 | 6.58% | 19% |
| structural `log1m` | 2.56 | 6.68 | 444 | 6.25% | 20% |

`logit` and `log1m` are indistinguishable (2.57 vs 2.56); `log1m` wins on simplicity.

**Verdict: adopt `log1m`, but B1 is not the single fix the plan expected.** It clears the gate —
the fan narrows and A1 symmetry improves — and it compresses the pathological magnitudes (max z
1,807 → 444), which drops the rows whose `p = ½erfc(z/√2)` underflows to exactly 0 from **554 to
188**. That is a 66% reduction, **not** elimination: `erfc` underflows above z ≈ 39, and 188
structural rows plus patristic's untouched 64 still auto-pass BH on a p of exactly zero. The
gold-tier effect is 1,533 → 1,371, the 162 rows that rode the underflow, none gained.

**This is the argument for B3 being mandatory rather than optional.** No transform that leaves z
above 39 can fix the underflow, because the failure is in the p-value function, not the scale.

But structural still sits at 1.8× physchem's fan, z ≥ 3.5 still selects 6.25% of a median
group against physchem's 1.32%, and 70% of groups remain asymmetric. Read the *width* of the
bundle in `z_vs_quantile_struct-log1m.png`, not its height: the vertical extent shrinks a lot,
the width at the 3.5 line only modestly.

So **B2 (resolution gate) and B3 (empirical null) are still required for structural** — the
plan's §4 framing of B1 as "the most likely single fix" and "highest-expected-value change" was
half right: highest-value, not sufficient. Recording that as a failed prediction, per §5.

### Shipped, 2026-08-27

**B1 (`log1m`) is now the production structural scale.**
`lib/structural_peripherality.py` MAD-z's `log(1 − mean_tm)` instead of `−mean_tm`, via
`_structural_z_input`. TM is clipped to `[1e-6, 1−1e-6]` so an exact 1.0 cannot produce
`log(0)`. `STRUCTURAL_Z_SCALE = "neg_tm"` reverts it in one line, and that path was verified
to reproduce the shipped z bit-for-bit (max 1,807.0 on both). The adopted scale reproduces the
testbed figures exactly: max z 443.9, median max-z 6.68, median domain flag rate 9.33% → 6.25%.

*Newly measured cost, recorded in `SCORING_OPTIONS.md` §5.1:* the rescale is less stable than the
scale it replaces — clade-drop retention falls 92% → 82%, because compressing the extremes moves
members closer to the fixed 3.5 line. The comparability and underflow gains are larger, so this
is not a reason to revert, but it strengthens the case for replacing the fixed cutoff.

**A4 partially addressed — the p-value is now computed in log space.**
`lib/triage.py` uses `log_ndtr(-z)` and runs Benjamini-Hochberg on log p
(`_bh_log_qvalues`), emitting `<modality>_log_p`, `<modality>_log_q` and `min_log_q` alongside
the existing linear columns.

**This does NOT fix the free pass, and an earlier note here implying it would was wrong.**
Verified across all three modalities on the cached run: **zero** BH pass/fail decisions change,
and `p` matches the old `erfc` values to 1×10⁻¹³ relative. The 554 structural and 64 patristic
rows that underflow pass either way, because under the normal model their p genuinely *is*
astronomically small — log p reaches −1.6×10⁶. The underflow is a *marker* of the model failing
at those z, not the mechanism by which those rows pass. Only an empirical null fixes the pass.

What log space does buy is ordering. Those 554 rows were a single tie at `p = 0`, so `min_q` —
which the briefs and the MCP layer display — could not rank them at all. All 554 now separate.

### Shipped, 2026-08-28 — p censored, effect size reported, degenerate groups marked

Completes the underflow work. `lib/triage.py` now floors p at `P_CENSOR_Z = 8`, emitting
`<modality>_p_censored`. The justification is about decisions rather than statistics: the smallest
p any decision depends on is α/N ≈ 1.1×10⁻⁶, and z = 8 sits nine orders of magnitude below that,
so censoring cannot move a flag — verified across all three modalities, zero decisions changed,
and no row retains `p == 0.0`. A guard raises if the constant is lowered to where it could matter.

Also added: `<modality>_effect` (raw gap from the family median, oriented so peripheral is
positive) and `<modality>_degenerate_scale` (MAD under 1% of the corpus median; 4 patristic
groups, 1 structural, 0 physchem — marked, never dropped).

**Two hypotheses were tested and refuted on the way**, both recorded in
`PLAN_EMPIRICAL_NULL.md` §4.1: there is no measurement-precision floor to gate on (TM-align
resolves to 3×10⁻⁹, far below any group MAD), and a minimum effect size does not remove the
pathological rows (they have *large* effects — median 0.056 TM — and are real outliers in tight
families).

**Correction, 2026-09-08 — censoring cancels the ordering the 2026-08-27 entry claims.** Those two
entries were written a day apart and conflict; this one wins, because it describes what the code
does. Censoring is applied *before* BH, and BH cannot break a tie it was not given, so every row
above z = 8 now shares one `log_q` — a **wider** set than the 554 that underflowed at z ≈ 39. The
"all 554 now separate" claim above no longer holds, and `min_log_q`'s comment in `lib/triage.py`
("keeps them ordered") is false. Confirmed on a 45k-row simulation: 8 distinct `log_q` among the
extreme rows uncensored, 1 censored.

The redundancy also runs the other way. Once p is floored at 6.2×10⁻¹⁶, the smallest quantity BH
computes is ≈ 2.8×10⁻¹¹, nowhere near underflow — so plain `_bh_qvalues` on censored p returns
results identical to `exp(_bh_log_qvalues(·))` to 1×10⁻⁹ relative. **The log-space machinery is
solving a problem the censoring already removed.** The two changes point in opposite directions on
the same rows (preserve the distinctions / erase them as meaningless), and the second one wins.

**Resolved the same day.** Kept censoring, deleted `_bh_log_qvalues` / `_log_p` / `_log_q` /
`min_log_q`, and reverted the p computation to plain `0.5 · erfc(z/√2)` — the underflow region sits
entirely above `P_CENSOR_Z`, so the floor repairs it and no log-space path is needed. The extreme
tail is ranked by z or `_effect`, which is what `P_CENSOR_Z`'s docstring already instructed and what
`cross_modality` already sorted by (`max_z`, never `min_q`). Net effect on the p-value layer versus
the last committed state: one constant, one boolean column, and a guard. Flags pinned by test
against the uncensored implementation; nothing downstream sorts on q.

**A further reason it is low stakes: the FDR layer is not filtering anything.** Simulated on
realistic heavy tails, BH at α = 0.05 begins passing rows at z ≈ 2.7 (structural-like, 6.3% tail)
and z ≈ 3.2 (physchem-like, 1.3% tail) — *below* the z ≥ 3.5 line. So `is_<modality>_outlier_fdr`
passes everything the z rule passes plus a few more, and the "gold tier" (both schemes agreeing)
reduces in practice to the z rule alone. This is the same too-narrow-null result seen from the other
side: BH is adaptive, so a null that over-produces small p makes the procedure *more* permissive,
not less. The one thing it does genuinely buy is a modality-level guard — on a pure-noise column it
correctly passes 0 rows where z ≥ 3.5 still passes ~10. Recorded in `METHODS.md`.

**And the calibration question got a real answer.** `diagnostics/effect_size.py`: z ≥ 3.5 selects
2.40% / 5.22% / 9.10% of rows against the 0.023% a standard normal implies, and the *shoulders* —
not just the tails — are wide on all three axes, physchem included. That cannot be real signal.
**The null is too narrow everywhere we use it**, which makes the empirical null necessary rather
than optional. Separately, 29% of structural flags rest on a TM gap below 0.01, which is not a
structural distinction worth claiming.

### Still to do → now planned in `PLAN_EMPIRICAL_NULL.md`

A4 proper (the empirical-null fit) — needed for all three modalities, not just structural, and
now the only remaining route to the underflowing rows; the patristic rescale (`log(mean_dist)`);
B2's resolution gate for the degenerate groups a transform cannot help (OG0001458 domain1: 42
leaves, MAD 2.6×10⁻⁶, z = 49,092); n-dependence; modality-specific checks; and the quarantined
independence test.

All of the above are now sequenced in **`PLAN_EMPIRICAL_NULL.md`**, which is the plan of record
for the next phase. Two things there change the shape of this list: the resolution gate moves
*ahead* of the null fit (degenerate groups would otherwise contaminate it), and the plan is
explicit that **no ground-truth benchmark is coming**, so every criterion we decide on is
self-referential. That is a permanent property of the project now, not a temporary gap — see
that document's §3 for what it costs and §1 for the shipping rule that replaces it.
