# Plan — the empirical null and the resolution gate

Third of the testbed documents. `README.md` audited the current scoring and found the faults.
`SCORING_OPTIONS.md` asked whether to replace the scorer instead, and answered no. This one is
the plan for fixing what `README.md` found.

Status: **plan of record.** Unlike `SCORING_OPTIONS.md`, this is meant to be executed.

> **Revised 2026-08-27: there will be no ground-truth benchmark.** An earlier draft of this plan
> froze production scoring until a benchmark could adjudicate, with the benchmark on the critical
> path. That is cancelled — a deliberate decision, taken via the escape hatch in §7 rather than by
> letting the freeze quietly lapse. §1 and §3 now record what replaces it and what it costs us.
> The technical body (§2, §4) is unchanged, because it turns out most of it never needed a
> benchmark: see §1.

---

## 0. Plain-language summary

**Read this first.** Everything below is the detailed version.

### Where we are

The pipeline flags a protein as unusual when its score passes 3.5, and turns that score into a
probability so we can control how many flags are false alarms. Two problems, both documented:

1. **The probability is made up.** It assumes scores follow a bell curve. They don't — every
   modality is lopsided, and on the structural and evolutionary axes the assumption fails so
   badly that hundreds of results claim odds beyond anything the arithmetic can even represent.
2. **The yardstick can be almost zero.** In a family where every member is nearly identical, the
   "typical spread" we divide by is microscopic, so ordinary differences produce enormous scores.

We tried to sidestep both by switching to a fundamentally different kind of score. That was
tested and it didn't work — see `SCORING_OPTIONS.md`. So we're fixing these two directly.

### What we're going to do

**Learn what a "normal" score actually looks like from our own data, instead of assuming it.**
That's the empirical null. Take the great majority of proteins that aren't outliers, see how
their scores are really distributed, and judge every protein against *that* rather than against
a textbook bell curve.

Plus a smaller, cheaper fix first: **refuse to score a family whose spread is smaller than our
ability to measure it.** If the differences between members are finer than the precision of the
tool that measured them, we're scoring rounding error.

### The one thing an empirical null cannot do

It will not make a score of 444 meaningful. *No* model can — at that distance from the bulk,
any answer is extrapolation far past the data. So the plan pairs the null with two admissions:

- **A ceiling on claimed evidence.** Past a stated point we report "stronger than X" and stop
  pretending to a precise number.
- **Significance and size reported separately.** How confident we are that a protein is unusual
  is a different question from how unusual it is. Fusing them into one number is what produced
  the current mess, twice.

### Working without a benchmark

We are not going to test any of this against proteins whose real behaviour we know. That was
considered and decided against, so the honest question is what it costs.

**Less than it first appears, because the three things this plan fixes are demonstrable errors,
not competing opinions.** Scoring differences finer than your instrument can measure is wrong
whether or not you have ground truth. Quoting odds of one-in-10³⁰⁰ from a few hundred data points
is indefensible on its own terms. A reference distribution that visibly doesn't match the data it
claims to describe is simply misfitted. None of that needs a biological experiment to establish —
you can check each one against the data we already have.

**What we do give up is real, and it is one specific thing:** we will never know whether the
proteins we flag are *biologically* interesting. Our scores could become perfectly calibrated and
still be pointing at boring proteins, and nothing in this plan would detect it. That was the one
question only outside evidence could answer, and we are choosing not to answer it.

The practical consequence is a limit on what we may claim. We can say a protein is unusual for
its family and defend how we measured it. We cannot say it is *worth looking at* — that inference
stays with the person reading the brief, and briefs should not imply otherwise.

---

## 1. No freeze — but a rule for shipping, since nothing external will catch our mistakes

The freeze is lifted; with no benchmark coming it would have meant never shipping anything. What
replaces it is a per-change discipline. **Every production scoring change must:**

1. **Correct a demonstrable error**, not express a preference. State the error and how it was
   demonstrated. "This distribution doesn't fit" qualifies; "this feels better calibrated" does
   not.
2. **Be revertible in one line**, following the `STRUCTURAL_Z_SCALE` pattern, with the revert path
   verified to reproduce prior output exactly.
3. **Carry a recorded before/after** on the §6 criteria, in `testbed/results/`.
4. **Re-check the written-up candidates** (`WRITTEN_UP` in `remediation/structural_transform.py`)
   and report any status change as a finding — not tune the change until they stop moving.

Rule 1 is doing the real work. It is what lets us ship without ground truth: we are only allowed
to fix things that are wrong *for reasons we can state*, which rules out the failure mode a
benchmark would normally guard against — quietly tuning the statistics until the output looks
appealing.

**Why this is enough for the three fixes in §2, and would not have been enough for a scorer
replacement.** The benchmark's real job was adjudicating between *whole alternative methods* that
are each internally coherent and disagree with each other — current vs. rank sums vs. LOF, where
agreement was 19% and nothing internal could break the tie. **`SCORING_OPTIONS.md` already closed
that question** by finding both alternatives worse on every measurable criterion. So the thing the
benchmark was most needed for is a question we are no longer asking. What remains is repair work,
and repairs can be checked against the data we have.

**Resolved:** the `log1m` structural rescale, which landed before the freeze was proposed, simply
stands. It already satisfies all four rules above.

---

## 2. What the null actually has to fix, stated precisely

Not "the p-values are wrong" but three separable failures, because they have different fixes:

| | Failure | Where it bites | Fixed by |
|---|---|---|---|
| **F1** | The reference distribution is wrong near the decision boundary. Bulk is skewed, so z = 3.5 is not the top 0.05% it's assumed to be. | Every flag. This is the one that matters most and gets the least attention. | The null itself |
| **F2** | The reference distribution is catastrophically wrong far into the tail. `p = ½erfc(z/√2)` underflows to 0 above z ≈ 39; 618 rows sit there. | The FDR step, which those rows pass unconditionally. | An evidence ceiling. **Not** the null — see §0. |
| **F3** | The divisor can be below measurement precision, so z is amplified rounding error. | A minority of families, but they produce the most extreme values and would dominate any null fit. | The resolution gate |

**F3 must be fixed before F1 can be measured**, because degenerate groups contaminate the fit of
whatever null we choose. That ordering is the main structural constraint on the phases below.

---

## 3. What we forfeit, recorded so it isn't forgotten

Three things become permanently unanswerable. They are listed here because the risk of a
no-benchmark decision is not that it goes wrong loudly — it is that these quietly stop being
mentioned.

**3.1 Whether our outliers are biologically interesting.** The central one. Every criterion in §6
is self-referential: it tests whether the statistics behave, never whether they point at anything.
A fully repaired pipeline could still be flagging proteins nobody would want to assay, and we
would have no signal at all that this was happening.

**3.2 Which of two disagreeing methods is right.** The current method and rank sums agree on only
19% of flags at equal flag counts (`SCORING_OPTIONS.md` §4 B1b). That disagreement is now
permanent. We keep the current method because it wins on the internal criteria, which is a
defensible reason, but not the same as being correct.

**3.3 Whether the 3.5 threshold is anywhere near right.** It was chosen as "roughly the top 0.05%
under Gaussian-ish data at N≈30" — an assumption the audit has since shown is false on all three
axes. An empirical null will make the number *mean* something consistent across families; it
cannot tell us whether that meaning is set at a useful level. Without outside evidence, 3.5 stays
a convention, and should be described as one.

**Consequence for how results are written up.** Briefs may say a protein is unusual for its family
and show how that was measured. They should not imply it is therefore promising. If any existing
brief language does imply that, it needs revisiting — that is a documentation task this decision
creates, and it is not currently assigned.

---

## 4. The work

Ordered cheapest-and-most-defensible first, which is also the order that might let us stop early
(§7). Each item ships under the §1 rules once its before/after is recorded.

### 4.1 ~~B2 — the resolution gate~~ — DONE, and it was not what we thought. Shipped 2026-08-28.

**The precision argument is dead.** The plan was to floor the MAD at the precision of the
instrument. Measured: TM-align resolves differences down to **3×10⁻⁹**, four orders of magnitude
below the smallest group MAD (1.8×10⁻⁵). These numbers are not rounding artifacts, so there is
no precision floor to stand on. A percentile cut would have worked mechanically — gating the
bottom 5% of structural groups by MAD removes 92% of rows above z = 39 — but that is precisely
the tuned constant this section set out to avoid.

**The follow-up hypothesis also failed.** If not precision, then perhaps the pathological rows
are tiny differences amplified by a small divisor, and a minimum effect size would remove them.
It does not: the 152 structural rows with z ≥ 39 have a **median TM gap of 0.056, up to 0.46** —
larger than the median flagged gap of 0.022. They are genuine structural outliers that happen to
sit in tight families. 146 of 152 survive any sane effect floor.

**So the extreme rows stay flagged.** The only thing wrong with them was the number attached,
which makes this a reporting problem, and much smaller than a gate. What shipped instead:

- **p censored at `P_CENSOR_Z = 8`** (`lib/triage.py`). Justified on decisions, not statistics:
  the smallest p any decision depends on is the Bonferroni bound α/N ≈ 1.1×10⁻⁶, and z = 8 floors
  p nine orders of magnitude below that, so no flag can move. Verified: **zero** decisions change
  across all three modalities, and no row retains `p == 0.0`. A guard raises if anyone lowers the
  constant to where censoring could matter.
- **`<modality>_effect`** — the raw gap from the family median, oriented so peripheral is
  positive. Reported, never filtered.
- **`<modality>_degenerate_scale`** — marks groups whose MAD is under 1% of the corpus median
  (`DEGENERATE_MAD_FRACTION`). Catches 4 patristic groups including OG0001458 domain1, 1
  structural, 0 physchem. Marked, not dropped: dropping would shrink the BH denominator and
  loosen the threshold for every other row.

**Output:** `testbed/diagnostics/effect_size.py`, `testbed/results/effect_size.csv`.

### 4.1b The finding that came out of it — F1 is worse than assumed, and measured

Running the calibration check properly settles something §2 could only assert. Under N(0,1),
z ≥ 3.5 selects 0.023% of rows. Observed: **2.40% physchem, 5.22% patristic, 9.10% structural** —
103× to 391× the null. On its own that is ambiguous, since real signal also produces a heavy
tail. The quantiles disambiguate it:

| | IQR | q90 | q95 | q99 |
|---|---|---|---|---|
| N(0,1) | 1.35 | 1.28 | 1.64 | 2.33 |
| physchem | 1.44 | 1.90 | 2.67 | 4.68 |
| patristic | 1.48 | 2.30 | 3.61 | 10.13 |
| structural | 1.59 | 3.19 | 6.16 | 18.99 |

The IQR is near-normal **by construction** — MAD-z calibrates the inner half — so the shoulders
are the test, and they are wide on **all three axes, physchem included**. A heavy shoulder cannot
be real signal: it would require roughly 10% of every family to be genuine outliers.

**The null is too narrow everywhere we use it.** Censoring stops us overclaiming; it does not
make z = 3.5 mean what the threshold was chosen to mean. That makes §4.2 more clearly necessary
than the "skip unless needed" position taken when this plan was revised — recorded as a changed
call, not quietly folded in.

### 4.2 B3 — the null itself

Fit on the bulk (having excluded the groups the gate catches), per modality, never pooled across
modalities. Three candidates, in increasing order of assumption-shedding:

| | Approach | Fixes F1? | Cost | Risk |
|---|---|---|---|---|
| **N1** | Efron-style empirical null: fit a normal to the central mass, use its (δ, σ) instead of (0, 1) | partly — recentres and rescales but stays symmetric, and our bulk is not | low | may not improve much, since skew is the documented problem |
| **N2** | Skew-tolerant parametric null (skew-normal or Student-t) fit to the bulk | yes — this is the one aimed squarely at F1 | low-moderate | 3 parameters fit to a bulk that also contains some real outliers |
| **N3** | Nonparametric bulk + explicit tail model (peaks-over-threshold / generalised Pareto) | yes, and it's the principled way to extrapolate | moderate | GPD assumes independent exceedances; our members within a family are **not** independent, so a naive fit will be over-confident |

**Recommendation: fit N1 and N2, treat N3 as the diagnostic rather than the product.** N3's value
is telling us how fast the real tail decays compared with the Gaussian we're currently assuming —
that number quantifies F2 and sets the evidence ceiling in §4.3. Using it *as* the p-value
requires handling the dependence, which is a bigger job than it's worth right now.

**The question that has to be answered along the way — one null, or many?** Whether the null
depends on group size. If it does, we need per-n or n-stratified nulls, which changes the
architecture (still reduce-step, but more parameters to carry). This is the long-standing
"n-dependence" open item and this is where it gets settled. **Check it before fitting anything**,
because the answer determines what "the null" even means.

#### ANSWERED, 2026-09-08 — one null. `diagnostics/n_dependence.py`, `results/n_dependence.csv`

Simulated groups containing no real outlier at 14 sizes spanning the observed range, scored with
the pipeline's own `_mad_z`, 20,000 groups per size:

    n      95th   99th   99.9th   med max z   % of null groups flagging
    10     1.88   3.31     6.08        1.61        7.2%
    35     1.72   2.58     3.72        2.12        4.8%
    75     1.68   2.45     3.37        2.40        5.0%
    175    1.66   2.38     3.21        2.68        6.9%

**The spurious-flag rate is flat in n at ~5%, and it is 3x the 1.6% normal theory predicts.** So
the null is wrong, but wrong *uniformly* rather than size-dependently. At small n two effects
cancel: the noisy MAD divisor fattens the tail while `_mad_z`'s MAD=0 fallback caps z near
sqrt(n-1). The extreme *quantiles* do move with n (99.9th: 6.08 at n=10 vs 3.37 at n=75), which
matters for pricing a tail p-value rather than for thresholding — but weighted by the corpus's own
size distribution (median 75, 5th-95th 15-105) only **1.9% of rows** sit where that shift reaches
0.5 z. **No stratification. One null fitted at the corpus median, with n-dependence recorded as a
caveat to revisit if groups smaller than ~15 are ever admitted.**

Keep one number from this: a group containing **no outlier at all** reached **z = 16.54**, which
the shipped null prices at p ~ 9e-62.

#### AND A PROBLEM WITH N1/N2 AS WRITTEN — fitting "to the bulk" is circular

Both N1 and N2 say to fit the null to the central mass of the observed z. Attempting it exposed
why that cannot work here. Learning the within-family shape means standardising each family and
pooling across families — and the pooled result is not a null:

    physchem     pooled sd   1.15   skew   2.69
    patristic    pooled sd 552.95   skew  27.37     99.9th pct = 11,552
    structural   pooled sd   8.55   skew  43.89     99.9th pct = 53

Two of those numbers were our own bugs and are fixed (trimming the wrong end for structural, since
LOW `mean_tm` is peripheral; and not excluding the degenerate groups `DEGENERATE_MAD_FRACTION`
marks). **The residual failure is structural to the approach.** Dividing each family by its own MAD
and pooling means the pool is dominated by the tightest families, because the MAD divisor varies
enormously between families — which is precisely the comparability fan this testbed exists to
measure. **We cannot learn the null by dividing by the thing that is broken.** `n_dependence.py`
now refuses to emit a verdict from `--shape empirical` and says why, so the artefact cannot be
mistaken for a result.

What survives, and what this leaves:

* **A usable null exists today without any shape fitting.** The simulation above IS the exact
  distribution of our estimator under no signal. It needs only the input draws, not a fitted shape,
  and it already yields a defensible operating point: ~5% of groups throw a flag under pure null,
  not 1.6%.
* **N1 and N2 need re-specifying, not re-running.** Any route that standardises per-family first
  inherits the circularity. The candidates that do not are: fit on a scale that does not use each
  family's own MAD, or model the between-family MAD variation explicitly as part of the null.
* **N3 (peaks-over-threshold) is unaffected by this particular objection** but still has the
  dependence problem it was always going to have.

**Output:** `testbed/scorers/empirical_null.py`, per-modality fits, and a calibration plot per
modality showing observed vs. fitted tail.

### 4.3 The evidence ceiling — F2

Not a statistical fix, a reporting honesty fix, and cheap.

Pick a z (or a fitted p) beyond which we stop quoting a number and report "stronger than X".
The ceiling should be set where the fit stops being supported by data — concretely, around the
most extreme z the bulk fit can be validated against, which §4.2's N3 diagnostic gives us.

Then **report effect size as a separate column** — the raw distance gap in its own units, which
`README.md` §6 already showed is the thing that fails to track z on the structural axis. Two
columns, two questions, no fusing. This is the one design lesson that survived from
`SCORING_OPTIONS.md`, and it applies regardless of which null wins.

### 4.4 The patristic rescale

`log(mean_dist)`, by direct analogy with what `log1m` did for structural. Cheap, and patristic is
the axis we've done least to. Ships under the §1 rules like everything else, but note it inherits
`log1m`'s known trade — a rescale that compresses the extremes moves members toward the threshold
and costs some stability (92% → 82% clade retention on structural). Measure that here too rather
than assuming the structural result transfers.

Worth pairing with a look at **B5** (`SCORING_OPTIONS.md` §4): asking whether a leaf's own branch
is unusually long, rather than whether it's far from the others. That remains the only option
identified that would make the patristic axis mean something we'd actively want to claim, and the
per-domain trees already exist.

### 4.5 Physchem — A1 and A3

Unchanged from `SCORING_OPTIONS.md` §7 step 3, and now unblocked: A3 (recalibrate IsolationForest,
the minimum-change baseline) and A1 (robust Mahalanobis on the 7 property classes, which comes
with its own null and would take physchem out of scope for this whole problem). Run together.

---

## 5. Adoption

Per change, not as a phase — there is no longer a gate to batch them behind. Each of §4.1–§4.5,
once characterised in `testbed/`, ships on its own under the §1 rules. Smaller independent
changes are the right shape here precisely because nothing external will catch a mistake: a bad
one is easier to spot and cheaper to revert when it isn't bundled with four others.

Re-run the corpus after each, diff the candidate list, and record the diff.

---

## 6. How we decide, fixed before we look

Inherits `SCORING_OPTIONS.md` §5 — stability, planted-outlier recovery, comparability, honest
disagreement — with one added at the top.

**6.1 Goodness of fit where the decision is made.** Does the fitted null actually match the
observed distribution in the region around the threshold? This is checkable without ground truth
— it is a claim about our data, not about biology — and it is the closest thing to a primary
criterion we now have. Checked at the decision boundary, not in the far tail: F1, not F2. A null
that fixes the tail and leaves the boundary wrong has fixed the wrong thing.

**Every criterion on this list is self-referential**, and with no benchmark that is now a
permanent property of the project rather than a temporary gap. Passing all of them means the
statistics are internally sound. It does not mean they are useful. Do not let a full set of green
ticks be reported as validation — see §3.1.

Note that **§5.2 (recovery of planted outliers) inherits more weight than it deserves** now that
it is the only criterion involving anything like a known answer. Its caveat stands and gets more
important, not less: it rewards whichever method matches how we chose to plant them, so it is a
supporting criterion and never the deciding one.

---

## 7. What would make us abandon this plan

Stated now so it's not rationalised away later:

- ~~The gate alone fixes it.~~ **Tested and refuted, 2026-08-28.** There is no sub-precision
  group to exclude (§4.1), and the bulk is *not* near-normal once you look past the MAD-calibrated
  IQR — the shoulders are wide on all three axes (§4.1b). This was the cheap way out and it is
  closed.
- ~~No benchmark is obtainable in reasonable time.~~ **Taken, 2026-08-27.** This was the escape
  hatch and it has been used deliberately. See §1 and §3.
- **The null turns out to depend on n so strongly that every group needs its own.** At that point
  we are back to per-group inference, whose resolution is capped at 1/n
  (`SCORING_OPTIONS.md` §4 B1a) — which does not reach corpus-wide significance. That would mean
  the corpus-wide threshold is itself the thing that has to go, and this plan would be replaced
  rather than amended.
