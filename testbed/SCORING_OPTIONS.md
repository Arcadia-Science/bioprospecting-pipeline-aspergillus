# Scoring options — an exploration, not a plan of record

Companion to `README.md`. That file audits the **current** scoring and found specific faults.
This file asks the wider question: given what we're actually trying to detect, what are the
options — including ones the pipeline has never used?

**Nothing here is a commitment.** Every option is evaluated in the testbed against the same
cached data, and the current method is one option among several rather than the baseline to be
defended. The point is to be able to change our mind cheaply, and to still be able to change it
after we've picked something.

---

## 0. Plain-language summary

### The reframing that motivates this file

We have been treating three modalities as three problems. They are really **two**:

| | Problem | What we're given |
|---|---|---|
| **Problem A** | physicochemical | ~14 different measurements of each protein. Find the odd one out in that measurement space. |
| **Problem B** | patristic **and** structural | A full table of every-pair-to-every-pair distances. Find the member sitting at the edge of that network. |

Patristic and structural differ only in what the distance means — evolutionary separation, or
structural dissimilarity. Statistically they are the identical problem, and today they use the
identical method. So an improvement to one is an improvement to both.

### The single idea behind most of the options below

Right now every modality does the same two-step: **compute a raw number, then standardise it
against the family's own spread.** That second step is where all four of our documented faults
come from — the spread can be nearly zero, it varies wildly between families, and the
score-to-probability conversion assumes a shape the data doesn't have.

Most options below avoid that step entirely, by using statistics that are **already comparable
across families by construction** — ranks, depths, and density ratios. If a member is "3rd most
distant out of 60", that means the same thing in every family, with no yardstick needed and no
division by anything that can be near zero.

That single change would dissolve faults A2, A3 and A4 together, rather than patching each.

> **Update, 2026-08-27 — this premise has been tested and it does not hold.** Two of these
> options (B1b rank sums, B2 LOF) have now been run on real families. Neither is more comparable
> across families than the current method, and B1b's headline "exact null" is wrong by a factor
> of ~4.4. **Being unit-free turns out not to imply being comparable** — family size and shape
> still shape the distribution, with or without a yardstick. The repairs in `README.md` (B2
> resolution gate, B3 empirical null) are therefore back to being the main line of work. Read
> §5.1, §4 B1b and §7 for the numbers; the rest of this file is preserved as written so the
> reasoning that led here stays legible.

### What Problem B is currently throwing away

A family of 60 members has 1,770 pairwise distances. The pipeline reduces that to **one number
per member** (its mean distance to everyone else) and then to one score. Almost all the
structure — who is close to whom, whether the family has sub-clusters, whether a member is far
from everyone or just far from one dense clique — is discarded before scoring begins.

That's the strongest argument that better methods exist: not that our statistics are wrong, but
that they're answering a much simpler question than the data can support.

---

## 1. Ground rules for this exploration

1. **Reversible by construction.** Every option is a pluggable scorer evaluated in `testbed/`.
   No pipeline change until one option wins on stated criteria, and the comparison is kept so a
   later reversal is a re-run, not an archaeology exercise.
2. **All options scored on the same cached data** (`testbed/data/*.csv.gz`), so differences come
   from the method and nothing else.
3. **The current method competes on equal terms.** It is not the default that alternatives must
   beat; it is one row in the comparison table. If it wins a category, it stays.
4. **Problem A and Problem B stay separate**, and within Problem B patristic and structural are
   still fitted and judged separately — sharing a *method* is not pooling *data*.
5. **No option is adopted on theory alone.** Each has to be run and to produce numbers on the
   criteria in §5.

---

## 2. Constraints any winner has to satisfy

These are real and have killed otherwise-attractive options before, so they're stated up front.

| Constraint | Why | What it rules out |
|---|---|---|
| **Per-feature attribution must survive** | Brief section 1 shows *which* properties moved, with a per-feature contribution. Losing that guts the briefs and the whole "functional novelty" story. | Any black box with no decomposition |
| **Works at n = 40–130 with ~14 features** | Typical group sizes. Some methods need n ≫ features. | Full covariance estimation without dimension reduction, on the smallest groups |
| **Comparable across families** | The corpus-wide cutoff and the FDR step both assume it. | Anything needing a per-family yardstick that can approach zero |
| **Computable per-orthogroup, in isolation** | The pipeline fans out one OG per Batch task; a scorer that needs to see the whole corpus can only run in the single reduce step. | Corpus-wide fitting *inside* the per-OG step — but it's fine in reduce |
| **No heavy new dependency** | `scipy`, `numpy`, `scikit-learn`, `pandas` are already in the env. | Anything needing a new compiled package |

The fourth one is an architectural point worth making explicitly: **scale-free per-group
statistics fit the existing fan-out perfectly** (each task can compute them alone), whereas
anything corpus-wide — including the empirical null in the current plan — has to live in the
reduce step. That's an argument in favour of the rank/depth family, independent of statistics.

---

## 3. Problem A — many measurements per protein

**What we want:** a protein whose *combination* of biochemical properties is unlike its family's,
even though its fold and its tree position look normal. That is the `physchem_only` class, the
one we care most about.

**Current method:** 14 features (in 7 property classes, four down-weighted) → IsolationForest →
anomaly score → standardise against family spread. Per-feature attribution comes from SHAP.

**What's actually wrong with it:** less than with Problem B. Physchem is the best-behaved axis
and passes most checks. Its real weaknesses are (i) the anomaly score has no meaningful scale,
so we're forced to standardise it and inherit that machinery, (ii) the 14 features are
correlated because biology makes them correlated, and IsolationForest doesn't model that, and
(iii) the feature weights (0.5 for four of them) are a judgement call with no stated basis.

### A1 — Robust Mahalanobis distance on property-class summaries

**Plain version:** measure how far a protein is from the family's centre, but in a way that
knows which properties travel together. If two properties always move in step, a protein that
shifts both isn't twice as unusual — it's one unusual thing. Mahalanobis distance handles that
by construction; plain distance doesn't. "Robust" means the family's centre and spread are
estimated from the well-behaved majority, so the outliers we're hunting don't hide themselves by
dragging the reference.

**Why it addresses our faults:** it comes with a **known null distribution** (chi-squared-ish in
the number of properties), so the score-to-probability step stops being a guess and our whole
A4 problem goes away for this modality. And it models the correlation instead of ignoring it.

**The dimension problem and its fix — measured, not assumed.** Estimating relationships between
14 properties needs more members than the smallest families have. `sklearn`'s robust estimator
doesn't *error* at n = 40 with 14 features, which is why this needs testing rather than
eyeballing: it returns an answer, just an unreliable one. Dropping 10% of a simulated family and
re-scoring, then asking whether the ordering survives (1.0 = identical, 0 = unrelated):

| family size | 14 features | 7 property classes |
|---|---|---|
| 40 | **0.66** | 0.93 |
| 60 | 0.80 | 0.95 |
| 130 | 0.96 | 0.98 |

At n = 40 with 14 features, **dropping four members substantially reshuffles who looks unusual**
— not usable. On the 7 property classes it holds up. So: score on the **7 classes**, which
already exist and are already the unit we explain results in. Above n ≈ 130 either works.

Worth noting this is the §5.1 stability criterion earning its place immediately — it settled a
design question in one test, before any of the real work.

**Attribution:** survives — Mahalanobis distance decomposes into per-property contributions
directly, no SHAP needed. Arguably more interpretable than SHAP, since it's exact rather than
estimated.

**Cost:** moderate. `sklearn` has `MinCovDet` and `EllipticEnvelope`.
**Priority: high — the strongest single candidate for Problem A.**

### A2 — Per-property tests, combined with a correlation correction

**Plain version:** test each property on its own, then combine the results into one verdict
while accounting for the fact that the properties aren't independent.

**Why it's attractive:** maximum transparency. You always know exactly which property fired and
by how much, because the per-property test *is* the primary signal rather than a
post-hoc explanation. The pipeline already computes per-feature z-scores for the driver display
— this promotes them from explanation to evidence.

**Risk:** combining correlated tests properly is fiddly, and this is weaker than A1 at catching
outliers that are unremarkable on every single property but odd in combination — which is
exactly the subtle case we most want. **Best as a companion to A1, not a replacement.**
**Priority: medium.**

### A3 — Keep IsolationForest, fix only its calibration

**Plain version:** leave the detector alone; replace only the step that turns its score into a
probability, by learning what "normal" scores look like from the data itself.

**Why consider it:** by far the cheapest option, keeps SHAP attribution and every existing
driver display untouched, and physchem is already the best-behaved axis. This is the
minimum-change path and it may be enough.

**Limitation:** doesn't touch the correlation problem or the arbitrary weights.
**Priority: high — the cheap baseline every other option must beat.**

### A4 — Depth in the measurement space

**Plain version:** instead of "how far from the centre", ask "how deeply buried in the cloud is
this protein?" Depth runs from 0 (right at the edge) to about 0.5 (dead centre) and is **bounded
and scale-free**, so it's comparable across families with no standardisation at all.

**Why it's appealing:** kills faults A2, A3 and A4 in one move for this modality, same as it
does for Problem B — so both problems could share one philosophy, which is worth something for
explaining the pipeline.

**Risk:** depth at 14 dimensions with 40 members is thin; needs dimension reduction first, and
some depth variants are slow. Attribution is less natural than A1's.
**Priority: medium — appealing for consistency with Problem B, needs a feasibility check.**

### A5 — Revisit the feature weights honestly

**Plain version:** the four down-weighted properties are down-weighted by judgement. Either
justify that from the data or drop it.

This isn't a scoring method, it's a loose end — but it's cheap to check (score with and without
weights, see if anything moves) and it's the kind of unexamined choice that's embarrassing when
someone asks. **Priority: low effort, do it opportunistically.**

---

## 4. Problem B — outliers in a network of pairwise distances

**What we want:** the member sitting at the edge of the family's network — evolutionarily or
structurally.

**Current method for both:** average each member's distance to all others, then standardise
against the family's spread.

**What's wrong:** everything documented in `README.md` §6, plus the bigger point from §0 — one
average per member discards the entire structure of the matrix. Two specific failures the
average cannot distinguish:

- a member genuinely far from *everyone* (what we want), versus
- a member close to a small sub-clade but far from a large dense clique elsewhere — which
  produces a high average without the member being unusual at all.

**That second case is a false-positive mechanism the current method cannot see**, and it should
be common: any family with two sub-clades of unequal size manufactures it.

### B1 — Rank-based peripherality

**Plain version:** stop asking "how far?" and ask "how far, compared to everyone else here?"
Ranks are unit-free, so they're comparable across families by construction — no yardstick to
divide by, nothing that can be near zero.

#### B1a — a member's ordinal position. **Rejected — tested and dead.**

The obvious version: rank the members by average distance, and "3rd most distant of 60" is your
statistic. It has the comparability property, and the probability is exact combinatorics — if a
member is exchangeable with its 59 relatives, the chance it is the most distant of 60 is exactly
1/60.

**But its evidence has a hard ceiling of 1/n, and 1/n is nowhere near small enough.** With
44,504 tests in the corpus, BH needs p below 0.05/44,504 = 1.1×10⁻⁶ for the top-ranked test.
The most favourable group we have (n = 172) bottoms out at p = 0.0058. Giving *every* group a
perfect outlier and running BH: **smallest achievable q anywhere in the corpus = 0.90, and zero
results pass.** A member's ordinal position carries only about log₂(n) bits — roughly 6 bits at
our group sizes — and that is not enough to be significant at this scale, no matter how extreme
the biology.

This is the same reason `README.md` §4 rejected per-group permutation p-values. It applies to
any statistic whose support is the n possible positions.

#### B1b — rank the DISTANCES, not the members. **This is the live option.**

A member has n−1 distances, and each can be ranked among all n(n−1)/2 pairwise distances in the
family. Sum those ranks (a Wilcoxon-type statistic). The null depends only on n, which we know
exactly, and its support is near-continuous — so the resolution problem vanishes:

| family size | pairs | ceiling on evidence, ordinal rank | ceiling on evidence, rank sum |
|---|---|---|---|
| 40 | 780 | p = 0.025 | p = 3×10⁻²⁶ |
| 75 | 2,775 | p = 0.013 | p = 3×10⁻⁴⁹ |
| 172 | 14,706 | p = 0.0058 | p = 1×10⁻¹¹² |

Still unit-free, so still comparable across families; still an exact null, so no reliance on the
`erfc` formula that breaks above 39.

**And note what fixes it:** using more of the distance matrix. That is the same complaint as §0
— that we collapse 1,770 distances to one number before scoring. The resolution problem and the
information-discarding problem have one solution, which is a good sign we're pointed the right
way.

**What we still give up:** effect size. A rank statistic says a member's distances are
systematically high, not that they're *dramatically* high. **Report the rank p-value and the raw
distance gap as separate columns** — significance and magnitude are different questions and
fusing them into one number is what produced the structural mess in the first place.

#### TESTED ON REAL DATA — both headline claims failed

`scorers/rank_sum.py`, the same 48 real structural families used everywhere else.

**1. The "exact null" is not exact, and the error is large.** The table above assumes a member's
n−1 distances are a uniformly random subset of the family's N ranks — the Wilcoxon null. They are
not: they all share an endpoint, so they rise and fall together. If a member is peripheral, *all*
its distances are large at once. Measuring it directly — the within-family SD of the standardised
rank-sum z, which must be ~1.0 if the null holds:

| | median | IQR | range |
|---|---|---|---|
| SD of rank-sum z within a family | **4.40** | 3.71–4.94 | 2.18–6.72 |

The theoretical variance is **~4.4× too small**, so the closed-form p-values are wildly
anti-conservative. **This is the same failure as the current method** — manufactured significance
— reached by a different route, and it voids the p = 3×10⁻²⁶ / 1×10⁻¹¹² column above. Those
numbers should not be quoted.

**2. "Comparable across families by construction" also fails.** Measured with the same A3 fan
(p90/p10 of per-family IQR, unit-free, so fair across statistics):

| | A3 fan |
|---|---|
| physchem (reference) | 1.40 |
| **current, log1m** | **1.61** |
| rank fraction, raw statistic | 1.93 |
| rank sum, standardised | 2.17 |

The raw rank fraction is reported separately on purpose: standardising by the broken variance
would have meant the fan was measuring the standardisation rather than the statistic. It isn't —
**even the bare rank statistic is less comparable than the rescaled current method.** Being
unit-free turns out not to imply being comparable, because family size still shapes the
distribution.

**What it does do:** it disagrees. At equal flag counts, Jaccard agreement with the current method
is **19%** (32 shared, 69 each-only) — this is a substantively different answer, not a tidier
version of the same one. And it is slightly more robust to the realistic perturbation: 86%
retention under a clade drop against the current method's 82%, the one criterion it wins.

**Priority: downgraded to medium, and it now needs the same empirical null as everything else.**
Its distinguishing advantage — a free, exact, high-resolution null — does not exist. What remains
is a scale-free statistic that uses the whole matrix, which is still worth something, but it no
longer short-circuits B3. B1a remains closed.

### B2 — Local Outlier Factor

**Plain version:** compare how crowded a member's own neighbourhood is with how crowded its
neighbours' neighbourhoods are. A member in a sparse pocket surrounded by dense regions is an
outlier. The output is a **ratio**, so ~1 means normal and >1 means peripheral, and it means the
same thing regardless of how tight the family is overall.

**Why it fits our problem unusually well:** LOF was designed for exactly the situation that
breaks us — data where different regions have genuinely different densities. "Some families are
conserved and some are variable" is that situation. And because it's a local comparison, **it
correctly handles the two-sub-clade false positive** that defeats the current average.

**Cost:** low; `sklearn` has it, and it accepts a precomputed distance matrix, so it drops
straight onto our data.

#### TESTED ON REAL DATA — the claim above did NOT hold

`scorers/lof_vs_current.py`, 48 families sampled across the flag-rate range, real pairwise TM
matrices. LOF's threshold was calibrated to flag the **same total** as the current method, so
the question was where flags move, not how many.

| | predicted | observed |
|---|---|---|
| flags in more-split families | fall | **rise** (137 → 155) |
| flags in less-split families | rise | **fall** (227 → 209) |

Three follow-ups, all negative:

1. **Subfamily structure is not what drives whole-family flagging.** Spearman(separation, flag
   rate) = **−0.12** — weak, and the *opposite* sign to the hypothesis. Heavily-flagged families
   are slightly more *homogeneous*, which is consistent with the cause we already documented in
   `README.md` §6: a uniform family has a tiny MAD and z explodes. The mechanism was never
   subfamily structure.
2. **Neighbourhood size is not the explanation.** k = 5, 10, 20, 40 all give the same picture
   (130/234 through 155/209). The parameter I flagged as load-bearing isn't.
3. **LOF is not a per-family quota** — the "top X of every family" objection. Spread of
   per-family flag rate: current SD 10.6, LOF SD **10.5**, with 11 families still flagging
   nothing. So it does not level everything. **But that also means it does not improve
   comparability**, which was the other reason to want it.

**Why the simulation misled:** the `two_clades` case I built had subfamily sizes and separations
I chose, and the neighbourhood size happened to sit inside the smaller subfamily. It encoded the
hypothesis rather than the data. A simulated control is only worth what its generating model is
worth, and mine wasn't checked against the real matrices first.

**Where that leaves LOF:** it changes *which* members are flagged substantially (in the heavy
stratum 244 → 176, in the never-flagged stratum 0 → 60) but is not better on any aggregate
measure tested. Whether its different choices are *better* cannot be settled without either
ground truth or the stability criterion — **which is exactly the step §7 said to run first, and
which I skipped to build this.** Do stability before revisiting LOF.

**Priority: downgraded to medium, and blocked on stability.**

### B3 — Depth on the distance matrix

**Plain version:** the same "how deeply buried" idea as A4, computed directly from distances
without needing coordinates. Bounded, scale-free, comparable across families.

#### TESTED — `scorers/local_structure.py`. Closed, along with B4 and B7.

Implemented as **lens depth**: the fraction of pairs (i,j) whose "lens" contains member k, i.e.
how often k sits *between* two others (`d(k,i) < d(i,j)` and `d(k,j) < d(i,j)`). Bounded [0,1],
scale-free, uses every triple — the strongest form of "use the whole matrix".

**First, an algebraic result that closes most of this section at once.** Every *centre-based*
whole-matrix measure reduces to the mean. Classical MDS gives the squared distance from the true
centroid as

    b_ii = (1/n) Σ_j d²_ij − (1/2n²) Σ_jk d²_jk

and the second term is **constant within a family**, so ranking by distance-from-centroid is
ranking by mean squared distance. Kernel mean embeddings have the same structure. Measured on 48
real families against the mean:

| method | uses | ρ vs mean | same top-1 |
|---|---|---|---|
| eigenvector centrality | whole similarity graph | **1.000** | 48/48 |
| rank sum (B1b) | all n(n−1)/2 pairs | 0.993 | 46/48 |
| MDS centroid (B4) | all pairs, double-centred | 0.970 | 47/48 |
| lens depth (B3) | all triples | 0.938 | 29/48 |
| nearest neighbour | closest relative only | 0.604 | 25/48 |

**So §0's headline complaint — that collapsing 1,770 distances to one mean discards the
structure — is wrong.** The discarded structure does not change the ordering. The mean is not a
lazy shortcut; it is within a monotone transform of the canonical answer. That retires B4
(coordinates) and B7 (graph measures) too: both are centre-based and land in the same place.

**What genuinely differs is local structure**, and the case for adding it rested entirely on one
mechanism: a member close to a small sub-clade but far from a large clique gets a high mean
without being unusual. Testing whether any local statistic catches it — disagreement with the
mean should grow with subfamily separation:

| statistic | ρ(disagreement, separation) | p |
|---|---|---|
| median | 0.213 | 0.147 |
| nearest neighbour | 0.140 | 0.341 |
| lens depth | 0.183 | 0.214 |

**No relationship, for any of them.** This is the *second* independent failure of the sub-clade
hypothesis — `lof_vs_current.py` already found ρ(separation, flag rate) = −0.12. Power at n = 48
families is 81% for ρ = 0.4 and 55% for ρ = 0.3, so a moderate effect is ruled out; a weak one
could still hide.

**Stability, and a prediction of mine that was backwards.** I expected nearest neighbour to be
the least stable, resting as it does on a single closest relative. Under the *realistic*
perturbation it is the most stable of all four:

| statistic | clade-drop rank ρ | top-5 kept |
|---|---|---|
| nearest neighbour | **1.000** | **100%** |
| mean | 0.993 | 95% |
| median | 0.985 | 92% |
| lens depth | 0.981 | 85% |

Mechanism verified directly: under a clade drop only **0.8%** of survivors lose their nearest
neighbour, against 10.5% under a random drop — because a member's nearest neighbour is nearly
always inside its own clade, so a coherent drop removes both together. Random resampling breaks
neighbour relationships; the realistic perturbation does not.

**Verdict: rank on the mean (or median), and add nothing.** Not for want of alternatives — four
were built and measured. The centre-based ones are the mean by another name, and the local ones
have no demonstrated problem to solve. If a sub-clade artifact is ever actually demonstrated,
nearest neighbour is the statistic to add, on stability grounds — not lens depth.

**Priority: closed.** B3, B4 and B7 all resolve here.

### B4 — Turn distances into coordinates, then use standard multivariate methods

**Plain version:** a distance table can be converted into a set of coordinates that reproduce
those distances (this is what the pipeline's existing PCA plots already do for visualisation).
Once you have coordinates you can use the whole standard toolkit — including robust Mahalanobis
from A1, giving both problems one method.

**Attractive because:** it unifies Problems A and B. One statistical story for the whole
pipeline is worth real communication value.
**Risk:** the conversion is lossy and needs a choice of how many dimensions to keep; a poor
choice can invent or hide outliers. Must be validated, not assumed.
**Priority: medium — highest upside, highest risk.**

### B5 — For patristic only: use the tree, not just the distances

**Plain version:** patristic distances come from a tree, and we're ignoring the tree. Rather
than "is this leaf's average distance large", ask the question a phylogeneticist would: **is
this leaf's own branch unusually long?** A leaf in a small early-branching clade has a large
average distance while having a perfectly ordinary branch of its own — the current method calls
that an outlier, and it isn't one.

**Why this matters beyond statistics:** it changes what patristic peripherality *means*, from
"far from the others" to "evolving unusually fast", which is a far more defensible claim and one
with established tests behind it.

**Cost:** moderate — the per-domain trees are already written, so the inputs exist.
**Priority: high, and note it's the only option that could make the patristic axis mean
something we'd actively want to claim.** Distinct from the PGLS question, which is about
non-independence between members; this is about the statistic itself.

### B6 — Leave-one-out influence

**Plain version:** peripherality as "how much does the family's overall shape change if we
remove this member?" A member whose removal barely matters is typical; one whose removal
noticeably shrinks the family's spread is peripheral.

**Appeal:** intuitive, and it naturally gives an effect size in units anyone can interpret.
**Risk:** with several outliers in one family they mask each other; needs an iterative version.
**Priority: medium — good as a cross-check on whatever wins, since it's a different lens.**

### B7 — Graph measures on a nearest-neighbour network

**Plain version:** build a network linking each member to its closest relatives, then use
network position — few connections, or far from the centre in hops — as peripherality.

**Priority: low.** Mostly a coarser version of B2 with an extra arbitrary choice (how many
neighbours to link), and no clear advantage over it. Listed for completeness so we don't
rediscover it later and think it's new.

---

## 5. How we decide — the criteria, fixed before we look

Without labelled truth, "better" has to be defined in advance or every option will look good in
whichever light we happen to shine on it. Four criteria, in priority order:

### 5.1 Stability — the primary criterion

**Drop a random 10% of a family and re-score. Does the same member still get flagged?**

A method that flags different proteins depending on which relatives happen to be in the run is
not measuring a property of the protein. This is model-free, needs no ground truth, and is the
single most informative check available. **It also tests something we've never tested and that
directly threatens published candidates**: our runs vary in species composition, so if scores
aren't stable under resampling, candidate lists aren't reproducible between runs.

#### RESULT — the current method is stable. I expected it not to be.

`scorers/stability.py`. 48 real structural families (n ≥ 25), scores recomputed from the
**distance matrix** each time, so both effects are captured: dropping a member changes the
group's median/MAD *and* changes every remaining member's mean-distance statistic.

| resampling | flagged members that stay flagged | clean members newly flagged | overlap of flag sets |
|---|---|---|---|
| random 10% | 96% | 0.6% | 83% |
| random 20% | 94% | 0.8% | 78% |
| **whole clade, ~11%** | **92%** | **1.1%** | **72%** |

The clade drop is the realistic one — runs differ by species, and species are related, so a real
change removes a related block rather than a random scatter. It is the harshest of the three on
every metric, but retention still holds above 90%.

*Provenance note (2026-08-27):* the first version of this table was produced by a script that was
never saved, and the numbers above are from the rebuild. They differ in the third significant
figure — the original recorded 92 / 90 / 90% retention and 88 / 85 / 80% overlap, and a 1.9%
clade new-flag rate against the rebuild's 1.1%. The clade-selection rule is the likely source
(the rebuild cuts the family's own dendrogram at k = 2..10 and keeps clusters within ±60% of an
11% target; the original's rule is unrecoverable). **The conclusion is unaffected** — retention
>90% under every scheme, clade harsher than random — but the rebuild's numbers are the ones with
a script behind them and supersede the originals.

**Cost of the log1m rescale, which was not previously measured.** Running both scales through the
identical test shows the rescale trades some stability for its comparability gain:

| | random 10% retention | clade retention | clade overlap |
|---|---|---|---|
| `neg_tm` (old scale) | 96% | 92% | 72% |
| `log1m` (shipped) | 91% | **82%** | 69% |

Compressing the extremes moves members closer to the 3.5 line, so flags flip more readily. A 10
point drop in clade retention is a real cost and is not an argument to revert — the fan and
underflow gains are larger — but it belongs in the record, and it raises the value of eventually
replacing the fixed 3.5 cutoff rather than tuning the scale underneath it.

**Read it as two different statements.** An individual flagged candidate is robust: ~90% survive
a clade being removed. The flag *set* is less so: ~20% of it changes identity, almost all of that
being new members appearing rather than existing ones dropping out.

**Consequence for this whole document: "candidate lists don't reproduce between runs" is
withdrawn as an argument for replacing the scorer.** It was one of my main reasons for expecting
the current method to fail, and it doesn't. What remains genuinely broken is unchanged —
comparability (z = 3.5 means different things in different families), the fabricated p-values,
and whole-family flagging. Those are faults of the *threshold and the null*, not of the
statistic. That argues for fixing the cutoff first and leaving the statistic alone.

**Scope:** structural only. Physchem needs the feature tables (IsolationForest must be refitted,
not just re-standardised) and patristic needs its own distance matrices — neither extracted yet.
Families with fewer than 25 members are untested and are the ones most likely to be unstable.

### 5.2 Recovery of planted outliers

Simulate families with known outliers planted at known strengths and see which methods find
them, across a range of family tightness. The machinery exists in
`diagnostics/contamination_sweep.py`. Gives a genuine power comparison — with the caveat that it
rewards whichever method matches how we chose to plant them, so it's a supporting criterion,
never the deciding one.

### 5.3 Comparability across families

The A3 fan measure already in use, reported for every option. Options that are comparable by
construction (B1, B2, B3, A4) should score near-perfectly; if they don't, something is wrong
with our implementation and we want to know.

### 5.4 Agreement, and honest disagreement, with what we have

For each option: how many current gold-tier candidates survive, and — more informative — **what
does it flag that we currently miss?** A method that merely reproduces the current answer more
defensibly is worth adopting; one that surfaces plausible candidates we've been blind to is
worth much more. Any newly-flagged protein gets scoped like any other candidate before it
counts as evidence for the method.

---

## 6. The harness — built

`testbed/scorers/families.py`. A scorer is any function of the same shape:

```
scorer(distance_matrix)  ->  per-member score      # higher = more peripheral
```

so every option goes through the identical test on the identical families. What it provides:

| | |
|---|---|
| `load_sample()` | the 48-family stratified sample, with distance matrices |
| `load_matrix()` | `1 − TM` matrix per family, cached as `.npz` under `data/matrices/` |
| `current_z(D, scale)` | the production scorer, recomputed from the matrix; `scale="neg_tm"` gives pre-rescale behaviour |
| `stability.run_scheme(fams, scheme, scorer, ...)` | §5.1 resampling against any scorer |
| `rank_sum.fan(...)` | §5.3 comparability, unit-free so it is fair across statistics |

Families are sampled **stratified by current flag rate**, not uniformly — a uniform sample is
dominated by the quiet middle and would under-represent both the never-flagged families and the
pathologically-flagged ones, which are the two ends any replacement has to handle.

Matrices are cached because pulling ~50 families from S3 takes minutes and every scorer wants
the same ones. Delete `data/matrices/` to force a refetch.

This is what makes the exploration genuinely reversible: **the choice of scorer becomes a
parameter rather than an architecture.** If we adopt something and regret it in three months,
reverting is a config change and a re-run.

*Known wart:* `lof_vs_current.py` predates this module and still carries its own copies of
`load_pairs` / `to_matrix`. Left alone deliberately so its recorded results stay reproducible
from the code that produced them; fold it in next time that file is touched.

---

## 7. Suggested order

Cheap and high-information first, so we learn the most before committing to anything.

| | Do | Status |
|---|---|---|
| 1 | The harness + **stability test on the current method** | **done** — `families.py`, `stability.py`. Current method is stable; the "lists don't reproduce" argument is withdrawn. |
| 2 | **B1b (rank sums)** and **B2 (LOF)** for patristic + structural | **done for structural** — both underperformed. Neither is comparable-by-construction in practice, and B1b's exact null is wrong by ~4.4×. Patristic not yet run (needs its own matrices extracted). |
| 3 | **A3 (recalibrate IsolationForest)** and **A1 (robust Mahalanobis)** for physchem | next. A3 is the minimum-change baseline; A1 is the strongest candidate. Run them together so the comparison is direct. |
| 4 | **B5 (branch-length test)** for patristic | Highest conceptual payoff — it's the option that could make the patristic axis worth claiming. |
| 5 | **B4 (coordinates)**, **A4/B3 (depth)** | Higher risk, higher upside; worth trying once the cheap options have set the bar. |
| 6 | A2, A5, B6, B7 | Cross-checks and loose ends. |

**What steps 1 and 2 did to the plan — the scale-free bet did not pay off.** The premise of this
document (§0) was that the standardise-against-family-spread step causes our faults, and that
statistics which are comparable *by construction* would dissolve A2/A3/A4 together. Two such
statistics have now been measured against real families, and **neither is actually comparable**:

| | A3 fan (1.0 = perfect) |
|---|---|
| physchem reference | 1.40 |
| current method, log1m | **1.61** |
| rank fraction (B1b) | 1.93 |
| LOF (B2) | no improvement on per-family flag-rate spread: SD 10.6 → 10.5 |

Being unit-free does not make a statistic comparable across families — family size and shape
still drive the distribution. That was the load-bearing assumption and it was wrong.

**Consequence: `README.md`'s B2 (resolution gate) and B3 (empirical null) are back to being the
main line of work, not contingent on this exploration.** The hoped-for shortcut — a scorer needing
no transform, no divisor floor and no empirical null — does not exist among the options tested.
B1b in particular now needs an empirical null of its own, so it competes with the current method
on even terms rather than skipping the hard part.

Two things worth keeping from the exploration: the harness itself, which made each of these tests
a day rather than a week; and the finding that these methods **disagree substantially** with the
current one (B1b Jaccard 19% at equal flag counts). That disagreement is unresolved and is what a
ground-truth benchmark (§5.2, or better, a real DMS/fluorescent-protein set) would settle.

**Superseded by `PLAN_EMPIRICAL_NULL.md`.** This file stays as the record of what was tried and
why it was dropped; steps 3–6 of the table above are folded into that plan.

**And that 19% disagreement will not be resolved.** The project has decided against a ground-truth
benchmark, so there is no way to tell whether the current method or rank sums is closer to right.
We keep the current method because it wins on the internal criteria — a defensible reason, and not
the same as being correct. Recorded in `PLAN_EMPIRICAL_NULL.md` §3.2.

---

## 8. Not doing, and why

- **Neural embeddings / UMAP / t-SNE for the distance matrices.** They don't preserve distances,
  so outlier claims from them aren't defensible. Fine for a figure, not for evidence.
- **Capping or winsorising scores.** Tidies the numbers, leaves the probabilities just as wrong.
  Already rejected in `README.md` §4 and still rejected.
- **PGLS / phylogenetic non-independence.** Still out of scope, still for the same reason: it
  changes what the score means rather than whether the scoring is sound. B5 is not this.
- **Pooling modalities into one score.** Rules out by ground rule 4, and the reason stands —
  the three axes fire for different biological reasons and a combined number would hide which.
