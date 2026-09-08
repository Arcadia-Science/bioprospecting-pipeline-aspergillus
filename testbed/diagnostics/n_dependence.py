#!/usr/bin/env python3
"""A4 support — does the null distribution of MAD-z depend on group size?

    conda run -n aspergillus-bioutility-env python testbed/diagnostics/n_dependence.py

**Why this runs before anything else in PLAN_EMPIRICAL_NULL.md §4.2.** That section
asks "one null, or many?" and says to settle it *before* fitting, because the answer
decides what "the null" even means: a single corpus-wide reference distribution, or
one per group-size stratum (which changes the architecture — more parameters to carry
through the reduce step). This script answers it.

**What it does.** Draws synthetic groups that contain NO real outliers, at a grid of
sizes, and scores them with the pipeline's own `_mad_z`. Everything that comes out is
null by construction, so the resulting spread of z *is* the null distribution for that
group size. Compares it with the standard normal the pipeline currently assumes.

**Why simulation rather than a formula.** `_mad_z` divides by the MAD, which is itself
estimated from the same handful of values. At small n that divisor is noisy, and
dividing by a noisy number produces a heavier tail than the standard normal predicts —
`null_reference.py` already measured the consequence: under a pure null, ~5% of groups
contain a member above z = 3.5 where normal theory says ~1.6%. No closed form captures
that, because the culprit is the estimator, not the data. Simulating the estimator does.

**Two questions, and the second is the one that decides the architecture.**

  1. *Does the null depend on n at all?* Almost certainly yes, in the direction above.
  2. *Does it depend on n across the range this corpus actually occupies?* Real group
     sizes are concentrated — median 75, interquartile 70–78 — so a null fitted at
     n ≈ 75 may serve the great majority of rows even if the n-dependence is real. A
     per-n null is only worth its cost where enough rows sit at sizes whose null
     differs materially.

So the output is weighted by the observed size distribution, not just plotted against
n. A large effect at n = 10 matters little if almost nothing sits at n = 10.

**Shapes.** `--shape normal` (default) draws from N(0, 1), matching `null_reference.py`,
and is therefore modality-independent — one table covering every modality. `--shape
empirical` instead learns the within-family shape from the real data per modality
(each group trimmed of its top `--trim` fraction to remove plausible real outliers,
then standardised by that group's own median/MAD and pooled). That distinguishes
n-dependence intrinsic to `_mad_z` from n-dependence caused by assuming normality —
a distinction §4.2 will need when it picks between N1 and N2.

Reports, per (shape, n): the null's 95th/99th/99.9th percentile of member z, the
probability that a group contains at least one member at or above the 3.5 threshold,
and the median per-group maximum. Writes `results/n_dependence.csv` and
`results/n_dependence.png`.

**What this does NOT do.** It assumes members within a group are independent draws.
They are not — they are related by evolution, so a group of 75 carries fewer than 75
independent observations, and every null built this way is somewhat over-confident.
That is `PLAN_EMPIRICAL_NULL.md` §4.24 (B4), deliberately out of scope here. The
n-dependence question is separable from it: dependence changes the effective n, which
is a reason to answer "how does the null move with n" carefully, not a reason to skip it.
"""

from __future__ import annotations
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "pipeline"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from aspergillus_bioutility.lib.patristic_peripherality import (  # noqa: E402
    _patristic_z_input,
)
from aspergillus_bioutility.lib.peripherality_common import _mad_z  # noqa: E402
from aspergillus_bioutility.lib.structural_peripherality import (  # noqa: E402
    _structural_z_input,
)
from plot_z_spread import (  # noqa: E402
    CMAP,
    INK,
    MODALITIES,
    MUTED,
    RESULTS,
    Z_THRESHOLD,
    load,
    style,
)
from scipy.stats import norm  # noqa: E402

#: Group sizes to simulate. Spans the observed range (10–177) with the dense region
#: 70–80 resolved, since that is where most of the corpus sits and therefore where a
#: single-null approximation would have to hold.
N_GRID = (10, 14, 20, 26, 35, 45, 60, 70, 75, 80, 90, 110, 140, 175)

#: The smallest group the pipeline will score (`MIN_LEAVES_FOR_PERIPHERALITY`,
#: `MIN_MEMBERS`). Real rows below this have no z and are excluded from the weighting.
MIN_SCORED_N = 4

#: A per-n null is worth its architectural cost only if the null it implies differs
#: materially from the one fitted at the corpus median. "Materially" here is a factor
#: on the false-positive rate at the operating threshold — 2x means a group at that
#: size is twice as likely to throw a spurious flag as the median group.
FPR_RATIO_MATERIAL = 2.0

#: A pooled empirical shape wider or more skewed than this is not a plausible null: it
#: has been contaminated by the between-family variation in the MAD divisor rather than
#: describing within-family spread. See `empirical_pool` and the `--shape empirical`
#: warning — the verdict is suppressed when this trips, because it would be an artefact.
POOL_SD_IMPLAUSIBLE = 3.0
POOL_SKEW_IMPLAUSIBLE = 5.0

#: The companion test for question (b) in `weight_by_corpus`: a shift in the null's
#: 99.9th percentile large enough to misprice a tail p-value. 0.5 z units is roughly
#: an order of magnitude in p out where the candidates live.
TAIL_SHIFT_MATERIAL_Z = 0.5

#: Which end of each modality's RAW statistic means "peripheral", mirroring
#: `triage._RAW_STATISTIC`. Structural is inverted: low mean_tm = divergent.
PERIPHERAL_HIGH = {"physchem": True, "patristic": True, "structural": False}

#: Reused from `triage.DEGENERATE_MAD_FRACTION` — a group whose MAD falls below this
#: fraction of the corpus median MAD has a divisor that is not measuring a comparable
#: quantity. Production marks them; the null must exclude them.
DEGENERATE_MAD_FRACTION = 0.01


def _basis(m: str, raw: np.ndarray) -> np.ndarray:
    """`raw` on the scale the pipeline MAD-z's, oriented so HIGH means peripheral.

    Only physchem z-scores its raw statistic directly. Structural z-scores
    `log(1 - mean_tm)` (`STRUCTURAL_Z_SCALE`) and patristic `sqrt(mean_dist)`
    (`PATRISTIC_Z_SCALE`); both are already oriented so divergent gives a high
    value, so neither needs an extra negation.
    """
    v = np.asarray(raw, dtype=float)
    if m == "structural":
        return _structural_z_input(v)
    if m == "patristic":
        return _patristic_z_input(v)
    return v if PERIPHERAL_HIGH.get(m, True) else -v


def _null_draws(rng: np.random.Generator, n: int, pool: np.ndarray | None) -> np.ndarray:
    """One synthetic group of `n` members containing no real outlier.

    `pool=None` draws from N(0, 1). Otherwise resamples the pooled empirical shape,
    which is already median/MAD-standardised, so re-applying `_mad_z` is close to
    idempotent and the group's spread reflects the real within-family shape.
    """
    if pool is None:
        return rng.standard_normal(n)
    return rng.choice(pool, size=n, replace=True)


def empirical_pool(m: str, *, trim: float) -> np.ndarray:
    """The within-family shape of `m`, learned from real groups.

    Each group is trimmed at its PERIPHERAL end by `trim` — the plausible genuine
    outliers, which must not be allowed to define the null — transformed onto the scale
    the pipeline's z actually divides by, standardised by that group's own median/MAD via
    `_mad_z`, and pooled.

    Two corrections that a naive version of this gets wrong, both found by running it:

    * **Which end to trim is modality-dependent.** Peripheral means HIGH `iso_score` and
      HIGH `mean_dist`, but LOW `mean_tm` (`PERIPHERAL_HIGH`). Trimming the top of
      `mean_tm` removes the most CONSERVED members and leaves the divergent ones in,
      which is how the first run produced a pooled skew of -28 for structural.
    * **Degenerate groups have to be excluded.** A group whose MAD is a rounding error
      returns astronomical z (patristic OG0001458: MAD 3e-6, z = 49,092), and pooling
      those swamps the shape — the first run gave patristic a pooled SD of 551 and a
      99.9th percentile of 11,588. This reuses the production rule from
      `triage.DEGENERATE_MAD_FRACTION`: drop groups whose MAD on the z basis is under 1%
      of the corpus median MAD. They are marked, never dropped, in production; here they
      must be dropped, because the question is what a NORMAL group looks like.
    """
    df = load(m)
    df = df[df.z.notna() & (df.n_group >= MIN_SCORED_N)]

    # Pass 1: per-group MAD on the z basis, to find the degenerate groups.
    groups, mads = [], []
    for key, g in df.groupby(["orthogroup", "domain"], sort=False):
        v = _basis(m, pd.to_numeric(g["raw"], errors="coerce").dropna().to_numpy())
        if len(v) < MIN_SCORED_N:
            continue
        groups.append((key, v))
        mads.append(float(np.median(np.abs(v - np.median(v)))))
    if not groups:
        raise SystemExit(f"{m}: no group had >= {MIN_SCORED_N} scored members")
    corpus_median_mad = float(np.median(mads))
    floor = DEGENERATE_MAD_FRACTION * corpus_median_mad

    # Pass 2: trim the peripheral end of each surviving group and pool.
    out, n_degenerate = [], 0
    for (_key, v), mad in zip(groups, mads, strict=True):
        if not np.isfinite(mad) or mad < floor:
            n_degenerate += 1
            continue
        k = int(np.ceil(trim * len(v)))
        s = np.sort(v)
        # `_basis` is oriented so HIGH means peripheral for every modality, so the
        # peripheral end is always the top after transformation.
        kept = s[: len(s) - k] if k else s
        if len(kept) < MIN_SCORED_N:
            continue
        z = _mad_z(kept)
        out.append(z[np.isfinite(z)])
    if not out:
        raise SystemExit(f"{m}: no group survived trimming at trim={trim}")
    if n_degenerate:
        print(
            f"[shape] {m}: excluded {n_degenerate} degenerate group(s) "
            f"(MAD < {DEGENERATE_MAD_FRACTION:.0%} of corpus median {corpus_median_mad:.3g})"
        )
    return np.concatenate(out)


#: Tail probabilities the null table records a z for, so an observed z can be
#: converted to "how far into the null for a family of this size" by interpolation.
#: A ladder rather than a fitted curve: no shape is assumed anywhere, and an entry
#: finer than the simulation can resolve is left empty instead of extrapolated.
TAIL_LADDER: tuple[float, ...] = (
    0.5,
    0.2,
    0.1,
    0.05,
    0.02,
    0.01,
    5e-3,
    2e-3,
    1e-3,
    5e-4,
    2e-4,
    1e-4,
    5e-5,
    2e-5,
    1e-5,
    5e-6,
    2e-6,
    1e-6,
)


def simulate(n: int, *, reps: int, seed: int, pool: np.ndarray | None) -> dict:
    """Null distribution of `_mad_z` for groups of size `n`, over `reps` groups.

    Returns the summary statistics plus `tail_<p>` keys giving the null z at each
    `TAIL_LADDER` probability — the raw material for the lookup table. `main`
    separates the two; the ladder costs one extra `np.quantile` on data already
    in memory.
    """
    rng = np.random.default_rng(seed)
    all_z = np.empty(reps * n, dtype=float)
    max_z = np.empty(reps, dtype=float)
    for i in range(reps):
        z = _mad_z(_null_draws(rng, n, pool))
        all_z[i * n : (i + 1) * n] = z
        max_z[i] = np.nanmax(z)
    finite = all_z[np.isfinite(all_z)]

    # A tail of p is only measurable if enough draws sit beyond it. Require at
    # least 10 expected exceedances, so the recorded z is not one lucky draw.
    resolvable = 10.0 / len(finite)
    ladder = {
        f"tail_{p:g}": (float(np.quantile(finite, 1.0 - p)) if p >= resolvable else np.nan)
        for p in TAIL_LADDER
    }
    return {
        "n": n,
        "reps": reps,
        "p95": float(np.quantile(finite, 0.95)),
        "p99": float(np.quantile(finite, 0.99)),
        "p999": float(np.quantile(finite, 0.999)),
        "p9999": float(np.quantile(finite, 0.9999)),
        "median_max_z": float(np.median(max_z)),
        "max_max_z": float(np.nanmax(max_z)),
        # The operationally meaningful number: how often a wholly-null group of this
        # size throws at least one flag at the shipped threshold.
        "pct_groups_flagging": float(np.mean(max_z >= Z_THRESHOLD) * 100),
        # Same, per member, against what the standard normal claims.
        "member_fpr": float(np.mean(finite >= Z_THRESHOLD)),
        # Finest tail this many draws can measure; the lookup table's ceiling.
        "resolution": resolvable,
        **ladder,
    }


def emit_null_table(sim: pd.DataFrame, path: Path) -> pd.DataFrame:
    """Write the long-format null lookup table: one row per (shape, n, tail, z).

    This is the artefact the calibrated score reads — `families.calibrated` in the
    testbed, and eventually `lib/null_reference.py` in production. Long format
    rather than one column per tail so adding a rung to `TAIL_LADDER` does not
    change the schema, and rows the simulation could not resolve are simply absent
    rather than present-and-empty.
    """
    ladder_cols = [c for c in sim.columns if c.startswith("tail_")]
    long = sim.melt(
        id_vars=["shape", "n", "reps", "resolution"],
        value_vars=ladder_cols,
        var_name="tail",
        value_name="z",
    )
    long["tail"] = long["tail"].str.removeprefix("tail_").astype(float)
    long = long.dropna(subset=["z"]).sort_values(
        ["shape", "n", "tail"], ascending=[True, True, False]
    )
    long.to_csv(path, index=False)
    return long


# The consumer of this table — `calibrate` — lives in `testbed/scorers/families.py`
# alongside the other scorers, not here: this module is the table's GENERATOR, and
# importing it would drag matplotlib and the plotting module into every scorer run.


def real_size_distribution() -> pd.DataFrame:
    """Observed group sizes per modality, for weighting. One row per (modality, group)."""
    rows = []
    for m in MODALITIES:
        df = load(m)
        df = df[df.z.notna() & (df.n_group >= MIN_SCORED_N)]
        g = df.groupby(["orthogroup", "domain"], sort=False).agg(
            n=("n_group", "first"), rows=("z", "size")
        )
        g["modality"] = m
        rows.append(g.reset_index())
    return pd.concat(rows, ignore_index=True)


def weight_by_corpus(sim: pd.DataFrame, sizes: pd.DataFrame) -> pd.DataFrame:
    """For each modality, what share of real groups/rows sits at a size whose null
    false-positive rate differs from the corpus-median group's by >= FPR_RATIO_MATERIAL.

    This is the question that decides one-null-vs-many. A steep curve at sizes nothing
    occupies is a mathematical curiosity; a steep curve where the corpus lives is an
    architectural requirement.
    """
    grid = sim.sort_values("n")
    out = []
    for m in MODALITIES:
        s = sizes[sizes.modality == m]
        if s.empty:
            continue
        med_n = float(s.n.median())
        n_real = s.n.to_numpy(float)
        w = s.rows.to_numpy(float)

        # Two different questions, which do NOT have the same answer here.
        #
        # (a) THRESHOLDING at z = 3.5. Does a group's chance of throwing a spurious
        #     flag depend on its size? At small n two effects fight each other — the
        #     noisy MAD divisor fattens the tail, while the MAD=0 fallback caps z at
        #     roughly sqrt(n-1) (see `_mad_z`) — and near 3.5 they largely cancel.
        # (b) ASSIGNING A P-VALUE in the tail. That reads a quantile off the null, and
        #     the extreme quantiles are NOT flat in n. A single null would misprice
        #     small groups even where it thresholds them correctly.
        #
        # §4.2 needs (b), because the deliverable is a p-value, not just a flag. Both
        # are reported so the verdict cannot rest on the flatter one by accident.
        ref_fpr = float(np.interp(med_n, grid.n, grid.pct_groups_flagging))
        fpr = np.interp(n_real, grid.n, grid.pct_groups_flagging)
        mat_fpr = np.abs(np.log(np.where(ref_fpr > 0, fpr / ref_fpr, np.nan))) >= np.log(
            FPR_RATIO_MATERIAL
        )

        ref_tail = float(np.interp(med_n, grid.n, grid.p999))
        tail = np.interp(n_real, grid.n, grid.p999)
        # On a z scale a ratio is the wrong comparison — a shift of the 99.9th
        # percentile is what misprices a p-value, so compare in z units.
        mat_tail = np.abs(tail - ref_tail) >= TAIL_SHIFT_MATERIAL_Z

        out.append(
            {
                "modality": m,
                "groups": int(len(s)),
                "median_n": med_n,
                "n_p05": float(s.n.quantile(0.05)),
                "n_p95": float(s.n.quantile(0.95)),
                "null_fpr_at_median_n": ref_fpr,
                "null_p999_at_median_n": ref_tail,
                "pct_rows_material_fpr": float(w[mat_fpr].sum() / w.sum() * 100),
                "pct_rows_material_tail": float(w[mat_tail].sum() / w.sum() * 100),
            }
        )
    return pd.DataFrame(out)


def figure(sim: pd.DataFrame, sizes: pd.DataFrame, shape: str, path: Path) -> None:
    style()
    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

    # --- 1. null quantiles vs n, against the standard normal the pipeline assumes
    ax = axes[0]
    for col, lab, lw in (("p95", "95th", 1.2), ("p99", "99th", 1.6), ("p999", "99.9th", 2.2)):
        ax.plot(sim.n, sim[col], color=INK, lw=lw, marker="o", ms=2.6, label=f"{lab} pct")
    for q in (0.95, 0.99, 0.999):
        ax.axhline(norm.ppf(q), color=MUTED, lw=0.9, ls=":")
    ax.axhline(Z_THRESHOLD, color=CMAP["structural"](0.75), lw=1.3, ls="--")
    ax.annotate(
        "dotted = standard normal\ndashed = z = 3.5 threshold",
        xy=(0.97, 0.04),
        xycoords="axes fraction",
        ha="right",
        va="bottom",
        fontsize=7,
        color=MUTED,
    )
    ax.set_xscale("log")
    ax.set_xlabel("group size n")
    ax.set_ylabel("null z")
    ax.set_title("Null percentiles of MAD-z", loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=7, loc="upper right")

    # --- 2. the operationally meaningful curve: spurious flags per group
    ax = axes[1]
    ax.plot(sim.n, sim.pct_groups_flagging, color=INK, lw=2.0, marker="o", ms=3.0)
    # Normal theory: 1 - (1 - tail)^n, the "1.6% at n=70" figure in null_reference.py.
    tail = float(norm.sf(Z_THRESHOLD))
    ax.plot(
        sim.n,
        (1 - (1 - tail) ** sim.n) * 100,
        color=MUTED,
        lw=1.2,
        ls=":",
        label="standard-normal theory",
    )
    ax.set_xscale("log")
    ax.set_xlabel("group size n")
    ax.set_ylabel("% of null groups with a flag")
    ax.set_title(f"Spurious flags at z ≥ {Z_THRESHOLD}", loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=7, loc="upper left")

    # --- 3. where the corpus actually sits — the weighting that decides the question
    ax = axes[2]
    bins = np.geomspace(max(MIN_SCORED_N, 4), max(sizes.n.max(), 10), 34)
    for m in MODALITIES:
        s = sizes[sizes.modality == m]
        if s.empty:
            continue
        ax.hist(
            s.n,
            bins=bins,
            histtype="step",
            lw=1.6,
            color=CMAP[m](0.7),
            label=f"{m} ({len(s)} groups)",
        )
    ax.set_xscale("log")
    ax.set_xlabel("group size n")
    ax.set_ylabel("groups")
    ax.set_title("Observed group sizes", loc="left", fontsize=9)
    ax.legend(frameon=False, fontsize=7)

    fig.suptitle(
        f"Does the null depend on group size?  (shape = {shape})",
        x=0.005,
        ha="left",
        fontsize=10,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(path, dpi=170)
    plt.close(fig)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument(
        "--shape",
        default="normal",
        choices=("normal", "empirical"),
        help="null shape: N(0,1), or learned per modality from trimmed real groups",
    )
    ap.add_argument("--reps", type=int, default=20_000, help="synthetic groups per size")
    ap.add_argument(
        "--draws-per-size",
        type=int,
        default=None,
        help="instead of a fixed group count, simulate this many MEMBER draws at every "
        "size (reps = draws // n). Equalises the resolvable tail across sizes, which "
        "the lookup table needs — see `calibrate` on the shared ceiling. Recommended "
        "with --emit-table; 5000000 gives a ceiling near 5.7.",
    )
    ap.add_argument(
        "--trim",
        type=float,
        default=0.05,
        help="fraction of each real group dropped before learning the empirical shape",
    )
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument(
        "--emit-table",
        action="store_true",
        help="also write results/null_quantiles.csv, the lookup table the calibrated "
        "score reads (see `calibrate`)",
    )
    args = ap.parse_args()

    RESULTS.mkdir(parents=True, exist_ok=True)
    sizes = real_size_distribution()

    # `normal` is modality-independent, so it is simulated once; `empirical` needs one
    # pass per modality because each learns a different shape.
    shapes: list[tuple[str, np.ndarray | None]]
    if args.shape == "normal":
        shapes = [("normal", None)]
    else:
        shapes = [(m, empirical_pool(m, trim=args.trim)) for m in MODALITIES]

    frames, weighted, implausible = [], [], []
    for label, pool in shapes:
        if pool is not None:
            sd, skew = float(pool.std()), float(pd.Series(pool).skew())
            print(
                f"[shape] {label}: pooled {len(pool):,} trimmed members "
                f"(sd {sd:.2f}, skew {skew:.2f})"
            )
            if sd > POOL_SD_IMPLAUSIBLE or abs(skew) > POOL_SKEW_IMPLAUSIBLE:
                implausible.append(label)
                print(
                    f"          WARNING: a null shape with sd {sd:.2f} / skew {skew:.2f} is not "
                    "credible. Pooling per-family MAD-standardised values is CIRCULAR here: the "
                    "MAD divisor varies enormously between families (that is the comparability "
                    "fan this testbed exists to measure), so the pool is dominated by the "
                    "tightest families rather than describing within-family spread. Learning the "
                    "null shape this way cannot work; see the module docstring."
                )

        # A fixed group count leaves small sizes with a coarser resolvable tail than
        # large ones; `--draws-per-size` equalises it, which is what the lookup table
        # needs. Floored at 2,000 groups so the per-GROUP statistics (flag rate,
        # median max z) stay meaningful at the largest sizes.
        def reps_for(n: int) -> int:
            if args.draws_per_size is None:
                return args.reps
            return max(2_000, args.draws_per_size // n)

        sim = pd.DataFrame(
            simulate(n, reps=reps_for(n), seed=args.seed + i, pool=pool)
            for i, n in enumerate(N_GRID)
        )
        sim.insert(0, "shape", label)
        frames.append(sim)

        subset = sizes if args.shape == "normal" else sizes[sizes.modality == label]
        w = weight_by_corpus(sim, subset)
        w.insert(0, "shape", label)
        weighted.append(w)

        print(f"\n[null] shape={label}  ({args.reps:,} synthetic groups per size)")
        print(
            f"{'n':>5} {'95th':>7} {'99th':>7} {'99.9th':>8} {'med max z':>10} "
            f"{'max max z':>10} {'% groups flagging':>18}"
        )
        for _, r in sim.iterrows():
            print(
                f"{r.n:>5.0f} {r.p95:>7.2f} {r.p99:>7.2f} {r.p999:>8.2f} "
                f"{r.median_max_z:>10.2f} {r.max_max_z:>10.2f} {r.pct_groups_flagging:>17.1f}%"
            )

    sim_all = pd.concat(frames, ignore_index=True)
    w_all = pd.concat(weighted, ignore_index=True)
    # The summary CSV keeps its original schema; the ladder columns are the lookup
    # table's raw material and are split out rather than widening this file.
    ladder_cols = [c for c in sim_all.columns if c.startswith("tail_")]
    sim_all.drop(columns=ladder_cols).to_csv(RESULTS / "n_dependence.csv", index=False)
    figure(frames[0], sizes, shapes[0][0], RESULTS / "n_dependence.png")

    if args.emit_table:
        table = emit_null_table(sim_all, RESULTS / "null_quantiles.csv")
        finest = table.groupby("n")["tail"].min()
        print(
            f"\n[table] {len(table):,} rungs over {table['n'].nunique()} sizes; finest tail "
            f"measured {finest.min():.1e} (n={finest.idxmin()}) to {finest.max():.1e} "
            f"(n={finest.idxmax()}). Scores saturate there rather than extrapolating."
        )
        print(f"  -> {(RESULTS / 'null_quantiles.csv').relative_to(REPO)}")

    # ---- the verdict
    print("\n[verdict] one null, or many?")
    print(
        f"{'modality':>11} {'groups':>7} {'med n':>6} {'n 5–95%':>11} "
        f"{'FPR@med':>8} {'p999@med':>9} {'% rows mat (flag)':>18} {'% rows mat (tail)':>18}"
    )
    for _, r in w_all.iterrows():
        print(
            f"{r.modality:>11} {r.groups:>7.0f} {r.median_n:>6.0f} "
            f"{r.n_p05:>4.0f}–{r.n_p95:<6.0f} {r.null_fpr_at_median_n:>7.1f}% "
            f"{r.null_p999_at_median_n:>9.2f} {r.pct_rows_material_fpr:>17.1f}% "
            f"{r.pct_rows_material_tail:>17.1f}%"
        )

    g = frames[0].sort_values("n")
    lo, hi = g.iloc[0], g.iloc[-1]
    print(
        f"\n  Across the simulated range the null's 99.9th percentile moves "
        f"{lo.p999:.2f} (n={lo.n:.0f}) -> {hi.p999:.2f} (n={hi.n:.0f}), and the spurious-flag "
        f"rate per group {lo.pct_groups_flagging:.1f}% -> {hi.pct_groups_flagging:.1f}%."
    )
    print(
        f"  A group containing NO real outlier reached z = {g.max_max_z.max():.2f} somewhere on "
        f"this grid. Under the shipped standard-normal null that is "
        f"p ~ {norm.sf(g.max_max_z.max()):.1e}."
    )
    w_fpr = float(w_all.pct_rows_material_fpr.max()) if not w_all.empty else 0.0
    w_tail = float(w_all.pct_rows_material_tail.max()) if not w_all.empty else 0.0
    print(
        f"\n  Thresholding at z = {Z_THRESHOLD}: {w_fpr:.1f}% of rows sit at a size whose null "
        f"flag rate differs from the median group's by >={FPR_RATIO_MATERIAL:g}x."
    )
    print(
        f"  Tail p-values: {w_tail:.1f}% of rows sit at a size whose null 99.9th percentile is "
        f">={TAIL_SHIFT_MATERIAL_Z:g} z from the median group's."
    )
    if implausible:
        print(
            f"\n  VERDICT SUPPRESSED for {', '.join(implausible)}: the pooled shape(s) above are "
            "artefacts of the circular standardisation, so any null built on them — and the "
            "row-share figures in this table — are not meaningful. Use `--shape normal` for the "
            "architecture question, and treat learning the shape as an OPEN problem "
            "(PLAN_EMPIRICAL_NULL.md §4.2 N2, which assumed this would be straightforward)."
        )
    elif max(w_fpr, w_tail) >= 10.0:
        print(
            "  -> STRATIFY the null by n. A single reference distribution would misprice a "
            "material share of the corpus."
        )
    else:
        print(
            "  -> A SINGLE null fitted at the corpus median is defensible. The n-dependence is "
            "real but the corpus does not occupy the sizes where it bites; record it as a "
            "caveat and revisit if small groups are ever admitted."
        )
    print(
        "\n  Both readings are conditional on the independence assumption in the module "
        "docstring (§4.24 B4), which inflates the effective n and is not modelled here."
    )

    print(f"\n  -> {(RESULTS / 'n_dependence.csv').relative_to(REPO)}")
    print(f"  -> {(RESULTS / 'n_dependence.png').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
