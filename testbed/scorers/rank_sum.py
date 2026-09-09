#!/usr/bin/env python3
"""B1b — rank-sum peripherality, and an honest test of its "exact null" claim.

    conda run -n aspergillus-bioutility-env python testbed/scorers/rank_sum.py

THE STATISTIC
-------------
A family of n members has N = n(n−1)/2 pairwise distances. Rank all of them, then for
member i sum the ranks of the n−1 distances that involve i. A peripheral member's
distances sit systematically high in that ranking, so its rank sum is large.

    R_i = sum of ranks of member i's n−1 distances,  ranks over all N pairs

This is unit-free, so it is comparable across families with no per-family yardstick —
which is the point. Nothing here divides by a MAD that can approach zero, and it uses
the WHOLE matrix instead of collapsing it to one mean per member (see §0 of
SCORING_OPTIONS.md: a 60-member family has 1,770 distances and we currently keep 60
numbers).

THE NULL, AND WHY I DO NOT TRUST IT AS WRITTEN
----------------------------------------------
§4 B1b claims an exact null "depending only on n". That is the Wilcoxon/Mann-Whitney
null: if member i's n−1 distances were a UNIFORMLY RANDOM subset of the N ranks,

    E[R] = m(N+1)/2        Var[R] = m(N−m)(N+1)/12      (m = n−1)

But a member's distances are NOT a random subset — they all share an endpoint, and they
are constrained by the triangle inequality. So the theoretical variance is the wrong
variance, and a z built on it will be miscalibrated. The size of that error is an
empirical question, so this script measures it rather than assuming it either way:

    calibration ratio = SD(observed rank-sum z across a family's members) / 1.0

Under a correct null that is ~1. Below 1, the theoretical null is too WIDE and we would
be throwing away real signal; above 1, too NARROW and we would be manufacturing
significance — the same failure mode as the current method, just from a different
direction. This is the check that decides whether B1b can use its closed-form p-value or
needs an empirical null like everything else.

WHAT IS COMPARED
----------------
Against the current method, on the same 48 real structural families, on the §5 criteria
that are cheap here: comparability (§5.3, the A3 fan), stability (§5.1), and agreement
(§5.4). Recovery of planted outliers (§5.2) needs the contamination sweep and is not
done here.
"""

from __future__ import annotations
import argparse

import numpy as np
import pandas as pd
from families import RESULTS, Z_THRESHOLD, current_z, flags, load_sample
from scipy.stats import rankdata
from stability import run_scheme


def rank_sum_z(D: np.ndarray) -> np.ndarray:
    """Standardised Wilcoxon-type rank sum per member. Higher = more peripheral.

    Ties get average ranks (`rankdata` default), which matters because TM values
    repeat at the precision TM-align reports.
    """
    n = len(D)
    if n < 4:
        return np.full(n, np.nan)
    iu = np.triu_indices(n, k=1)
    ranks = rankdata(D[iu])  # 1 = smallest distance = most similar pair
    N = len(ranks)
    m = n - 1

    # Scatter each pair's rank back onto both of its endpoints.
    R = np.zeros(n)
    np.add.at(R, iu[0], ranks)
    np.add.at(R, iu[1], ranks)

    mean = m * (N + 1) / 2.0
    var = m * (N - m) * (N + 1) / 12.0
    if var <= 0:
        return np.full(n, np.nan)
    return (R - mean) / np.sqrt(var)


def rank_frac(D: np.ndarray) -> np.ndarray:
    """Mean rank of a member's distances, as a fraction of N. Bounded (0, 1).

    The rank sum WITHOUT the disputed variance. Needed because `fan(rank_sum_z)`
    divides by the theoretical SD, so it would measure the broken standardisation
    rather than the statistic — and the whole claim under test is that the raw
    statistic is comparable across families by construction. 0.5 = a typical
    member, → 1 = every one of its distances is among the family's largest.
    """
    n = len(D)
    if n < 4:
        return np.full(n, np.nan)
    iu = np.triu_indices(n, k=1)
    ranks = rankdata(D[iu])
    N = len(ranks)
    R = np.zeros(n)
    np.add.at(R, iu[0], ranks)
    np.add.at(R, iu[1], ranks)
    return R / ((n - 1) * N)


def fan(per_group_z: list[np.ndarray]) -> float:
    """A3 comparability: p90/p10 of the per-family IQR of z. 1.0 = perfectly comparable."""
    iqrs = np.array(
        [
            np.subtract(*np.percentile(z[np.isfinite(z)], [75, 25]))
            for z in per_group_z
            if np.isfinite(z).sum() >= 4
        ]
    )
    iqrs = iqrs[iqrs > 0]
    if len(iqrs) < 10:
        return float("nan")
    return float(np.percentile(iqrs, 90) / np.percentile(iqrs, 10))


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--per-stratum", type=int, default=12)
    ap.add_argument("--reps", type=int, default=5)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    fams = load_sample(per_stratum=args.per_stratum, seed=args.seed)
    if not fams:
        raise SystemExit("no families loaded — check S3 access")

    cur = [current_z(f["D"]) for f in fams]
    rsz = [rank_sum_z(f["D"]) for f in fams]

    # ---- Is the closed-form null right? ------------------------------------
    ratios = np.array([np.nanstd(z) for z in rsz])
    print("1. IS THE CLOSED-FORM NULL CORRECT?")
    print("   SD of rank-sum z within a family; should be ~1.0 if the Wilcoxon")
    print("   variance applies. Anything else means the shared-endpoint dependence")
    print("   breaks it and B1b needs an empirical null after all.\n")
    print(
        f"     median {np.median(ratios):.3f}   IQR {np.percentile(ratios, 25):.3f}"
        f"-{np.percentile(ratios, 75):.3f}   range {ratios.min():.3f}-{ratios.max():.3f}"
    )
    verdict = (
        "null is USABLE"
        if 0.8 <= np.median(ratios) <= 1.25
        else "null is WRONG — needs empirical calibration"
    )
    print(f"     -> {verdict}\n")

    # ---- Comparability (§5.3) ----------------------------------------------
    rfr = [rank_frac(f["D"]) for f in fams]
    print("2. COMPARABILITY (A3 fan, p90/p10 of per-family IQR; 1.0 = perfect).")
    print("   The fan is a ratio of IQRs, so it is unit-free and fair across statistics.")
    print(f"     current (log1m)        {fan(cur):.2f}")
    print(f"     rank sum, standardised {fan(rsz):.2f}   <- includes the broken variance")
    print(f"     rank fraction (raw)    {fan(rfr):.2f}   <- the statistic on its own")
    print("     physchem ref           1.40   (from README §6)\n")

    # ---- Agreement (§5.4), with the flag count held equal -------------------
    total = int(sum(int(flags(z).sum()) for z in cur))
    allz = np.concatenate([z[np.isfinite(z)] for z in rsz])
    cut = np.sort(allz)[::-1][total - 1] if 0 < total < len(allz) else np.inf
    print("3. AGREEMENT — rank-sum threshold calibrated to the same total flags")
    print(f"   ({total}), so this measures WHERE flags move, not how many.\n")
    shared = only_cur = only_rs = 0
    for zc, zr in zip(cur, rsz, strict=True):
        a, b = flags(zc), np.asarray(zr) >= cut
        shared += int((a & b).sum())
        only_cur += int((a & ~b).sum())
        only_rs += int((~a & b).sum())
    jaccard = 100 * shared / max(1, shared + only_cur + only_rs)
    print(f"     flagged by both          {shared}")
    print(f"     current only             {only_cur}")
    print(f"     rank sum only            {only_rs}")
    print(f"     Jaccard agreement        {jaccard:.0f}%\n")

    # ---- Stability (§5.1), the primary criterion ---------------------------
    print("4. STABILITY (§5.1) — same resampling as stability.py, same threshold rule")
    print(f"   {'scorer':>12} {'resampling':>12} {'retained':>9} {'new flags':>10} {'overlap':>9}")
    rows = []
    for name, scorer, thr in (
        ("current", current_z, Z_THRESHOLD),
        ("rank sum", rank_sum_z, float(cut)),
    ):
        for scheme in ("random10", "clade"):
            r = run_scheme(fams, scheme, scorer, thr, args.reps, args.seed)
            if not r:
                continue
            r["scorer"] = name
            rows.append(r)
            print(
                f"   {name:>12} {scheme:>12} {r['retention']:>8.0f}% "
                f"{r['new_flag']:>9.1f}% {r['jaccard']:>8.0f}%"
            )

    RESULTS.mkdir(parents=True, exist_ok=True)
    summary = pd.DataFrame(rows)
    summary.to_csv(RESULTS / "rank_sum_vs_current.csv", index=False)
    per_member = pd.concat(
        [
            pd.DataFrame(
                dict(
                    orthogroup=f["orthogroup"],
                    domain=f["domain"],
                    member=f["members"],
                    z_current=zc,
                    z_ranksum=zr,
                )
            )
            for f, zc, zr in zip(fams, cur, rsz, strict=False)
        ]
    )
    per_member.to_csv(RESULTS / "rank_sum_per_member.csv.gz", index=False)
    print("\n  -> testbed/results/rank_sum_vs_current.csv")
    print("  -> testbed/results/rank_sum_per_member.csv.gz")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
