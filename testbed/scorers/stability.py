#!/usr/bin/env python3
"""Stability under resampling — the §5.1 primary criterion, rebuilt.

    conda run -n aspergillus-bioutility-env python testbed/scorers/stability.py

THE QUESTION
------------
Drop some of a family's members and re-score. Does the same protein still get flagged?

A method that flags different proteins depending on which relatives happen to be in the
run is not measuring a property of the protein. This needs no ground truth, which is why
`SCORING_OPTIONS.md` §5.1 makes it the primary criterion — every other criterion needs
either labels we don't have or a simulation whose generating model we'd have to defend.

WHY IT IS RECOMPUTED FROM THE MATRIX
------------------------------------
Dropping a member does two things: it changes the group's median and MAD, and it changes
every survivor's mean-TM. Re-standardising the stored z would capture only the first, and
would overstate stability. `families.current_z` recomputes from the distance matrix so
both effects are in play.

THREE RESAMPLING SCHEMES
------------------------
random 10% / random 20%
    The naive version. Easy to reason about, but not what actually varies between runs.

whole clade (~11%)
    The realistic one. Runs differ by which species are included, and species are
    related — so a real change removes a RELATED BLOCK, not a random scatter. Built by
    cutting the family's own dendrogram and dropping a cluster of about the right size.
    Expected to be harsher than the random drop, and it is.

THREE METRICS, because "stability" hides a distinction that matters
-------------------------------------------------------------------
retention      of the flagged members that survive the drop, what fraction stay flagged.
               This is the question "is MY candidate robust?"
new-flag rate  of the clean members that survive, what fraction become newly flagged.
               Low retention and high new-flag rate are different failures.
Jaccard        overlap of the two flag SETS. This is the question "is the candidate LIST
               reproducible?" — and it is the weaker of the two, because a set can churn
               through additions while every original member holds.

Pooled across families (numerators and denominators summed, not a mean of per-family
rates) so a 200-member family counts for more than a 25-member one.
"""

from __future__ import annotations
import argparse

import numpy as np
import pandas as pd
from families import RESULTS, Z_THRESHOLD, current_z, flags, load_sample
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform


def clade_drops(D: np.ndarray, target: float = 0.11, tol: float = 0.6, max_k: int = 10):
    """Index sets forming a coherent clade of roughly `target` fraction of the family.

    Cuts the family's own average-linkage dendrogram at k = 2..max_k and keeps any
    cluster whose size is within `tol` (relative) of the target. Yields the distinct
    ones — several k's often rediscover the same clade.
    """
    n = len(D)
    want = target * n
    lo, hi = want * (1 - tol), want * (1 + tol)
    Z = linkage(squareform(D, checks=False), method="average")
    seen, out = set(), []
    for k in range(2, min(max_k, n - 1) + 1):
        lab = fcluster(Z, k, criterion="maxclust")
        for c in np.unique(lab):
            idx = np.flatnonzero(lab == c)
            if lo <= len(idx) <= hi and len(idx) < n - 4:
                key = tuple(idx)
                if key not in seen:
                    seen.add(key)
                    out.append(idx)
    return out


def evaluate(D: np.ndarray, drop: np.ndarray, scorer, threshold: float) -> dict | None:
    """One resampling replicate: baseline vs re-scored, restricted to survivors.

    `scorer` is any `D -> per-member score` (higher = more peripheral), so every
    option in `SCORING_OPTIONS.md` can be put through the identical test.
    """
    n = len(D)
    keep = np.setdiff1d(np.arange(n), drop)
    if len(keep) < 8:
        return None
    base = flags(scorer(D), threshold)
    sub = flags(scorer(D[np.ix_(keep, keep)]), threshold)

    base_keep = base[keep]  # baseline verdict for the members that survived
    n_flag = int(base_keep.sum())
    n_clean = int((~base_keep).sum())
    inter = int((base_keep & sub).sum())
    union = int((base_keep | sub).sum())
    return dict(
        n_flag=n_flag,
        n_retained=inter,
        n_clean=n_clean,
        n_new=int((~base_keep & sub).sum()),
        inter=inter,
        union=union,
        n_dropped=len(drop),
    )


def run_scheme(
    fams: list[dict], scheme: str, scorer, threshold: float, reps: int, seed: int
) -> dict:
    rng = np.random.default_rng(seed)
    acc = []
    for f in fams:
        D = f["D"]
        n = len(D)
        if scheme == "clade":
            drops = clade_drops(D)[:reps]
        else:
            frac = 0.10 if scheme == "random10" else 0.20
            k = max(1, int(round(frac * n)))
            drops = [rng.choice(n, k, replace=False) for _ in range(reps)]
        for d in drops:
            r = evaluate(D, np.asarray(d), scorer, threshold)
            if r is not None:
                acc.append(r)
    if not acc:
        return {}
    A = pd.DataFrame(acc)
    return dict(
        scheme=scheme,
        replicates=len(A),
        pct_dropped=100 * A.n_dropped.sum() / max(1, A.n_flag.sum() + A.n_clean.sum()),
        retention=100 * A.n_retained.sum() / max(1, A.n_flag.sum()),
        new_flag=100 * A.n_new.sum() / max(1, A.n_clean.sum()),
        jaccard=100 * A.inter.sum() / max(1, A.union.sum()),
        n_flagged_tested=int(A.n_flag.sum()),
    )


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--per-stratum", type=int, default=12)
    ap.add_argument("--reps", type=int, default=5, help="replicates per family per scheme")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--threshold", type=float, default=Z_THRESHOLD)
    ap.add_argument(
        "--scales",
        nargs="+",
        default=["neg_tm", "log1m"],
        help="neg_tm reproduces the pre-rescale numbers; log1m is what ships now",
    )
    args = ap.parse_args()

    fams = load_sample(per_stratum=args.per_stratum, seed=args.seed)
    if not fams:
        raise SystemExit("no families loaded — check S3 access")
    print(
        f"{len(fams)} families, {sum(len(f['members']) for f in fams)} members, "
        f"z >= {args.threshold}\n"
    )

    rows = []
    for scale in args.scales:
        print(f"scale = {scale}")
        print(
            f"  {'resampling':>14} {'reps':>5} {'flagged':>8} {'retained':>9} "
            f"{'new flags':>10} {'set overlap':>12}"
        )
        scorer = (lambda s: lambda D: current_z(D, s))(scale)
        for scheme in ("random10", "random20", "clade"):
            r = run_scheme(fams, scheme, scorer, args.threshold, args.reps, args.seed)
            if not r:
                continue
            r["scale"] = scale
            rows.append(r)
            print(
                f"  {scheme:>14} {r['replicates']:>5} {r['n_flagged_tested']:>8} "
                f"{r['retention']:>8.0f}% {r['new_flag']:>9.1f}% {r['jaccard']:>11.0f}%"
            )
        print()

    print("Read retention and set-overlap as different claims: retention is whether an")
    print("individual candidate survives, overlap is whether the candidate LIST does.")

    RESULTS.mkdir(parents=True, exist_ok=True)
    out = RESULTS / "stability.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"\n  -> {out.relative_to(out.parents[2])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
