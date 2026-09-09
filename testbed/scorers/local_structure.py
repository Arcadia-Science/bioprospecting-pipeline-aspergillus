#!/usr/bin/env python3
"""Does the pairwise matrix hold anything beyond the mean, and is it stable enough to use?

    conda run -n aspergillus-bioutility-env python testbed/scorers/local_structure.py

THE SETUP
---------
Every *centre-based* whole-matrix peripherality measure collapses to the mean. That is
algebra, not coincidence: classical MDS gives the squared distance from the true centroid as

    b_ii = (1/n) sum_j d_ij^2  -  (1/2n^2) sum_jk d_jk^2

whose second term is constant within a family, so ranking by it IS ranking by mean squared
distance. Kernel mean embeddings do the same thing, and eigenvector centrality measures
ρ = 1.000 against the mean on real families. Rank sums come in at 0.993.

So if the matrix holds more than the mean, it is not in the centre — it is in LOCAL
structure. Two candidates, and they disagree with the mean where it matters:

nearest neighbour   distance to the closest relative. "Is anything near it at all?"
                    ρ = 0.604 vs the mean — the most different statistic we have.
lens depth          fraction of pairs (i,j) whose "lens" contains k, i.e. how often k sits
                    BETWEEN two other members: d(k,i) < d(i,j) and d(k,j) < d(i,j).
                    Bounded [0,1], scale-free, uses every triple. ρ = 0.938.

WHAT THIS DECIDES
-----------------
Which local statistic joins the mean in a two-number summary. The worry about nearest
neighbour is stability: it rests on a SINGLE closest relative, so dropping that one protein
should move it a lot. Lens depth averages over all triples and should not care. Runs differ
by species composition, so this is a practical question, not a theoretical one.

Tested on within-family RANK, because the proposed design is a ranked list — no threshold,
no MAD divisor, so this isolates the statistic from the standardisation.

    rank stability   Spearman of the statistic before vs after a drop, on survivors
    top-5 overlap    does the shortlist keep the same members
    sub-clade test   the falsifiable one. A member close to a small sub-clade but far from a
                     large clique has a HIGH mean while not being unusual — the false
                     positive the mean structurally cannot see. If a local statistic catches
                     it, its disagreement with the mean should GROW with subfamily
                     separation. If disagreement is flat in separation, it is just noise.
"""

from __future__ import annotations
import argparse

import numpy as np
import pandas as pd
from families import RESULTS, load_sample
from lof_vs_current import separation
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from scipy.stats import spearmanr

#: n above which lens depth's n^3 boolean array is built in chunks rather than at once.
_LENS_CHUNK_N = 120


def lens_peripherality(D: np.ndarray) -> np.ndarray:
    """1 − lens depth. Higher = more peripheral, bounded [0, 1].

    lens_depth[k] = fraction of pairs (i,j) with d(k,i) < d(i,j) and d(k,j) < d(i,j).
    Chunked over k because the fully-vectorised form allocates an n^3 boolean.
    """
    n = len(D)
    if n < 4:
        return np.full(n, np.nan)
    iu = np.triu_indices(n, 1)
    depth = np.empty(n)
    step = max(1, _LENS_CHUNK_N**3 // max(1, n * n))
    for lo in range(0, n, step):
        hi = min(n, lo + step)
        blk = D[lo:hi]
        # M[k,i,j] = (d(k,i) < d(i,j)) & (d(k,j) < d(i,j))
        m = (blk[:, :, None] < D[None, :, :]) & (blk[:, None, :] < D[None, :, :])
        depth[lo:hi] = m[:, iu[0], iu[1]].mean(axis=1)
    return 1.0 - depth


def statistics(D: np.ndarray) -> dict[str, np.ndarray]:
    """Every candidate, oriented so HIGHER = more peripheral."""
    n = len(D)
    A = np.where(~np.eye(n, dtype=bool), D, np.nan)
    return {
        "mean": D.sum(1) / (n - 1),
        "median": np.nanmedian(A, axis=1),
        "nearest": np.nanmin(A, axis=1),
        "lens": lens_peripherality(D),
    }


def clade_drops(D: np.ndarray, target: float = 0.11, tol: float = 0.6, max_k: int = 10):
    """Coherent clades of roughly `target` of the family — same rule as stability.py."""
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
                if tuple(idx) not in seen:
                    seen.add(tuple(idx))
                    out.append(idx)
    return out


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--per-stratum", type=int, default=12)
    ap.add_argument("--reps", type=int, default=4)
    ap.add_argument("--top", type=int, default=5, help="shortlist size for the overlap metric")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    fams = load_sample(per_stratum=args.per_stratum, seed=args.seed)
    if not fams:
        raise SystemExit("no families loaded — check S3 access")
    keys = ["mean", "median", "nearest", "lens"]
    rng = np.random.default_rng(args.seed)

    acc = []
    for f in fams:
        D = f["D"]
        n = len(D)
        base = statistics(D)
        sep = separation(D)
        drops = [
            ("random10", rng.choice(n, max(1, round(0.10 * n)), replace=False))
            for _ in range(args.reps)
        ]
        drops += [("clade", d) for d in clade_drops(D)[: args.reps]]
        for scheme, drop in drops:
            keep = np.setdiff1d(np.arange(n), np.asarray(drop))
            if len(keep) < 8:
                continue
            sub = statistics(D[np.ix_(keep, keep)])
            for k in keys:
                b, s = base[k][keep], sub[k]
                if not (np.isfinite(b).all() and np.isfinite(s).all()):
                    continue
                t = min(args.top, len(keep) // 3)
                b_top = set(np.argsort(-b)[:t])
                s_top = set(np.argsort(-s)[:t])
                acc.append(
                    dict(
                        stat=k,
                        scheme=scheme,
                        n=n,
                        sep=sep,
                        rho=spearmanr(b, s).statistic,
                        overlap=len(b_top & s_top) / t,
                    )
                )
    A = pd.DataFrame(acc)

    print("\n1. RANK STABILITY — does the ordering survive losing members?\n")
    print(f"   {'statistic':>10} | {'random 10%':^22} | {'whole clade':^22}")
    print(
        f"   {'':>10} | {'rank rho':>10} {'top-5 kept':>11} |"
        f" {'rank rho':>10} {'top-5 kept':>11}"
    )
    for k in keys:
        row = f"   {k:>10} |"
        for scheme in ("random10", "clade"):
            s = A[(A.stat == k) & (A.scheme == scheme)]
            row += f" {s.rho.median():>10.3f} {100 * s.overlap.mean():>10.0f}% |"
        print(row)

    print("\n\n2. SUB-CLADE TEST — does disagreement with the mean track subfamily structure?\n")
    print("   The mean cannot see a member that is close to a small sub-clade but far from a")
    print("   large clique. A local statistic that catches this should disagree with the mean")
    print("   MORE in split families. Flat in separation = the disagreement is just noise.\n")
    base_stats = [(f, statistics(f["D"]), separation(f["D"])) for f in fams]
    print(f"   {'statistic':>10} {'rho(disagreement, separation)':>32} {'verdict':>28}")
    for k in ("median", "nearest", "lens"):
        disag, seps = [], []
        for _f, s, sep in base_stats:
            if np.isfinite(s[k]).all():
                disag.append(1 - spearmanr(s["mean"], s[k]).statistic)
                seps.append(sep)
        r = spearmanr(disag, seps)
        verdict = (
            "tracks structure" if r.statistic > 0.25 and r.pvalue < 0.05 else "no relationship"
        )
        print(f"   {k:>10} {r.statistic:>25.3f} (p={r.pvalue:.3f}) {verdict:>22}")

    RESULTS.mkdir(parents=True, exist_ok=True)
    out = RESULTS / "local_structure.csv"
    A.to_csv(out, index=False)
    print(f"\n  -> {out.relative_to(RESULTS.parents[1])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
