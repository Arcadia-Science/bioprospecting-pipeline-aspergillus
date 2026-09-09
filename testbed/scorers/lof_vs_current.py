#!/usr/bin/env python3
"""Does LOF stop whole families being flagged? Tested on the real pairwise TM matrices.

    conda run -n aspergillus-bioutility-env python testbed/scorers/lof_vs_current.py

THE CLAIM UNDER TEST
--------------------
Simulation says the current method (mean distance -> MAD-z) produces ~5 spurious flags on a
family split into two subfamilies with no genuine outlier, where LOF produces ~0. If that holds
on real data it explains the 118 structural families with >20% of members flagged.

THE CONTROL THAT MAKES IT A TEST
--------------------------------
LOF flagging fewer members proves NOTHING by itself — any stricter threshold does that. So the
LOF threshold is **calibrated to flag the same total number** as the current method across the
sampled families. The question is then not "how many" but **"where did the flags move"**.

The falsifiable prediction: flags should move OUT of families with strong subfamily structure
and INTO families without it. If instead LOF just reshuffles flags at random with respect to
structure, the mechanism is wrong and the simulation was misleading.

Subfamily structure is measured independently of both scorers: split the family in two by
hierarchical clustering on its own distance matrix, then take

    separation = mean(between-cluster distance) / mean(within-cluster distance)

which is ~1 for a homogeneous family and grows as the two halves pull apart. Nothing about this
measure knows what either scorer did.

DATA
----
Real per-OG pairwise TM tables from the run (`structural_peripherality/pairs/`), long-form with
one row per (acc_a, acc_b) and a `tm_avg` column. Distance = 1 − tm_avg. Members are restricted
to those the pipeline actually scored, so the comparison is like-for-like.
"""

from __future__ import annotations
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform
from sklearn.neighbors import LocalOutlierFactor

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "testbed" / "data"
RESULTS = REPO / "testbed" / "results"
sys.path.insert(0, str(REPO / "pipeline"))

import asp_core.layout as layout  # noqa: E402
from aspergillus_bioutility.lib.peripherality_common import _mad_z  # noqa: E402

RUN_ID = "2026_08_human473"
Z_THRESHOLD = 3.5
N_NEIGHBORS = 20
MIN_MEMBERS = 25  # LOF needs a neighbourhood well inside the family


def load_pairs(og: str, domain: str) -> pd.DataFrame | None:
    dom_n = int(domain.replace("domain", ""))
    uri = f"{layout.run_root(RUN_ID)}/{layout.domain_tm_pairs_key(og, dom_n)}"
    try:
        return pd.read_csv(uri, usecols=["acc_a", "acc_b", "tm_avg"])
    except Exception:  # noqa: BLE001 — a missing per-OG artifact is not fatal to the sweep
        return None


def to_matrix(pairs: pd.DataFrame, members: list[str]) -> np.ndarray | None:
    """Square distance matrix (1 − TM) over `members`, or None if the pairs are incomplete."""
    idx = {m: i for i, m in enumerate(members)}
    n = len(members)
    D = np.full((n, n), np.nan)
    np.fill_diagonal(D, 0.0)
    p = pairs[pairs.acc_a.isin(idx) & pairs.acc_b.isin(idx)]
    ia = p.acc_a.map(idx).to_numpy()
    ib = p.acc_b.map(idx).to_numpy()
    d = 1.0 - p.tm_avg.to_numpy(float)
    D[ia, ib] = d
    D[ib, ia] = d
    if np.isnan(D).any():
        return None
    return D


def separation(D: np.ndarray) -> float:
    """How two-subfamily is this family? ~1 = homogeneous, higher = split.

    Deliberately independent of both scorers: it only reads the distance matrix.
    """
    Z = linkage(squareform(D, checks=False), method="average")
    lab = fcluster(Z, 2, criterion="maxclust")
    a, b = lab == 1, lab == 2
    if a.sum() < 2 or b.sum() < 2:
        return 1.0
    between = D[np.ix_(a, b)].mean()
    within = np.concatenate(
        [squareform(D[np.ix_(a, a)], checks=False), squareform(D[np.ix_(b, b)], checks=False)]
    ).mean()
    return float(between / within) if within > 0 else 1.0


def score_family(D: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(current z, LOF score) per member. Current = MAD-z of negated mean off-diagonal TM."""
    n = len(D)
    mean_tm = (1.0 - D).sum(1) / (n - 1)  # excludes the zero diagonal
    z = _mad_z(-mean_tm)
    lof = LocalOutlierFactor(n_neighbors=min(N_NEIGHBORS, n - 1), metric="precomputed")
    lof.fit(D)
    return z, -lof.negative_outlier_factor_


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--per-stratum", type=int, default=12, help="families to sample from each flag-rate stratum"
    )
    args = ap.parse_args()

    df = pd.read_csv(DATA / "structural.csv.gz", low_memory=False).dropna(subset=["z"])
    g = df.groupby(["orthogroup", "domain"])
    rate = (100 * g.z.apply(lambda s: (s >= Z_THRESHOLD).mean())).rename("pct")
    size = g.size().rename("n")
    fam = pd.concat([rate, size], axis=1).reset_index()
    fam = fam[fam.n >= MIN_MEMBERS]

    strata = {
        "none (0%)": fam[fam.pct == 0],
        "light (0-5%)": fam[(fam.pct > 0) & (fam.pct < 5)],
        "mid (5-20%)": fam[(fam.pct >= 5) & (fam.pct < 20)],
        "heavy (>20%)": fam[fam.pct >= 20],
    }
    rng = np.random.default_rng(0)
    picked = []
    for name, sub in strata.items():
        take = sub.iloc[rng.choice(len(sub), min(args.per_stratum, len(sub)), replace=False)]
        for _, r in take.iterrows():
            picked.append((name, r.orthogroup, r.domain, int(r.n)))
    print(
        f"sampling {len(picked)} families across {len(strata)} strata "
        f"(n >= {MIN_MEMBERS} members)\n"
    )

    rows = []
    for i, (stratum, og, dom, n) in enumerate(picked, 1):
        members = sorted(df[(df.orthogroup == og) & (df.domain == dom)].member.unique())
        pairs = load_pairs(og, dom)
        if pairs is None:
            print(f"  [{i}/{len(picked)}] {og} {dom}: no pairs artifact, skipped")
            continue
        D = to_matrix(pairs, members)
        if D is None:
            print(f"  [{i}/{len(picked)}] {og} {dom}: incomplete pair coverage, skipped")
            continue
        z, lof = score_family(D)
        rows.append(
            dict(
                stratum=stratum,
                orthogroup=og,
                domain=dom,
                n=len(members),
                sep=separation(D),
                n_flag_current=int((z >= Z_THRESHOLD).sum()),
                lof=lof,
                z=z,
            )
        )
        if i % 10 == 0:
            print(f"  [{i}/{len(picked)}] ...")

    if not rows:
        raise SystemExit("no families scored — check S3 access")
    R = pd.DataFrame(rows)

    # ---- the control: calibrate LOF to the SAME total flag count, then ask where they moved.
    total = int(R.n_flag_current.sum())
    alllof = np.concatenate(R.lof.to_numpy())
    cut = np.sort(alllof)[::-1][total - 1] if total < len(alllof) else alllof.min()
    R["n_flag_lof"] = [int((v >= cut).sum()) for v in R.lof]
    print(
        f"\nLOF threshold calibrated to match total flags: {cut:.3f} "
        f"({total} current vs {int(R.n_flag_lof.sum())} LOF)\n"
    )

    print(
        f"{'stratum':>14} {'fams':>5} {'members':>8} {'separation':>11} "
        f"{'flags now':>10} {'flags LOF':>10}"
    )
    for s in strata:
        sub = R[R.stratum == s]
        if not len(sub):
            continue
        print(
            f"{s:>14} {len(sub):>5} {int(sub.n.sum()):>8} {sub.sep.median():>11.2f} "
            f"{int(sub.n_flag_current.sum()):>10} {int(sub.n_flag_lof.sum()):>10}"
        )

    # ---- the falsifiable bit: does the flag change track subfamily structure?
    R["delta"] = R.n_flag_lof - R.n_flag_current
    hi = R[R.sep >= R.sep.median()]
    lo = R[R.sep < R.sep.median()]
    print(f"\nsubfamily separation, split at the median ({R.sep.median():.2f}):")
    print(
        f"  MORE split families ({len(hi)}): flags {int(hi.n_flag_current.sum())} -> "
        f"{int(hi.n_flag_lof.sum())}   ({hi.delta.sum():+d})"
    )
    print(
        f"  LESS split families ({len(lo)}): flags {int(lo.n_flag_current.sum())} -> "
        f"{int(lo.n_flag_lof.sum())}   ({lo.delta.sum():+d})"
    )
    print("\nPrediction: flags move OUT of the more-split families and INTO the less-split.")
    print("If both move the same way, the subfamily mechanism is NOT what LOF is fixing.")

    RESULTS.mkdir(parents=True, exist_ok=True)
    out = R.drop(columns=["lof", "z"])
    out.to_csv(RESULTS / "lof_vs_current.csv", index=False)
    print(f"\n  -> {(RESULTS / 'lof_vs_current.csv').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
