#!/usr/bin/env python3
"""What does a rescored modality do to the cross-modality and gold-tier counts?

    conda run -n aspergillus-bioutility-env python testbed/remediation/gold_tier_impact.py

Any change to a modality's z propagates two ways, and both must be reported:

  z-scheme    count of modalities with z >= 3.5  (a fixed cut, changes locally)
  FDR-scheme  count of modalities with q <= 0.05 after Benjamini-Hochberg WITHIN the
              modality, across every row. BH is a step-up over the whole modality, so
              changing one row's z can move other rows' q values. It has to be recomputed,
              not adjusted.

Gold tier = z-count >= 2 AND fdr-count >= 2. That is the number quoted downstream, so it is
the number a remediation has to be judged on.

Reads the three extracted modality tables plus the rescored structural table emitted by
`structural_transform.py --emit-z`, and reports the counts before and after.

Two conventions copied from the pipeline's triage step, so the baseline is comparable:
  * a modality's z for a (orthogroup, domain, member) row is the MAX over any duplicate
    rows for that key (the pipeline collapses tandem copies this way);
  * rows with no z for a modality do not count toward either total, and their p is NaN and
    excluded from that modality's BH family.

KNOWN DIVERGENCE FROM THE SHIPPED NUMBERS — deliberate, and it is the pipeline that is wrong
-------------------------------------------------------------------------------------------
This module's z-scheme counts reproduce the run's published triage summary exactly
(cross-modality z>=2 = 1,533; gold tier = 1,533). Its FDR counts do not: physchem comes out
at 1,828 here against 1,868 published, and cross-FDR at 2,535 against 2,549.

Cause: `lib/triage._candidate_ogs_for_physchem` restricts physchem to orthogroups where
`n_parent_proteins_flagged > 0`, i.e. OGs that already had a flagged protein. The other two
modalities use `_candidate_ogs_for_tree_modalities`, which is every OG in `domain_index`. So
physchem alone is pre-filtered by its own outcome, and 140 of 426 OGs (10,827 rows) carry a
valid physchem z in the per-OG artifacts but NaN in `cross_modality.csv`.

Consequences, verified:
  * NO z-scheme flags are lost. All 10,827 dropped rows have z < 3.5 (range -2.77 to 3.50),
    which is why the z-scheme and gold-tier counts still match exactly.
  * The BH family for physchem is 33,681 instead of 44,508. BH's q scales with n, so a
    smaller family makes q SMALLER for the same p — physchem's FDR flags are therefore
    slightly anti-conservative as shipped. That is the whole 1,868 vs 1,828 gap.
  * Any analysis of the physchem z DISTRIBUTION taken from `cross_modality.csv` is missing a
    quarter of its rows, and the missing quarter is non-random (it is the unflagged OGs).

This module computes every scale on the same complete family, so the comparison between
scales is internally consistent regardless.
"""

from __future__ import annotations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import erfc

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "testbed" / "data"
RESULTS = REPO / "testbed" / "results"

Z_THRESHOLD = 3.5
FDR_ALPHA = 0.05
KEY = ["orthogroup", "domain", "member"]


def one_sided_p(z: pd.Series) -> pd.Series:
    """Upper-tail standard-normal p, matching the pipeline: p = 0.5 * erfc(z / sqrt 2)."""
    out = pd.Series(np.nan, index=z.index, dtype=float)
    m = z.notna()
    out[m] = 0.5 * erfc(z[m].to_numpy(float) / np.sqrt(2.0))
    return out


def bh_qvalues(p: pd.Series) -> pd.Series:
    """Benjamini-Hochberg step-up over the finite-p rows only. NaN passes through."""
    q = pd.Series(np.nan, index=p.index, dtype=float)
    m = p.notna()
    if not m.any():
        return q
    vals = p[m].to_numpy(float)
    order = np.argsort(vals)
    n = len(vals)
    ranked = vals[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]  # enforce monotonicity
    adj = np.empty(n)
    adj[order] = np.clip(ranked, 0, 1)
    q[m] = adj
    return q


def load_modality(name: str, zcol: str = "z") -> pd.DataFrame:
    df = pd.read_csv(DATA / f"{name}.csv.gz", low_memory=False)
    df = df[KEY + [zcol]].rename(columns={zcol: name})
    # collapse duplicate keys by max, as triage does for tandem copies
    return df.groupby(KEY, as_index=False)[name].max()


def counts(wide: pd.DataFrame, mods: list[str]) -> dict:
    z_flags = pd.DataFrame({m: wide[m] >= Z_THRESHOLD for m in mods})
    n_z = z_flags.sum(axis=1)
    q_flags = {}
    for m in mods:
        q = bh_qvalues(one_sided_p(wide[m]))
        q_flags[m] = q <= FDR_ALPHA
    n_q = pd.DataFrame(q_flags).sum(axis=1)
    gold = (n_z >= 2) & (n_q >= 2)
    return dict(
        rows=len(wide),
        per_axis_z={m: int(z_flags[m].sum()) for m in mods},
        per_axis_fdr={m: int(q_flags[m].sum()) for m in mods},
        cross_z=int((n_z >= 2).sum()),
        cross_fdr=int((n_q >= 2).sum()),
        triple_z=int((n_z >= 3).sum()),
        gold=int(gold.sum()),
        gold_mask=gold,
        p_underflow={m: int((one_sided_p(wide[m]) == 0).sum()) for m in mods},
    )


def main() -> int:
    mods = ["physchem", "patristic", "structural"]
    base = load_modality("physchem").merge(load_modality("patristic"), on=KEY, how="outer")
    wide_cur = base.merge(load_modality("structural"), on=KEY, how="outer")

    resc_path = RESULTS / "structural_rescored.csv.gz"
    if not resc_path.exists():
        raise SystemExit(
            f"missing {resc_path}\n"
            "run: python testbed/remediation/structural_transform.py --emit-z"
        )
    resc = pd.read_csv(resc_path, low_memory=False)
    out = {}
    for scale in ("z_current", "z_logit", "z_log1m"):
        r = resc[KEY + [scale]].rename(columns={scale: "structural"})
        r = r.groupby(KEY, as_index=False).structural.max()
        out[scale] = counts(base.merge(r, on=KEY, how="outer"), mods)

    print(f"rows in the cross-modality join: {len(wide_cur):,}\n")
    cur = counts(wide_cur, mods)
    print("[baseline from the pipeline's own structural z]")
    print(f"  per-axis z>=3.5      {cur['per_axis_z']}")
    print(f"  per-axis FDR q<=0.05 {cur['per_axis_fdr']}")
    print(f"  cross-modality z>=2  {cur['cross_z']:,}      triple z>=3 {cur['triple_z']:,}")
    print(f"  cross-modality FDR>=2 {cur['cross_fdr']:,}")
    print(f"  GOLD TIER            {cur['gold']:,}")
    print(f"  p underflow to 0     {cur['p_underflow']}  <- these auto-pass BH")

    print(
        f"\n{'scale':>10} {'struct z-flags':>15} {'struct FDR':>11} {'cross z>=2':>11} "
        f"{'cross FDR>=2':>13} {'GOLD':>7} {'p underflow (struct)':>21}"
    )
    for scale, c in out.items():
        print(
            f"{scale.removeprefix('z_'):>10} {c['per_axis_z']['structural']:>15,} "
            f"{c['per_axis_fdr']['structural']:>11,} {c['cross_z']:>11,} "
            f"{c['cross_fdr']:>13,} {c['gold']:>7,} {c['p_underflow']['structural']:>21,}"
        )

    g_cur, g_new = out["z_current"]["gold_mask"], out["z_log1m"]["gold_mask"]
    print(
        f"\n[gold-tier churn, current -> log1m]  lost {int((g_cur & ~g_new).sum()):,}   "
        f"gained {int((~g_cur & g_new).sum()):,}   retained {int((g_cur & g_new).sum()):,}"
    )

    pd.DataFrame(
        [{k: v for k, v in dict(scale=s, **c).items() if k != "gold_mask"} for s, c in out.items()]
    ).to_csv(RESULTS / "gold_tier_impact.csv", index=False)
    print(f"  -> {(RESULTS / 'gold_tier_impact.csv').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
