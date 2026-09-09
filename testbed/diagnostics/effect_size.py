#!/usr/bin/env python3
"""How big is the difference behind a flag, and what does z = 3.5 actually select?

    conda run -n aspergillus-bioutility-env python testbed/diagnostics/effect_size.py

TWO QUESTIONS, both answerable without any ground truth.

1. EFFECT SIZE — when we flag a protein, by how much does it actually differ?
   The z-score says a member is unusual *for its family*, never by how much. On the
   structural axis those come apart badly: `README.md` §6 found the raw TM gap barely
   moves while z climbs from 3.5 past 100. So the flag needs its magnitude reported
   beside it, in the raw statistic's own units.

   For structural the units are interpretable, which makes this actionable: TM > 0.5
   means "same fold", and differences below ~0.01 are not a structural distinction
   anyone would defend. This script reports how many flags survive candidate floors.
   It does NOT pick one — that is a domain judgement.

2. CALIBRATION — is the standard normal null defensible at the threshold we use?
   `p = P(Z >= z)` assumes a standard normal. Under that assumption z >= 3.5 selects
   0.023% of rows. Measure what it actually selects, and compare the observed
   quantiles against the normal's. If the BULK is wider than N(0,1) then the null
   itself is too narrow — a heavy tail alone would be consistent with real signal,
   but a heavy *shoulder* is not, because it would require an implausible share of
   every family to be genuine outliers.

Structural z is recomputed on the shipped `log1m` scale, since the cached `z` column
predates that change.
"""

from __future__ import annotations
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "testbed" / "data"
RESULTS = REPO / "testbed" / "results"
sys.path.insert(0, str(REPO / "pipeline"))

from aspergillus_bioutility.lib.peripherality_common import _mad_z  # noqa: E402
from aspergillus_bioutility.lib.structural_peripherality import (  # noqa: E402
    _structural_z_input,
)

Z_THRESHOLD = 3.5
#: raw statistic, and whether HIGH means peripheral — mirrors triage._RAW_STATISTIC
MODALITIES = {
    "physchem": ("iso", True),
    "patristic": ("subs/site", True),
    "structural": ("TM", False),
}
STRUCTURAL_FLOORS = (0.01, 0.02, 0.05, 0.10)


def scored(modality: str) -> pd.DataFrame:
    """Per-member table with z on the SHIPPED scale and effect size in raw units."""
    d = pd.read_csv(DATA / f"{modality}.csv.gz", low_memory=False).dropna(subset=["z"])
    _unit, raw_high = MODALITIES[modality]
    out = []
    for _key, g in d.groupby(["orthogroup", "domain"], sort=False):
        v = g.raw.to_numpy(float)
        zin = _structural_z_input(v, "log1m") if modality == "structural" else v
        med = np.median(v)
        out.append(
            pd.DataFrame(
                {
                    "z": _mad_z(zin),
                    "effect": (v - med) if raw_high else (med - v),
                }
            )
        )
    return pd.concat(out, ignore_index=True)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--threshold", type=float, default=Z_THRESHOLD)
    args = ap.parse_args()

    rows = []
    print("1. EFFECT SIZE AMONG FLAGGED ROWS (raw units, family median to member)\n")
    print(
        f"   {'modality':<11} {'unit':>10} {'flags':>7} {'p10':>9} {'median':>9} "
        f"{'p90':>9} {'max':>9}"
    )
    tables = {}
    for m, (unit, _) in MODALITIES.items():
        t = scored(m)
        tables[m] = t
        f = t[t.z >= args.threshold]
        print(
            f"   {m:<11} {unit:>10} {len(f):>7,} {f.effect.quantile(.10):>9.4f} "
            f"{f.effect.median():>9.4f} {f.effect.quantile(.90):>9.4f} {f.effect.max():>9.4f}"
        )
        rows.append(
            dict(
                modality=m,
                unit=unit,
                n_flagged=len(f),
                effect_p10=f.effect.quantile(0.10),
                effect_median=f.effect.median(),
                effect_p90=f.effect.quantile(0.90),
                effect_max=f.effect.max(),
            )
        )

    f = tables["structural"][tables["structural"].z >= args.threshold]
    print("\n   Structural is the one with interpretable units. TM > 0.5 = same fold;")
    print("   a gap below 0.01 is not a structural distinction worth claiming.\n")
    print(f"   {'require gap >=':>16} {'flags surviving':>18} {'share':>8}")
    for fl in STRUCTURAL_FLOORS:
        n = int((f.effect >= fl).sum())
        print(f"   {fl:>16.2f} {f'{n:,} / {len(f):,}':>18} {100 * n / len(f):>7.0f}%")
    print(
        f"\n   -> {100 * (f.effect < STRUCTURAL_FLOORS[0]).mean():.0f}% of structural flags rest "
        f"on a TM gap below {STRUCTURAL_FLOORS[0]}."
    )

    print("\n\n2. IS THE STANDARD NORMAL NULL DEFENSIBLE AT THE THRESHOLD?\n")
    print(
        f"   Under N(0,1), z >= {args.threshold} selects "
        f"{100 * norm.sf(args.threshold):.3f}% of rows. Observed:\n"
    )
    print(f"   {'modality':<11} {'selected':>9} {'ratio to null':>14}")
    for m, t in tables.items():
        obs = float((t.z >= args.threshold).mean())
        print(f"   {m:<11} {100 * obs:>8.2f}% {obs / norm.sf(args.threshold):>13.0f}x")

    print("\n   Observed quantiles vs the normal's. The IQR is near-normal BY CONSTRUCTION")
    print("   (MAD-z calibrates the inner half), so the shoulders are the real test:\n")
    print(f"   {'modality':<11} {'IQR':>7} {'q90':>8} {'q95':>8} {'q99':>8}")
    print(
        f"   {'N(0,1)':<11} {norm.ppf(.75) - norm.ppf(.25):>7.2f} {norm.ppf(.90):>8.2f} "
        f"{norm.ppf(.95):>8.2f} {norm.ppf(.99):>8.2f}"
    )
    for m, t in tables.items():
        q25, q75, q90, q95, q99 = np.percentile(t.z.to_numpy(), [25, 75, 90, 95, 99])
        print(f"   {m:<11} {q75 - q25:>7.2f} {q90:>8.2f} {q95:>8.2f} {q99:>8.2f}")
        rows.append(
            dict(
                modality=m,
                selected_pct=100 * float((t.z >= args.threshold).mean()),
                iqr=q75 - q25,
                q90=q90,
                q95=q95,
                q99=q99,
            )
        )

    print("\n   The shoulders are wide on ALL THREE axes, physchem included. That cannot be")
    print("   explained as real signal — it would require ~10% of every family to be genuine")
    print("   outliers. The null is too narrow, so z = 3.5 does not mean what the threshold")
    print("   was chosen to mean, and censoring the p-value does not fix it. See")
    print("   PLAN_EMPIRICAL_NULL.md §2 F1.")

    RESULTS.mkdir(parents=True, exist_ok=True)
    out = RESULTS / "effect_size.csv"
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"\n  -> {out.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
