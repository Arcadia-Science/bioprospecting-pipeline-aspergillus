"""Can the RAW statistic distinguish "broken scale" from "genuinely huge effect"?

For the highest-z member of each group, report the actual measured value against its group's
median. If a z in the hundreds corresponds to a biologically trivial difference in the real
units, the magnitude is coming from the denominator, not from biology.
"""

from pathlib import Path

import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data"

for m, unit, note in (
    ("structural", "mean TM", "TM > 0.5 already means 'same fold'"),
    ("patristic", "mean patristic distance", "branch-length units"),
    ("physchem", "IsolationForest score", "arbitrary units"),
):
    df = pd.read_csv(DATA / f"{m}.csv.gz", low_memory=False).dropna(subset=["z", "raw"])
    rows = []
    for (og, dom), g in df.groupby(["orthogroup", "domain"]):
        top = g.loc[g.z.idxmax()]
        rows.append(
            dict(
                og=og,
                dom=dom,
                n=len(g),
                z=top.z,
                raw_top=top.raw,
                raw_median=g.raw.median(),
                delta=top.raw - g.raw.median(),
            )
        )
    s = pd.DataFrame(rows)
    print(f"\n=== {m}   ({unit}; {note}) ===")
    print(
        f"{'max z band':>14} {'groups':>7} {'median |delta|':>15} {'top value':>22} {'group median':>14}"
    )
    for lo, hi in ((3.5, 10), (10, 50), (50, 100), (100, 1e9)):
        sub = s[(s.z >= lo) & (s.z < hi)]
        if not len(sub):
            continue
        band = f"{lo:g}–{hi:g}" if hi < 1e9 else f">{lo:g}"
        print(
            f"{band:>14} {len(sub):>7} {sub.delta.abs().median():>15.4f} "
            f"{sub.raw_top.median():>22.4f} {sub.raw_median.median():>14.4f}"
        )
    worst = s.loc[s.z.idxmax()]
    print(
        f"  most extreme group: {worst.og} {worst.dom}  n={int(worst.n)}  z={worst.z:,.0f}\n"
        f"    its value {worst.raw_top:.4f} vs group median {worst.raw_median:.4f} "
        f"(difference {worst.delta:+.4f})"
    )
