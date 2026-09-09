#!/usr/bin/env python3
"""A2 — is MAD a usable scale estimate, and how often is it not?

Per modality, per (orthogroup, domain) group, recompute the location and scale that
`lib/peripherality_common._mad_z` would have used, classify which branch of its fallback
chain the group took, and census the regimes.

    conda run -n aspergillus-bioutility-env python testbed/diagnostics/divisor.py

Each modality is analysed independently and reported separately. Nothing is pooled.

Two things this establishes:

  1. A correctness check. We recompute z from the raw statistic and compare against the
     pipeline's own z. If they don't match, every downstream diagnostic is suspect, so
     this runs first and is reported first.

  2. The regime census. `_mad_z` has three branches, and two of them misbehave in
     OPPOSITE directions:
       MAD > 0  ... primary. If MAD is tiny but positive, z explodes without bound.
       MAD == 0 ... falls back to (x - median)/SD, which CAPS z near sqrt(N-1); at small
                    N a genuine outlier then cannot reach the 3.5 threshold at all.
       SD == 0  ... returns zeros; no outlier is representable.
     Which branch a group lands in turns on whether ties are exact or merely close, so
     the census has to count both tails, not just the blow-ups.

Scoring subset: for structural, the pipeline computes its baseline over length-matched
members only, so the divisor is recomputed from rows with a non-null z. Same convention
for the other two (where it is a no-op).
"""

from __future__ import annotations
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parents[1] / "data"
RESULTS = Path(__file__).resolve().parents[1] / "results"
MODALITIES = ("physchem", "patristic", "structural")

#: `_mad_z`'s scale constant, and the pipeline's one-sided flag threshold.
IGLEWICZ = 0.6745
Z_THRESHOLD = 3.5


def load(modality: str) -> pd.DataFrame:
    p = DATA / f"{modality}.csv.gz"
    if not p.exists():
        raise SystemExit(f"missing {p} — run testbed/extract/fetch_modality_tables.py first")
    return pd.read_csv(p, low_memory=False)


def per_group(df: pd.DataFrame) -> pd.DataFrame:
    """One row per (orthogroup, domain): recovered location/scale, branch, and checks.

    `sign` handles structural, where the pipeline z-scores the NEGATED statistic so that
    high z means peripheral. Detected per group from the raw/z relationship rather than
    hardcoded, so this file does not have to know each modality's convention.
    """
    rows = []
    for (og, dom), g in df.groupby(["orthogroup", "domain"], sort=False):
        scored = g[g.z.notna() & g.raw.notna()]
        n = len(scored)
        if n == 0:
            continue
        x = scored.raw.to_numpy(float)
        z = scored.z.to_numpy(float)

        # orientation: does z increase or decrease with the raw statistic?
        sign = 1.0
        if n >= 3 and np.ptp(x) > 0:
            sign = 1.0 if np.corrcoef(x, z)[0, 1] >= 0 else -1.0
        v = sign * x

        med = float(np.median(v))
        mad = float(np.median(np.abs(v - med)))
        sd = float(v.std(ddof=0))

        if mad > 0:
            branch = "primary"
            z_hat = IGLEWICZ * (v - med) / mad
        elif sd > 0:
            branch = "sd_fallback"
            z_hat = (v - med) / sd
        else:
            branch = "all_zero"
            z_hat = np.zeros_like(v)

        # agreement with the pipeline's own z
        finite = np.isfinite(z) & np.isfinite(z_hat)
        max_abs_err = float(np.max(np.abs(z_hat[finite] - z[finite]))) if finite.any() else np.nan

        tied = float(np.mean(np.isclose(v, med, rtol=0, atol=1e-12)))
        loc_scale = abs(mad / med) if med != 0 else np.nan

        rows.append(
            dict(
                orthogroup=og,
                domain=dom,
                n=n,
                n_total=len(g),
                sign=sign,
                median=med,
                mad=mad,
                sd=sd,
                mad_over_median=loc_scale,
                frac_tied_at_median=tied,
                branch=branch,
                z_max=float(np.nanmax(z)),
                z_max_recomputed=float(np.nanmax(z_hat)),
                max_abs_err=max_abs_err,
                n_flagged=int((z >= Z_THRESHOLD).sum()),
            )
        )
    return pd.DataFrame(rows)


def report(modality: str, gp: pd.DataFrame, df: pd.DataFrame) -> None:
    print(f"\n{'=' * 78}\n{modality.upper()}   groups={len(gp):,}  rows scored={int(gp.n.sum()):,}")

    # ---- 1. correctness of the reimplementation
    err = gp.max_abs_err.dropna()
    bad = gp[gp.max_abs_err > 1e-6]
    print(
        f"\n  [check] recomputed z vs pipeline z: max abs error {err.max():.2e}"
        f"   groups disagreeing >1e-6: {len(bad)} of {len(gp)}"
    )
    if len(bad):
        print("          worst offenders (investigate before trusting anything below):")
        for _, r in bad.nlargest(3, "max_abs_err").iterrows():
            print(
                f"            {r.orthogroup} {r.domain}: err={r.max_abs_err:.3g} branch={r.branch}"
            )

    # ---- 2. which branch did each group take
    print("\n  [branch] which arm of the _mad_z fallback chain:")
    for b, sub in gp.groupby("branch"):
        rows = int(sub.n.sum())
        print(
            f"            {b:12s} groups={len(sub):5,d} ({len(sub)/len(gp)*100:5.1f}%)   "
            f"rows={rows:7,d}   z_max range [{sub.z_max.min():.2f}, {sub.z_max.max():,.1f}]"
        )

    # ---- 3. the divisor itself
    ls = gp.mad_over_median.replace([np.inf, -np.inf], np.nan).dropna()
    print("\n  [scale] MAD/|median| across groups:")
    for q in (0.01, 0.05, 0.25, 0.50, 0.75):
        print(f"            {int(q*100):>3d}th pct {ls.quantile(q):.3e}")
    for t in (1e-2, 1e-3, 1e-4, 1e-5):
        sub = gp[gp.mad_over_median < t]
        if len(sub):
            print(
                f"            MAD/|median| < {t:.0e}: groups={len(sub):4,d}  "
                f"rows={int(sub.n.sum()):6,d}  max z reached {sub.z_max.max():,.1f}"
            )

    # ---- 4. the exploding tail
    print("\n  [explode] groups by max z reached:")
    for t in (10, 50, 100, 1000):
        sub = gp[gp.z_max >= t]
        if len(sub):
            print(
                f"            z_max >= {t:5d}: groups={len(sub):4,d}  rows={int(sub.n.sum()):6,d}  "
                f"median MAD/|median|={sub.mad_over_median.median():.2e}"
            )

    # ---- 5. the capped tail: groups where the threshold is unreachable
    cap = gp[gp.branch == "sd_fallback"].copy()
    if len(cap):
        cap["ceiling"] = (cap.n - 1) / np.sqrt(cap.n)
        unreachable = cap[cap.ceiling < Z_THRESHOLD]
        print(f"\n  [capped] SD-fallback groups: {len(cap)}")
        print(
            f"            of these, geometric ceiling < {Z_THRESHOLD}: {len(unreachable)}  "
            f"-> no member can ever be flagged, whatever the biology"
        )
        if len(unreachable):
            print(
                f"            N range in that set: {int(unreachable.n.min())}–{int(unreachable.n.max())}"
            )
    else:
        print("\n  [capped] no group took the SD fallback (no exact-tie degeneracy)")

    # ---- 6. does the scale estimate predict the blow-up
    ok = gp[(gp.mad_over_median > 0) & np.isfinite(gp.mad_over_median) & (gp.z_max > 0)]
    if len(ok) > 10:
        r = np.corrcoef(np.log10(ok.mad_over_median), np.log10(ok.z_max))[0, 1]
        print(
            f"\n  [relation] corr(log10 MAD/|median|, log10 z_max) = {r:+.3f}"
            "   (strongly negative = the divisor, not the biology, sets the magnitude)"
        )


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    for m in MODALITIES:
        df = load(m)
        gp = per_group(df)
        gp.insert(0, "modality", m)
        report(m, gp, df)
        out = RESULTS / f"divisor_{m}.csv"
        gp.to_csv(out, index=False)
        print(f"\n  -> {out.relative_to(Path(__file__).resolve().parents[2])}")
    print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
