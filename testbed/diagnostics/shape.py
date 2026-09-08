#!/usr/bin/env python3
"""A1 — is the within-group distribution the shape MAD-z assumes?

    conda run -n aspergillus-bioutility-env python testbed/diagnostics/shape.py

`_mad_z` is Iglewicz-Hoaglin: `0.6745 * (x - median) / MAD`. The constant 0.6745
(= 1/1.4826) is chosen so that MAD estimates the SD **of a normal distribution**, and the
downstream `p = 0.5 * erfc(z / sqrt 2)` then reads z off a standard normal. Both steps assume
the group is roughly symmetric and unimodal. Where it is not:

  * right skew inflates z for the upper tail specifically — the direction we flag on, so the
    error is not symmetric noise, it is a bias toward false positives;
  * heavy tails mean the 3.5 cut sits at a very different tail probability than 1 in 4,300.

So A1 is not cosmetic: it decides whether the z -> p step is meaningful at all, which is what
B3 (empirical null) exists to replace if the answer is no.

Measured per (orthogroup, domain), on the RAW statistic oriented so high = peripheral — the
same quantity `_mad_z` receives. Reporting per group and never pooling, per the ground rules.

Two skew measures, because n is 40-130 and they fail differently:

  moment skew   the usual third standardised moment. Sensitive to exactly the few extreme
                members we are trying to detect, so a real outlier RAISES it. Cannot separate
                "skewed bulk" from "symmetric bulk + genuine outlier".
  Bowley skew   ((q75 - q50) - (q50 - q25)) / (q75 - q25). Quartile-based, bounded [-1, 1],
                and blind to the tails by construction — so it describes the BULK. This is the
                one that bears on whether the standardisation is sound, because MAD is itself
                a bulk statistic.

Reading them together is the point: high moment skew with near-zero Bowley skew is the
signature of a symmetric bulk plus a few true outliers, which is the regime MAD-z is FOR.
High Bowley skew means the bulk itself is asymmetric and the divisor is being estimated on a
shape the constant 0.6745 does not describe.

For structural, also reports the transformed scales so A1 and A3 give a verdict on the same
candidate transform (see remediation/structural_transform.py).
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "testbed" / "data"
RESULTS = REPO / "testbed" / "results"
sys.path.insert(0, str(REPO / "pipeline"))

MODALITIES = ("physchem", "patristic", "structural")
#: |Bowley| above this and the bulk is asymmetric enough that MAD/0.6745 is not estimating
#: what the z -> p step assumes. 0.2 is the conventional "noticeably skewed" mark for a
#: bounded [-1, 1] quartile measure; it is a reporting threshold, not a pipeline gate.
BOWLEY_FAIL = 0.2
MIN_N = 8


def oriented_raw(m: str, df: pd.DataFrame) -> pd.Series:
    """The quantity `_mad_z` actually sees, high = peripheral.

    physchem/patristic are stored already oriented that way; structural is a TM-score, where
    LOW means divergent, and the pipeline negates it before scoring.
    """
    return -df["raw"] if m == "structural" else df["raw"]


def bowley(x: np.ndarray) -> float:
    q25, q50, q75 = np.percentile(x, [25, 50, 75])
    denom = q75 - q25
    if denom == 0:
        return np.nan  # no bulk spread: the degenerate case B2 is for, not a shape result
    return float(((q75 - q50) - (q50 - q25)) / denom)


def per_group(df: pd.DataFrame, value: pd.Series) -> pd.DataFrame:
    rows = []
    tmp = df[["orthogroup", "domain"]].copy()
    tmp["v"] = value.to_numpy(float)
    tmp = tmp.dropna(subset=["v"])
    for (og, dom), sub in tmp.groupby(["orthogroup", "domain"], sort=False):
        x = sub["v"].to_numpy(float)
        if len(x) < MIN_N:
            continue
        s = pd.Series(x)
        rows.append(
            dict(
                orthogroup=og,
                domain=dom,
                n=len(x),
                moment_skew=float(s.skew()),
                bowley_skew=bowley(x),
                excess_kurtosis=float(s.kurt()),
            )
        )
    return pd.DataFrame(rows)


def summarise(g: pd.DataFrame, label: str) -> dict:
    b = g.bowley_skew.dropna()
    return dict(
        scale=label,
        groups=len(g),
        median_moment_skew=g.moment_skew.median(),
        median_bowley=b.median(),
        median_abs_bowley=b.abs().median(),
        pct_bulk_asymmetric=100.0 * (b.abs() > BOWLEY_FAIL).mean(),
        pct_right_skewed_bulk=100.0 * (b > BOWLEY_FAIL).mean(),
        median_excess_kurtosis=g.excess_kurtosis.median(),
        degenerate_iqr=int(g.bowley_skew.isna().sum()),
    )


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    out = []

    for m in MODALITIES:
        df = pd.read_csv(DATA / f"{m}.csv.gz", low_memory=False)
        df = df[df.z.notna() & df.raw.notna()].reset_index(drop=True)
        g = per_group(df, oriented_raw(m, df))
        g.to_csv(RESULTS / f"shape_{m}.csv", index=False)
        out.append(summarise(g, m))

    # structural under the candidate transforms, on the same rows, so A1 and A3 judge the
    # same object. v_* are the transformed values written by structural_transform.py.
    resc = RESULTS / "structural_rescored.csv.gz"
    if resc.exists():
        r = pd.read_csv(resc, low_memory=False)
        # Same row filter as the baseline above (`z` here is the pipeline's own structural z,
        # carried through by structural_transform.py). Filtering on `raw` alone would admit
        # rows the pipeline never scored and put the transformed scales on 627 groups against
        # the baseline's 623 — a shape comparison across different group sets.
        r = r[r.z.notna() & r.raw.notna()].reset_index(drop=True)
        t = np.clip(r.raw.to_numpy(float), 1e-6, 1.0 - 1e-6)
        for label, v in (
            ("structural[logit]", -np.log(t / (1.0 - t))),
            ("structural[log1m]", np.log(1.0 - t)),
        ):
            out.append(summarise(per_group(r, pd.Series(v)), label))
    else:
        print(f"  (no {resc.name} — skipping the transformed scales)\n", file=sys.stderr)

    s = pd.DataFrame(out)
    s.to_csv(RESULTS / "shape_summary.csv", index=False)

    print("A1 — within-group shape of the statistic MAD-z is applied to\n")
    print(
        f"{'scale':>18} {'groups':>7} {'moment skew':>12} {'Bowley':>8} {'|Bowley|':>9} "
        f"{'% bulk asym':>12} {'% right-skew':>13} {'exc kurt':>9} {'flat IQR':>9}"
    )
    for _, r in s.iterrows():
        print(
            f"{r.scale:>18} {r.groups:>7,} {r.median_moment_skew:>12.2f} "
            f"{r.median_bowley:>8.3f} {r.median_abs_bowley:>9.3f} "
            f"{r.pct_bulk_asymmetric:>11.1f}% {r.pct_right_skewed_bulk:>12.1f}% "
            f"{r.median_excess_kurtosis:>9.2f} {r.degenerate_iqr:>9,}"
        )
    print(
        "\n  moment skew  third moment; a genuine outlier raises it, so high is NOT by itself"
        "\n               a standardisation problem."
        f"\n  Bowley       quartile skew of the BULK, bounded [-1,1]; |Bowley| > {BOWLEY_FAIL}"
        "\n               counted as asymmetric. This is the one that bears on MAD-z validity."
        "\n  flat IQR     groups with q75 == q25: no bulk spread, so skew is undefined. These"
        "\n               are B2's resolution-gate cases, not shape failures."
    )
    print(f"\n  -> {(RESULTS / 'shape_summary.csv').relative_to(REPO)}")
    print(f"  -> {(RESULTS / 'shape_<modality>.csv').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
