#!/usr/bin/env python3
"""B1 for the patristic axis — does a transform fix it, and which one?

    conda run -n aspergillus-bioutility-env python testbed/remediation/patristic_transform.py

Mirrors `structural_transform.py` so the two axes are judged the same way. That
script established the method; this one applies it to the axis we have done least to.

**The diagnosis.** Patristic is milder than structural was, but faults in the same
direction. `mean_dist` is a distance on (0, inf) — no ceiling to crowd against, so
none of structural's cap-crowding — but the distribution is right-skewed
(median within-group skew 1.21, 64% of groups asymmetric per `diagnostics/shape.py`)
and less comparable across families than physchem (A3 fan 1.81 against 1.40).

**Candidates.** Both compress the right tail; neither is bounded, so unlike the
structural case there is no `logit` analogue to consider.

    current   z = mad_z(mean_dist)          what ships today
    log       z = mad_z(log(mean_dist))     the direct analogue of structural's log1m
    sqrt      z = mad_z(sqrt(mean_dist))    milder, included because `log` may overshoot

**Targets**, carried over from `structural_transform.py` — they come from the
simulated null-plus-realistic-signal control in `diagnostics/null_reference.py`, which
is what a sound standardisation of this corpus should look like:

    median max z              ~3.9
    median within-group skew  ~0.6
    % of median group flagged ~1-2%
    % groups flagging any     ~59%
    A3 fan                    1.40 is physchem, the reference for "working"

**The judgement this script exists to inform.** A transform that lands FURTHER from
the targets than the current scale should be rejected; one that overshoots them is not
automatically better than one that lands on them. Overshoot matters more here than it
did for structural, because `n_modalities_flagging` — still the primary sort key after
the 2026-09-08 ranking change — counts z-threshold flags, so shrinking this axis's flag
count directly moves rows between agreement tiers.

Nothing here writes to the pipeline; this is an evaluation. `--emit-z` writes the
rescored table for `diagnostics/plot_z_spread.py`.
"""

from __future__ import annotations
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DATA = REPO / "testbed" / "data"
RESULTS = REPO / "testbed" / "results"
sys.path.insert(0, str(REPO / "pipeline"))

from aspergillus_bioutility.lib.peripherality_common import (  # noqa: E402
    _mad_z,
)

Z_THRESHOLD = 3.5
MIN_MEMBERS = 4

#: Where a sound standardisation of this corpus should land. See the module docstring.
TARGETS = {
    "med_max_z": 3.9,
    "med_skew": 0.6,
    "med_pct_flagged": 1.5,
    "pct_groups_flagging": 59.0,
    "fan": 1.40,
}

#: The candidates written up so far, shared with `structural_transform.py`. Rule 4 of
#: `PLAN_EMPIRICAL_NULL.md` §1 requires re-checking them on every scoring change.
WRITTEN_UP = {
    ("OG0005043", "domain1", "A0A3A2Z9P2"): "APRT (A. sclerotialis)",
    ("OG0002921", "domain2", "A0A0F8X9N6"): "Thr deaminase (A. rambellii)",
    ("OG0001086", "domain1", "A0A5M3YLF9"): "ITPase (A. terreus)",
    ("OG0003018", "domain1", "A0A5N7B2M9"): "aminopeptidase P (A. bertholletiae)",
    ("OG0004084", "domain3", "A0A318YDI2"): "acyl-CoA DH (A. neoniger)",
    ("OG0002039", "domain1", "A0A4S3JV82"): "MR/MLE catalytic (A. tanneri)",
}


def scales(mean_dist: np.ndarray) -> dict[str, np.ndarray]:
    """Each entry is the quantity to MAD-z. Peripheral is HIGH `mean_dist` — further
    from the rest of the tree — so every scale here is increasing, and none needs
    the negation `structural_transform` applies to TM."""
    v = np.asarray(mean_dist, dtype=float)
    return {
        "current": v,
        "log": np.log(v),
        "sqrt": np.sqrt(v),
    }


def rescore(df: pd.DataFrame) -> pd.DataFrame:
    """Recompute z per (orthogroup, domain) under every scale."""
    cols = list(scales(np.array([1.0])).keys())
    out = df.copy()
    for c in cols:
        out[f"z_{c}"] = np.nan
        # The transformed statistic itself, kept because the skew and the
        # MAD/|median| comparisons are properties of the SCALE, not of the raw
        # values — computing them on `raw` makes them identical for every
        # candidate and silently useless.
        out[f"v_{c}"] = np.nan
    for _key, g in df.groupby(["orthogroup", "domain"], sort=False):
        raw = g["raw"].to_numpy(float)
        if len(raw) < MIN_MEMBERS or not np.isfinite(raw).all() or (raw <= 0).any():
            continue
        for c, v in scales(raw).items():
            out.loc[g.index, f"v_{c}"] = v
            out.loc[g.index, f"z_{c}"] = _mad_z(v)
    return out


def group_metrics(df: pd.DataFrame, col: str, basis_col: str) -> dict:
    """The five comparison statistics, all per-group then aggregated.

    `basis_col` must be the TRANSFORMED statistic, not the raw one: the skew and
    the MAD/|median| ratio describe the scale being proposed, so computing them on
    the raw values would return the same number for every candidate.
    """
    max_z, iqrs, skews, pcts, mads = [], [], [], [], []
    for _key, g in df.groupby(["orthogroup", "domain"], sort=False):
        z = g[col].to_numpy(float)
        if not np.isfinite(z).all() or len(z) < MIN_MEMBERS:
            continue
        v = g[basis_col].to_numpy(float)
        max_z.append(z.max())
        iqr = np.percentile(z, 75) - np.percentile(z, 25)
        if iqr > 0:
            iqrs.append(iqr)
        skews.append(float(pd.Series(v).skew()))
        pcts.append(float((z >= Z_THRESHOLD).mean() * 100))
        med = np.median(v)
        mads.append(np.median(np.abs(v - med)) / abs(med) if med else np.nan)
    iqrs = np.array(iqrs)
    return {
        "groups": len(max_z),
        "med_mad_over_med": float(np.nanmedian(mads)),
        "med_max_z": float(np.median(max_z)),
        "max_z": float(np.max(max_z)),
        "med_skew": float(np.median(skews)),
        "med_pct_flagged": float(np.median(pcts)),
        "pct_groups_flagging": float(np.mean([p > 0 for p in pcts]) * 100),
        "fan": float(np.percentile(iqrs, 90) / np.percentile(iqrs, 10)),
    }


def _distance_from_targets(row: pd.Series) -> float:
    """Mean relative distance from the targets — a single number to rank scales by.

    Relative, because the five statistics are on wildly different scales. Reported
    rather than used to decide automatically: a scale that overshoots one target and
    lands on four is not obviously worse than one that is mediocre on all five, and
    that trade is a judgement.
    """
    return float(np.mean([abs(row[k] - v) / v for k, v in TARGETS.items() if np.isfinite(row[k])]))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--emit-z", action="store_true", help="write the rescored table")
    args = ap.parse_args()
    RESULTS.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(DATA / "patristic.csv.gz", low_memory=False)
    df = df[df.z.notna() & df.raw.notna()].copy()
    print(f"[data] {len(df):,} scored rows, {df.groupby(['orthogroup', 'domain']).ngroups} groups")
    print(
        f"       mean_dist range {df.raw.min():.3g} - {df.raw.max():.3g}; "
        f"{(df.raw <= 0).sum()} non-positive (a log needs zero of these)"
    )

    out = rescore(df)

    # Sanity: the reimplemented `current` must reproduce the shipped z.
    both = out.z.notna() & out.z_current.notna()
    err = float(np.abs(out.loc[both, "z"] - out.loc[both, "z_current"]).max())
    print(f"[check] reimplemented 'current' vs pipeline z: max abs error {err:.2e}")

    rows = []
    for c in ("current", "log", "sqrt"):
        m = group_metrics(out, f"z_{c}", f"v_{c}")
        m["scale"] = c
        rows.append(m)
    tbl = pd.DataFrame(rows).set_index("scale")
    tbl["dist_from_targets"] = tbl.apply(_distance_from_targets, axis=1)

    print("\n[metrics] against the simulated-ideal targets")
    hdr = (
        f"{'scale':>9} {'med MAD/|med|':>14} {'med max z':>10} {'max z':>10} "
        f"{'med skew':>9} {'med % flag':>11} {'% grps flag':>12} {'fan':>6} {'dist':>6}"
    )
    print(hdr)
    print(
        f"{'TARGET':>9} {'—':>14} {TARGETS['med_max_z']:>10.2f} {'—':>10} "
        f"{TARGETS['med_skew']:>9.2f} {TARGETS['med_pct_flagged']:>10.1f}% "
        f"{TARGETS['pct_groups_flagging']:>11.1f}% {TARGETS['fan']:>6.2f} {'—':>6}"
    )
    for c, r in tbl.iterrows():
        print(
            f"{c:>9} {r.med_mad_over_med:>14.4f} {r.med_max_z:>10.2f} {r.max_z:>10,.0f} "
            f"{r.med_skew:>9.2f} {r.med_pct_flagged:>10.1f}% {r.pct_groups_flagging:>11.1f}% "
            f"{r.fan:>6.2f} {r.dist_from_targets:>6.2f}"
        )

    print("\n[churn] flag-state changes vs current")
    base = out.z_current >= Z_THRESHOLD
    for c in ("log", "sqrt"):
        new = out[f"z_{c}"] >= Z_THRESHOLD
        both_ok = out.z_current.notna() & out[f"z_{c}"].notna()
        gained = int((new & ~base & both_ok).sum())
        lost = int((~new & base & both_ok).sum())
        print(
            f"  {c:>6}: flagged now {int((new & both_ok).sum()):,} "
            f"(was {int((base & both_ok).sum()):,})   gained {gained:,}  lost {lost:,}"
        )
    print(
        "  A purely subtractive change (gained 0) retracts over-flagging rather than\n"
        "  discovering anything new — the same property that made the structural\n"
        "  rescale trustworthy. But note `n_modalities_flagging` is the primary sort\n"
        "  key, so every lost flag moves a row down an agreement tier."
    )

    print("\n[candidates] patristic z for the briefs written so far")
    print(f"{'candidate':>36} {'current':>9} {'log':>9} {'sqrt':>9}  flag change")
    key = out.set_index(["orthogroup", "domain", "member"])
    recheck = []
    for k, label in WRITTEN_UP.items():
        if k not in key.index:
            print(f"{label:>36}   (not in the scored subset)")
            continue
        r = key.loc[k]
        r = r.iloc[0] if isinstance(r, pd.DataFrame) else r
        st = {
            c: ("flag" if r[f"z_{c}"] >= Z_THRESHOLD else "clean")
            for c in ("current", "log", "sqrt")
        }
        changed = (
            ""
            if len(set(st.values())) == 1
            else f"  <-- {st['current']} -> {st['log']}/{st['sqrt']}"
        )
        print(
            f"{label:>36} {r.z_current:>9.2f} {r.z_log:>9.2f} {r.z_sqrt:>9.2f}"
            f"  {st['current']}{changed}"
        )
        recheck.append(
            {
                "candidate": label,
                **{f"z_{c}": float(r[f"z_{c}"]) for c in st},
                **{f"status_{c}": st[c] for c in st},
                "status_changed": st["current"] != st["log"],
            }
        )
    rc = pd.DataFrame(recheck)
    rc.to_csv(RESULTS / "patristic_written_up_recheck.csv", index=False)
    n_changed = int(rc.status_changed.sum()) if len(rc) else 0
    print(f"\n  {n_changed} of {len(rc)} written-up candidate(s) change status under log")

    tbl.reset_index().to_csv(RESULTS / "patristic_transform_summary.csv", index=False)
    if args.emit_z:
        keep = [
            "orthogroup",
            "domain",
            "member",
            "raw",
            "n_group",
            "z",
            "z_current",
            "z_log",
            "z_sqrt",
        ]
        keep = [c for c in keep if c in out.columns]
        out[keep].to_csv(RESULTS / "patristic_rescored.csv.gz", index=False, compression="gzip")
        print(f"  -> {(RESULTS / 'patristic_rescored.csv.gz').relative_to(REPO)}")
    print(f"  -> {(RESULTS / 'patristic_transform_summary.csv').relative_to(REPO)}")
    print(f"  -> {(RESULTS / 'patristic_written_up_recheck.csv').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
