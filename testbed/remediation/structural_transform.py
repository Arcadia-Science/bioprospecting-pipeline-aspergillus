#!/usr/bin/env python3
"""B1 prototype — does a variance-stabilising transform fix the structural axis?

    conda run -n aspergillus-bioutility-env python testbed/remediation/structural_transform.py

The diagnosis: `mean_tm` is bounded on (0, 1] and a conserved domain piles its whole group
above 0.98 (corpus median 0.9803, max 0.9996). MAD is then minuscule by construction —
median MAD/|median| = 2.0e-3, two orders of magnitude tighter than the other two modalities —
so z tracks how uniform the group is rather than how unusual the member is. Evidence: as z
climbs from 3.5 to >100 the actual TM difference only grows 0.037 -> 0.102, while the group
median RISES 0.971 -> 0.993.

A floor or gate cannot fix that, because 92% of groups are in the affected regime. The scale
itself has to change. Candidates, both of which decompress the region near 1 where the whole
group sits:

    current   z = mad_z(-TM)                baseline, what ships today
    logit     z = mad_z(-logit(TM))         logit(TM) = log(TM / (1 - TM))
    log1m     z = mad_z(log(1 - TM))        works on the "distance" 1 - TM

Sign convention throughout: peripheral means structurally DIVERGENT, i.e. LOW TM, and must
give HIGH z — matching the pipeline, which z-scores the negated statistic for this reason.

Everything is scored with the pipeline's own `_mad_z`, so differences between columns come
from the scale and nothing else. Nothing here writes to the pipeline; this is an evaluation.

Targets, taken from what the other modalities and the simulated control already established:

    median MAD/|median|      2.0e-3  ->  ~1e-2   (physchem sits at 7.9e-2)
    median max z             14.44   ->  ~3.9    (simulated ideal, 2% real outliers)
    median within-group skew 2.49    ->  ~0.6
    % of median group flagged 9.3%   ->  ~1-2%
    % groups flagging anything 92%   ->  ~59%

A transform that does not also narrow the A3 comparability fan is not worth adopting, so
`--emit-z` writes the rescored table for `diagnostics/plot_z_spread.py` to re-plot.
"""

from __future__ import annotations
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "testbed" / "data"
RESULTS = REPO / "testbed" / "results"
sys.path.insert(0, str(REPO / "pipeline"))

from aspergillus_bioutility.lib.peripherality_common import _mad_z  # noqa: E402

Z_THRESHOLD = 3.5
EPS = 1e-6

#: the candidates written up this month, to check none silently changes status
WRITTEN_UP = {
    ("OG0005043", "domain1", "A0A3A2Z9P2"): "APRT (A. sclerotialis)",
    ("OG0002921", "domain2", "A0A0F8X9N6"): "Thr deaminase (A. rambellii)",
    ("OG0001086", "domain1", "A0A5M3YLF9"): "ITPase (A. terreus)",
    ("OG0003018", "domain1", "A0A5N7B2M9"): "aminopeptidase P (A. bertholletiae)",
    ("OG0004084", "domain3", "A0A318YDI2"): "acyl-CoA DH (A. neoniger)",
    ("OG0002039", "domain1", "A0A4S3JV82"): "MR/MLE catalytic (A. tanneri)",
}


def scales(tm: np.ndarray) -> dict[str, np.ndarray]:
    """Each entry is the quantity to MAD-z, oriented so that low TM gives high z."""
    t = np.clip(tm, EPS, 1.0 - EPS)
    return {
        "current": -t,
        "logit": -np.log(t / (1.0 - t)),
        "log1m": np.log(1.0 - t),
    }


def rescore(df: pd.DataFrame) -> pd.DataFrame:
    """Recompute z per (orthogroup, domain) under every scale, on the scored subset only.

    Rows the pipeline did not score (length-filtered, or no successful pair) are carried
    through with NaN so the frame stays joinable, but they never enter a baseline — same
    convention as the pipeline itself.
    """
    out = df.copy()
    for name in scales(np.array([0.5])):
        out[f"z_{name}"] = np.nan
        out[f"v_{name}"] = np.nan
    for _, g in df.groupby(["orthogroup", "domain"], sort=False):
        m = g.z.notna() & g.raw.notna()
        if m.sum() < 4:
            continue
        idx = g.index[m]
        for name, v in scales(g.loc[idx, "raw"].to_numpy(float)).items():
            out.loc[idx, f"z_{name}"] = _mad_z(v)
            out.loc[idx, f"v_{name}"] = v
    return out


def per_group_metrics(out: pd.DataFrame, col: str) -> pd.DataFrame:
    """`mad_over_median` is computed on the TRANSFORMED value for this scale, not on raw TM —
    otherwise it is identical for every scale by construction and says nothing."""
    vcol = "v_" + col.removeprefix("z_")
    g = out.dropna(subset=[col]).groupby(["orthogroup", "domain"])
    rows = []
    for (og, dom), sub in g:
        v = sub[col].to_numpy(float)
        tv = sub[vcol].to_numpy(float)
        med, mad = np.median(tv), np.median(np.abs(tv - np.median(tv)))
        rows.append(
            dict(
                orthogroup=og,
                domain=dom,
                n=len(v),
                z_max=v.max(),
                pct_flagged=100.0 * (v >= Z_THRESHOLD).mean(),
                any_flagged=bool((v >= Z_THRESHOLD).any()),
                skewness=float(pd.Series(v).skew()),
                mad_over_median=abs(mad / med) if med else np.nan,
            )
        )
    return pd.DataFrame(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--emit-z", action="store_true", help="write the rescored table for re-plotting the A3 fan"
    )
    args = ap.parse_args()

    RESULTS.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(DATA / "structural.csv.gz", low_memory=False)
    out = rescore(df)

    # sanity: the reimplemented baseline must reproduce the pipeline's own z
    m = out.z.notna() & out.z_current.notna()
    err = float(np.max(np.abs(out.loc[m, "z_current"] - out.loc[m, "z"])))
    print(f"[check] reimplemented 'current' vs pipeline z: max abs error {err:.2e}\n")

    cols = ["z_current", "z_logit", "z_log1m"]
    print(
        f"{'scale':>10} {'med MAD/|med|':>14} {'med max z':>10} {'max z':>10} "
        f"{'med skew':>9} {'med % flagged':>14} {'% groups flag':>14}"
    )
    print(
        f"{'TARGET':>10} {'~1e-2':>14} {'~3.9':>10} {'~8':>10} {'~0.6':>9} {'~1-2%':>14} {'~59%':>14}"
    )
    summary = []
    for c in cols:
        gm = per_group_metrics(out, c)
        row = dict(
            scale=c.removeprefix("z_"),
            med_mad_over_median=gm.mad_over_median.median(),
            med_max_z=gm.z_max.median(),
            max_z=gm.z_max.max(),
            med_skew=gm.skewness.median(),
            med_pct_flagged=gm.pct_flagged.median(),
            pct_groups_flagging=100.0 * gm.any_flagged.mean(),
            groups=len(gm),
        )
        summary.append(row)
        print(
            f"{row['scale']:>10} {row['med_mad_over_median']:>14.2e} {row['med_max_z']:>10.2f} "
            f"{row['max_z']:>10,.0f} {row['med_skew']:>9.2f} {row['med_pct_flagged']:>13.2f}% "
            f"{row['pct_groups_flagging']:>13.1f}%"
        )
    pd.DataFrame(summary).to_csv(RESULTS / "structural_transform_summary.csv", index=False)

    # ---- churn: how many structural flags change state.
    # Cross-modality / gold-tier impact is NOT computed here — it needs all three
    # modalities and a BH recompute; see remediation/gold_tier_impact.py.
    print("\n[churn] structural flag-state changes vs current, on the scored subset")
    base = out.z_current >= Z_THRESHOLD
    for c in ("z_logit", "z_log1m"):
        new = out[c] >= Z_THRESHOLD
        both = out.z_current.notna() & out[c].notna()
        gained = int((new & ~base & both).sum())
        lost = int((~new & base & both).sum())
        print(
            f"          {c.removeprefix('z_'):>6}: flagged now {int((new & both).sum()):,} "
            f"(was {int((base & both).sum()):,})   gained {gained:,}  lost {lost:,}"
        )

    # ---- the written-up candidates
    #
    # PLAN_EMPIRICAL_NULL.md §1 rule 4 requires this recheck to be *reported*, so
    # it is written out and not only printed — a status change that exists solely
    # in a terminal scrollback is not a recorded finding.
    print("\n[candidates] structural z for the briefs written this month")
    print(f"{'candidate':>36} {'current':>9} {'logit':>9} {'log1m':>9}  flag change")
    key = out.set_index(["orthogroup", "domain", "member"])
    recheck = []
    for k, label in WRITTEN_UP.items():
        if k not in key.index:
            print(f"{label:>36}   (not in the scored subset)")
            recheck.append(
                {
                    "candidate": label,
                    "orthogroup": k[0],
                    "domain": k[1],
                    "member": k[2],
                    "in_scored_subset": False,
                }
            )
            continue
        r = key.loc[k]
        r = r.iloc[0] if isinstance(r, pd.DataFrame) else r
        was = "flag" if r.z_current >= Z_THRESHOLD else "clean"
        now_l = "flag" if r.z_logit >= Z_THRESHOLD else "clean"
        now_m = "flag" if r.z_log1m >= Z_THRESHOLD else "clean"
        changed = "" if (was == now_l == now_m) else f"  <-- {was} -> {now_l}/{now_m}"
        print(
            f"{label:>36} {r.z_current:>9.2f} {r.z_logit:>9.2f} {r.z_log1m:>9.2f}"
            f"  {was}{changed}"
        )
        recheck.append(
            {
                "candidate": label,
                "orthogroup": k[0],
                "domain": k[1],
                "member": k[2],
                "in_scored_subset": True,
                "z_current": r.z_current,
                "z_logit": r.z_logit,
                "z_log1m": r.z_log1m,
                "status_current": was,
                "status_logit": now_l,
                "status_log1m": now_m,
                "status_changed": was != now_m,
            }
        )
    recheck_df = pd.DataFrame(recheck)
    recheck_df.to_csv(RESULTS / "written_up_recheck.csv", index=False)
    n_changed = int(recheck_df.get("status_changed", pd.Series(dtype=bool)).sum())
    print(f"\n  {n_changed} of {len(recheck_df)} written-up candidate(s) change status under log1m")
    print(f"  -> {(RESULTS / 'written_up_recheck.csv').relative_to(REPO)}")

    if args.emit_z:
        keep = ["orthogroup", "domain", "member", "raw", "n_group", "z", *cols]
        out[keep].to_csv(RESULTS / "structural_rescored.csv.gz", index=False, compression="gzip")
        print(f"\n  -> {(RESULTS / 'structural_rescored.csv.gz').relative_to(REPO)}")
    print(f"  -> {(RESULTS / 'structural_transform_summary.csv').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
