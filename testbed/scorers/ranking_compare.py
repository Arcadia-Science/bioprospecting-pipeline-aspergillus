#!/usr/bin/env python3
"""Which ranking should order the shortlist? Measured on the whole cached corpus.

    conda run -n aspergillus-bioutility-env python testbed/scorers/ranking_compare.py

**The question.** The shortlist is ordered by z — the difference from the family
median divided by that family's own spread. Because the spread varies enormously
between families, the divisor may be driving the order more than the difference
does. This measures whether it is, and by how much.

Three rankings, all over the same rows:

    z            what ships today: (raw - median) / MAD, per family
    effect       the raw difference from the family median, no divisor. Comparable
                 across families by construction — a TM gap of 0.3 is 0.3 anywhere.
    calibrated   z re-expressed on the simulated null for THIS family's size
                 (`families.calibrate`). Restores the family- and size-context that
                 `effect` discards, on a scale that is common across both.

**Why this reads the cached per-member tables, not the matrix harness.** The other
scorers in this directory take a distance matrix, because resampling a family
requires recomputing every survivor's mean-TM from the matrix. Nothing here
resamples: each ranking is a monotone function of columns the tables already carry
(`raw`, `z`, `n_group`). Working from the tables covers all ~45,000 rows and all
three modalities instead of the ~50 structural families with cached matrices, which
is what makes the answer corpus-wide rather than indicative.

**Reads:** `testbed/data/{modality}.csv.gz`, `testbed/results/null_quantiles.csv`
**Writes:** `results/ranking_compare.csv`, `results/written_up_ranks.csv`
"""

from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "pipeline"))

from aspergillus_bioutility.lib.patristic_peripherality import (  # noqa: E402
    _patristic_z_input,
)
from aspergillus_bioutility.lib.structural_peripherality import (  # noqa: E402
    _structural_z_input,
)
from families import DATA, RESULTS, Z_THRESHOLD, calibrate  # noqa: E402

MODALITIES = ("physchem", "patristic", "structural")

#: Which end of each modality's raw statistic means "peripheral". Mirrors
#: `triage._RAW_STATISTIC`; structural is inverted because LOW mean TM is divergent.
PERIPHERAL_HIGH = {"physchem": True, "patristic": True, "structural": False}

#: Shortlist depths to compare at. 100 is roughly a year of validation capacity;
#: 500 is the per-modality `top_n` the pipeline keeps today.
DEPTHS = (100, 500)

#: From `triage.DEGENERATE_MAD_FRACTION`. Groups below it have a divisor that is not
#: measuring a comparable quantity, so it matters whether a ranking promotes them.
DEGENERATE_MAD_FRACTION = 0.01

#: The candidates written up so far, from `remediation/structural_transform.py`.
#: PLAN_EMPIRICAL_NULL.md §1 rule 4 requires re-checking them on every scoring
#: change — and for a RANKING change the flag-only check that script performs is
#: not enough, because a candidate can keep its flag and still fall off a top-N.
WRITTEN_UP = {
    ("OG0005043", "domain1", "A0A3A2Z9P2"): "APRT (A. sclerotialis)",
    ("OG0002921", "domain2", "A0A0F8X9N6"): "Thr deaminase (A. rambellii)",
    ("OG0001086", "domain1", "A0A5M3YLF9"): "ITPase (A. terreus)",
    ("OG0003018", "domain1", "A0A5N7B2M9"): "aminopeptidase P (A. bertholletiae)",
    ("OG0004084", "domain3", "A0A318YDI2"): "acyl-CoA DH (A. neoniger)",
    ("OG0002039", "domain1", "A0A4S3JV82"): "MR/MLE catalytic (A. tanneri)",
}


def _basis(m: str, raw: np.ndarray) -> np.ndarray:
    """`raw` on the scale the pipeline MAD-z's, oriented so HIGH means peripheral.

    Defined here rather than imported from `diagnostics/n_dependence.py` because that
    module pulls in matplotlib and the plotting harness at import time.
    """
    v = np.asarray(raw, dtype=float)
    if m == "structural":
        return _structural_z_input(v)
    if m == "patristic":
        return _patristic_z_input(v)
    return v if PERIPHERAL_HIGH.get(m, True) else -v


def score_table(m: str) -> pd.DataFrame:
    """The modality's scored rows with all three rankings attached."""
    df = pd.read_csv(DATA / f"{m}.csv.gz", low_memory=False)
    df = df[df.z.notna() & df.raw.notna()].copy()

    g = df.groupby(["orthogroup", "domain"], sort=False)["raw"]
    med = g.transform("median")
    # Same orientation convention as `triage._add_effect_and_scale_flags`.
    df["effect"] = (df.raw - med) if PERIPHERAL_HIGH[m] else (med - df.raw)

    # Degenerate-scale marking, on the basis the z actually divides by — the
    # correction made to the production code on 2026-09-08.
    basis = pd.Series(_basis(m, df.raw.to_numpy()), index=df.index)
    mad = basis.groupby([df.orthogroup, df.domain], sort=False).transform(
        lambda s: (s - s.median()).abs().median()
    )
    corpus_med_mad = float(
        df.assign(_m=mad).drop_duplicates(subset=["orthogroup", "domain"])["_m"].median()
    )
    df["degenerate"] = (mad < DEGENERATE_MAD_FRACTION * corpus_med_mad).fillna(False)

    # Calibrated: one call per distinct family size, since the lookup is size-keyed.
    df["calibrated"] = np.nan
    for n, idx in df.groupby("n_group", sort=False).groups.items():
        if not np.isfinite(n) or n < 4:
            continue
        df.loc[idx, "calibrated"] = calibrate(df.loc[idx, "z"].to_numpy(), int(n))

    # Percentile of the effect WITHIN this modality. Needed only for combining
    # across modalities: `effect` is in each modality's own units (TM, substitutions
    # per site, iso-score), so a bare max() across them would compare incommensurable
    # quantities and be won by whichever modality has the largest numeric scale —
    # patristic, whose p99 is ~6.6x structural's. That would be the same class of
    # artefact as ranking by the divisor. A percentile is unit-free, and because it
    # is monotone in effect it leaves every WITHIN-modality ordering untouched.
    df["effect_pct"] = df.effect.rank(pct=True)
    return df


def _key(df: pd.DataFrame) -> pd.Series:
    return df.orthogroup + "|" + df.domain + "|" + df.member


def compare(m: str, df: pd.DataFrame) -> list[dict]:
    """Top-N overlap and what each ranking's shortlist actually contains.

    `distinct_in_top` is the load-bearing diagnostic for `calibrated`: it saturates
    at the simulation's resolution ceiling, and a ranking whose top-N holds only a
    couple of distinct values is not ordering those rows at all — `nlargest` is
    picking arbitrarily from a large tied pool. Reported so the choice of primary
    sort key rests on measurement rather than on the overlap column alone.
    """
    rows = []
    for depth in DEPTHS:
        tops = {r: df.nlargest(depth, r) for r in ("z", "effect", "calibrated")}
        base = set(_key(tops["z"]))
        for ranking, top in tops.items():
            col = df[ranking].dropna()
            ceiling = col.max()
            rows.append(
                {
                    "modality": m,
                    "depth": depth,
                    "ranking": ranking,
                    "overlap_with_z": len(base & set(_key(top))),
                    "pct_overlap_with_z": 100 * len(base & set(_key(top))) / depth,
                    # The point of the exercise: does the shortlist hold proteins that
                    # actually differ? Reported in the raw statistic's own units.
                    "effect_median": float(top.effect.median()),
                    "effect_p10": float(top.effect.quantile(0.10)),
                    "n_group_median": float(top.n_group.median()),
                    "from_degenerate": int(top.degenerate.sum()),
                    # Tie diagnostics.
                    "distinct_in_top": int(top[ranking].nunique()),
                    "corpus_at_ceiling": int((col >= ceiling - 1e-9).sum()),
                }
            )
    return rows


def cross_modality(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Join the modalities and test the candidate cross-modality tiebreakers.

    The agreement count itself is deliberately unchanged — still `z >= 3.5` in each
    modality, still the primary sort key, because three independent methods agreeing
    is the strongest evidence in the system and this change does not touch it. What
    is under test is the TIEBREAK inside an agreement tier, which today is `max_z`.
    """
    frames = []
    for m, df in tables.items():
        keep = df[["orthogroup", "domain", "member", "z", "effect", "effect_pct", "calibrated"]]
        frames.append(keep.rename(columns={c: f"{m}_{c}" for c in keep.columns[3:]}))
    out = frames[0]
    for f in frames[1:]:
        out = out.merge(f, on=["orthogroup", "domain", "member"], how="outer")

    zc = [f"{m}_z" for m in tables]
    out["n_flagging"] = sum((out[c] >= Z_THRESHOLD).fillna(False).astype(int) for c in zc)
    out["max_z"] = out[zc].max(axis=1)
    out["max_effect_raw"] = out[[f"{m}_effect" for m in tables]].max(axis=1)
    out["max_effect_pct"] = out[[f"{m}_effect_pct" for m in tables]].max(axis=1)
    out["max_calibrated"] = out[[f"{m}_calibrated" for m in tables]].max(axis=1)
    # Which modality supplies the winning value under each tiebreaker.
    for key, cols in (
        ("z", zc),
        ("effect_raw", [f"{m}_effect" for m in tables]),
        ("effect_pct", [f"{m}_effect_pct" for m in tables]),
    ):
        out[f"winner_{key}"] = (
            out[cols].idxmax(axis=1).str.replace(f"_{key.split('_')[0]}.*$", "", regex=True)
        )
    return out


def written_up_ranks(tables: dict[str, pd.DataFrame]) -> pd.DataFrame:
    """Where each already-written-up candidate lands under each ranking."""
    rows = []
    for (og, dom, member), label in WRITTEN_UP.items():
        for m, df in tables.items():
            hit = df[(df.orthogroup == og) & (df.domain == dom) & (df.member == member)]
            if hit.empty:
                continue
            r = hit.iloc[0]
            rec = {"candidate": label, "modality": m, "n_group": int(r.n_group)}
            for ranking in ("z", "effect", "calibrated"):
                # Rank 1 = top of the shortlist under that ranking.
                rec[f"rank_{ranking}"] = int((df[ranking] > r[ranking]).sum()) + 1
                rec[f"score_{ranking}"] = float(r[ranking])
            rec["effect_units"] = float(r.effect)
            rows.append(rec)
    return pd.DataFrame(rows)


def main() -> int:
    RESULTS.mkdir(parents=True, exist_ok=True)
    tables, rows = {}, []
    for m in MODALITIES:
        df = score_table(m)
        tables[m] = df
        rows += compare(m, df)
        print(
            f"[{m}] {len(df):,} scored rows, {df.degenerate.sum():,} in degenerate-scale "
            f"groups, {(df.z >= Z_THRESHOLD).sum():,} above z={Z_THRESHOLD}"
        )

    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "ranking_compare.csv", index=False)

    print("\n[overlap] how much of the CURRENT (z-ranked) shortlist each ranking keeps")
    print(
        f"{'modality':>11} {'depth':>6} {'ranking':>11} {'kept':>7} {'med effect':>11} "
        f"{'p10 effect':>11} {'med n':>6} {'degen':>6} {'distinct':>9}"
    )
    for _, r in out.iterrows():
        print(
            f"{r.modality:>11} {r.depth:>6.0f} {r.ranking:>11} {r.pct_overlap_with_z:>6.0f}% "
            f"{r.effect_median:>11.4f} {r.effect_p10:>11.4f} {r.n_group_median:>6.0f} "
            f"{r.from_degenerate:>6.0f} {r.distinct_in_top:>9.0f}"
        )

    print("\n[saturation] can `calibrated` order the top of the list on its own?")
    for m in MODALITIES:
        s = out[(out.modality == m) & (out.depth == 500) & (out.ranking == "calibrated")]
        d, sat = int(s.distinct_in_top.iloc[0]), int(s.corpus_at_ceiling.iloc[0])
        verdict = "NO" if d < 50 else "usable"
        print(
            f"  {m:>11}: {sat:,} rows sit at the resolution ceiling; the top 500 holds "
            f"{d} distinct value(s) -> {verdict} as a primary sort key"
        )
    print(
        "  A ranking whose top 500 holds two distinct values is not ordering those rows;\n"
        "  `nlargest` is choosing arbitrarily from the tied pool, which is why the\n"
        "  calibrated top-100 skews to large families (they saturate more readily).\n"
        "  This is why `effect` is the primary key and `calibrated` only breaks its ties."
    )

    print("\n[verdict] does the divisor or the difference drive the current order?")
    for m in MODALITIES:
        s = out[(out.modality == m) & (out.depth == 100)]
        z_eff = float(s[s.ranking == "z"].effect_median.iloc[0])
        e_eff = float(s[s.ranking == "effect"].effect_median.iloc[0])
        keep = float(s[s.ranking == "effect"].pct_overlap_with_z.iloc[0])
        ratio = e_eff / z_eff if z_eff else float("nan")
        print(
            f"  {m:>11}: effect-ranking keeps {keep:.0f}% of the z top-100 and holds "
            f"differences {ratio:.1f}x larger ({z_eff:.4f} -> {e_eff:.4f})"
        )

    xm = cross_modality(tables)
    xm.to_csv(RESULTS / "cross_modality_rankings.csv", index=False)
    print("\n[cross-modality] agreement tiers are UNCHANGED (still z >= 3.5 per modality)")
    tiers = xm.n_flagging.value_counts().sort_index()
    for k, v in tiers.items():
        print(f"  {k} modality/ies flagging: {v:,} rows")

    print("\n  Which modality wins the tiebreak inside a tier — a balanced tiebreaker")
    print("  should not be dominated by one modality:")
    tied = xm[xm.n_flagging >= 2]
    print(f"{'tiebreaker':>14}  " + "  ".join(f"{m:>11}" for m in MODALITIES))
    for key, label in (
        ("z", "max_z (now)"),
        ("effect_raw", "max_effect"),
        ("effect_pct", "max_effect_pct"),
    ):
        share = tied[f"winner_{key}"].value_counts(normalize=True) * 100
        row = "  ".join(f"{share.get(m, 0.0):>10.0f}%" for m in MODALITIES)
        print(f"{label:>14}  {row}")
    print(
        "\n  `max_effect` on raw units is dominated by whichever modality has the\n"
        "  largest numeric scale, which is an artefact, not a finding. The percentile\n"
        "  is unit-free and monotone in effect, so it combines across modalities\n"
        "  without disturbing any within-modality ordering."
    )

    wu = written_up_ranks(tables)
    wu.to_csv(RESULTS / "written_up_ranks.csv", index=False)
    print("\n[candidates] rank of each written-up candidate under each ranking (1 = top)")
    print(f"{'candidate':>36} {'modality':>11} {'z':>8} {'effect':>8} {'calib':>8} {'units':>9}")
    for _, r in wu.sort_values(["candidate", "modality"]).iterrows():
        print(
            f"{r.candidate:>36} {r.modality:>11} {r.rank_z:>8.0f} {r.rank_effect:>8.0f} "
            f"{r.rank_calibrated:>8.0f} {r.effect_units:>9.4f}"
        )

    moved = wu[(wu.rank_z <= 500) & (wu.rank_effect > 500)]
    if len(moved):
        print(
            f"\n  {len(moved)} candidate-modality pair(s) leave the top 500 under the new "
            "ranking. Report as a finding; do not tune the ranking until they stop moving."
        )
        for _, r in moved.iterrows():
            print(f"    {r.candidate} ({r.modality}): rank {r.rank_z:.0f} -> {r.rank_effect:.0f}")
    else:
        print("\n  No written-up candidate leaves the top 500 under the new ranking.")

    print(f"\n  -> {(RESULTS / 'ranking_compare.csv').relative_to(REPO)}")
    print(f"  -> {(RESULTS / 'written_up_ranks.csv').relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
