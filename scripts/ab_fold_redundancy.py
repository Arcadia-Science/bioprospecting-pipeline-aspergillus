#!/usr/bin/env python3
"""Compare the production fold-redundancy merge rule (median cross-cluster TM
≥ 0.9) against a Mann–Whitney U alternative on the same input data.

The library writes per-OG CSV side artefacts at
`data/fold_redundancy_ab/<og>.csv` whenever `compute_cluster_fold_groups`
runs with `ab_log_path` set (default behaviour of `process_orthogroup`).
This script walks every such CSV and computes:

  1. Per-pair four-way contingency: median-merge × MWU-merge.
  2. OG-level partition agreement: do the two rules end up with the same
     `domain_label → fold_group` mapping after union-find?
  3. Disagreement details: the actual cluster pairs where the two rules
     diverge, with cross/within medians + MWU p-value + effect size so
     you can spot-check the failure modes (rigid fold below 0.9, flexible
     fold above the MWU acceptance threshold, etc.).

Usage:

    python scripts/ab_fold_redundancy.py                # walks data/fold_redundancy_ab/
    python scripts/ab_fold_redundancy.py --out report/  # also writes plots + summary CSVs
    python scripts/ab_fold_redundancy.py --ab-dir path/ # override input dir

The production partition is unaffected — this is a read-only analysis.
"""

from __future__ import annotations
import argparse
import sys
from pathlib import Path

# Headless matplotlib so this runs in CI / over SSH without a display.
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

# ---------------------------------------------------------------------------
# Union-find replay (identical algorithm to lib/domain_splitting)
# ---------------------------------------------------------------------------


def _partition(labels: list[str], merges: list[tuple[str, str]]) -> dict[str, str]:
    """Apply a list of pairwise merges via union-find; return label → root."""
    parent = {lab: lab for lab in labels}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry

    for a, b in merges:
        union(a, b)
    return {lab: find(lab) for lab in labels}


def _normalised_partition(partition: dict[str, str]) -> frozenset[frozenset[str]]:
    """Canonicalise a label→root partition as a set-of-sets, so two partitions
    can be compared by equality without depending on which member was picked
    as the canonical root by either rule's iteration order."""
    groups: dict[str, set[str]] = {}
    for lab, root in partition.items():
        groups.setdefault(root, set()).add(lab)
    return frozenset(frozenset(s) for s in groups.values())


# ---------------------------------------------------------------------------
# Per-OG aggregation
# ---------------------------------------------------------------------------


def _per_og_summary(og: str, df: pd.DataFrame) -> dict:
    """Compute partition-level agreement for ONE OG."""
    labels = sorted(set(df["cluster_a"]) | set(df["cluster_b"]))
    median_merges = [
        (r["cluster_a"], r["cluster_b"]) for _, r in df.iterrows() if r["merge_under_median"]
    ]
    mwu_merges = [
        (r["cluster_a"], r["cluster_b"]) for _, r in df.iterrows() if r["merge_under_mwu"]
    ]
    p_median = _normalised_partition(_partition(labels, median_merges))
    p_mwu = _normalised_partition(_partition(labels, mwu_merges))
    return {
        "orthogroup": og,
        "n_clusters": len(labels),
        "n_pairs": len(df),
        "n_pairs_disagree": int((df["merge_under_median"] != df["merge_under_mwu"]).sum()),
        "n_groups_under_median": len(p_median),
        "n_groups_under_mwu": len(p_mwu),
        "same_partition": bool(p_median == p_mwu),
    }


# ---------------------------------------------------------------------------
# Contingency table + plots
# ---------------------------------------------------------------------------


def _contingency(pairs: pd.DataFrame) -> pd.DataFrame:
    """Four-way table: median-merge × MWU-merge. Always shows all four cells
    (False/True × False/True), even when one bool is constant across the
    corpus — otherwise `pd.crosstab` collapses to one row/column and obscures
    the symmetry of the comparison."""
    tab = pd.crosstab(
        pairs["merge_under_median"].astype(bool),
        pairs["merge_under_mwu"].astype(bool),
        dropna=False,
    )
    tab = tab.reindex(index=[False, True], columns=[False, True], fill_value=0)
    tab.index.name = "merge_under_median"
    tab.columns.name = "merge_under_mwu"
    return tab


def _parse_floats(s: str) -> list[float]:
    """Parse a ';'-joined float list (NaN-tolerant)."""
    if not isinstance(s, str) or not s:
        return []
    out: list[float] = []
    for x in s.split(";"):
        try:
            out.append(float(x))
        except ValueError:
            out.append(float("nan"))
    return out


# ---------------------------------------------------------------------------
# Within-cluster multimodality detector (KDE + peak finding).
#
# Self-contained read-only DIAGNOSTIC. Operates on the existing AB-log CSV
# data — does NOT touch the pipeline library and does NOT change any pipeline
# output. To revert: delete `_detect_subclusters` (and its call site in
# main()); the rest of the analysis script is unchanged. The detector is
# additive on purpose so the splitting policy can be designed offline before
# any production code is touched.
#
# What it does:
#   - For each (orthogroup, cluster) seen in the AB log (deduplicated, since
#     a cluster appears as both `cluster_a` and `cluster_b` in different
#     rows), collect its within-cluster TM-score vector (e.g. 10 entries
#     from the upper-triangular 5x5 within-sample).
#   - Fit a Gaussian KDE on that 1-D vector, evaluate on a grid over [0, 1].
#   - find_peaks → multimodal when ≥2 well-separated peaks with a clear
#     density valley between them.
#   - Output one row per multimodal cluster (orthogroup, cluster_final,
#     cluster_putdom, n_peaks, peak_positions, valley_position, …).
#
# CAVEAT: with the current 5-PDB sample, there are only 10 within-cluster
# TM pairs. That's enough to flag obvious bimodal cases (well-separated
# 0.95/0.25 peaks like OG0000220's putdom3) but borderline cases will be
# noisy. If we proceed to splitting, the SAMPLE SIZE in
# compute_cluster_fold_groups should be bumped (10 PDBs → 45 within-cluster
# pairs gives much cleaner KDEs).


def _detect_subclusters(
    pairs: pd.DataFrame,
    *,
    grid_size: int = 100,
    kde_bandwidth: float = 0.08,
    min_peak_height_frac: float = 0.30,
    min_valley_drop: float = 0.50,
    min_peak_separation: float = 0.20,
    min_samples: int = 6,
) -> pd.DataFrame:
    """Flag clusters whose within-cluster TM-score distribution is multimodal.

    Returns one row per multimodal `(orthogroup, cluster)`:

        orthogroup, cluster_final, cluster_putdom,
        n_within_tms, n_peaks,
        peak_positions, peak_densities,
        valley_position, valley_density_ratio,
        n_low_tm (TM ≤ valley), n_high_tm (TM > valley)

    Thresholds:
        - `min_peak_height_frac`: peak's KDE density must be ≥ this fraction
          of the global max KDE density (filters out KDE noise).
        - `min_valley_drop`: valley between adjacent peaks must dip below
          (1 - min_valley_drop) × min(adjacent peak densities) — ensures the
          modes are actually separated, not just a wobble on one peak.
        - `min_peak_separation`: adjacent peaks must be ≥ this far apart in
          TM-score (filters out closely-spaced KDE artefacts).
        - `min_samples`: clusters with fewer than this many within-cluster
          TM samples are skipped (KDE on <6 points is noisy).
        - `kde_bandwidth`: passed as `bw_method` to `gaussian_kde`. Default
          0.08 (in TM-score units). Smaller than the Silverman auto for
          N≈10 — keeps the KDE narrow enough that two well-separated
          modes (e.g. 0.25 and 0.95 from a heterogeneous OG cluster)
          produce a clear valley between them. Increasing the within-cluster
          sample size (currently 5 PDBs → 10 within-pairs) would justify a
          wider bandwidth for cleaner statistics.
    """
    # Detection logic lives in the lib so the production splitter
    # (`_split_heterogeneous_clusters`) and this diagnostic produce
    # identical decisions. Import here (not at module top) to keep the
    # ab_fold_redundancy.py script's import surface light.
    import sys as _sys

    _sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "pipeline"))
    from aspergillus_bioutility.lib.domain_splitting import detect_multimodal_within_tms

    # De-dupe within-cluster TM vectors: each cluster appears in multiple
    # (a, b) pair rows but its `within_<x>_tms` is computed once per
    # cluster. Index by (og, putdom_label) → (final_label, tms).
    by_cluster: dict[tuple[str, str], tuple[str, list[float]]] = {}
    for _, row in pairs.iterrows():
        og = row["orthogroup"]
        for side in ("a", "b"):
            putdom = row.get(f"cluster_{side}")
            final = row.get(f"cluster_{side}_final", putdom)
            tms_str = row.get(f"within_{side}_tms")
            if not isinstance(tms_str, str):
                continue
            key = (og, putdom)
            if key in by_cluster:
                continue  # already seen this cluster's within-distribution
            tms = [t for t in _parse_floats(tms_str) if t == t]  # drop NaN
            by_cluster[key] = (final, tms)

    out_rows: list[dict] = []
    for (og, putdom), (final, tms) in by_cluster.items():
        if len(tms) < min_samples:
            continue
        detection = detect_multimodal_within_tms(
            tms,
            grid_size=grid_size,
            kde_bandwidth=kde_bandwidth,
            min_peak_height_frac=min_peak_height_frac,
            min_valley_drop=min_valley_drop,
            min_peak_separation=min_peak_separation,
            min_samples=min_samples,
        )
        if detection is None:
            continue
        valley_x = detection["valley_tm"]
        peaks_xy = list(zip(detection["peak_positions"], detection["peak_densities"], strict=False))
        tms_arr = np.asarray(tms)
        n_low = int((tms_arr <= valley_x).sum())
        n_high = int((tms_arr > valley_x).sum())
        out_rows.append(
            {
                "orthogroup": og,
                "cluster_final": final,
                "cluster_putdom": putdom,
                "n_within_tms": len(tms),
                "n_peaks": len(peaks_xy),
                "peak_positions": ";".join(f"{p:.3f}" for p, _ in peaks_xy),
                "peak_densities": ";".join(f"{d:.3f}" for _, d in peaks_xy),
                "valley_position": valley_x,
                "valley_density_ratio": detection["valley_density_ratio"],
                "n_low_tm": n_low,
                "n_high_tm": n_high,
            }
        )

    if not out_rows:
        return pd.DataFrame(
            columns=[
                "orthogroup",
                "cluster_final",
                "cluster_putdom",
                "n_within_tms",
                "n_peaks",
                "peak_positions",
                "peak_densities",
                "valley_position",
                "valley_density_ratio",
                "n_low_tm",
                "n_high_tm",
            ]
        )
    return (
        pd.DataFrame(out_rows)
        .sort_values(["orthogroup", "cluster_final"], kind="stable")
        .reset_index(drop=True)
    )


def _detect_contamination(
    pairs: pd.DataFrame,
    *,
    min_high_tm: float = 0.9,
    min_high_fraction: float = 0.8,
) -> pd.DataFrame:
    """Per (orthogroup, cluster_pair), look for accessions whose cross-cluster
    TM-scores against the other cluster cluster systematically sit near the
    same-fold regime (≥ `min_high_tm`) — i.e. one specific protein in cluster
    A scores ≥0.9 against most of cluster B's sample, while the rest of A
    scores ~0.25–0.6.

    Returns one row per suspected contaminator:

        orthogroup, current_cluster, suspected_cluster,
        contaminator_acc, n_high_to_suspected, n_total_to_suspected,
        mean_tm_to_suspected, mean_tm_within_current,
        cluster_mean_tm_to_suspected

    Where `cluster_mean_tm_to_suspected` is the mean TM-score from the rest
    of `current_cluster` (excluding the suspected contaminator) against the
    suspected cluster — gives you the "normal" cross-cluster baseline for
    comparison.

    Detection is conservative: a candidate qualifies when ≥ `min_high_fraction`
    of its cross-scores against the suspected cluster's sample are ≥
    `min_high_tm`. With 5 samples per cluster, that's "≥4 of 5 scores ≥ 0.9".
    """
    out_rows: list[dict] = []
    for _, row in pairs.iterrows():
        if not isinstance(row.get("sample_a_accs"), str) or not isinstance(
            row.get("sample_b_accs"), str
        ):
            continue  # AB log from before the accession-tracking refactor
        accs_a = row["sample_a_accs"].split(";")
        accs_b = row["sample_b_accs"].split(";")
        cross_tms = _parse_floats(row["cross_tms"])
        n_a, n_b = len(accs_a), len(accs_b)
        if not cross_tms or len(cross_tms) != n_a * n_b:
            continue  # malformed log; skip rather than guess the grid shape

        # Row-major grid: cross_tms[i*n_b + j] = (a[i], b[j])
        import numpy as _np

        grid = _np.array(cross_tms, dtype=float).reshape(n_a, n_b)

        # For each accession in A, look at its row of n_b cross-scores against B.
        for i, acc in enumerate(accs_a):
            cell_scores = grid[i, :]
            finite_mask = ~_np.isnan(cell_scores)
            if finite_mask.sum() == 0:
                continue
            n_high = int(((cell_scores >= min_high_tm) & finite_mask).sum())
            if n_high / finite_mask.sum() >= min_high_fraction:
                # The rest of cluster A (excluding this candidate) — what's
                # its typical cross-score against B?
                rest_grid = _np.delete(grid, i, axis=0)
                rest_mean = float(_np.nanmean(rest_grid)) if rest_grid.size else float("nan")
                out_rows.append(
                    {
                        "orthogroup": row["orthogroup"],
                        "current_cluster_final": row.get("cluster_a_final", row["cluster_a"]),
                        "suspected_cluster_final": row.get("cluster_b_final", row["cluster_b"]),
                        "current_cluster_putdom": row["cluster_a"],
                        "suspected_cluster_putdom": row["cluster_b"],
                        "contaminator_acc": acc,
                        "n_high_to_suspected": n_high,
                        "n_total_to_suspected": int(finite_mask.sum()),
                        "mean_tm_to_suspected": float(_np.nanmean(cell_scores)),
                        "cluster_mean_tm_to_suspected_excl_this": rest_mean,
                    }
                )

        # Symmetric check: each accession in B against A (column of the grid).
        for j, acc in enumerate(accs_b):
            cell_scores = grid[:, j]
            finite_mask = ~_np.isnan(cell_scores)
            if finite_mask.sum() == 0:
                continue
            n_high = int(((cell_scores >= min_high_tm) & finite_mask).sum())
            if n_high / finite_mask.sum() >= min_high_fraction:
                rest_grid = _np.delete(grid, j, axis=1)
                rest_mean = float(_np.nanmean(rest_grid)) if rest_grid.size else float("nan")
                out_rows.append(
                    {
                        "orthogroup": row["orthogroup"],
                        "current_cluster_final": row.get("cluster_b_final", row["cluster_b"]),
                        "suspected_cluster_final": row.get("cluster_a_final", row["cluster_a"]),
                        "current_cluster_putdom": row["cluster_b"],
                        "suspected_cluster_putdom": row["cluster_a"],
                        "contaminator_acc": acc,
                        "n_high_to_suspected": n_high,
                        "n_total_to_suspected": int(finite_mask.sum()),
                        "mean_tm_to_suspected": float(_np.nanmean(cell_scores)),
                        "cluster_mean_tm_to_suspected_excl_this": rest_mean,
                    }
                )

    if not out_rows:
        return pd.DataFrame(
            columns=[
                "orthogroup",
                "current_cluster_final",
                "suspected_cluster_final",
                "current_cluster_putdom",
                "suspected_cluster_putdom",
                "contaminator_acc",
                "n_high_to_suspected",
                "n_total_to_suspected",
                "mean_tm_to_suspected",
                "cluster_mean_tm_to_suspected_excl_this",
            ]
        )
    return (
        pd.DataFrame(out_rows)
        .sort_values(["orthogroup", "contaminator_acc"], kind="stable")
        .reset_index(drop=True)
    )


def _plot_cross_median_vs_mwu_effect(pairs: pd.DataFrame, out_path: Path) -> None:
    """Scatter cross_median against MWU effect size, coloured by agreement."""
    fig, ax = plt.subplots(figsize=(7, 5))
    agree = pairs["merge_under_median"] == pairs["merge_under_mwu"]
    ax.scatter(
        pairs.loc[agree, "cross_median"],
        pairs.loc[agree, "mwu_effect"],
        s=20,
        alpha=0.5,
        color="#888888",
        label=f"agree (n={int(agree.sum())})",
    )
    disagree_old_merge = (~agree) & pairs["merge_under_median"]
    disagree_new_merge = (~agree) & pairs["merge_under_mwu"]
    ax.scatter(
        pairs.loc[disagree_old_merge, "cross_median"],
        pairs.loc[disagree_old_merge, "mwu_effect"],
        s=40,
        alpha=0.85,
        color="#d62728",
        label=f"median merges, MWU splits (n={int(disagree_old_merge.sum())})",
    )
    ax.scatter(
        pairs.loc[disagree_new_merge, "cross_median"],
        pairs.loc[disagree_new_merge, "mwu_effect"],
        s=40,
        alpha=0.85,
        color="#1f77b4",
        label=f"median splits, MWU merges (n={int(disagree_new_merge.sum())})",
    )
    ax.axvline(0.9, color="k", linestyle="--", linewidth=0.8, label="median rule = 0.9")
    ax.set_xlabel("cross-cluster median TM-score")
    ax.set_ylabel("MWU effect size = P(cross < within)")
    ax.set_title("Fold-redundancy rule comparison (per cluster pair)")
    ax.legend(fontsize=8, loc="best")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "--ab-dir",
        type=Path,
        default=Path("data/fold_redundancy_ab"),
        help="Directory of per-OG AB CSVs (default: data/fold_redundancy_ab/)",
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="If set, write summary CSVs and a plot under this directory.",
    )
    args = parser.parse_args(argv)

    csvs = sorted(args.ab_dir.glob("*.csv"))
    if not csvs:
        print(
            f"No CSVs found under {args.ab_dir}. Did the pipeline run with "
            "log_fold_redundancy_ab=True?",
            file=sys.stderr,
        )
        return 2

    print(f"Reading {len(csvs)} per-OG AB log(s) from {args.ab_dir}")
    frames: list[pd.DataFrame] = []
    for p in csvs:
        try:
            frames.append(pd.read_csv(p))
        except Exception as exc:  # noqa: BLE001
            print(f"  WARN: failed to read {p.name}: {exc}", file=sys.stderr)
    if not frames:
        print("Every AB log failed to parse.", file=sys.stderr)
        return 2
    pairs = pd.concat(frames, ignore_index=True)
    pairs["merge_under_median"] = pairs["merge_under_median"].astype(bool)
    pairs["merge_under_mwu"] = pairs["merge_under_mwu"].astype(bool)

    n_pairs = len(pairs)
    n_disagree = int((pairs["merge_under_median"] != pairs["merge_under_mwu"]).sum())

    # ----- pair-level
    print()
    print("=" * 70)
    print(f"Pair-level: {n_pairs} cluster pairs across {pairs['orthogroup'].nunique()} OG(s)")
    print(f"  Disagreements: {n_disagree} ({100*n_disagree/max(n_pairs,1):.1f}% of pairs)")
    print()
    print("Contingency (merge_under_median  ×  merge_under_mwu):")
    print(_contingency(pairs))

    # ----- OG-level
    # Iterate manually rather than using groupby().apply() — pandas 3.x stops
    # passing the grouping column into the apply function by default, so
    # df["orthogroup"] inside the callback raises KeyError.
    og_summaries = [
        _per_og_summary(og, df_og) for og, df_og in pairs.groupby("orthogroup", sort=False)
    ]
    og_df = pd.DataFrame(og_summaries)
    n_ogs = len(og_df)
    n_same_partition = int(og_df["same_partition"].sum())
    print()
    print("=" * 70)
    print(f"OG-level: {n_ogs} OG(s) with at least one cluster pair to compare")
    print(
        f"  Same final partition under both rules: {n_same_partition}"
        f" ({100*n_same_partition/max(n_ogs,1):.1f}%)"
    )
    print(f"  Partition differs: {n_ogs - n_same_partition}")
    if n_ogs - n_same_partition > 0:
        print()
        print("OGs with differing partitions:")
        print(
            og_df.loc[
                ~og_df["same_partition"],
                [
                    "orthogroup",
                    "n_clusters",
                    "n_pairs",
                    "n_pairs_disagree",
                    "n_groups_under_median",
                    "n_groups_under_mwu",
                ],
            ].to_string(index=False)
        )

    # ----- disagreement details
    if n_disagree > 0:
        print()
        print("=" * 70)
        print("Disagreeing cluster pairs (top 20 by |cross_median - 0.9|):")
        cols = [
            "orthogroup",
            "cluster_a",
            "cluster_b",
            "n_a_sampled",
            "n_b_sampled",
            "cross_median",
            "within_a_median",
            "within_b_median",
            "mwu_p",
            "mwu_effect",
            "merge_under_median",
            "merge_under_mwu",
        ]
        diff = pairs.loc[pairs["merge_under_median"] != pairs["merge_under_mwu"], cols].copy()
        diff["dist_to_threshold"] = (diff["cross_median"] - 0.9).abs()
        diff = diff.sort_values("dist_to_threshold", ascending=True).head(20)
        diff = diff.drop(columns=["dist_to_threshold"])
        with pd.option_context("display.max_rows", 30, "display.width", 200):
            print(diff.to_string(index=False))

    # ----- contamination scan
    contam = _detect_contamination(pairs)
    print()
    print("=" * 70)
    print(f"Suspected contaminations: {len(contam)} accession(s)")
    print("  (cluster X member that TM-aligns ≥ 0.9 to ≥80% of cluster Y's sample)")
    if not contam.empty:
        with pd.option_context(
            "display.max_rows", 40, "display.width", 200, "display.float_format", "{:.3f}".format
        ):
            print(contam.to_string(index=False))

    # ----- within-cluster multimodality scan (KDE + peak detection)
    subc = _detect_subclusters(pairs)
    print()
    print("=" * 70)
    print(f"Suspected multimodal clusters: {len(subc)} cluster(s)")
    print("  (within-cluster TM distribution has ≥2 well-separated KDE peaks —")
    print("   the cluster likely contains 2+ structurally distinct sub-populations)")
    if not subc.empty:
        with pd.option_context(
            "display.max_rows", 40, "display.width", 200, "display.float_format", "{:.3f}".format
        ):
            print(subc.to_string(index=False))

    # ----- artefacts
    if args.out is not None:
        args.out.mkdir(parents=True, exist_ok=True)
        pairs.to_csv(args.out / "pairs_all.csv", index=False)
        og_df.to_csv(args.out / "og_partition_summary.csv", index=False)
        _contingency(pairs).to_csv(args.out / "contingency.csv")
        contam.to_csv(args.out / "suspected_contaminations.csv", index=False)
        subc.to_csv(args.out / "suspected_subclusters.csv", index=False)
        _plot_cross_median_vs_mwu_effect(pairs, args.out / "cross_median_vs_mwu_effect.png")
        print()
        print(f"Wrote summary CSVs + plot to {args.out}/")

    return 0


if __name__ == "__main__":
    sys.exit(main())
