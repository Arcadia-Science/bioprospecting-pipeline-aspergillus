"""Arcadia figures: screening patterns, effects, sensitivity and model explanations."""

from __future__ import annotations
from pathlib import Path

import numpy as np
from asp_core.features import PHYS_DRIVER_FEATURES

from .coverage_figures import LABELS
from .noveltree_figures import save
from .outliers import MODALITIES
from .style import arcadia_style

FIGURES = (
    "outlier-overlap",
    "outlier-scores-effects",
    "outlier-sensitivity",
    "outlier-property-drivers",
)


def percent(n, d):
    return 100 * n / d if d else np.nan


def make_outlier_figures(directory: Path, stats: dict, cross) -> list[Path]:
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter, SymmetricalLogLocator

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-outlier-v1",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "font.size": 15,
            "axes.labelsize": 15,
            "axes.titlesize": 15,
            "xtick.labelsize": 14.5,
            "ytick.labelsize": 14.5,
            "legend.fontsize": 15,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    colors = [style[k] for k in ("tm_kept", "qc_hist_b", "qc_hist_c")]
    files = []
    modalities = stats["modalities"]
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), layout="constrained")
    for i, m in enumerate(MODALITIES):
        s = modalities[m]
        n, d = s["flagged"]["memberships"], s["scored"]["memberships"]
        axes[0, 0].barh(i, percent(n, d), color=colors[i])
        axes[0, 0].text(percent(n, d) + 0.25, i, f"{n:,} / {d:,}", va="center", fontsize=15)
    axes[0, 0].set(
        yticks=range(3),
        yticklabels=[LABELS[m] for m in MODALITIES],
        xlabel="Flagged / scored memberships (%)",
        title="A  Each screen's eligible population",
    )
    axes[0, 0].set_xlim(
        0,
        max(
            percent(modalities[m]["flagged"]["memberships"], modalities[m]["scored"]["memberships"])
            for m in MODALITIES
        )
        * 1.8,
    )
    patterns = [f"{i:03b}" for i in range(1, 8)]
    counts = [stats["complete_case_flags"][p] for p in patterns]
    axes[0, 1].bar(range(7), counts, color=style["outlier_both"])
    for i, count in enumerate(counts):
        axes[0, 1].text(i, count, f"{count:,}", ha="center", va="bottom", fontsize=15)
    labels = [
        "+".join(k for k, bit in zip(["P", "E", "S"], p, strict=True) if bit == "1")
        for p in patterns
    ]
    axes[0, 1].set(
        xticks=range(7),
        xticklabels=labels,
        ylabel="Jointly scored memberships",
        title="B  Exclusive flag combinations",
        xlabel=f"P: physicochemical · E: evolutionary · S: structural\n"
        f"Joint n={stats['jointly_scored']['memberships']:,}; "
        f"none flagged={stats['complete_case_flags']['000']:,}",
    )
    axes[0, 1].margins(y=0.18)
    availability = stats["availability_patterns"]
    y = np.arange(8)
    axes[1, 0].barh(y, [availability[f"{i:03b}"] for i in range(8)], color=style["nonoutlier"])
    axes[1, 0].set(
        yticks=y,
        yticklabels=[f"{i:03b}" for i in range(8)],
        xlabel="Memberships in full triage table",
        ylabel="Scored: P E S (1=yes, 0=no)",
        title="C  Missing scores remain explicit",
    )
    axes[1, 0].xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    for i in range(8):
        count = availability[f"{i:03b}"]
        axes[1, 0].text(count + 5000, i, f"{count:,}", va="center", fontsize=15)
    axes[1, 0].set_xlim(0, max(availability.values()) * 1.22)
    for m, color in zip(MODALITIES, colors, strict=True):
        bins = modalities[m]["group_size_bins"]
        axes[1, 1].plot(
            range(6),
            [percent(b["flagged"], b["scored"]) for b in bins],
            marker={"physchem": "s", "patristic": "^", "structural": "D"}[m],
            linestyle={"physchem": "--", "patristic": ":", "structural": "-."}[m],
            markersize=4,
            color=color,
            label=LABELS[m],
        )
    axes[1, 1].set(
        xticks=range(6),
        xticklabels=[b["label"] for b in bins],
        xlabel="Scored members per OG/domain group",
        ylabel="Flagged / scored memberships (%)",
        title="D  Screening rate by eligible group size",
    )
    axes[1, 1].legend(frameon=False)
    files += save(fig, directory, FIGURES[0])
    plt.close(fig)

    fig, axes = plt.subplots(2, 3, figsize=(13, 8), layout="constrained")
    units = [
        "IsolationForest anomaly-score difference",
        "Mean tree-distance difference",
        "Mean TM-score deficit",
    ]
    for i, m in enumerate(MODALITIES):
        z = cross[f"{m}_z_rescaled"]
        valid = np.isfinite(z)
        flagged = valid & z.ge(stats["threshold"])
        s = modalities[m]
        for values, ax, color in [
            (z[valid], axes[0, i], colors[i]),
            (
                cross.loc[
                    flagged & cross[f"{m}_source_domain"].eq(cross[f"{m}_rescaled_source_domain"]),
                    f"{m}_effect",
                ],
                axes[1, i],
                colors[i],
            ),
        ]:
            values = np.sort(np.asarray(values)[np.isfinite(values)])
            # Deterministic empirical-CDF sampling includes both extremes; no truncated tail.
            indices = np.unique(
                np.linspace(0, max(0, len(values) - 1), min(2001, len(values))).astype(int)
            )
            if len(values):
                ax.plot(values[indices], 100 * (indices + 1) / len(values), color=color)
            ax.set(ylim=(0, 101), ylabel="Cumulative memberships (%)")
        axes[0, i].axvline(
            stats["threshold"], linestyle="--", color=style["outlier_z"], label="Flag: z ≥3.5"
        )
        axes[0, i].set(
            xscale="symlog",
            xlabel=f"Rescaled modified z (symlog) · n={int(valid.sum()):,}",
            title=f"{'ABC'[i]}  {LABELS[m]}",
        )
        axes[0, i].legend(frameon=False)
        locator = SymmetricalLogLocator(base=10, linthresh=2)
        locator.set_params(numticks=7)
        axes[0, i].xaxis.set_major_locator(locator)
        if np.abs(z[valid]).max() > 1e6:
            # Across many decades, ±1 crowd the zero label in the linear core.
            ticks = locator.tick_values(*axes[0, i].get_xlim())
            axes[0, i].set_xticks([t for t in ticks if t == 0 or abs(t) >= 100])
        axes[1, i].set(
            xlabel=f"{units[i]}\n"
            f"Flagged, same-copy effect n={s['flagged_effect_available_same_copy']:,}",
            title=f"{'DEF'[i]}  Raw effect relative to group median",
        )
        axes[1, i].axvline(0, color=style["axis_zero"], linewidth=0.8)
    files += save(fig, directory, FIGURES[1])
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(14, 5.5), layout="constrained")
    left = np.zeros(3)
    for state, label, color in [
        ("both_flag", "Both scales", style["outlier_both"]),
        ("original_only", "Original only", style["outlier_z"]),
        ("rescaled_only", "Rescaled only", style["outlier_secondary"]),
    ]:
        values = [
            percent(
                modalities[m]["scale_comparison"][state],
                modalities[m]["scale_comparison"]["both_scored"],
            )
            for m in MODALITIES
        ]
        axes[0].barh(range(3), values, left=left, label=label, color=color)
        left += values
    axes[0].set(
        yticks=range(3),
        yticklabels=[LABELS[m] for m in MODALITIES],
        xlabel="Flagged / scored on both scales (%)",
        title="A  Effect of score scaling",
    )
    axes[0].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2))
    for i, (m, color) in enumerate(zip(MODALITIES, colors, strict=True)):
        s = modalities[m]
        axes[1].bar(
            np.arange(len(stats["threshold_sensitivity"])) + (i - 1) * 0.25,
            [
                percent(s["sensitivity"][str(t)]["flagged"], s["scored"]["memberships"])
                for t in stats["threshold_sensitivity"]
            ],
            width=0.25,
            color=color,
            label=LABELS[m],
        )
    axes[1].set(
        xlabel="Rescaled modified-z threshold",
        ylabel="Flagged / scored memberships (%)",
        title="B  Modest threshold changes",
        xticks=range(len(stats["threshold_sensitivity"])),
        xticklabels=stats["threshold_sensitivity"],
    )
    axes[1].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2))
    for i, m in enumerate(MODALITIES):
        s = modalities[m]
        n, d = s["low_dispersion"]["flagged"], s["flagged"]["memberships"]
        axes[2].barh(i, percent(n, d), color=colors[i])
        axes[2].text(percent(n, d) + 0.3, i, f"{n:,} / {d:,}", fontsize=15, va="center")
    axes[2].set(
        yticks=range(3),
        yticklabels=["P", "E", "S"],
        xlim=(
            0,
            max(
                6,
                1.8
                * max(
                    percent(
                        modalities[m]["low_dispersion"]["flagged"],
                        modalities[m]["flagged"]["memberships"],
                    )
                    for m in MODALITIES
                ),
            ),
        ),
        xlabel="Low-dispersion / flagged memberships (%)",
        title="C  Flags in very tight groups",
    )
    files += save(fig, directory, FIGURES[2])
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(14, 9), layout="constrained")
    features = [
        (k, short.replace(chr(949), "Ext. "), label)
        for k, short, label in reversed(PHYS_DRIVER_FEATURES)
    ]
    data = stats["drivers"]["features"]
    y = np.arange(len(features))
    axes[0].barh(
        y,
        [-percent(data[k]["flagged_low"], data[k]["flagged_available"]) for k, _, _ in features],
        color=style["outlier_secondary"],
        label="Low: feature z ≤−2",
    )
    axes[0].barh(
        y,
        [percent(data[k]["flagged_high"], data[k]["flagged_available"]) for k, _, _ in features],
        color=style["outlier_z"],
        label="High: feature z ≥2",
    )
    axes[0].set(
        yticks=y,
        yticklabels=[f"{label}\nn={data[k]['flagged_available']:,}" for k, _, label in features],
        xlabel="Physicochemical flags with an available feature (%)",
        title="A  Signed model-input deviations",
    )
    axes[0].xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{abs(v):g}"))
    axes[0].axvline(0, color=style["axis_zero"], linewidth=0.8)
    axes[0].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.08))
    for offset, prefix, label, color in [
        (-0.15, "all_", "All physicochemically scored", style["nonoutlier"]),
        (0.15, "flagged_", "Physicochemical flags", style["outlier_both"]),
    ]:
        axes[1].barh(
            y + offset,
            [
                percent(data[k][prefix + "attr_driver"], data[k][prefix + "attr_available"])
                for k, _, _ in features
            ],
            height=0.28,
            color=color,
            label=label,
        )
    axes[1].set(
        yticks=y,
        yticklabels=[
            f"{short}\nn={data[k]['flagged_attr_available']:,} / {data[k]['all_attr_available']:,}"
            for k, short, _ in features
        ],
        xlabel="≥15% of positive attribution mass (%)",
        title="B  IsolationForest explanations\nAvailable n: flagged / all",
    )
    axes[1].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.08))
    files += save(fig, directory, FIGURES[3])
    plt.close(fig)
    return files
