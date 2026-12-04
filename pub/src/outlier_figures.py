"""Arcadia figures: screening patterns, effects, sensitivity and model explanations."""

from __future__ import annotations
from pathlib import Path

import numpy as np
from asp_core.features import PHYS_DRIVER_FEATURES, PROPERTY_CLASS

from .coverage_figures import LABELS
from .noveltree_figures import save
from .outliers import MODALITIES
from .style import arcadia_style

FIGURES = (
    "outlier-overlap",
    "outlier-scores-effects",
    "outlier-sensitivity",
    "outlier-property-drivers",
    "screens-overview",
)
PROPERTY_GROUPS = (
    ("Charge and\nelectrostatics", ("charge",)),
    ("Hydropathy", ("hydrophobicity",)),
    ("Aromatic\ncontent and\nabsorbance", ("aromatic content",)),
    ("Flexibility and\npredicted\nstability", ("flexibility", "stability")),
    ("Disulfide and\nglycosylation\nproxies", ("disulfides", "glycosylation")),
)
DEVIATION_LABELS = {
    "isoelectric_point": "Isoelectric point (pI)",
    "gravy_kyte_doolittle": "Mean hydropathy (GRAVY)",
    "flexibility_mean": "Mean flexibility",
    "molar_ext_coeff_reduced": "Extinction coefficient\n(reduced)",
    "acid_charge_shift": "Charge shift (pH 3 vs. 7)",
    "cys_fraction": "Cysteine fraction",
    "glyc_sequon_density": "N-glycosylation motif density",
    "surface_charge_at_pH7": "Surface charge at pH 7",
    "surface_gravy": "Surface hydropathy",
    "frac_charged_surface": "Charged surface fraction",
    "n_salt_bridges_per100": "Salt bridges / 100 residues",
}


def percent(n, d):
    return 100 * n / d if d else np.nan


def plot_property_deviations(ax, label_ax, data, style):
    from matplotlib.ticker import FuncFormatter

    label_ax.set_xlim(0, 1)
    label_ax._publication_panel_letter = "C"
    label_ax.set_axis_off()
    rows = []
    position = 0.0
    for heading, classes in PROPERTY_GROUPS:
        first = position
        for key, _, label in PHYS_DRIVER_FEATURES:
            if PROPERTY_CLASS[key] in classes:
                rows.append((position, key))
                label_ax.text(
                    0.99,
                    position,
                    DEVIATION_LABELS.get(key, label[:1].upper() + label[1:]),
                    ha="right",
                    va="center",
                )
                position += 1
        last = position - 1
        label_ax.plot(
            [0.345, 0.325, 0.325, 0.345],
            [first - 0.35, first - 0.35, last + 0.35, last + 0.35],
            color=style["neutral_mid"],
            linewidth=1.1,
        )
        label_ax.text(
            0.29,
            (first + last) / 2,
            heading,
            ha="right",
            va="center",
            fontweight="semibold",
        )
        position += 0.5

    for direction, sign, color, label in (
        ("low", -1, style["low"], "Low (z ≤ −2)"),
        ("high", 1, style["high"], "High (z ≥ 2)"),
    ):
        ax.barh(
            [position for position, _ in rows],
            [
                sign * percent(data[key][f"flagged_{direction}"], data[key]["flagged_available"])
                for _, key in rows
            ],
            height=0.72,
            color=color,
            label=label,
        )
    ax.set(
        yticks=[],
        ylim=(rows[-1][0] + 0.65, -0.65),
        xlabel="Flagged domains (%)",
    )
    limit = max(abs(bound) for bound in ax.get_xlim())
    ax.set_xlim(-limit, limit)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{abs(v):g}"))
    ax.axvline(0, color=style["axis_zero"], linewidth=0.8)
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(1, -0.1), ncol=2)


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
    colors = [style[k] for k in ("screen_physchem", "screen_patristic", "screen_structural")]
    files = []
    modalities = stats["modalities"]
    comma = FuncFormatter(lambda v, _: f"{v:,.0f}")
    features = [
        (k, short.replace(chr(949), "Ext. "), label)
        for k, short, label in reversed(PHYS_DRIVER_FEATURES)
    ]
    data = stats["drivers"]["features"]
    y_features = np.arange(len(features))

    # Main figure: what each screen flags, how little the screens overlap, and
    # which physicochemical directions the flagged domains take.
    fig = plt.figure(figsize=(14, 10))
    grid = fig.add_gridspec(
        2,
        3,
        width_ratios=[281, 310, 211],
        height_ratios=[0.75, 1.25],
        left=0.155,
        right=0.985,
        top=0.93,
        bottom=0.175,
        wspace=0.07,
        hspace=0.4,
    )
    rates = fig.add_subplot(grid[0, 0])
    rates._publication_panel_letter = "A"
    combos = fig.add_subplot(grid[1, 0])
    combos._publication_panel_letter = "B"
    deviations = fig.add_subplot(grid[:, 2])
    deviation_labels = fig.add_subplot(grid[:, 1], sharey=deviations)
    for i, m in enumerate(MODALITIES):
        s = modalities[m]
        n, d = s["flagged"]["memberships"], s["scored"]["memberships"]
        rates.barh(i, percent(n, d), color=colors[i])
        rates.text(percent(n, d) + 0.25, i, f"{n:,} / {d:,}", va="center")
    rates.set(
        yticks=range(3),
        yticklabels=[LABELS[m] for m in MODALITIES],
        xlabel="Flagged member-domains (%)",
        xlim=(
            0,
            max(
                percent(
                    modalities[m]["flagged"]["memberships"], modalities[m]["scored"]["memberships"]
                )
                for m in MODALITIES
            )
            * 1.9,
        ),
    )
    rates.invert_yaxis()
    patterns = [f"{i:03b}" for i in range(1, 8)]
    counts = [stats["complete_case_flags"][p] for p in patterns]
    bar_colors = [
        colors[p.index("1")] if p.count("1") == 1 else style["nonoutlier"] for p in patterns
    ]
    combos.bar(range(7), counts, width=0.6, color=bar_colors)
    for i, count in enumerate(counts):
        combos.text(i, count, f"{count / 1000:.1f}k", ha="center", va="bottom", fontsize=13)
    combos.set(
        xticks=range(7),
        xticklabels=[
            "+".join(k for k, bit in zip(["P", "E", "S"], p, strict=True) if bit == "1")
            for p in patterns
        ],
        ylabel="Flagged member-domains",
        xlabel="Screens flagging the member-domain",
    )
    combos.yaxis.set_major_formatter(comma)
    combos.tick_params(axis="x", labelsize=13)
    combos.margins(y=0.15)
    plot_property_deviations(deviations, deviation_labels, data, style)
    files += save(
        fig,
        directory,
        FIGURES[4],
        description=(
            "A shows the proportion of member-domains flagged by each screen. "
            "B counts flags by screen combination among member-domains scored by all three. "
            "C shows the proportions with unusually high and low values for each "
            "physicochemical property among physicochemically flagged member-domains."
        ),
    )
    plt.close(fig)

    # Supplementary: score availability and size dependence of the flag rate.
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.5), layout="constrained")
    availability = stats["availability_patterns"]
    y = np.arange(8)
    axes[0].barh(y, [availability[f"{i:03b}"] for i in range(8)], color=style["nonoutlier"])
    axes[0].set(
        yticks=y,
        yticklabels=[f"{i:03b}" for i in range(8)],
        xlabel="Memberships in full triage table",
        ylabel="Scored: P E S (1=yes, 0=no)",
        title="A  Score availability across screens",
    )
    axes[0].xaxis.set_major_formatter(comma)
    for i in range(8):
        count = availability[f"{i:03b}"]
        axes[0].text(count + 5000, i, f"{count:,}", va="center", fontsize=15)
    axes[0].set_xlim(0, max(availability.values()) * 1.3)
    for m, color in zip(MODALITIES, colors, strict=True):
        bins = modalities[m]["group_size_bins"]
        axes[1].plot(
            range(6),
            [percent(b["flagged"], b["scored"]) for b in bins],
            marker={"physchem": "s", "patristic": "^", "structural": "D"}[m],
            linestyle={"physchem": "--", "patristic": ":", "structural": "-."}[m],
            markersize=5,
            color=color,
            label=LABELS[m],
        )
    axes[1].set(
        xticks=range(6),
        xticklabels=[b["label"] for b in bins],
        xlabel="Scored members per OG/domain group",
        ylabel="Flagged / scored memberships (%)",
        title="B  Flag rate by group size",
        ylim=(0, None),
    )
    axes[1].legend(frameon=False)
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
            stats["threshold"], linestyle="--", color=style["neutral_dark"], label="Flag: z ≥3.5"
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
        ("both_flag", "Both scales", style["neutral_dark"]),
        ("original_only", "Original only", style["neutral_mid"]),
        ("rescaled_only", "Rescaled only", style["neutral"]),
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

    fig, ax = plt.subplots(figsize=(10, 9), layout="constrained")
    for offset, prefix, label, color in [
        (-0.15, "all_", "All physicochemically scored", style["nonoutlier"]),
        (0.15, "flagged_", "Physicochemical flags", style["screen_physchem"]),
    ]:
        ax.barh(
            y_features + offset,
            [
                percent(data[k][prefix + "attr_driver"], data[k][prefix + "attr_available"])
                for k, _, _ in features
            ],
            height=0.28,
            color=color,
            label=label,
        )
    ax.set(
        yticks=y_features,
        yticklabels=[
            f"{label}\nn={data[k]['flagged_attr_available']:,} / {data[k]['all_attr_available']:,}"
            for k, _, label in features
        ],
        xlabel="Domains where the feature carries ≥15% of positive attribution (%)",
        title="IsolationForest explanations (available n: flagged / all)",
    )
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.08), ncol=2)
    files += save(fig, directory, FIGURES[3])
    plt.close(fig)
    return files
