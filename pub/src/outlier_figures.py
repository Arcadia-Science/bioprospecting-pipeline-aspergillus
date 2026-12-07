"""Arcadia figures: screening patterns, effects, sensitivity and model explanations."""

from __future__ import annotations
from pathlib import Path

import numpy as np
from asp_core.features import PHYS_DRIVER_FEATURES, PROPERTY_CLASS

from .coverage import LABELS
from .outliers import MODALITIES
from .plot_export import save
from .style import arcadia_style

FIGURE = "screens-overview"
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


def make_outlier_figure(directory: Path, stats: dict) -> list[Path]:
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FuncFormatter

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
    modalities = stats["modalities"]
    comma = FuncFormatter(lambda v, _: f"{v:,.0f}")
    data = stats["drivers"]["features"]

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
    combos.set_xticks(
        range(7),
        labels=[
            "+".join(k for k, bit in zip(["P", "E", "S"], p, strict=True) if bit == "1")
            for p in patterns
        ],
        rotation=45,
        ha="right",
        rotation_mode="anchor",
    )
    combos.set(ylabel="Flagged member-domains", xlabel="Screens flagging the member-domain")
    combos.yaxis.set_major_formatter(comma)
    combos.tick_params(axis="x", labelsize=13)
    combos.margins(y=0.15)
    plot_property_deviations(deviations, deviation_labels, data, style)
    files = save(
        fig,
        directory,
        FIGURE,
        description=(
            "A shows the proportion of member-domains flagged by each screen. "
            "B counts flags by screen combination among member-domains scored by all three. "
            "C shows the proportions with unusually high and low values for each "
            "physicochemical property among physicochemically flagged member-domains."
        ),
    )
    plt.close(fig)

    return files
