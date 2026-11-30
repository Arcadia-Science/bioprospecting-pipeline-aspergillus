"""Dataset overview: family landscape, copy-number composition and domain content."""

from __future__ import annotations
import json
import math

import numpy as np
import pandas as pd

from .plot_export import save
from .style import arcadia_style, contrast_text

FIGURE = "dataset-overview"
CAPTION = (
    "A–B, number of species represented and number of proteins (log scale) for every family "
    "inferred by NovelTree (A) and for the families submitted to bioprospecting (B); hexagons "
    "share bin geometry and a logarithmic color scale, and the dashed line marks one protein "
    "per represented species. C, copy-number composition. Single copy: exactly one protein in "
    "every species where the family occurs; multicopy: two or more proteins in at least one "
    "such species. All species: the family occurs in all sampled species; some species: it is "
    "absent from at least one. "
    "D, the same gate-passed families in both series: distinct structural (base) domains "
    "assigned per family, and the number of "
    "those shared by enough unambiguously assigned proteins to be compared (the domain gate); "
    "families with no comparable domain are omitted "
    "from both bar series: {not_screened:,} families, including {no_assignment:,} with no domain "
    "assignments and {assigned_not_comparable:,} with assignments but no comparable domain. "
    "The gate requires at least 10 unambiguously assigned proteins. "
    "Each screened family enters each distribution once; these counts must not be added. "
    "E, domain copies per "
    "annotated protein, including ambiguous assignments. Counts use original NovelTree "
    "membership before bioprospecting member filtering."
)


def capped(hist, cap):
    """Integer-keyed histogram folded into 0..cap, with the last bar meaning 'cap or more'."""
    counts = np.zeros(cap + 1, dtype=int)
    for key, value in hist.items():
        counts[min(int(key), cap)] += value
    return counts


def make_overview(root, coverage):
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib import colors, ticker

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-overview-v1",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 15,
            "axes.labelsize": 15,
            "axes.titlesize": 15,
            "xtick.labelsize": 14,
            "ytick.labelsize": 14,
            "legend.fontsize": 14,
        }
    )
    config = json.loads((root / "config/noveltree.json").read_text())
    novel = json.loads((root / "stats/noveltree.json").read_text())
    sizes = pd.read_csv(root / "exports/noveltree-family-sizes.csv.gz")
    if (
        len(sizes) != novel["cohorts"]["all_families"]["families"]
        or int(sizes.submitted.sum()) != novel["cohorts"]["submitted"]["families"]
    ):
        raise ValueError("Family-size export differs from NovelTree statistics")
    n_species = novel["species"]
    fig = plt.figure(figsize=(14, 14))
    grid = fig.add_gridspec(
        3,
        2,
        height_ratios=[1.3, 0.42, 1.0],
        hspace=0.62,
        wspace=0.28,
        left=0.1,
        right=0.97,
        top=0.96,
        bottom=0.06,
    )
    xmax = n_species + 0.5
    ymax = float(sizes.proteins.max()) * 1.15
    norm = colors.LogNorm(vmin=1, vmax=2)
    hexes = []
    for col, (mask, title) in enumerate(
        [
            (np.ones(len(sizes), dtype=bool), "All inferred families"),
            (sizes.submitted.to_numpy(bool), "Bioprospecting subset"),
        ]
    ):
        ax = fig.add_subplot(grid[0, col])
        x, y = sizes.species[mask], sizes.proteins[mask]
        dots = ax.hexbin(
            x,
            y,
            gridsize=config["hexbin_gridsize"],
            yscale="log",
            extent=[0.5, xmax, math.log10(1.5), math.log10(ymax)],
            mincnt=1,
            norm=norm,
            cmap=style["count_cmap"],
            linewidths=0,
        )
        if int(dots.get_array().sum()) != len(x):
            raise ValueError("Hexbin omitted family observations")
        norm.vmax = max(norm.vmax, float(dots.get_array().max()))
        ax.plot(
            np.arange(1, n_species + 1),
            np.arange(1, n_species + 1),
            color=style["axis_zero"],
            linestyle="--",
            linewidth=1,
        )
        ax.set(
            xlim=(0.5, xmax),
            ylim=(1.5, ymax),
            xlabel="Species in family",
            ylabel="Proteins in family",
            title=f"{'AB'[col]}  {title} (n = {len(x):,})",
        )
        ax.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
        hexes.append((ax, dots))
    for _, dots in hexes:
        dots.set_norm(norm)
    fig.colorbar(
        hexes[1][1], ax=[a for a, _ in hexes], shrink=0.8, pad=0.02, label="Families per hexagon"
    )
    ax = fig.add_subplot(grid[1, :])
    categories = [
        ("single_copy_all_species", f"Single copy, all {n_species} species", style["neutral_dark"]),
        ("single_copy_subset", "Single copy, some species", style["neutral_mid"]),
        ("multicopy_all_species", f"Multicopy, all {n_species} species", style["neutral"]),
        ("multicopy_subset", "Multicopy, some species", style["neutral_alt"]),
    ]
    cohorts = [("all_families", "All"), ("submitted", "Submitted")]
    left = np.zeros(2)
    for key, label, color in categories:
        values = np.array(
            [
                100 * novel["cohorts"][c]["copy_categories"][key] / novel["cohorts"][c]["families"]
                for c, _ in cohorts
            ]
        )
        ax.barh([1, 0], values, left=left, color=color, label=label, height=0.6)
        for y, (v, start) in enumerate(zip(values[::-1], left[::-1], strict=True)):
            if v >= 6:
                ax.text(
                    start + v / 2,
                    y,
                    f"{v:.0f}%",
                    ha="center",
                    va="center",
                    fontsize=13,
                    color=contrast_text(colors.to_rgba(color)),
                )
        left += values
    ax.set(
        xlim=(0, 100),
        xticks=[0, 25, 50, 75, 100],
        yticks=[1, 0],
        yticklabels=[label for _, label in cohorts],
        xlabel="Families (%)",
        title="C  Copy-number composition",
    )
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.42), ncol=2, fontsize=13)
    hist = coverage["histograms"]
    cap = 10
    assigned = capped(hist["base_domains_per_screened_og"], cap)
    comparable = capped(hist["comparable_domains_per_og"], cap)
    if (
        assigned.sum() != coverage["gate_passed_ogs"]
        or assigned[0] != 0
        or comparable[1:].sum() != coverage["gate_passed_ogs"]
    ):
        raise ValueError("Per-family domain counts do not reconcile with the domain gate")
    ax = fig.add_subplot(grid[2, 0])
    positions = np.arange(1, cap + 1)
    ax.bar(
        positions - 0.2,
        assigned[1:],
        width=0.4,
        color=style["nonoutlier"],
        label="Assigned domains",
    )
    ax.bar(
        positions + 0.2,
        comparable[1:],
        width=0.4,
        color=style["focal"],
        edgecolor=style["neutral_dark"],
        linewidth=0.6,
        label=f"Comparable (≥{coverage['gate_minimum_members']} proteins)",
    )
    ax.set(
        xticks=positions,
        xticklabels=[*map(str, range(1, cap)), f"{cap}+"],
        xlabel="Distinct domains per family",
        ylabel="Screened families",
        title=f"D  Same screened families in both series (n = {coverage['gate_passed_ogs']:,})",
    )
    ax.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
    ax.legend(frameon=False, loc="upper right")
    ax = fig.add_subplot(grid[2, 1])
    copies = hist["domains_per_annotated_protein"]
    keys = sorted(map(int, copies))
    ax.bar(keys, [copies[str(k)] for k in keys], color=style["nonoutlier"], width=0.7)
    ax.set(
        yscale="log",
        xticks=keys,
        xlabel="Domain copies per protein",
        ylabel="Annotated proteins (log)",
        title="E  Domains per protein",
    )
    files = save(fig, root / "figures", FIGURE)
    plt.close(fig)
    return files
