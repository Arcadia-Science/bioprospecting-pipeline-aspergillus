"""Dataset overview: family landscape, copy-number composition and domain content."""

from __future__ import annotations
import json
import math

import numpy as np
import pandas as pd
from arcadia_pycolor import colors as arcadia_colors

from .plot_export import HEIGHTS, save
from .style import BASE_DPI, BODY_FONT, arcadia_style, positive_count_colormap

FIGURE = "dataset-overview"
CAPTION = (
    "A–B, number of input proteomes represented and number of proteins (log scale) for every "
    "family "
    "inferred by NovelTree (A, neutral colors) and for the families submitted to bioprospecting "
    "(B, teal). Both panels use the same bins and logarithmic count limits. The dashed line "
    "marks one protein per represented proteome. C, percentage of families in each "
    "copy-number category, for "
    "all inferred families and for the bioprospecting subset; each cohort's four bars sum to "
    "100%. Single copy: exactly one protein in "
    "every input proteome where the family occurs. Multicopy: two or more proteins in at least one "
    "such proteome. Families can occur in all input proteomes or be missing "
    "from at least one. "
    "D, {assigned_domains:,} structural domain assignments, counted once per base domain "
    "and submitted family. The axis shows how many proteins in the family carry that domain "
    "unambiguously (log scale). Domains with at least {gate_minimum} unambiguous carriers meet "
    "the carrier threshold (dark bars). Domains seen only in ambiguous assignments "
    "({ambiguous_only:,}) "
    "are included in the below-threshold total and omitted from the histogram. An OG passes "
    "the gate if at least one domain meets the threshold. Of the {not_screened:,} OGs "
    "that did not pass, {no_assignment:,} have no domain assignment and "
    "{assigned_not_comparable:,} have assignments below the carrier threshold. "
    "E, percentage of annotated protein entries with at least one exact CATH assignment label "
    "on two or more of their assigned domains. Every domain occurrence counts toward the row, "
    "including ambiguous assignments. The right column gives the number of annotated protein "
    "entries in each row, with six or more domains pooled. A protein with one assigned domain "
    "cannot have a repeated label. Counts use original NovelTree membership before "
    "bioprospecting member filtering."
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

    plt.rcParams["svg.hashsalt"] = "aspergillus-overview-v1"
    config = json.loads((root / "config/noveltree.json").read_text())
    novel = json.loads((root / "stats/noveltree.json").read_text())
    sizes = pd.read_csv(root / "exports/noveltree-family-sizes.csv.gz")
    if (
        len(sizes) != novel["cohorts"]["all_families"]["families"]
        or int(sizes.submitted.sum()) != novel["cohorts"]["submitted"]["families"]
    ):
        raise ValueError("Family-size export differs from NovelTree statistics")
    n_species = novel["species"]
    height = HEIGHTS[FIGURE]
    fig = plt.figure(figsize=(1000 / BASE_DPI, height / BASE_DPI))
    grid = fig.add_gridspec(
        3,
        2,
        height_ratios=[1.2, 0.73, 1.12],
        hspace=0.49,
        wspace=0.33,
        left=0.1,
        right=0.97,
        top=1 - 40 / height,
        bottom=1 - 880 / height,
    )
    xmax = n_species + 0.5
    ymax = float(sizes.proteins.max()) * 1.15
    norm = colors.LogNorm(vmin=1, vmax=2)
    hexes = []
    for col, (mask, title, cmap) in enumerate(
        [
            (
                np.ones(len(sizes), dtype=bool),
                "All inferred families",
                positive_count_colormap(arcadia_colors.crow),
            ),
            (sizes.submitted.to_numpy(bool), "Bioprospecting subset", positive_count_colormap()),
        ]
    ):
        ax = fig.add_subplot(grid[0, col])
        left, bottom, width, height = ax.get_position().bounds
        ax.set_position([left + 0.012, bottom + 0.010, width - 0.024, height - 0.010])
        x, y = sizes.species[mask], sizes.proteins[mask]
        dots = ax.hexbin(
            x,
            y,
            gridsize=config["hexbin_gridsize"],
            yscale="log",
            extent=[0.5, xmax, math.log10(1.5), math.log10(ymax)],
            mincnt=1,
            norm=norm,
            cmap=cmap,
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
            xlabel="Input proteomes in family",
            ylabel="Proteins in family",
        )
        ax.set_title(rf"{title} ($\mathbfit{{n}}$ = {len(x):,})")
        ax.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
        hexes.append((ax, dots))
    for ax, dots in hexes:
        dots.set_norm(norm)
        fig.colorbar(dots, ax=ax, shrink=0.8, pad=0.025, label="Families per hexagon")
    ax = fig.add_subplot(grid[1, :])
    left, bottom, width, height = ax.get_position().bounds
    ax.set_position([left, bottom + 0.008, width, height - 0.008])
    # Side-by-side bars per category; each cohort's four bars sum to 100%.
    categories = [
        ("single_copy_all_species", f"Single copy,\nall {n_species} proteomes"),
        ("single_copy_subset", "Single copy,\nsome proteomes"),
        ("multicopy_all_species", f"Multicopy,\nall {n_species} proteomes"),
        ("multicopy_subset", "Multicopy,\nsome proteomes"),
    ]
    cohorts = [
        ("all_families", "All inferred families", style["neutral"]),
        ("submitted", "Bioprospecting subset", style["neutral_dark"]),
    ]
    positions = np.arange(len(categories))
    for k, (cohort, label, color) in enumerate(cohorts):
        values = [
            100
            * novel["cohorts"][cohort]["copy_categories"][key]
            / novel["cohorts"][cohort]["families"]
            for key, _ in categories
        ]
        offset = (k - 0.5) * 0.38
        ax.bar(positions + offset, values, width=0.36, color=color, label=label)
        for x, v in zip(positions + offset, values, strict=True):
            ax.text(x, v + 1.5, f"{v:.0f}%", ha="center", va="bottom", fontsize=12)
    ax.set(
        xticks=positions,
        xticklabels=[label for _, label in categories],
        ylim=(0, 70),
        yticks=[0, 20, 40, 60],
        ylabel="Families (%)",
    )
    legend_inset = 15
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(legend_inset / (1000 * ax.get_position().width), 1),
        borderaxespad=0,
        frameon=False,
    )
    hist = coverage["histograms"]
    gate = coverage["gate_minimum_members"]
    totals = coverage["family_domains"]
    members = hist["members_per_base_domain"]
    carriers = np.repeat([int(k) for k in members], [members[k] for k in members])
    ambiguous_only = totals["assigned"] - totals["with_unambiguous_members"]
    if (
        len(carriers) != totals["with_unambiguous_members"]
        or int((carriers >= gate).sum()) != totals["screenable"]
        or ambiguous_only < 0
        or carriers.min() < 1
    ):
        raise ValueError("Per-domain carrier counts do not reconcile with domain assignments")
    ax = fig.add_subplot(grid[2, 0])
    # Log-spaced bins with an edge exactly at the screening threshold.
    edges = 10 ** np.arange(0, np.log10(max(carriers.max(), gate) + 1) + 0.2, 0.2)
    edges[0] = 0.999
    edges = np.union1d(edges, [gate])
    counts, _ = np.histogram(carriers, bins=edges)
    below = edges[:-1] < gate
    not_screened = totals["assigned"] - totals["screenable"]
    for mask, color, label in (
        (below, style["nonoutlier"], f"Below carrier threshold ($n$ = {not_screened:,})"),
        (
            ~below,
            style["neutral_dark"],
            f"Meets carrier threshold ($n$ = {totals['screenable']:,})",
        ),
    ):
        ax.bar(
            edges[:-1][mask],
            counts[mask],
            width=np.diff(edges)[mask],
            align="edge",
            color=color,
            edgecolor=style["neutral_dark"],
            linewidth=0.6,
            label=label,
        )
    peak = int(counts.max())
    legend_headroom = 1.5
    ax.axvline(
        gate,
        ymax=1 / legend_headroom,
        color=style["neutral_dark"],
        linestyle="--",
        linewidth=1.2,
        label=f"Threshold: {gate} proteins",
    )
    ax.set(
        xscale="log",
        xlim=(0.9, edges[-1]),
        ylim=(0, peak * legend_headroom),
        xlabel="Proteins in the family carrying the domain",
        ylabel="Domains, counted per family",
    )
    ax.xaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
    ax.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
    ax.legend(
        loc="upper left",
        bbox_to_anchor=(legend_inset / (1000 * ax.get_position().width), 1),
        borderaxespad=0,
        frameon=False,
    )
    ax = fig.add_subplot(grid[2, 1])
    copies = hist["domains_per_annotated_protein"]
    repeats = hist["repeat_domains_per_annotated_protein"]
    if any(n > copies.get(key, 0) for key, n in repeats.items()) or repeats.get("1", 0):
        raise ValueError("Repeat-domain counts do not reconcile with domains per protein")
    cap = 6
    total = capped(copies, cap)
    with_repeat = capped(repeats, cap)
    keys = np.flatnonzero(total)
    positions = np.arange(len(keys))
    percent = 100 * with_repeat[keys] / total[keys]
    ax.barh(positions, percent, height=0.64, color=style["neutral_dark"])
    for y, value, count in zip(positions, percent, total[keys], strict=True):
        ax.text(value + 2, y, f"{value:.0f}%", va="center", fontsize=13)
        ax.text(130, y, f"{count:,}", ha="right", va="center", fontsize=13)
    ax.text(130, -0.82, "Total proteins", ha="right", va="center", fontsize=13)
    ax.set(
        xlim=(0, 132),
        ylim=(len(keys) - 0.5, -1.15),
        xticks=[0, 25, 50, 75, 100],
        yticks=positions,
        yticklabels=[f"{k}+" if k == cap else f"{k}" for k in keys],
        xlabel="Repeated CATH label (% of proteins)",
        ylabel="Assigned domains per protein",
    )
    ax.spines["bottom"].set_bounds(0, 100)
    with plt.rc_context({"mathtext.bfit": f"{BODY_FONT}:style=italic:weight=medium"}):
        files = save(fig, root / "figures", FIGURE)
    plt.close(fig)
    return files
