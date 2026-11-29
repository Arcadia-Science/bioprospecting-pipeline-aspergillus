"""Standalone NovelTree figures; no HTML or manuscript content is exported here."""

from __future__ import annotations
import math
from pathlib import Path

import numpy as np

from .noveltree import depths_from_root
from .plot_export import save
from .style import arcadia_style

FIGURE_IDS = (
    "noveltree-family-landscape",
    "noveltree-occupancy-copy",
    "noveltree-species-sampling",
)


def make_figures(directory: Path, config: dict, stats: dict, data: dict) -> dict:
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib import colors, ticker

    # Fixed metadata and SVG IDs make rebuilds stable within the recorded environment.
    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-noveltree-v1",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 15,
            "axes.labelsize": 15,
            "axes.titlesize": 15,
            "xtick.labelsize": 14.5,
            "ytick.labelsize": 14.5,
            "legend.fontsize": 15,
        }
    )
    output = []
    n_species = stats["species"]
    xmax = n_species + 0.5
    ymax = float(max(data["protein_count"])) * 1.15
    extent = [0.5, xmax, math.log10(1.5), math.log10(ymax)]
    norm = colors.LogNorm(vmin=1, vmax=2)
    # Fixed axes avoid unequal widths from a colorbar spanning nested grids.
    fig = plt.figure(figsize=(12, 6))
    plots, bin_max, bin_sums = [], 1, {}
    for index, (name, mask) in enumerate(data["masks"].items()):
        left = 0.075 + index * 0.49
        ax = fig.add_axes([left, 0.23, 0.32, 0.60])
        top = fig.add_axes([left, 0.855, 0.32, 0.105], sharex=ax)
        right = fig.add_axes([left + 0.335, 0.23, 0.065, 0.60], sharey=ax)
        x, y = data["species_count"][mask], data["protein_count"][mask]
        dots = ax.hexbin(
            x,
            y,
            gridsize=config["hexbin_gridsize"],
            yscale="log",
            extent=extent,
            mincnt=1,
            norm=norm,
            cmap=style["perip_cmap"],
            linewidths=0,
        )
        bin_sums[name] = int(dots.get_array().sum())
        if bin_sums[name] != len(x):
            raise ValueError(f"Hexbin omitted family observations: {name}")
        bin_max = max(bin_max, float(dots.get_array().max()))
        ax.plot(
            np.arange(1, n_species + 1),
            np.arange(1, n_species + 1),
            color=style["axis_zero"],
            linestyle="--",
            linewidth=1,
            label="One protein per represented species",
        )
        ax.set(
            xlim=(0.5, xmax),
            ylim=(1.5, ymax),
            xlabel="Species in family",
            ylabel="Proteins in family (log scale)",
        )
        ax.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
        top.hist(x, bins=np.arange(0.5, n_species + 1.5), color=style["nonoutlier"])
        right.hist(
            y, bins=np.geomspace(1.5, ymax, 35), orientation="horizontal", color=style["nonoutlier"]
        )
        top.tick_params(axis="x", labelbottom=False)
        right.tick_params(axis="y", labelleft=False)
        top.set_ylabel("Families", fontsize=15)
        right.set_xlabel("Families", fontsize=15)
        top.yaxis.set_major_locator(ticker.MaxNLocator(2, integer=True))
        right.xaxis.set_major_locator(ticker.MaxNLocator(2, integer=True))
        top.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
        right.xaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
        top.tick_params(labelsize=8)
        right.tick_params(labelsize=8)
        title = "All inferred families" if name == "all_families" else "Bioprospecting subset"
        top.set_title(f"{'AB'[index]}  {title} · n = {len(x):,}", loc="left", fontsize=15)
        plots.append((ax, dots))
    norm.vmax = max(2, bin_max)
    for _ax, dots in plots:
        dots.set_norm(norm)
    fig.colorbar(
        plots[0][1],
        cax=fig.add_axes([0.30, 0.085, 0.40, 0.025]),
        orientation="horizontal",
        label="Families per hexagon (shared logarithmic scale)",
    )
    output += save(fig, directory, FIGURE_IDS[0])
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(15, 5), layout="constrained")
    names = [
        ("all_families", "All families", style["nonoutlier"]),
        ("submitted", "Bioprospecting subset", style["tm_kept"]),
    ]
    ymax = 0
    for i, (key, label, color) in enumerate(names):
        cohort = stats["cohorts"][key]
        values = [
            100 * cohort["occupancy_counts"].get(str(s), 0) / cohort["families"]
            for s in range(1, n_species + 1)
        ]
        ymax = max(ymax, max(values))
        axes[i].bar(range(1, n_species + 1), values, width=0.85, color=color)
        axes[i].set(
            xlabel="Species represented in family",
            ylabel="Families in cohort (%)",
            title=f"{'CD'[i]}  {label} · n={cohort['families']:,}",
            xlim=(0.5, xmax),
        )
    for ax in axes[:2]:
        ax.set_ylim(0, ymax * 1.07)
    categories = [
        ("single_copy_all_species", f"Single copy · all {n_species} species", style["tm_kept"]),
        ("single_copy_subset", "Single copy · subset of species", style["nonoutlier"]),
        ("multicopy_all_species", f"Multicopy · all {n_species} species", style["qc_hist_c"]),
        ("multicopy_subset", "Multicopy · subset of species", style["qc_hist_b"]),
    ]
    left = np.zeros(2)
    for key, label, color in categories:
        values = np.array(
            [
                100
                * stats["cohorts"][name]["copy_categories"][key]
                / stats["cohorts"][name]["families"]
                for name, _, _ in names
            ]
        )
        axes[2].barh([1, 0], values, left=left, color=color, label=label, height=0.5)
        left += values
    axes[2].set(
        xlim=(0, 100),
        xlabel="Families in cohort (%)",
        title="E  Copy-number composition",
        yticks=[1, 0],
        yticklabels=[x[1] for x in names],
        ylim=(-0.6, 1.6),
    )
    axes[2].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.27), fontsize=15)
    output += save(fig, directory, FIGURE_IDS[1])
    plt.close(fig)

    tree = data["tree"]
    tips = tree.get_terminals()
    tip_order = [t.name for t in tips]
    # Two vertical windows of the same tree preserve all branches at readable type.
    # Crossing branches are clipped at the boundary, never re-rooted or rescaled.
    fig, axes = plt.subplots(
        1, 4, figsize=(1000 / 72, 1160 / 72), gridspec_kw={"width_ratios": [2.5, 1, 2.5, 1]}
    )
    depths = depths_from_root(tree)
    positions = {tip: len(tips) - i for i, tip in enumerate(tips)}
    for node in tree.find_clades(order="postorder"):
        if node.clades:
            positions[node] = (positions[node.clades[0]] + positions[node.clades[-1]]) / 2
    max_depth = max(depths.values())
    rows = {r["species"]: r for r in data["per_species"]}
    count_max = max(r["assigned_protein_ids"] + r["unassigned_protein_ids"] for r in rows.values())
    split = (len(tips) + 1) // 2
    for band, (start, stop) in enumerate(((0, split), (split, len(tips)))):
        ax, bars = axes[band * 2 : band * 2 + 2]
        for node in tree.find_clades(order="postorder"):
            if node.clades:
                ax.plot(
                    [depths[node]] * 2,
                    [positions[node.clades[0]], positions[node.clades[-1]]],
                    color=style["hist_kept"],
                    linewidth=0.65,
                )
                for child in node.clades:
                    ax.plot(
                        [depths[node], depths[child]],
                        [positions[child]] * 2,
                        color=style["hist_kept"],
                        linewidth=0.65,
                    )
        for tip in tips[start:stop]:
            ax.text(
                max_depth * 1.02,
                positions[tip],
                tip.name.replace("Aspergillus-", "A. "),
                va="center",
                fontstyle="italic",
            )
        bounds = (len(tips) - stop + 0.5, len(tips) - start + 0.5)
        ax.set(
            xlim=(0, max_depth * 3.3),
            ylim=bounds,
            xlabel="Saved tree units",
            title=f"Species {start + 1}–{stop}",
        )
        ax.set_xticks([0, max_depth])
        ax.xaxis.set_major_formatter(ticker.StrMethodFormatter("{x:.0f}"))
        ax.spines["bottom"].set_bounds(0, max_depth)
        y = [positions[t] for t in tips[start:stop]]
        assigned = [rows[t.name]["assigned_protein_ids"] for t in tips[start:stop]]
        unassigned = [rows[t.name]["unassigned_protein_ids"] for t in tips[start:stop]]
        bars.barh(y, assigned, color=style["nonoutlier"], height=0.72, label="Assigned")
        bars.barh(
            y,
            unassigned,
            left=assigned,
            color=style["qc_hist_b"],
            hatch="//",
            height=0.72,
            label="Unassigned",
        )
        bars.set(
            ylim=bounds, xlim=(0, count_max * 1.08), xlabel="Protein IDs", title="Input counts"
        )
        bars.set_xticks([0, 10000])
        bars.xaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
        for axis in (ax, bars):
            axis.tick_params(axis="y", left=False, labelleft=False)
            axis.spines["left"].set_visible(False)
    handles, labels = axes[1].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False)
    fig.suptitle(f"Species sampling · {len(tips)} species · read left then right", y=0.985)
    fig.text(
        0.5,
        0.04,
        "Same tree and scales in both windows; branches continue across the split.\n"
        + config["tree_axis_label"],
        ha="center",
    )
    fig.subplots_adjust(left=0.025, right=0.98, top=0.95, bottom=0.12, wspace=0.22)
    output += save(fig, directory, FIGURE_IDS[2])
    plt.close(fig)
    return {"files": output, "hexbin_observations": bin_sums, "tree_tip_order": tip_order}
