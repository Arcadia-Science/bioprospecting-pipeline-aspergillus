"""Standalone NovelTree figures; no HTML or manuscript content is exported here."""

from __future__ import annotations
import math
from pathlib import Path

import numpy as np

from .noveltree import depths_from_root
from .style import arcadia_style

FIGURE_IDS = (
    "noveltree-family-landscape",
    "noveltree-occupancy-copy",
    "noveltree-species-sampling",
)


def save(fig, directory: Path, name: str) -> list[Path]:
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    for suffix in ("svg", "pdf", "png"):
        path = directory / f"{name}.{suffix}"
        metadata = (
            {"Date": None}
            if suffix == "svg"
            else ({"CreationDate": None, "ModDate": None} if suffix == "pdf" else {})
        )
        fig.savefig(path, dpi=200, bbox_inches="tight", metadata=metadata)
        paths.append(path)
    return paths


def make_figures(directory: Path, config: dict, stats: dict, data: dict) -> dict:
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib import colors, ticker

    # Fixed metadata and SVG IDs make rebuilds stable within the recorded environment.
    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-noveltree-v1",
            "svg.fonttype": "path",
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 10,
            "axes.labelsize": 11,
            "axes.titlesize": 12,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 9,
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
        top.set_ylabel("Families", fontsize=9)
        right.set_xlabel("Families", fontsize=9)
        top.yaxis.set_major_locator(ticker.MaxNLocator(2, integer=True))
        right.xaxis.set_major_locator(ticker.MaxNLocator(2, integer=True))
        top.yaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
        right.xaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
        top.tick_params(labelsize=8)
        right.tick_params(labelsize=8)
        title = "All inferred families" if name == "all_families" else "Bioprospecting subset"
        top.set_title(f"{'AB'[index]}  {title} · n = {len(x):,}", loc="left", fontsize=12)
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

    fig, axes = plt.subplots(
        1, 2, figsize=(12, 4.9), layout="constrained", gridspec_kw={"width_ratios": [1.05, 1]}
    )
    names = [
        ("all_families", "All families", style["nonoutlier"]),
        ("submitted", "Bioprospecting subset", style["tm_kept"]),
    ]
    for key, label, color in names:
        cohort = stats["cohorts"][key]
        values = [
            100 * cohort["occupancy_counts"].get(str(s), 0) / cohort["families"]
            for s in range(1, n_species + 1)
        ]
        axes[0].step(
            range(1, n_species + 1),
            values,
            where="mid",
            color=color,
            label=f"{label} (n = {cohort['families']:,})",
            linewidth=1.7,
        )
    axes[0].set(
        xlabel="Species represented in family",
        ylabel="Families in cohort (%)",
        title="C  Species occupancy",
        xlim=(0.5, xmax),
    )
    axes[0].legend(frameon=False, loc="upper left", fontsize=9)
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
        axes[1].barh([1, 0], values, left=left, color=color, label=label, height=0.5)
        left += values
    axes[1].set(
        xlim=(0, 100),
        xlabel="Families in cohort (%)",
        title="D  Copy-number composition",
        yticks=[1, 0],
        yticklabels=[x[1] for x in names],
        ylim=(-0.6, 1.6),
    )
    axes[1].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.27), fontsize=9)
    output += save(fig, directory, FIGURE_IDS[1])
    plt.close(fig)

    tree = data["tree"]
    tips = tree.get_terminals()
    tip_order = [t.name for t in tips]
    height = max(5, 0.215 * len(tips))
    fig, (ax, bars) = plt.subplots(
        1,
        2,
        figsize=(13, height),
        layout="constrained",
        gridspec_kw={"width_ratios": [2.1, 1]},
        sharey=True,
    )
    depths = depths_from_root(tree)
    positions = {tip: len(tips) - i for i, tip in enumerate(tips)}
    for node in tree.find_clades(order="postorder"):
        if node.clades:
            positions[node] = (positions[node.clades[0]] + positions[node.clades[-1]]) / 2
            ax.plot(
                [depths[node], depths[node]],
                [positions[node.clades[0]], positions[node.clades[-1]]],
                color=style["hist_kept"],
                linewidth=0.65,
            )
            for child in node.clades:
                ax.plot(
                    [depths[node], depths[child]],
                    [positions[child], positions[child]],
                    color=style["hist_kept"],
                    linewidth=0.65,
                )
    max_depth = max(depths.values())
    for tip in tips:
        ax.text(
            max_depth * 1.02,
            positions[tip],
            tip.name.replace("Aspergillus-", "A. "),
            va="center",
            fontsize=8.3,
            fontstyle="italic",
        )
    ax.set(
        xlim=(0, max_depth * 1.72),
        ylim=(0, len(tips) + 1),
        xlabel=config["tree_axis_label"],
        title=f"E  Species sampling · {len(tips)} species",
    )
    ax.set_xticks(np.linspace(0, max_depth, 5))
    ax.xaxis.set_major_formatter(ticker.StrMethodFormatter("{x:.0f}"))
    ax.tick_params(axis="y", left=False, labelleft=False)
    ax.spines["left"].set_visible(False)
    ax.spines["bottom"].set_bounds(0, max_depth)
    rows = {r["species"]: r for r in data["per_species"]}
    assigned = [rows[s]["assigned_protein_ids"] for s in tip_order]
    unassigned = [rows[s]["unassigned_protein_ids"] for s in tip_order]
    y = [positions[t] for t in tips]
    bars.barh(y, assigned, color=style["nonoutlier"], height=0.72, label="Assigned to families")
    bars.barh(
        y, unassigned, left=assigned, color=style["qc_hist_b"], height=0.72, label="Unassigned"
    )
    bars.set(xlabel="Input protein IDs", title="F  OrthoFinder input representation")
    bars.xaxis.set_major_formatter(ticker.StrMethodFormatter("{x:,.0f}"))
    bars.tick_params(axis="y", left=False, labelleft=False)
    bars.spines["left"].set_visible(False)
    bars.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.065), ncol=2, fontsize=9)
    output += save(fig, directory, FIGURE_IDS[2])
    plt.close(fig)
    return {"files": output, "hexbin_observations": bin_sums, "tree_tip_order": tip_order}
