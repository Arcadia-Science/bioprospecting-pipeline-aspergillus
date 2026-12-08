"""Standalone NovelTree figures; no HTML or manuscript content is exported here."""

from __future__ import annotations
from pathlib import Path

from .noveltree import depths_from_root
from .plot_export import HEIGHTS, save
from .style import BASE_DPI, COLORS, arcadia_style

FIGURE = "noveltree-species-sampling"


def make_figures(directory: Path, config: dict, stats: dict, data: dict, annotations: dict) -> dict:
    style = arcadia_style()
    import matplotlib.pyplot as plt

    # Fixed metadata and SVG IDs make rebuilds stable within the recorded environment.
    plt.rcParams["svg.hashsalt"] = "aspergillus-noveltree-v1"
    # The family-size landscape is drawn in the dataset overview (overview_figure.py);
    # here we only confirm that every family enters each cohort exactly once.
    bin_sums = {
        name: sum(cohort["occupancy_counts"].values()) for name, cohort in stats["cohorts"].items()
    }
    if any(total != stats["cohorts"][name]["families"] for name, total in bin_sums.items()):
        raise ValueError("Family landscape omitted observations")

    tree = data["tree"]
    tips = tree.get_terminals()
    tip_order = [t.name for t in tips]
    output = species_tree_figure(directory, config, stats, data, annotations, style)
    return {"files": output, "hexbin_observations": bin_sums, "tree_tip_order": tip_order}


def section_clades(tree, sections: dict) -> list[tuple[str, int, int]]:
    """Contiguous tip ranges of each curated section; every section must be a clade."""
    tips = [t.name for t in tree.get_terminals()]
    index = {name: i for i, name in enumerate(tips)}
    unknown = set(sections) - set(tips)
    if unknown:
        raise ValueError(f"Section annotations for species absent from the tree: {sorted(unknown)}")
    members = {}
    for species, record in sections.items():
        if record["section"]:
            members.setdefault(record["section"], []).append(species)
    ranges = []
    for name, species in members.items():
        ancestor = tree.common_ancestor(*species) if len(species) > 1 else None
        clade = {t.name for t in ancestor.get_terminals()} if ancestor is not None else set(species)
        if clade != set(species):
            raise ValueError(f"Section {name} is not a clade in the species tree")
        positions = sorted(index[s] for s in species)
        ranges.append((name, positions[0], positions[-1]))
    return sorted(ranges, key=lambda r: r[1])


def _layout(tree, ages: bool):
    """Tip rows and node x positions: ages from the root, or a right-aligned cladogram."""
    tips = tree.get_terminals()
    y = {tip: i for i, tip in enumerate(tips)}
    for node in tree.find_clades(order="postorder"):
        if node.clades:
            y[node] = (y[node.clades[0]] + y[node.clades[-1]]) / 2
    if ages:
        x = depths_from_root(tree)
    else:
        levels = {}
        for node in tree.find_clades(order="postorder"):
            levels[node] = 0 if not node.clades else 1 + max(levels[c] for c in node.clades)
        x = {node: levels[tree.root] - level for node, level in levels.items()}
    return tips, x, y


def _draw_tree(ax, tree, x, y, color):
    for node in tree.find_clades(order="postorder"):
        if node.clades:
            ax.plot([x[node]] * 2, [y[node.clades[0]], y[node.clades[-1]]], color=color, lw=0.8)
            for child in node.clades:
                ax.plot([x[node], x[child]], [y[child]] * 2, color=color, lw=0.8)


def _short(name: str) -> str:
    epithet = name.replace("Aspergillus-", "").replace("Aspergillus ", "")
    return "A. sp. HF37" if epithet in ("spHF37", "sp. HF37") else f"A. {epithet}"


def species_tree_figure(directory, config, stats, data, annotations, style) -> list[Path]:
    """Left, the tree as NovelTree delivered it; right, re-rooted with corrected identities."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle
    from matplotlib.transforms import blended_transform_factory

    naive = data["tree"]
    tree = data.get("display_tree", naive)
    proteomes = annotations.get("proteomes", {})
    rows = {r["species"]: r for r in data["per_species"]}
    sections = section_clades(tree, annotations["sections"])
    tips_a, x_a, y_a = _layout(naive, ages=True)
    tips, x_b, y_b = _layout(tree, ages=False)
    n = len(tips)
    all_tips = frozenset(t.name for t in tips)
    canvas_height = HEIGHTS[FIGURE]
    axes_bottom = 100 / canvas_height
    fig = plt.figure(figsize=(1000 / BASE_DPI, canvas_height / BASE_DPI))
    grid = fig.add_gridspec(
        1,
        4,
        width_ratios=[2.5, 3.35, 0.94, 0.95],
        wspace=0.085,
        left=0.012,
        right=0.988,
        top=1 - 40 / canvas_height,
        bottom=axes_bottom,
    )
    ax_a, ax_b, ax_sec, ax_prot = (fig.add_subplot(grid[0, i]) for i in range(4))
    for ax, left_pad, right_pad in (
        (ax_a, 0.008, 0.010),
        (ax_b, 0.010, 0.007),
        (ax_sec, -0.006, 0.010),
        (ax_prot, 0.002, 0.021),
    ):
        left, bottom, width, height = ax.get_position().bounds
        ax.set_position([left + left_pad, bottom, width - left_pad - right_pad, height])
    # Leave space below the last tip or bar while keeping all four axes aligned.
    limits = (n + 1, -0.5)
    dark = style["neutral_dark"]

    def reidentified(name):
        record = proteomes.get(name)
        return bool(record) and record["identity"] != record["label"]

    # A: the raw NovelTree tree, with its root, treePL ages and input labels.
    _draw_tree(ax_a, naive, x_a, y_a, dark)
    age_max = max(x_a.values())
    for tip in tips_a:
        ax_a.text(
            age_max * 1.04,
            y_a[tip],
            _short(tip.name) + ("*" if reidentified(tip.name) else ""),
            va="center",
            fontsize=9.5,
            fontstyle="italic",
        )
    ax_a.set(xlim=(0, age_max * 2.12), ylim=limits)
    for side in ("left", "top", "right"):
        ax_a.spines[side].set_visible(False)
    ax_a.tick_params(axis="y", left=False, labelleft=False)
    ax_a.spines["bottom"].set_bounds(0, age_max)
    ages = range(0, int(age_max) + 1, 40)
    ax_a.set_xticks([age_max - a for a in ages])
    ax_a.set_xticklabels([str(a) for a in ages], fontsize=10)
    ax_a.set_xlabel("NovelTree ages (millions of years)", fontsize=11, loc="left")

    # B: re-rooted on the outgroup lineage, corrected identities, section brackets.
    band_left = ax_b.get_position().x0
    band_width = ax_prot.get_position().x1 - band_left
    band_transform = blended_transform_factory(fig.transFigure, ax_b.transData)
    for k, (_, first, last) in enumerate(sections):
        if k % 2 == 0:
            pad = 0.69 if first == last else 0.5
            fig.add_artist(
                Rectangle(
                    (band_left, first - pad),
                    band_width,
                    last - first + 2 * pad,
                    transform=band_transform,
                    facecolor=style["neutral"],
                    alpha=0.25,
                    linewidth=0,
                    zorder=-0.5,
                )
            )
    _draw_tree(ax_b, tree, x_b, y_b, dark)
    support = data.get("quartet_support", {})
    threshold = data.get("weak_support_threshold")

    def split_support(node):
        side = frozenset(t.name for t in node.get_terminals())
        return support.get(side, support.get(all_tips - side, 1))

    weak = [
        node
        for node in tree.get_nonterminals()
        if node is not tree.root and split_support(node) < (threshold or 0)
    ]
    if weak:
        ax_b.scatter(
            [x_b[node] for node in weak],
            [y_b[node] for node in weak],
            s=25,
            color=COLORS["Amber"],
            linewidths=0,
            zorder=3,
            label=f"Quartet support < {threshold:g}",
        )
    depth_b = max(x_b.values())
    for tip in tips:
        record = proteomes.get(tip.name)
        label = _short(tip.name)
        if record and reidentified(tip.name):
            identity = record["identity"]
            identity = "A. parasiticus/sojae" if " or " in identity else _short(identity)
            label = f"{identity} ({label.removeprefix('A. ')})"
        ax_b.text(
            depth_b * 1.035,
            y_b[tip],
            label,
            va="center",
            fontsize=9.5,
            fontstyle="italic",
        )
    ax_b.set(xlim=(0, depth_b * 2.82), ylim=limits)
    ax_b.axis("off")
    for name, first, last in sections:
        ax_sec.plot([0.06, 0.06], [first - 0.3, last + 0.3], color=dark, lw=1.6)
        ax_sec.text(0.12, (first + last) / 2, name, va="center", fontsize=10)
    ax_sec.set(xlim=(0, 1), ylim=limits)
    ax_sec.axis("off")
    positions = [y_b[t] for t in tips]
    assigned = [rows[t.name]["assigned_protein_ids"] for t in tips]
    unassigned = [rows[t.name]["unassigned_protein_ids"] for t in tips]
    # Keep the bars slim as the taller canvas opens up the gap between tip rows.
    bar_height = 0.49
    ax_prot.barh(positions, assigned, color=COLORS["Vital"], height=bar_height, label="In a family")
    ax_prot.barh(
        positions,
        unassigned,
        left=assigned,
        color=COLORS["Lapis"],
        height=bar_height,
        label="Unassigned",
    )
    ax_prot.set_ylim(limits)
    ax_prot.tick_params(axis="y", left=False, labelleft=False)
    ax_prot.spines["left"].set_visible(False)
    ax_prot.tick_params(axis="x", labelsize=10)
    ax_prot.set_xticks([0, 5000, 10000, 15000])
    ax_prot.set_xticklabels(["0", "5k", "10k", "15k"])
    ax_prot.set_xlabel("Protein count", labelpad=6)
    legend_top = 50 / canvas_height
    if weak:
        ax_b.legend(
            loc="center left",
            bbox_to_anchor=(ax_b.get_position().x0, axes_bottom),
            bbox_transform=fig.transFigure,
        )
    ax_prot.legend(
        loc="upper left",
        bbox_to_anchor=(ax_prot.get_position().x0, legend_top),
        bbox_transform=fig.transFigure,
    )
    files = save(
        fig,
        directory,
        FIGURE,
        description=(
            "A shows the original dated NovelTree species tree. B shows the same tree re-rooted "
            "and relabelled, with orange dots marking low quartet support. The aligned bars "
            "in B show protein counts by proteome, with light blue for proteins assigned to a "
            "family and dark blue for unassigned proteins."
        ),
    )
    plt.close(fig)
    return files
