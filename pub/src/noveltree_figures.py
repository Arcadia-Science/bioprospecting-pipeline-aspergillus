"""Standalone NovelTree figures; no HTML or manuscript content is exported here."""

from __future__ import annotations
from pathlib import Path

from .noveltree import depths_from_root
from .plot_export import save
from .style import BACKGROUND, arcadia_style

FIGURE_IDS = (
    "noveltree-occupancy-copy",
    "noveltree-species-sampling",
)


def make_figures(directory: Path, config: dict, stats: dict, data: dict, annotations: dict) -> dict:
    style = arcadia_style()
    import matplotlib.pyplot as plt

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
    # The family-size landscape is drawn in the dataset overview (overview_figure.py);
    # here we only confirm that every family enters each cohort exactly once.
    bin_sums = {
        name: sum(cohort["occupancy_counts"].values()) for name, cohort in stats["cohorts"].items()
    }
    if any(total != stats["cohorts"][name]["families"] for name, total in bin_sums.items()):
        raise ValueError("Family landscape omitted observations")

    fig, axes = plt.subplots(1, 2, figsize=(12, 5), layout="constrained")
    names = [
        ("all_families", "All families", style["nonoutlier"]),
        ("submitted", "Bioprospecting subset", style["neutral_dark"]),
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
            xlabel="Input proteomes represented in family",
            ylabel="Families in cohort (%)",
            title=f"{'AB'[i]}  {label} · n={cohort['families']:,}",
            xlim=(0.5, xmax),
        )
    for ax in axes[:2]:
        ax.set_ylim(0, ymax * 1.07)
    output += save(fig, directory, FIGURE_IDS[0])
    plt.close(fig)

    tree = data["tree"]
    tips = tree.get_terminals()
    tip_order = [t.name for t in tips]
    output += species_tree_figure(directory, config, stats, data, annotations, style)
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

    naive = data["tree"]
    tree = data.get("display_tree", naive)
    proteomes = annotations.get("proteomes", {})
    notes = annotations["notes"]
    rows = {r["species"]: r for r in data["per_species"]}
    sections = section_clades(tree, annotations["sections"])
    tips_a, x_a, y_a = _layout(naive, ages=True)
    tips, x_b, y_b = _layout(tree, ages=False)
    n = len(tips)
    all_tips = frozenset(t.name for t in tips)
    height = 1190 / 72  # matches the native export height in plot_export
    fig = plt.figure(figsize=(1000 / 72, height))
    grid = fig.add_gridspec(
        1,
        4,
        width_ratios=[2.5, 3.35, 0.94, 0.95],
        wspace=0.04,
        left=0.012,
        right=0.988,
        top=1 - 0.55 / height,
        bottom=0.8 / height,
    )
    ax_a, ax_b, ax_sec, ax_prot = (fig.add_subplot(grid[0, i]) for i in range(4))
    limits = (n - 0.5, -0.5)
    dark = style["neutral_dark"]

    def reidentified(name):
        record = proteomes.get(name)
        return bool(record) and record["identity"] != record["label"]

    # A: the raw NovelTree tree, with its root, treePL ages and input labels.
    _draw_tree(ax_a, naive, x_a, y_a, dark)
    age_max = max(x_a.values())
    for tip in tips_a:
        ax_a.text(
            age_max * 1.03,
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
    for k, (_, first, last) in enumerate(sections):
        if k % 2 == 0:
            for ax in (ax_b, ax_sec, ax_prot):
                ax.axhspan(first - 0.5, last + 0.5, color=style["neutral"], alpha=0.25, lw=0)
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
            s=22,
            facecolors=BACKGROUND,
            edgecolors=dark,
            linewidths=1.0,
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
        note = notes.get(tip.name)
        name = ax_b.text(
            depth_b * 1.02,
            y_b[tip],
            label,
            va="center",
            fontsize=9.5,
            fontstyle="italic",
            fontweight="bold" if note else "normal",
        )
        if note:
            ax_b.annotate(
                note["note"],
                xy=(1, 0.5),
                xycoords=name,
                xytext=(5, 0),
                textcoords="offset points",
                va="center",
                fontsize=9,
                color=style["neutral_mid"],
            )
    ax_b.set(xlim=(0, depth_b * 2.82), ylim=limits)
    ax_b.axis("off")
    for name, first, last in sections:
        ax_sec.plot([0.06, 0.06], [first - 0.3, last + 0.3], color=dark, lw=1.6)
        ax_sec.text(0.12, (first + last) / 2, name, va="center", fontsize=10)
    ax_sec.set(xlim=(0, 1), ylim=limits)
    ax_sec.axis("off")
    ax_sec.set_title("Section", fontsize=13, loc="left")
    positions = [y_b[t] for t in tips]
    assigned = [rows[t.name]["assigned_protein_ids"] for t in tips]
    unassigned = [rows[t.name]["unassigned_protein_ids"] for t in tips]
    ax_prot.barh(positions, assigned, color=style["neutral_mid"], height=0.72, label="In a family")
    ax_prot.barh(
        positions,
        unassigned,
        left=assigned,
        color=style["neutral_alt"],
        hatch="////",
        edgecolor=style["neutral_mid"],
        linewidth=0,
        height=0.72,
        label="Unassigned",
    )
    ax_prot.set_ylim(limits)
    ax_prot.tick_params(axis="y", left=False, labelleft=False)
    ax_prot.spines["left"].set_visible(False)
    ax_prot.tick_params(axis="x", labelsize=10)
    ax_prot.set_xticks([0, 5000, 10000, 15000])
    ax_prot.set_xticklabels(["0", "5k", "10k", "15k"])
    for ax, letter, title in (
        (ax_a, "A", "Raw Noveltree tree"),
        (ax_b, "B", "Re-rooted, updated labels"),
        (ax_prot, "C", "Proteins"),
    ):
        # Place the letter beside the heading within the current header space.
        heading_offset = 36 / (1000 * ax.get_position().width)
        ax.set_title(title, fontsize=13, loc="left", x=heading_offset)
        ax.annotate(
            letter,
            xy=(0, 1),
            xycoords="axes fraction",
            xytext=(0, 6),
            textcoords="offset points",
            fontsize=38,
            va="baseline",
            annotation_clip=False,
        )
    handles, labels = ax_prot.get_legend_handles_labels()
    tree_handles, tree_labels = ax_b.get_legend_handles_labels()
    fig.legend(
        tree_handles + handles,
        tree_labels + labels,
        loc="lower right",
        bbox_to_anchor=(0.988, 0.0),
        ncol=3,
        frameon=False,
        fontsize=10.5,
    )
    files = save(fig, directory, FIGURE_IDS[1])
    plt.close(fig)
    return files
