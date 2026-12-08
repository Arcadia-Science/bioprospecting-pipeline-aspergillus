"""Arcadia worked-example figures; no manuscript or HTML publication."""

from __future__ import annotations
from copy import deepcopy

import numpy as np
from asp_core.features import PHYS_FEATURE_KEYS, PHYS_FEATURE_LABELS
from asp_core.thresholds import DRIVER_ATTR_SHARE_THRESHOLD
from aspergillus_bioutility.lib.structural_peripherality import _length_window

from .plot_export import (
    CANDIDATE_LEGEND_HEIGHT,
    CANDIDATE_PROPERTY_TOP,
    CANDIDATE_SCREEN_TOP,
    CANDIDATE_TREE_TOP,
    HEIGHTS,
    save,
)
from .style import (
    BASE_DPI,
    COLORS,
    SCREEN_PILL_HEIGHT,
    SCREEN_PILL_WIDTH,
    arcadia_style,
    screen_pill,
)

FIGURE = "case-worked-example"
MARKERS = {"focal": "s", "central": "^", "background": "o"}
# The two comparison markers share the same width and height.
COMPARISON_MARKER_SIZE = 46
MARKER_SIZES = {"focal": 36, "central": COMPARISON_MARKER_SIZE, "background": 24 / (np.pi / 4)}
MARKER_EDGE_WIDTH = 0.8
FLAG_RING_SIZE = 110
FLAG_RING_WIDTH = 1.6
FLAG_RING_COLOR = COLORS["Aegean"]
SCREEN_MARKER_SCALE = 1.4
TREE_MARKER_SCALE = 1.55
TREE_MARKER_OFFSET = 9
COMPARISON_MARKER_COLOR = COLORS["Black"]


def marker_size(role, *, warning=False):
    return COMPARISON_MARKER_SIZE if warning else MARKER_SIZES[role]


def screen_flag_rings(ax, records, x, y, *, scale=1, transform=None):
    ax.scatter(
        [x(r) for r in records],
        [y(r) for r in records],
        s=scale * FLAG_RING_SIZE,
        marker="o",
        facecolors="none",
        edgecolors=FLAG_RING_COLOR,
        linewidths=FLAG_RING_WIDTH,
        zorder=4,
        transform=ax.transData if transform is None else transform,
    )


WORKED_ROLES = {
    "focal": "Focal protein",
    "central": "Typical across screens",
    "background": "Other scored members",
}


def midpoint_display_tree(saved_tree):
    """Root a display copy at the midpoint; leave the saved evidence untouched."""
    tree = deepcopy(saved_tree)
    tree.root_at_midpoint()
    tree.ladderize()
    return tree


def blank_architecture_rows(tips, displayed, domain_lengths, length_bounds):
    """Count missing architecture rows by their aligned domain length."""
    missing = set(tips).difference(displayed)
    _, _, lower, upper = _length_window(
        list(domain_lengths.values()), length_bounds["n_sd"], length_bounds["pad_aa"]
    )
    below = sum(domain_lengths[tip] < lower for tip in missing)
    above = sum(domain_lengths[tip] > upper for tip in missing)
    return {
        "blank": len(missing),
        "below": below,
        "above": above,
        "within": len(missing) - below - above,
    }


def make_case_figures(directory, stats, datasets, evidence, *, attribution):
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-cases-v1",
            # Keep axis labels and the adjacent legend and violin titles apart.
            "axes.labelpad": 4,
            "axes.titlepad": 6,
        }
    )
    colors = {
        "focal": style["focal"],
        "central": COMPARISON_MARKER_COLOR,
        "background": style["neutral"],
    }
    edges = {"focal": "none", "central": "none", "background": COLORS["White"]}

    def legend(fig):
        handles = {
            k: Line2D(
                [],
                [],
                marker=MARKERS[k],
                linestyle="",
                markersize=np.sqrt(SCREEN_MARKER_SCALE * marker_size(k)),
                markerfacecolor=colors[k],
                markeredgecolor=edges[k],
                markeredgewidth=MARKER_EDGE_WIDTH,
                label=label,
            )
            for k, label in WORKED_ROLES.items()
        }
        long_protein = Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            markersize=np.sqrt(SCREEN_MARKER_SCALE * marker_size("background", warning=True)),
            markerfacecolor=COMPARISON_MARKER_COLOR,
            markeredgecolor="none",
            label="Unusually long protein",
        )
        flag = Line2D(
            [],
            [],
            marker="o",
            linestyle="",
            markersize=np.sqrt(SCREEN_MARKER_SCALE * FLAG_RING_SIZE),
            markerfacecolor="none",
            markeredgecolor=FLAG_RING_COLOR,
            markeredgewidth=FLAG_RING_WIDTH,
            label="Flagged protein",
        )
        rows = ((handles["focal"], handles["central"], long_protein), (handles["background"], flag))
        for row_number, row in enumerate(rows, start=1):
            y = CANDIDATE_LEGEND_HEIGHT * row_number / 3
            fig.legend(
                handles=row,
                loc="center",
                bbox_to_anchor=(0.5, 1 - y / HEIGHTS[FIGURE]),
                ncol=len(row),
                frameon=False,
                columnspacing=2,
                handletextpad=0.4,
            )

    def points(ax, records, x, y, *, scale=1, transform=None):
        for role in ("background", "central", "focal"):
            for r in records:
                if r["comparison_role"] != role:
                    continue
                xx, yy = x(r), y(r)
                if xx is None or yy is None:
                    continue
                warning = bool(r["quality_warnings"])
                ax.scatter(
                    xx,
                    yy,
                    s=scale * marker_size(role, warning=warning),
                    marker=MARKERS[role],
                    c=COMPARISON_MARKER_COLOR if warning else colors[role],
                    edgecolors="none" if warning else edges[role],
                    linewidths=MARKER_EDGE_WIDTH,
                    zorder=2 if role == "background" else 3,
                    transform=ax.transData if transform is None else transform,
                )

    return worked_example(
        directory,
        stats,
        datasets,
        evidence,
        style,
        colors,
        points,
        legend,
        attribution,
    )


PROFILE_LABELS = {
    **{key: label[:1].upper() + label[1:] for key, label in PHYS_FEATURE_LABELS},
    "gravy_kyte_doolittle": "Hydrophobicity (GRAVY)",
    "isoelectric_point": "Isoelectric point",
    "charge_at_pH_7": "Net charge at pH 7",
    "cys_fraction": "Cysteine fraction",
    "glyc_sequon_density": "N-glyc. motifs / 100 aa",
    "instability_index": "Instability index",
    "confident_surface_gravy": "Surface hydrophobicity*",
    "confident_frac_charged_surface": "Charged surface fraction*",
    "flexibility_mean": "Mean flexibility",
    "molar_ext_coeff_reduced": "Extinction at 280 nm",
    "acid_charge_shift": "Charge shift (pH 3 vs. 7)",
    "surface_charge_at_pH7": "Surface charge at pH 7",
    "surface_gravy": "Surface hydrophobicity",
    "frac_charged_surface": "Charged surface fraction",
}
PROFILE_KEYS = (
    *PHYS_FEATURE_KEYS,
    "confident_surface_gravy",
    "confident_frac_charged_surface",
)
WORKED_PROFILE_LIMIT = 3


def worked_example(
    directory, stats, datasets, evidence, style, colors, points, legend, attribution
):
    """One candidate traced from all three screens to construct-level properties."""
    import matplotlib.pyplot as plt
    from Bio import Phylo
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator, StrMethodFormatter
    from matplotlib.transforms import Affine2D, ScaledTranslation

    index = next(i for i, c in enumerate(stats["cases"]) if c["role"] == "agreement")
    case, data = stats["cases"][index], datasets[index]
    focal = case["selected"]["focal"]
    selected_accessions = {acc for role, acc in case["selected"].items() if role in WORKED_ROLES}
    records = sorted(
        (
            r if r["comparison_role"] in WORKED_ROLES else {**r, "comparison_role": "background"}
            for r in data["records"]
        ),
        key=lambda r: r["accession"],
    )
    member = next(m for m in case["members"] if m["accession"] == focal)
    focal_record = next(r for r in records if r["accession"] == focal)
    fig = plt.figure(figsize=(14, 16.5))
    height = HEIGHTS[FIGURE]
    screens = fig.add_gridspec(
        1,
        3,
        top=1 - (CANDIDATE_SCREEN_TOP + 42) / height,
        bottom=1 - (CANDIDATE_SCREEN_TOP + 163) / height,
        left=0.06,
        right=0.97,
        wspace=0.35,
    )
    low = fig.add_gridspec(
        1,
        1,
        top=1 - (CANDIDATE_PROPERTY_TOP + 46) / height,
        bottom=93 / height,
        left=0.085,
        right=0.97,
    )
    pill_transform = Affine2D().scale(1 / 1000, 1 / height) + fig.transFigure
    offsets = {r["accession"]: (k % 7 - 3) * 0.065 for k, r in enumerate(records)}
    for j, (m, label) in enumerate(
        [
            ("physchem", "Isolation Forest anomaly score"),
            ("patristic", "Mean patristic distance"),
            ("structural", "Mean TM-score"),
        ]
    ):
        ax = fig.add_subplot(screens[0, j])
        left, bottom, width, axis_height = ax.get_position().bounds
        width -= 0.012 if j < 2 else 0
        ax.set_position([left, bottom, width, axis_height])
        role = f"screen_{m}"
        screen_pill(
            fig,
            1000 * (left + width / 2) - SCREEN_PILL_WIDTH / 2,
            height - CANDIDATE_SCREEN_TOP - 8 - SCREEN_PILL_HEIGHT,
            role,
            style[role],
            pill_transform,
        )
        flagged = [r for r in records if r["screen_flags"][m]]
        flagged_peers = [r for r in flagged if r["accession"] != focal]
        panel_offsets = dict(offsets)
        if len(flagged_peers) > 1:
            panel_offsets.update(
                (r["accession"], y)
                for r, y in zip(
                    flagged_peers, np.linspace(-0.28, 0.28, len(flagged_peers)), strict=True
                )
            )
        points(
            ax,
            records,
            lambda r, m=m: r["raw"][m],
            lambda r, positions=panel_offsets: positions[r["accession"]],
            scale=SCREEN_MARKER_SCALE,
        )
        screen_flag_rings(
            ax,
            flagged,
            lambda r, m=m: r["raw"][m],
            lambda r, positions=panel_offsets: positions[r["accession"]],
            scale=SCREEN_MARKER_SCALE,
        )
        ax.set(
            yticks=[],
            ylim=(-0.4, 0.4),
            xlabel=label,
        )
        ax.annotate(
            f"$z$ = {member['screen_z'][m]:.1f}",
            xy=(focal_record["raw"][m], offsets[focal]),
            xytext=(0, 10),
            textcoords="offset points",
            ha="center",
            va="bottom",
        )
        ax.spines["left"].set_visible(False)
    legend(fig)
    tree = midpoint_display_tree(evidence[case["og"]]["tree"])
    # The tree and each tip's full-protein architecture share rows.
    tree_grid = fig.add_gridspec(
        1,
        2,
        top=1 - (CANDIDATE_TREE_TOP + 29) / height,
        bottom=1 - (CANDIDATE_PROPERTY_TOP - 74) / height,
        left=0.06,
        right=0.97,
        width_ratios=[1.15, 1],
        wspace=0.04,
    )
    ax = fig.add_subplot(tree_grid[0])
    Phylo.draw(
        tree,
        axes=ax,
        do_show=False,
        label_func=lambda n: None,
        label_colors=lambda name: style["hist_kept"],
        show_confidence=False,
    )
    for branches in ax.collections:
        branches.set_linewidth(0.9)
    ax.set(
        xlabel="Branch length (substitutions/site)",
        ylabel="",
        yticks=[],
    )
    lo, _ = ax.get_xlim()
    depths = tree.depths()
    # Allow at least a fifth of the axis span for markers and accessions.
    ax.set_xlim(lo, max(1, lo + (max(depths.values()) - lo) / 0.8))
    ax.xaxis.set_major_locator(MaxNLocator(nbins=5))
    ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
    row_limits = (len(tree.get_terminals()) + 0.8, -4)
    ax.set_ylim(row_limits)
    ax.spines["left"].set_visible(False)
    tips = {tip.name: tip for tip in tree.get_terminals()}
    # Bio.Phylo.draw places terminal rows at 1..N in get_terminals() order.
    rows = {tip.name: i for i, tip in enumerate(tree.get_terminals(), start=1)}
    marked = [
        r
        for r in records
        if r["accession"] in tips
        and (r["accession"] in selected_accessions or r["quality_warnings"])
    ]
    flagged_tips = [
        r for r in records if r["accession"] in tips and any(r["screen_flags"].values())
    ]
    tip_symbols = {r["accession"]: r for r in (*marked, *flagged_tips)}
    marker_transform = ax.transData + ScaledTranslation(
        TREE_MARKER_OFFSET / BASE_DPI, 0, fig.dpi_scale_trans
    )
    points(
        ax,
        tip_symbols.values(),
        lambda r: depths[tips[r["accession"]]],
        lambda r: rows[r["accession"]],
        scale=TREE_MARKER_SCALE,
        transform=marker_transform,
    )
    screen_flag_rings(
        ax,
        flagged_tips,
        lambda r: depths[tips[r["accession"]]],
        lambda r: rows[r["accession"]],
        scale=TREE_MARKER_SCALE,
        transform=marker_transform,
    )
    arch = fig.add_subplot(tree_grid[1], sharey=ax)
    by_accession = {r["accession"]: r for r in records}
    # Keep the tree rows aligned and leave gaps for tips outside the scored cohort.
    longest = max(len(by_accession[n]["sequence"]) for n in rows if n in by_accession)
    for name, y in rows.items():
        if name not in by_accession:
            continue
        r = by_accession[name]
        arch.plot([1, len(r["sequence"])], [y, y], lw=1.6, color=style["grid_muted"], zorder=0)
        for a in r["architecture"]:
            screened = a["domain_label"] == case["domain"]
            is_focal = name == focal and screened
            arch.broken_barh(
                [(int(a["start"]), int(a["end"]) - int(a["start"]) + 1)],
                (y - 0.32, 0.64),
                facecolors=colors["focal"]
                if is_focal
                else style["neutral_mid"]
                if screened
                else style["neutral"],
                edgecolors="none",
            )
    arch.set(
        xlim=(0, longest * 1.03),
        xlabel="Full-protein residue position",
    )
    arch.set_ylim(row_limits)
    arch.tick_params(axis="y", left=False, labelleft=False)
    arch.spines["left"].set_visible(False)
    arch.legend(
        handles=[
            Patch(
                facecolor=colors["focal"],
                edgecolor="none",
                label=f"Focal domain ({case['domain']})",
            ),
            Patch(facecolor=style["neutral_mid"], label="Matching domain"),
            Patch(facecolor=style["neutral"], label="Other domains"),
        ],
        loc="upper left",
        bbox_to_anchor=(0, 1.025),
        frameon=False,
        handlelength=0.8,
        handletextpad=0.45,
        borderaxespad=0,
        borderpad=0.2,
        labelspacing=0.12,
    )
    label_transform = marker_transform + ScaledTranslation(10 / BASE_DPI, 0, fig.dpi_scale_trans)
    for record in marked:
        accession = record["accession"]
        row = rows[accession]
        ax.annotate(
            accession,
            xy=(1, row),
            xycoords=arch.transData,
            xytext=(depths[tips[accession]], row),
            textcoords=label_transform,
            ha="left",
            va="center",
            annotation_clip=False,
            color=style["hist_kept"],
            arrowprops={
                "arrowstyle": "-",
                "relpos": (1, 0.5),
                "shrinkA": 4,
                "shrinkB": 0,
                "linestyle": (0, (1, 2.5)),
                "linewidth": 0.9,
                "color": style["neutral_mid"],
            },
        )
    contribution_violins(
        fig, low[0, 0], records, marked, data["features"], style, attribution, points
    )
    files = save(
        fig,
        directory,
        FIGURE,
        description=(
            "Physicochemical properties, evolutionary distance and structural similarity for "
            "one focal domain and its peers. Below are the domain tree, protein architectures "
            "and domain versus full-protein property distributions."
        ),
    )
    plt.close(fig)
    return files, blank_architecture_rows(
        rows, by_accession, evidence[case["og"]]["domain_lengths"], case["length_bounds"]
    )


def paired_property_values(records):
    scopes = ("domain", "full")
    shown = {}
    for key in PROFILE_KEYS:
        both = [
            r
            for r in records
            if all(
                r["values"][s].get(key) is not None and np.isfinite(r["values"][s][key])
                for s in scopes
            )
        ]
        if len(both) < 3:
            continue
        values = np.array([[r["values"][s][key] for s in scopes] for r in both])
        shown[key] = values, both
    return shown


def property_groups(shown, attribution):
    cutoff = DRIVER_ATTR_SHARE_THRESHOLD
    model_keys = sorted(
        (k for k in shown if k in attribution), key=attribution.__getitem__, reverse=True
    )
    return (
        (f"Driver ≥{cutoff:.0%}", [k for k in model_keys if attribution[k] >= cutoff]),
        ("Other model inputs", [k for k in model_keys if attribution[k] < cutoff]),
        ("Additional\nsurface measures", [k for k in shown if k not in attribution]),
    )


def contribution_violins(fig, slot, records, marked, features, style, attribution, points):
    """Show paired values for the properties with the largest positive SHAP shares."""
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator

    highlighted = {r["accession"] for r in marked}
    shown = paired_property_values(records)
    selected_keys = sorted(
        (key for key in shown if attribution.get(key, 0) > 0),
        key=attribution.__getitem__,
        reverse=True,
    )[:WORKED_PROFILE_LIMIT]
    if not selected_keys:
        ax = fig.add_subplot(slot)
        ax.set_axis_off()
        ax.text(0.5, 0.5, "No positive SHAP shares available", ha="center", va="center")
        return

    grid = slot.subgridspec(1, len(selected_keys), wspace=0.52)
    units = {feature["key"]: feature["unit"] for feature in features}
    counts = {len(shown[key][1]) for key in selected_keys}
    peer_color = style["neutral_mid"]
    fills = (peer_color, "none")
    positions = (0, 1.22)
    for j, key in enumerate(selected_keys):
        ax = fig.add_subplot(grid[0, j])
        values, both = shown[key]
        unit = units[key]
        if unit == "fraction":
            unit = "% of residues" if key == "cys_fraction" else "%"
            values = values * 100
        violins = ax.violinplot(
            values,
            positions=positions,
            widths=0.55,
            showextrema=False,
            showmedians=True,
        )
        for body, fill in zip(violins["bodies"], fills, strict=True):
            body.set_facecolor(fill)
            body.set_edgecolor(peer_color)
            body.set_alpha(1)
            body.set_linewidth(0.75)
        violins["cmedians"].set_color(style["hist_kept"])
        violins["cmedians"].set_linewidth(1)
        selected = [r for r in both if r["accession"] in highlighted]
        by_accession = {
            r["accession"]: pair
            for r, pair in zip(both, values, strict=True)
            if r["accession"] in highlighted
        }
        for column, position in enumerate(positions):
            # Place markers in one column beside the violin. Separate only
            # values close enough for the markers to cover one another.
            ordered = sorted(by_accession, key=lambda acc: by_accession[acc][column])
            heights = [by_accession[acc][column] for acc in ordered]
            gaps = np.flatnonzero(np.diff(heights) > 0.04 * np.ptp(values)) + 1
            marker_x = {}
            for group in np.split(np.asarray(ordered), gaps):
                offsets = 0.12 * (np.arange(len(group)) - (len(group) - 1) / 2)
                marker_x.update(zip(group, position + 0.42 + offsets, strict=True))
            points(
                ax,
                selected,
                lambda r, marker_x=marker_x: marker_x[r["accession"]],
                lambda r, column=column, values=by_accession: values[r["accession"]][column],
                scale=0.85,
            )
            screen_flag_rings(
                ax,
                [r for r in selected if any(r["screen_flags"].values())],
                lambda r, marker_x=marker_x: marker_x[r["accession"]],
                lambda r, column=column, values=by_accession: values[r["accession"]][column],
                scale=0.85,
            )
        ax.set(
            ylabel=f"{PROFILE_LABELS[key]} ({unit})",
            xticks=positions,
            xticklabels=("Domain", "Whole protein"),
            xlabel=f"{len(both)} proteins with both values" if len(counts) > 1 else "",
            xlim=(-0.37, 1.83),
        )
        ax.legend(
            handles=[
                Patch(
                    facecolor="none", edgecolor="none", label=f"{attribution[key]:.1%} SHAP share"
                )
            ],
            loc="lower center",
            bbox_to_anchor=(0.5, 1.01),
            frameon=False,
            handlelength=0,
            handletextpad=0,
            borderaxespad=0,
        )
        ax.margins(y=0.12)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
