"""Arcadia worked-example figures; no manuscript or HTML publication."""

from __future__ import annotations
from copy import deepcopy

import numpy as np
from asp_core.features import PHYS_FEATURE_KEYS, PHYS_FEATURE_LABELS
from asp_core.thresholds import DRIVER_ATTR_SHARE_THRESHOLD

from .plot_export import (
    CANDIDATE_LEGEND_HEIGHT,
    CANDIDATE_PROPERTY_TOP,
    CANDIDATE_SCREEN_TOP,
    CANDIDATE_TREE_TOP,
    HEIGHTS,
    save,
)
from .style import COLORS, SCREEN_PILL_HEIGHT, SCREEN_PILL_WIDTH, arcadia_style, screen_pill

FIGURE = "case-worked-example"
MARKERS = {"focal": "s", "central": "^", "background": "o"}
# Scatter's s is a scale factor, not the visible area: triangles and circles
# occupy less of their marker box than squares/diamonds. Normalize the shapes
# to equal filled area, and share the same edge width in plots and keys.
HIGHLIGHT_AREA = 36
MARKER_AREA = {"s": 1.0, "^": 0.5, "o": np.pi / 4}
MARKER_EDGE_WIDTH = 0.8
FLAG_RING_SIZE = 110
FLAG_RING_WIDTH = 1.6
FLAG_RING_COLOR = COLORS["Aegean"]
SCREEN_MARKER_SCALE = 1.4
WORKED_LENGTH_COLOR = COLORS["Redwood"]


def marker_size(role, *, warning=False):
    area = HIGHLIGHT_AREA if role != "background" or warning else 24
    return area / MARKER_AREA[MARKERS[role]]


def screen_flag_rings(ax, records, x, y, *, scale=1):
    ax.scatter(
        [x(r) for r in records],
        [y(r) for r in records],
        s=scale * FLAG_RING_SIZE,
        marker="o",
        facecolors="none",
        edgecolors=FLAG_RING_COLOR,
        linewidths=FLAG_RING_WIDTH,
        zorder=4,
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
        "central": style["neutral_mid"],
        "background": style["neutral"],
    }

    def legend(fig):
        handles = [
            Line2D(
                [],
                [],
                marker=MARKERS[k],
                linestyle="",
                markersize=np.sqrt(SCREEN_MARKER_SCALE * marker_size(k)),
                markerfacecolor=colors[k],
                markeredgecolor=style["neutral_dark"] if k == "focal" else COLORS["White"],
                markeredgewidth=MARKER_EDGE_WIDTH,
                label=label,
            )
            for k, label in WORKED_ROLES.items()
        ]
        handles.append(
            Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                markersize=np.sqrt(SCREEN_MARKER_SCALE * marker_size("background", warning=True)),
                markerfacecolor=WORKED_LENGTH_COLOR,
                markeredgecolor=WORKED_LENGTH_COLOR,
                markeredgewidth=MARKER_EDGE_WIDTH,
                label="Unusually long protein",
            )
        )
        handles.append(
            Line2D(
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
        )
        fig.legend(
            handles=handles,
            loc="center",
            bbox_to_anchor=(0.5, 1 - CANDIDATE_LEGEND_HEIGHT / (2 * HEIGHTS[FIGURE])),
            ncol=3,
            frameon=False,
            columnspacing=2,
            handletextpad=0.4,
            labelspacing=0.8,
        )

    def points(ax, records, x, y, *, scale=1):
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
                    c=WORKED_LENGTH_COLOR if warning else colors[role],
                    # Lime needs a dark edge on parchment.
                    edgecolors=WORKED_LENGTH_COLOR
                    if warning
                    else (style["neutral_dark"] if role == "focal" else COLORS["White"]),
                    linewidths=MARKER_EDGE_WIDTH,
                    zorder=2 if role == "background" else 3,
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
    from matplotlib.patches import ConnectionPatch, Patch
    from matplotlib.transforms import Affine2D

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
            f"z = {member['screen_z'][m]:.1f}",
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
    ax.set(
        xlabel="Branch length (substitutions/site)",
        ylabel="",
        yticks=[],
    )
    lo, hi = ax.get_xlim()
    ax.set_xlim(lo, hi * 1.85)
    row_limits = (len(tree.get_terminals()) + 0.8, -4)
    ax.set_ylim(row_limits)
    ax.spines["left"].set_visible(False)
    tips = {tip.name: tip for tip in tree.get_terminals()}
    depths = tree.depths()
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
    points(
        ax,
        tip_symbols.values(),
        lambda r: depths[tips[r["accession"]]],
        lambda r: rows[r["accession"]],
    )
    screen_flag_rings(
        ax,
        flagged_tips,
        lambda r: depths[tips[r["accession"]]],
        lambda r: rows[r["accession"]],
    )
    for r in marked:
        acc = r["accession"]
        # Label leaders keep the accessions clear of the dotted architecture guides.
        offset = -8 if acc == focal else 8
        ax.annotate(
            acc,
            xy=(depths[tips[acc]], rows[acc]),
            xytext=(10, offset),
            textcoords="offset points",
            va="top" if offset < 0 else "bottom",
            color=style["hist_kept"],
            arrowprops={"arrowstyle": "-", "color": style["neutral_mid"], "lw": 0.6},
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
                edgecolors=style["neutral_dark"] if is_focal else "none",
                linewidth=0.8,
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
                edgecolor=style["neutral_dark"],
                linewidth=MARKER_EDGE_WIDTH,
                label=f"Focal domain ({case['domain']})",
            ),
            Patch(facecolor=style["neutral_mid"], label="Same domain in other proteins"),
            Patch(facecolor=style["neutral"], label="Other domains"),
        ],
        loc="upper left",
        ncol=2,
        frameon=False,
        handlelength=1.2,
        columnspacing=0.8,
        borderaxespad=0,
        labelspacing=0.2,
    )
    missing = rows.keys() - by_accession.keys()
    if missing:
        lengths = evidence[case["og"]]["domain_lengths"]
        aligned = np.array(list(lengths.values()), dtype=float)
        n_sd, pad = case["length_bounds"]["n_sd"], case["length_bounds"]["pad_aa"]
        short_limit = aligned.mean() - (n_sd * aligned.std(ddof=1) + pad)
        reason = (
            "assigned domains below the length cutoff"
            if all(lengths[name] < short_limit for name in missing)
            else "proteins outside the physicochemically scored set"
        )
        arch.text(
            0.01,
            -0.35,
            f"{len(missing)} blank rows · {reason}",
            transform=arch.get_yaxis_transform(),
            va="center",
        )
    for record in marked:
        accession = record["accession"]
        row = rows[accession]
        ax.add_artist(
            ConnectionPatch(
                xyA=(depths[tips[accession]], row),
                xyB=(1, row),
                coordsA=ax.transData,
                coordsB=arch.transData,
                arrowstyle="-",
                linestyle=(0, (1, 2.5)),
                linewidth=0.9,
                color=style["neutral_mid"],
                clip_on=False,
                zorder=1,
            )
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
    return files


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
    fills = (style["neutral"], "none")
    positions = (0, 1)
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
            widths=0.50,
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
                offsets = 0.11 * (np.arange(len(group)) - (len(group) - 1) / 2)
                marker_x.update(zip(group, position + 0.39 + offsets, strict=True))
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
            title=f"{PROFILE_LABELS[key]}\n{attribution[key]:.1%} SHAP share",
            ylabel=unit,
            xticks=positions,
            xticklabels=("Domain", "Whole protein"),
            xlabel=f"{len(both)} proteins with both values" if len(counts) > 1 else "",
            xlim=(-0.42, 1.59),
        )
        ax.margins(y=0.12)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
