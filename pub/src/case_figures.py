"""Arcadia worked-example figures; no manuscript or HTML publication."""

from __future__ import annotations
from copy import deepcopy
from functools import partial

import numpy as np
from asp_core.features import PHYS_FEATURE_KEYS, PHYS_FEATURE_LABELS
from asp_core.thresholds import DRIVER_ATTR_SHARE_THRESHOLD

from .noveltree_figures import save
from .style import COLORS, arcadia_style

FIGURES = (
    "case-screen-context",
    "case-domain-full",
    "case-property-ranks",
    "case-domain-architecture",
    "case-tree-structure",
    "case-worked-example",
)
MARKERS = {"focal": "s", "central": "^", "hydrophobicity_contrast": "D", "background": "o"}
# Scatter's s is a scale factor, not the visible area: triangles and circles
# occupy less of their marker box than squares/diamonds. Normalize the shapes
# to equal filled area, and share the same edge width in plots and keys.
HIGHLIGHT_AREA = 36
MARKER_AREA = {"s": 1.0, "^": 0.5, "D": 1.0, "o": np.pi / 4}
MARKER_EDGE_WIDTH = 0.8
FLAG_RING_SIZE = 100
FLAG_RING_WIDTH = 1.1
WORKED_LENGTH_COLOR = COLORS["Redwood"]


def marker_size(role, *, warning=False):
    area = HIGHLIGHT_AREA if role != "background" or warning else 24
    return area / MARKER_AREA[MARKERS[role]]


def screen_flag_rings(ax, records, x, y):
    ax.scatter(
        [x(r) for r in records],
        [y(r) for r in records],
        s=FLAG_RING_SIZE,
        marker="o",
        facecolors="none",
        edgecolors=COLORS["Lapis"],
        linewidths=FLAG_RING_WIDTH,
        zorder=4,
    )


ROLES = {
    "focal": "Focal protein",
    "central": "Central comparator",
    "hydrophobicity_contrast": "Hydrophobicity comparator",
    "background": "Other scored members",
}
WORKED_ROLES = {
    "focal": ROLES["focal"],
    "central": "Typical across screens",
    "background": ROLES["background"],
}


def midpoint_display_tree(saved_tree):
    """Root a display copy at the midpoint; leave the saved evidence untouched."""
    tree = deepcopy(saved_tree)
    tree.root_at_midpoint()
    tree.ladderize()
    return tree


def make_case_figures(directory, stats, datasets, evidence, *, attribution):
    # JSON snapshots sort keys. Keep the figure's focal/central/contrast order explicit.
    stats = {
        **stats,
        "cases": [
            {
                **case,
                "selected": {
                    role: case["selected"][role] for role in ROLES if role in case["selected"]
                },
            }
            for case in stats["cases"]
        ],
    }
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-cases-v1",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "font.size": 15,
            "axes.titlesize": 15,
            "axes.labelsize": 15,
            "xtick.labelsize": 14.5,
            "ytick.labelsize": 14.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    colors = {
        "focal": style["focal"],
        "central": style["neutral_mid"],
        "hydrophobicity_contrast": style["neutral_mid"],
        "background": style["neutral"],
    }

    def legend(fig, *, worked=False):
        role_labels = WORKED_ROLES if worked else ROLES
        handles = [
            Line2D(
                [],
                [],
                marker=MARKERS[k],
                linestyle="",
                markersize=np.sqrt(marker_size(k)),
                markerfacecolor=colors[k],
                markeredgecolor=style["neutral_dark"] if k == "focal" else "white",
                markeredgewidth=MARKER_EDGE_WIDTH,
                label=label,
            )
            for k, label in role_labels.items()
        ]
        handles.append(
            Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                markersize=np.sqrt(marker_size("background", warning=True)),
                markerfacecolor=WORKED_LENGTH_COLOR if worked else colors["background"],
                markeredgecolor=WORKED_LENGTH_COLOR if worked else style["warning"],
                markeredgewidth=MARKER_EDGE_WIDTH,
                label="Unusually long protein" if worked else "Quality warning (see table)",
            )
        )
        if worked:
            handles.append(
                Line2D(
                    [],
                    [],
                    marker="o",
                    linestyle="",
                    markersize=np.sqrt(FLAG_RING_SIZE),
                    markerfacecolor="none",
                    markeredgecolor=COLORS["Lapis"],
                    markeredgewidth=FLAG_RING_WIDTH,
                    label="Other flagged protein",
                )
            )
            fig.legend(
                handles=handles,
                loc="upper center",
                bbox_to_anchor=(0.5, 0.824),
                ncol=5,
                frameon=False,
                columnspacing=0.9,
                handletextpad=0.4,
            )
        else:
            fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False)

    def points(ax, records, x, y, *, scale=1, warning_color=None):
        for role in ("background", "central", "hydrophobicity_contrast", "focal"):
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
                    c=warning_color if warning and warning_color else colors[role],
                    # Lime needs a dark edge on parchment.
                    edgecolors=(warning_color or style["warning"])
                    if warning
                    else (style["neutral_dark"] if role == "focal" else "white"),
                    linewidths=MARKER_EDGE_WIDTH,
                    zorder=2 if role == "background" else 3,
                )

    output = []
    fig, axes = plt.subplots(4, 3, figsize=(13, 11))
    for i, (case, d) in enumerate(zip(stats["cases"], datasets, strict=True)):
        for j, (m, label) in enumerate(
            [
                ("physchem", "IsolationForest anomaly score"),
                ("patristic", "Mean patristic distance"),
                ("structural", "Mean TM-score (lower is peripheral)"),
            ]
        ):
            ax = axes[i, j]
            ordered = sorted(d["records"], key=lambda r: r["accession"])
            # Deterministic vertical offsets distinguish equal values; no statistical meaning.
            offsets = {r["accession"]: (k % 7 - 3) * 0.065 for k, r in enumerate(ordered)}
            points(
                ax,
                ordered,
                lambda r, m=m: r["raw"][m],
                lambda r, offsets=offsets: offsets[r["accession"]],
            )
            ax.set(
                yticks=[],
                ylim=(-0.4, 0.4),
                xlabel=label,
                title=f"{case['role'].capitalize()} · {case['og']} / {case['domain']}"
                if j == 0
                else f"{sum(r['raw'][m] is not None for r in ordered)} finite values",
            )
    fig.subplots_adjust(hspace=0.8, bottom=0.16, top=0.95, wspace=0.3)
    legend(fig)
    output += save(fig, directory, FIGURES[0])
    plt.close(fig)
    fig, axes = plt.subplots(4, 3, figsize=(12, 15))
    for i, (case, d) in enumerate(zip(stats["cases"], datasets, strict=True)):
        for j, (key, label) in enumerate(
            [
                ("gravy_kyte_doolittle", "GRAVY (KD mean)"),
                ("surface_gravy", "Surface GRAVY (KD mean)"),
                ("isoelectric_point", "Predicted pI (pH)"),
            ]
        ):
            ax = axes[i, j]
            records = d["records"]
            vals = [
                r["values"][s][key]
                for r in records
                for s in ("domain", "full")
                if r["values"][s][key] is not None
            ]
            lo, hi = min(vals), max(vals)
            pad = max((hi - lo) * 0.07, 0.05)
            lo -= pad
            hi += pad
            ax.plot([lo, hi], [lo, hi], color=style["axis_zero"], lw=1, ls="--")
            points(
                ax,
                records,
                lambda r, key=key: r["values"]["domain"][key],
                lambda r, key=key: r["values"]["full"][key],
            )
            ax.set(
                xlim=(lo, hi),
                ylim=(lo, hi),
                xlabel="Domain · " + label,
                ylabel="Full protein",
                title=f"{case['og']} / {case['domain']}\nn={case['comparison'][key]['all']['n']}",
            )
            ax.set_aspect("equal", adjustable="box")
    fig.subplots_adjust(hspace=0.76, wspace=0.45, bottom=0.16, top=0.94)
    legend(fig)
    output += save(fig, directory, FIGURES[1])
    plt.close(fig)
    features = datasets[0]["features"]
    keys = [f["key"] for f in features]
    matrix = np.array(
        [
            [
                case["comparison"][k][s]["tau"]
                if case["comparison"][k][s]["tau"] is not None
                else np.nan
                for case in stats["cases"]
                for s in ("all", "quality_checked")
            ]
            for k in keys
        ]
    )
    fig, ax = plt.subplots(figsize=(13, 12))
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list(
        "case-ranks", [style["low"], style["bar_bg"], style["high"]]
    )
    im = ax.imshow(matrix, vmin=-1, vmax=1, cmap=cmap, aspect="auto")
    ax.set_yticks(range(len(keys)), [f["label"] for f in features])
    ax.set_xticks(
        range(8),
        [f"{c['og']}\n{s}" for c in stats["cases"] for s in ("All", "Quality checked")],
        rotation=60,
        ha="right",
    )
    for i, k in enumerate(keys):
        for j, case in enumerate(stats["cases"]):
            for col, s in enumerate(("all", "quality_checked")):
                value = case["comparison"][k][s]
                label = "—" if value["tau"] is None else f"{value['tau']:.2f}"
                ax.text(
                    j * 2 + col,
                    i - 0.20,
                    label,
                    ha="center",
                    va="center",
                    fontsize=15,
                    color=style["hist_kept"],
                    bbox=dict(facecolor="white", edgecolor="none", alpha=1, pad=0.5),
                )
                ax.text(
                    j * 2 + col,
                    i + 0.22,
                    f"n={value['n']}",
                    ha="center",
                    va="center",
                    color=style["hist_kept"],
                    bbox=dict(facecolor="white", edgecolor="none", alpha=1, pad=0.3),
                )
    ax.set_title(
        "Domain versus full protein: tail-weighted rank concordance\n"
        "Paired finite values (n); no p-values; — = not evaluable",
        pad=15,
    )
    fig.colorbar(im, ax=ax, label="Weighted tie-aware concordance", shrink=0.6, pad=0.03)
    fig.subplots_adjust(left=0.29, bottom=0.20, right=0.92, top=0.88)
    output += save(fig, directory, FIGURES[2])
    plt.close(fig)
    fig, axes = plt.subplots(4, 1, figsize=(12, 9))
    for ax, case, d in zip(axes, stats["cases"], datasets, strict=True):
        rs = [
            next(r for r in d["records"] if r["accession"] == acc)
            for acc in case["selected"].values()
        ]
        for y, r in enumerate(rs):
            ax.plot(
                [1, len(r["sequence"])],
                [y, y],
                lw=3,
                color=style["grid_muted"],
                solid_capstyle="butt",
                zorder=0,
            )
            for a in r["architecture"]:
                focal = a["domain_label"] == case["domain"]
                ax.broken_barh(
                    [(int(a["start"]), int(a["end"]) - int(a["start"]) + 1)],
                    (y - 0.17, 0.34),
                    facecolors=colors[r["comparison_role"]] if focal else style["bar_bg"],
                    edgecolors=style["warning"]
                    if r["quality_warnings"]
                    else (
                        style["neutral_dark"]
                        if focal and r["comparison_role"] == "focal"
                        else "white"
                    ),
                    linewidth=1.5,
                )
        ax.set(
            yticks=range(3),
            yticklabels=[r["accession"] + "\n" + ROLES[r["comparison_role"]] for r in rs],
            xlabel="Full-protein residue position (1-based)",
            title=f"{case['og']} · colored span = {case['domain']}",
            ylim=(2.5, -0.5),
            xlim=(0, max(len(r["sequence"]) for r in rs) * 1.03),
        )
    fig.subplots_adjust(left=0.29, hspace=0.85, bottom=0.14)
    from matplotlib.patches import Patch

    fig.legend(
        handles=[
            Patch(
                facecolor=style["bar_bg"],
                edgecolor=style["bar_edge"],
                label="Other assigned domains",
            ),
            Patch(
                facecolor="none",
                edgecolor=style["warning"],
                label="Quality warning (yellow outline)",
            ),
        ],
        loc="lower center",
        ncol=2,
        frameon=False,
    )
    output += save(fig, directory, FIGURES[3])
    plt.close(fig)
    # Native saved evidence: a domain gene tree and a full pairwise TM matrix.
    ec = next(c for c in stats["cases"] if c["role"] == "evolutionary")
    sc = next(c for c in stats["cases"] if c["role"] == "structural")
    tree = midpoint_display_tree(evidence[ec["og"]]["tree"])
    fig, axes = plt.subplots(1, 2, figsize=(16, 10), gridspec_kw={"width_ratios": [1.2, 1]})
    from Bio import Phylo

    selected = {acc: colors[role] for role, acc in ec["selected"].items()}
    tags = {
        acc: {"focal": "F", "central": "C", "hydrophobicity_contrast": "H"}[role]
        for role, acc in ec["selected"].items()
    }
    Phylo.draw(
        tree,
        axes=axes[0],
        do_show=False,
        label_func=lambda n: (n.name + (" [" + tags[n.name] + "]" if n.name in tags else ""))
        if n.is_terminal()
        else None,
        label_colors=lambda name: style["hist_kept"],
        show_confidence=False,
    )
    axes[0].set(
        title=f"{ec['og']} / {ec['domain']} · midpoint-rooted domain tree",
        xlabel="Branch length (substitutions/site)",
        ylabel="",
    )
    lo, hi = axes[0].get_xlim()
    axes[0].set_xlim(lo, hi * 1.4)
    pairs = evidence[sc["og"]]["pairs"]
    accessions = sorted(set(pairs.acc_a) | set(pairs.acc_b))
    idx = {a: i for i, a in enumerate(accessions)}
    values = np.full((len(idx), len(idx)), np.nan)
    np.fill_diagonal(values, 1)
    for r in pairs.itertuples():
        values[idx[r.acc_a], idx[r.acc_b]] = values[idx[r.acc_b], idx[r.acc_a]] = r.tm_avg
    ax = axes[1]
    tm_cmap = style["count_cmap"].copy()
    tm_cmap.set_bad(style["bar_bg"])
    im = ax.imshow(values, vmin=0, vmax=1, cmap=tm_cmap)
    missing_y, missing_x = np.where(~np.isfinite(values))
    ax.scatter(missing_x, missing_y, marker="x", s=9, linewidths=0.5, color=style["hist_kept"])

    selected = {acc: colors[role] for role, acc in sc["selected"].items()}
    ticks = [idx[a] for a in selected if a in idx]
    names = [a for a in selected if a in idx]
    ax.set(
        xticks=ticks,
        xticklabels=names,
        yticks=ticks,
        yticklabels=names,
        title=(
            f"{sc['og']} / {sc['domain']}\n"
            "Saved mean of two length-normalized TM-scores\n"
            f"{len(accessions)} members; × = not evaluable"
        ),
    )
    for label in [*ax.get_xticklabels(), *ax.get_yticklabels()]:
        label.set_color(style["hist_kept"])
    role_tags = {
        acc: {"focal": "F", "central": "C", "hydrophobicity_contrast": "H"}[role]
        for role, acc in sc["selected"].items()
    }
    ax.set_xticks(ticks, [a + " [" + role_tags[a] + "]" for a in names])
    ax.set_yticks(ticks, [a + " [" + role_tags[a] + "]" for a in names])
    ax.tick_params(axis="x", labelrotation=60)
    fig.colorbar(im, ax=ax, shrink=0.5, label="Pairwise TM-score")
    fig.subplots_adjust(left=0.05, right=0.96, wspace=0.45, bottom=0.16)
    fig.text(
        0.5,
        0.025,
        "F: focal candidate · C: central comparator · H: hydrophobicity comparator",
        ha="center",
    )
    output += save(fig, directory, FIGURES[4])
    plt.close(fig)
    output += worked_example(
        directory,
        stats,
        datasets,
        evidence,
        style,
        colors,
        partial(points, warning_color=WORKED_LENGTH_COLOR),
        legend,
        attribution,
    )
    return output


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
    top = fig.add_gridspec(
        2,
        3,
        height_ratios=[0.45, 1.6],
        top=0.97,
        bottom=0.36,
        left=0.06,
        right=0.97,
        hspace=0.42,
        wspace=0.35,
    )
    low = fig.add_gridspec(1, 1, top=0.293, bottom=0.076, left=0.085, right=0.97)
    offsets = {r["accession"]: (k % 7 - 3) * 0.065 for k, r in enumerate(records)}
    for j, (m, label, heading) in enumerate(
        [
            ("physchem", "Isolation Forest anomaly score", "Physicochemical"),
            ("patristic", "Mean patristic distance", "Gene tree distance"),
            ("structural", "Mean TM-score", "Structure"),
        ]
    ):
        ax = fig.add_subplot(top[0, j])
        ax._publication_panel_letter = "ABC"[j]
        flagged = [r for r in records if r["accession"] != focal and r["screen_flags"][m]]
        panel_offsets = dict(offsets)
        if len(flagged) > 1:
            panel_offsets.update(
                (r["accession"], y)
                for r, y in zip(flagged, np.linspace(-0.28, 0.28, len(flagged)), strict=True)
            )
        points(
            ax,
            records,
            lambda r, m=m: r["raw"][m],
            lambda r, positions=panel_offsets: positions[r["accession"]],
        )
        screen_flag_rings(
            ax,
            flagged,
            lambda r, m=m: r["raw"][m],
            lambda r, positions=panel_offsets: positions[r["accession"]],
        )
        ax.set(
            yticks=[],
            ylim=(-0.4, 0.4),
            xlabel=label,
            title=heading,
        )
        ax.annotate(
            f"z = {member['screen_z'][m]:.1f}",
            xy=(focal_record["raw"][m], offsets[focal]),
            xytext=(0, 8),
            textcoords="offset points",
            ha="center",
            va="bottom",
        )
        ax.spines["left"].set_visible(False)
    legend(fig, worked=True)
    tree = midpoint_display_tree(evidence[case["og"]]["tree"])
    # The tree and each tip's full-protein architecture share rows.
    tree_grid = top[1, :].subgridspec(1, 2, width_ratios=[1.15, 1], wspace=0.04)
    ax = fig.add_subplot(tree_grid[0])
    Phylo.draw(
        tree,
        axes=ax,
        do_show=False,
        label_func=lambda n: None,
        label_colors=lambda name: style["hist_kept"],
        show_confidence=False,
    )
    ax._publication_panel_letter = "D"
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
        r
        for r in records
        if r["accession"] != focal and r["accession"] in tips and any(r["screen_flags"].values())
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
    files = save(fig, directory, FIGURES[5])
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
        ax._publication_panel_letter = "E"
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
        if j == 0:
            ax._publication_panel_letter = "E"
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
                offsets = 0.09 * (np.arange(len(group)) - (len(group) - 1) / 2)
                marker_x.update(zip(group, position + 0.39 + offsets, strict=True))
            points(
                ax,
                selected,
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
