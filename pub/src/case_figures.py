"""Arcadia worked-example figures; no manuscript or HTML publication."""

from __future__ import annotations
from copy import deepcopy

import numpy as np

from .noveltree_figures import save
from .style import arcadia_style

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


def marker_size(role, *, warning=False):
    area = HIGHLIGHT_AREA if role != "background" or warning else 24
    return area / MARKER_AREA[MARKERS[role]]


ROLES = {
    "focal": "Focal protein",
    "central": "Central comparator",
    "hydrophobicity_contrast": "Hydrophobicity comparator",
    "background": "Other scored members",
}


def midpoint_display_tree(saved_tree):
    """Root a display copy at the midpoint; leave the saved evidence untouched."""
    tree = deepcopy(saved_tree)
    tree.root_at_midpoint()
    tree.ladderize()
    return tree


def make_case_figures(directory, stats, datasets, evidence):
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
                label=v,
            )
            for k, v in ROLES.items()
        ]
        handles.append(
            Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                markersize=np.sqrt(marker_size("background", warning=True)),
                markerfacecolor=colors["background"],
                markeredgecolor=style["warning"],
                markeredgewidth=MARKER_EDGE_WIDTH,
                label="Quality warning" if worked else "Quality warning (see table)",
            )
        )
        if worked:
            fig.legend(
                handles=handles,
                loc="upper center",
                bbox_to_anchor=(0.5, 0.825),
                ncol=5,
                frameon=False,
                columnspacing=0.9,
                handletextpad=0.4,
            )
        else:
            fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False)

    def points(ax, records, x, y):
        for role in ("background", "central", "hydrophobicity_contrast", "focal"):
            for r in records:
                if r["comparison_role"] != role:
                    continue
                xx, yy = x(r), y(r)
                if xx is None or yy is None:
                    continue
                ax.scatter(
                    xx,
                    yy,
                    s=marker_size(role, warning=bool(r["quality_warnings"])),
                    marker=MARKERS[role],
                    c=colors[role],
                    # Lime needs a dark edge on parchment; warnings keep a yellow ring.
                    edgecolors=style["warning"]
                    if r["quality_warnings"]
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
    output += worked_example(directory, stats, datasets, evidence, style, colors, points, legend)
    return output


PROFILE = (
    ("gravy_kyte_doolittle", "Hydrophobicity (GRAVY)"),
    ("isoelectric_point", "Isoelectric point"),
    ("charge_at_pH_7", "Net charge at pH 7"),
    ("cys_fraction", "Cysteine fraction"),
    ("glyc_sequon_density", "N-glycosylation sequons"),
    ("instability_index", "Instability index"),
    ("confident_surface_gravy", "Surface hydrophobicity*"),
    ("confident_frac_charged_surface", "Charged surface fraction*"),
)


def worked_example(directory, stats, datasets, evidence, style, colors, points, legend):
    """One candidate traced from all three screens to construct-level properties."""
    import matplotlib.pyplot as plt
    from Bio import Phylo
    from matplotlib.patches import ConnectionPatch
    from scipy.stats import rankdata

    index = next(i for i, c in enumerate(stats["cases"]) if c["role"] == "agreement")
    case, data = stats["cases"][index], datasets[index]
    focal = case["selected"]["focal"]
    roles = {acc: ROLES[role] for role, acc in case["selected"].items()}
    records = sorted(data["records"], key=lambda r: r["accession"])
    member = next(m for m in case["members"] if m["accession"] == focal)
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
    low = fig.add_gridspec(
        1, 2, top=0.28, bottom=0.085, left=0.06, right=0.97, width_ratios=[0.78, 1], wspace=0.78
    )
    offsets = {r["accession"]: (k % 7 - 3) * 0.065 for k, r in enumerate(records)}
    for j, (m, label, title) in enumerate(
        [
            ("physchem", "IsolationForest anomaly score", "Physicochemical"),
            ("patristic", "Mean patristic distance", "Evolutionary"),
            ("structural", "Mean TM-score (lower = peripheral)", "Structural"),
        ]
    ):
        ax = fig.add_subplot(top[0, j])
        points(ax, records, lambda r, m=m: r["raw"][m], lambda r: offsets[r["accession"]])
        ax.set(
            yticks=[],
            ylim=(-0.4, 0.4),
            xlabel=label,
            title=f"{'ABC'[j]}  {title} (z = {member['screen_z'][m]:.1f})",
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
    ax.set(
        title=f"D  Domain tree and protein architecture ({len(tree.get_terminals())} members)",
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
        if r["accession"] in tips and (r["accession"] in roles or r["quality_warnings"])
    ]
    points(ax, marked, lambda r: depths[tips[r["accession"]]], lambda r: rows[r["accession"]])
    for r in marked:
        acc = r["accession"]
        warning = bool(r["quality_warnings"])
        label = roles.get(
            acc,
            "Full-length warning"
            if all("Full-length warning" in w for w in r["quality_warnings"])
            else "Quality warning",
        )
        # The warning and focal tips are adjacent; leader lines separate their labels
        # while symbols stay exactly at the corresponding tip coordinates.
        offset = 8 if warning else -8 if acc == focal else 0
        ax.annotate(
            f"{acc}\n{label}",
            xy=(depths[tips[acc]], rows[acc]),
            xytext=(10, offset),
            textcoords="offset points",
            va="bottom" if warning else "top" if acc == focal else "center",
            color=style["hist_kept"],
            arrowprops={"arrowstyle": "-", "color": style["neutral_mid"], "lw": 0.6},
        )
    arch = fig.add_subplot(tree_grid[1], sharey=ax)
    by_accession = {r["accession"]: r for r in records}
    # Architecture is plotted for the physicochemically scored cohort. Show domain
    # length warnings separately for tree tips outside that cohort.
    longest = max(len(by_accession[n]["sequence"]) for n in rows if n in by_accession)
    lengths = evidence[case["og"]]["domain_lengths"]
    aligned = np.array(list(lengths.values()), dtype=float)
    n_sd, pad = case["length_bounds"]["n_sd"], case["length_bounds"]["pad_aa"]
    spread = n_sd * aligned.std(ddof=1) + pad
    short_limit, long_limit = aligned.mean() - spread, aligned.mean() + spread
    for name, y in rows.items():
        if name not in by_accession:
            length = lengths[name]
            reason = (
                "short domain · no physicochemical score"
                if length < short_limit
                else "long domain · no physicochemical score"
                if length > long_limit
                else "outside physicochemical cohort"
            )
            arch.text(
                longest * 0.01,
                y,
                reason,
                va="center",
                fontsize=10,
                color=style["neutral_mid"],
                fontstyle="italic",
            )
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
    arch.set_title(f"{case['domain']} dark, other domains light", fontsize=13)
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
    pairs = evidence[case["og"]]["pairs"]
    involved = pairs.acc_a.eq(focal) | pairs.acc_b.eq(focal)
    ax = fig.add_subplot(low[0, 0])
    ax.scatter(
        pairs.loc[~involved, "shorter_identity"],
        pairs.loc[~involved, "tm_avg"],
        s=10,
        color=style["neutral"],
        alpha=0.8,
        linewidths=0,
        label="Other pairs",
    )
    ax.scatter(
        pairs.loc[involved, "shorter_identity"],
        pairs.loc[involved, "tm_avg"],
        s=marker_size("focal"),
        marker=MARKERS["focal"],
        color=colors["focal"],
        edgecolors=style["neutral_dark"],
        linewidths=MARKER_EDGE_WIDTH,
        label=f"Pairs with {focal}",
    )
    ax.set(
        xlim=(0, 1.02),
        ylim=(0, 1.02),
        xlabel="Domain sequence identity",
        ylabel="Pairwise TM-score",
        title=f"E  Focal pairs vs others ({len(pairs):,} pairs)",
    )
    ax.set_aspect("equal")
    ax.legend(frameon=False, loc="lower right", fontsize=12)
    ax = fig.add_subplot(low[0, 1])
    shown = []
    for key, label in PROFILE:
        both = [
            r
            for r in records
            if all(
                r["values"][s].get(key) is not None and np.isfinite(r["values"][s][key])
                for s in ("domain", "full")
            )
        ]
        if focal not in {r["accession"] for r in both} or len(both) < 3:
            continue
        position = [r["accession"] for r in both].index(focal)
        pct = {
            s: 100 * (rankdata([r["values"][s][key] for r in both])[position] - 1) / (len(both) - 1)
            for s in ("domain", "full")
        }
        shown.append((label, pct, len(both)))
    y = np.arange(len(shown))
    for i, (_, pct, _) in enumerate(shown):
        ax.plot([pct["domain"], pct["full"]], [i, i], color=style["grid_muted"], lw=2, zorder=1)
    ax.scatter(
        [p["full"] for _, p, _ in shown],
        y,
        facecolors="white",
        edgecolors=style["neutral_dark"],
        s=130,
        linewidths=1.5,
        zorder=2,
        label="Full protein",
    )
    ax.scatter(
        [p["domain"] for _, p, _ in shown],
        y,
        color=colors["focal"],
        edgecolors=style["neutral_dark"],
        linewidths=0.8,
        s=60,
        zorder=3,
        label="Domain",
    )
    for x in (10, 90):
        ax.axvline(x, color=style["axis_zero"], ls="--", lw=0.8)
    ax.set(
        yticks=y,
        yticklabels=[f"{label} (n={n})" for label, _, n in shown],
        xlim=(-3, 103),
        ylim=(len(shown) - 0.5, -0.5),
        xlabel="Percentile of the focal protein within its domain cohort",
        title="F  The focal protein is extreme for most properties at both levels",
    )
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2)
    files = save(fig, directory, FIGURES[5])
    plt.close(fig)
    return files
