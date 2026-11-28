"""Arcadia worked-example figures; no manuscript or HTML publication."""

from __future__ import annotations

import numpy as np

from .noveltree_figures import save
from .style import arcadia_style

FIGURES = (
    "case-screen-context",
    "case-domain-full",
    "case-property-ranks",
    "case-domain-architecture",
    "case-tree-structure",
)
ROLES = {
    "focal": "Focal candidate",
    "central": "Central comparator",
    "hydrophobicity_contrast": "Hydrophobicity comparator",
    "background": "Other scored members",
}


def make_case_figures(directory, stats, datasets, evidence):
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-cases-v1",
            "svg.fonttype": "path",
            "pdf.fonttype": 42,
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    colors = {
        "focal": style["outlier_z"],
        "central": style["outlier_secondary"],
        "hydrophobicity_contrast": style["outlier_both"],
        "background": style["grid_muted"],
    }

    def legend(fig):
        handles = [
            Line2D([], [], marker="o", linestyle="", markersize=6, color=colors[k], label=v)
            for k, v in ROLES.items()
        ]
        handles.append(
            Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                markersize=6,
                markerfacecolor="white",
                markeredgecolor=style["qc_hist_b"],
                markeredgewidth=1.5,
                label="Quality warning (see table)",
            )
        )
        fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False)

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
                    s=32,
                    c=colors[role],
                    edgecolors=style["qc_hist_b"] if r["quality_warnings"] else "white",
                    linewidths=1.2,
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
    fig.subplots_adjust(hspace=0.65, bottom=0.10, wspace=0.3)
    legend(fig)
    output += save(fig, directory, FIGURES[0])
    plt.close(fig)
    fig, axes = plt.subplots(4, 3, figsize=(12, 15))
    for i, (case, d) in enumerate(zip(stats["cases"], datasets, strict=True)):
        for j, (key, label) in enumerate(
            [
                ("gravy_kyte_doolittle", "Sequence hydrophobicity (KD mean)"),
                ("surface_gravy", "Surface hydrophobicity (KD mean)"),
                ("isoelectric_point", "Isoelectric point (pH)"),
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
                title=f"{case['og']} / {case['domain']} · n={case['comparison'][key]['all']['n']}",
            )
            ax.set_aspect("equal", adjustable="box")
    fig.subplots_adjust(hspace=0.5, wspace=0.4, bottom=0.08)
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
        "case-ranks", [style["outlier_secondary"], "white", style["outlier_z"]]
    )
    im = ax.imshow(matrix, vmin=-1, vmax=1, cmap=cmap, aspect="auto")
    ax.set_yticks(range(len(keys)), [f["label"] for f in features])
    ax.set_xticks(
        range(8),
        [
            f"{c['og']}\n{c['role']}\n{s}"
            for c in stats["cases"]
            for s in ("All", "Quality checked")
        ],
        rotation=45,
        ha="right",
    )
    for i, k in enumerate(keys):
        for j, case in enumerate(stats["cases"]):
            for col, s in enumerate(("all", "quality_checked")):
                value = case["comparison"][k][s]
                label = "NA" if value["tau"] is None else f"{value['tau']:.2f}"
                ax.text(
                    j * 2 + col,
                    i,
                    f"{label}\n(n={value['n']})",
                    ha="center",
                    va="center",
                    fontsize=7,
                    color=style["hist_kept"],
                    bbox=dict(facecolor="white", edgecolor="none", alpha=0.75, pad=0.5),
                )
    ax.set_title(
        "Domain versus full protein: tail-weighted rank concordance\n"
        "Paired finite values; no p-values",
        pad=15,
    )
    fig.colorbar(im, ax=ax, label="Weighted tie-aware concordance", shrink=0.6, pad=0.03)
    fig.subplots_adjust(left=0.30, bottom=0.22, right=0.88)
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
                    edgecolors=style["qc_hist_b"] if r["quality_warnings"] else "white",
                    linewidth=1,
                )
        ax.set(
            yticks=range(3),
            yticklabels=[r["accession"] for r in rs],
            xlabel="Full-protein residue position (1-based)",
            title=f"{case['og']} · colored span = {case['domain']}",
            ylim=(2.5, -0.5),
            xlim=(0, max(len(r["sequence"]) for r in rs) * 1.03),
        )
    fig.subplots_adjust(left=0.16, hspace=0.85, bottom=0.12)
    legend(fig)
    output += save(fig, directory, FIGURES[3])
    plt.close(fig)
    # Native saved evidence: a domain gene tree and a full pairwise TM matrix.
    ec = next(c for c in stats["cases"] if c["role"] == "evolutionary")
    sc = next(c for c in stats["cases"] if c["role"] == "structural")
    tree = evidence[ec["og"]]["tree"]
    tree.ladderize()
    fig, axes = plt.subplots(1, 2, figsize=(16, 10), gridspec_kw={"width_ratios": [1.1, 1]})
    from Bio import Phylo

    selected = {acc: colors[role] for role, acc in ec["selected"].items()}
    Phylo.draw(
        tree,
        axes=axes[0],
        do_show=False,
        label_func=lambda n: n.name if n.is_terminal() else None,
        label_colors=lambda name: selected.get(name, style["hist_kept"]),
        show_confidence=False,
    )
    axes[0].set(
        title=f"{ec['og']} / {ec['domain']} · saved domain tree",
        xlabel="Branch length (substitutions/site)",
        ylabel="",
    )
    pairs = evidence[sc["og"]]["pairs"]
    accessions = sorted(set(pairs.acc_a) | set(pairs.acc_b))
    idx = {a: i for i, a in enumerate(accessions)}
    values = np.full((len(idx), len(idx)), np.nan)
    np.fill_diagonal(values, 1)
    for r in pairs.itertuples():
        values[idx[r.acc_a], idx[r.acc_b]] = values[idx[r.acc_b], idx[r.acc_a]] = r.tm_avg
    ax = axes[1]
    im = ax.imshow(values, vmin=0, vmax=1, cmap=style["perip_cmap"])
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
            f"{len(accessions)} members; blank = no pair"
        ),
    )
    for label in [*ax.get_xticklabels(), *ax.get_yticklabels()]:
        label.set_color(selected[label.get_text()])
    ax.tick_params(axis="x", labelrotation=60)
    fig.colorbar(im, ax=ax, shrink=0.5, label="Pairwise TM-score")
    fig.subplots_adjust(left=0.05, right=0.96, wspace=0.45, bottom=0.16)
    # This panel uses colored tip/axis labels; no point-quality symbols are displayed.
    fig.legend(
        handles=[
            Line2D([], [], color=colors[k], lw=3, label=ROLES[k])
            for k in ("focal", "central", "hydrophobicity_contrast")
        ],
        loc="lower center",
        ncol=3,
        frameon=False,
    )
    output += save(fig, directory, FIGURES[4])
    plt.close(fig)
    return output
