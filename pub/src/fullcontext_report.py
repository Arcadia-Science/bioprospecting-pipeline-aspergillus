"""Run-wide domain/full-protein figure, provenance and the local audit panel."""

from __future__ import annotations
import base64
import html
import importlib.metadata
import json

import numpy as np
import pandas as pd
from asp_core.artifacts import sha256

from .fullcontext import PROPERTIES, analyze
from .plot_export import CONTEXT_TOP_ROW_EXTRA, HEIGHTS, figure_filename, figure_provenance, save
from .sources import write_json
from .style import BASE_DPI, COLORS, arcadia_style

FIGURE = "domain-full-overview"
LABELS = {"gravy_kyte_doolittle": "Hydrophobicity (GRAVY)", "isoelectric_point": "pI"}
CAPTION = (
    "A, fraction of each protein covered by its scored domain, across {n_members:,} members "
    "(exact-domain groups with ≥10 eligible members after excluding full-length warnings). "
    "B, within-group Spearman correlation between domain and full-protein values, by the "
    "group's median domain coverage; boxes span the 25th–75th percentiles of groups, whiskers "
    "the 5th–95th. C, of members in the top or bottom 10% of their group for a domain property, "
    "the percentage that remain in the same tail for the full protein, by member coverage; "
    "diamonds give retention among physicochemically flagged members already in the relevant "
    "domain tail, pooled over coverage. Gold identifies GRAVY and pink identifies pI in B–E. "
    "D–E, two "
    "quality-checked pairs: a large domain pI contrast that shrinks in the full proteins "
    "({pi_og}, {pi_identity:.1%} domain sequence identity), and near-identical domain "
    "hydrophobicity hiding a full-protein contrast carried by N-terminal sequence outside "
    "the domain ({gravy_og}, {gravy_identity:.1%} domain sequence identity). Solid and dashed "
    "lines identify the proteins in each pair. Pair identity is normalized by the shorter domain. "
    "Full-protein values are recalculated from the original NovelTree sequences. The cohort "
    "excludes domain slices that do not reproduce the saved values."
)


def bin_labels(stats):
    """Readable percent ranges; the final bin's upper edge includes complete coverage."""
    bins = [b["bin"].split("-") for b in stats["properties"][PROPERTIES[0]]["spearman_by_coverage"]]
    labels = [f"{100 * float(a):.0f}–{100 * float(b):.0f}" for a, b in bins]
    labels[0] = f"<{100 * float(bins[0][1]):.0f}"
    labels[-1] = f"≥{100 * float(bins[-1][0]):.0f}"
    return labels


def make_figure(root, stats, members, examples):
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-fullcontext-v1",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "font.size": 15,
            "axes.titlesize": 15,
            "axes.labelsize": 15,
            "xtick.labelsize": 14,
            "ytick.labelsize": 14,
            "legend.fontsize": 14,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    colors = {
        "gravy_kyte_doolittle": COLORS["Canary"],
        "isoelectric_point": style["property_alt"],
    }
    canvas_height = HEIGHTS[FIGURE]
    fig = plt.figure(figsize=(1000 / BASE_DPI, canvas_height / BASE_DPI))
    grid = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1], hspace=0.85, wspace=0.9)
    ax = fig.add_subplot(grid[0, :2])
    ax.hist(members.coverage, bins=np.linspace(0, 1, 21), color=style["nonoutlier"])
    median = float(np.median(members.coverage))
    ax.axvline(median, color=COLORS["Slate"], ls="--", lw=1)
    ax.text(median + 0.02, ax.get_ylim()[1] * 0.9, f"Median {median:.2f}")
    ax.set(
        xlabel="Domain length / full-protein length",
        ylabel="Member-domains",
    )
    ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:,.0f}"))
    labels = bin_labels(stats)
    ax = fig.add_subplot(grid[0, 2:])
    left, bottom, width, height = ax.get_position().bounds
    ax.set_position([left + 0.006, bottom, width - 0.006, height])
    for i, key in enumerate(PROPERTIES):
        bins = stats["properties"][key]["spearman_by_coverage"]
        for j, b in enumerate(bins):
            q = b["spearman"]
            if q["0.5"] is None:
                continue
            x = j + (i - 0.5) * 0.3
            ax.add_patch(
                plt.Rectangle(
                    (x - 0.12, q["0.25"]),
                    0.24,
                    q["0.75"] - q["0.25"],
                    color=colors[key],
                    lw=0,
                )
            )
            ax.plot([x, x], [q["0.05"], q["0.25"]], color=colors[key], lw=1)
            ax.plot([x, x], [q["0.75"], q["0.95"]], color=colors[key], lw=1)
            ax.plot([x - 0.12, x + 0.12], [q["0.5"]] * 2, color=COLORS["Black"], lw=1.2)
    ax.axhline(0, color=style["axis_zero"], lw=0.8)
    ax.set(
        xticks=range(len(labels)),
        xticklabels=labels,
        xlim=(-0.6, len(labels) - 0.4),
        ylim=(-0.5, 1.02),
        ylabel="Spearman rank correlation",
    )
    ax.set_xlabel("Group median domain coverage (%)", labelpad=4)
    legend_labels = LABELS | {"isoelectric_point": "pH at zero net charge (pI)"}
    ax.legend(
        handles=[
            Patch(facecolor=colors[key], edgecolor="none", label=legend_labels[key])
            for key in PROPERTIES
        ],
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.39),
        ncol=2,
        handlelength=1.15,
        columnspacing=1.45,
    )
    ax = fig.add_subplot(grid[1, :])
    for i, key in enumerate(PROPERTIES):
        tail = stats["properties"][key]["tail"]
        values = [
            100 * b["fraction"] if b["fraction"] is not None else np.nan
            for b in tail["by_member_coverage"]
        ]
        # Property colors match the legend under panel B.
        ax.plot(
            range(len(values)),
            values,
            marker="o",
            color=colors[key],
            label=LABELS[key],
        )
        if tail["flagged_fraction"] is None:
            continue
        ax.scatter(
            len(values) + 0.3 + 0.25 * i,
            100 * tail["flagged_fraction"],
            marker="D",
            s=60,
            color=colors[key],
        )
        ax.text(
            len(values) + 0.3 + 0.25 * i,
            100 * tail["flagged_fraction"] + 7,
            f"{100 * tail['flagged_fraction']:.0f}%",
            ha="center",
            va="bottom",
            fontsize=13,
        )
    ax.set(
        xticks=[*range(len(labels)), len(labels) + 0.42],
        xticklabels=[
            *labels,
            "Top or bottom 10% and\nphysicochemically flagged\n(all coverage bins)",
        ],
        xlim=(-0.6, len(labels) + 1),
        ylim=(0, 100),
    )
    ax.set_xlabel("Member domain coverage (%)", labelpad=4)
    ax.set_ylabel("Domain extremes still extreme\nin the full protein (%)", y=0.46)
    pi_pair, context = examples
    for col, (example, key, unit) in enumerate(
        [
            (pi_pair, "isoelectric_point", "Predicted pI (pH units)"),
            (context, "gravy_kyte_doolittle", "GRAVY"),
        ]
    ):
        ax = fig.add_subplot(grid[2, 2 * col : 2 * col + 2])
        # Each panel shows one property, so both proteins take that property's colour;
        # line style (solid / dashed) identifies the protein.
        for record, linestyle in zip(example["records"], ("-", "--"), strict=True):
            values = [record["values"][s][key] for s in ("domain", "full")]
            ax.plot(
                [0, 1],
                values,
                linestyle=linestyle,
                color=colors[key],
                label=record["accession"],
            )
            # Mark the measured values; the legend keeps plain line samples.
            ax.plot([0, 1], values, linestyle="none", marker="o", ms=7, color=colors[key])
            other = next(r for r in example["records"] if r is not record)
            for x, v in zip((0, 1), values, strict=True):
                partner = other["values"][("domain", "full")[x]][key]
                # Separate labels of near-equal endpoints without moving the lines.
                nudge = (
                    0.0
                    if abs(v - partner) > 0.04 * max(abs(v), 1)
                    else (0.02 if v >= partner else -0.02)
                )
                ax.text(
                    x + (-0.08 if x == 0 else 0.08),
                    v + nudge,
                    f"{v:.2f}",
                    ha="right" if x == 0 else "left",
                    va="center",
                    fontsize=13,
                )
        ax.set(
            xticks=[0, 1],
            xticklabels=["Domain", "Full protein"],
            xlim=(-0.45, 1.45),
            ylabel=unit,
        )
        ax.margins(y=0.25)
        ax.legend(
            frameon=False,
            loc="upper right" if col == 0 else "upper left",
            bbox_to_anchor=(0.95 if col == 0 else 0.06, 0.98),
            alignment="left",
            handlelength=2.3,
            borderaxespad=0,
            labelspacing=0.25,
        )
    fig.subplots_adjust(left=0.1, right=0.97, top=0.95, bottom=0.06)
    plot_height = canvas_height - CONTEXT_TOP_ROW_EXTRA
    # Inset the plots in the taller top row while preserving their native heights.
    for index, ax in enumerate(fig.axes):
        left, bottom, width, height = ax.get_position().bounds
        shift = CONTEXT_TOP_ROW_EXTRA - 12 if index < 2 else 0
        ax.set_position(
            [
                left,
                (bottom * plot_height + shift) / canvas_height,
                width,
                height * plot_height / canvas_height,
            ]
        )
    files = save(
        fig,
        root / "figures",
        FIGURE,
        description=(
            "Panels A and B show domain coverage and agreement between domain and full-protein "
            "ranks. Panel C shows how often domain members in the top or bottom 10% stay in the "
            "same category for the full protein. The diamonds show the subset also flagged by "
            "the physicochemical screen across all coverage bins. "
            "Panels D and E show paired examples."
        ),
    )
    plt.close(fig)
    return files


def build_fullcontext(root):
    stats, _, members, exports = analyze(root)
    return render_fullcontext(root, stats, exports, members=members)


def render_fullcontext(root, stats, exports, *, members=None):
    from .report import download, html_table

    pairs = json.loads((root / "stats/pairs.json").read_text())
    pi_pair = next(e for e in pairs["examples"] if e["role"] == "pi_contrast")
    context = json.loads((root / "stats/context.json").read_text())["example"]
    if members is not None:
        files = make_figure(root, stats, members, (pi_pair, context))
        style = figure_provenance()
        manifest = dict(
            schema_version=1,
            inputs={
                **stats["inputs"],
                "pairs_stats": sha256(root / "stats/pairs.json"),
                "context_stats": sha256(root / "stats/context.json"),
            },
            config_sha256=sha256(root / "config/fullcontext.json"),
            stats_sha256=sha256(root / "stats/fullcontext.json"),
            code={
                n: sha256(root / "src" / n)
                for n in (
                    "fullcontext.py",
                    "fullcontext_sources.py",
                    "fullcontext_report.py",
                    "cohort.py",
                    "cohort_sources.py",
                    "coverage_sources.py",
                    "outliers.py",
                    "sources.py",
                    "plot_export.py",
                    "style.py",
                )
            },
            exports={n: sha256(root / "exports" / n) for n in exports},
            environment={
                **style["environment"],
                **{n: importlib.metadata.version(n) for n in ("pandas", "scipy", "biopython")},
            },
            font_sha256=style["font_sha256"],
            shared_style_sha256=style["shared_style_sha256"],
            style_assets=style["style_assets"],
            figure_files={p.name: dict(sha256=sha256(p), bytes=p.stat().st_size) for p in files},
        )
        write_json(root / "manifests/fullcontext_figures.json", manifest)
    ex = stats["exclusions"]
    panel = '<section id="fullcontext"><h2>Run-wide domain and full-protein properties</h2>'
    panel += (
        "<p>For every exact-domain group in the run-wide comparison, full-protein GRAVY and pI "
        "were recalculated from the original NovelTree sequences with the pipeline's own "
        "cleaning rule and Biopython ProteinAnalysis. Each domain slice had to reproduce the "
        "saved domain value before its full-protein value was used. Members with full-length "
        "warnings (group mean ± [2 SD + 5 residues]) were excluded, and groups needed at least "
        f"{stats['rules']['minimum_members']} remaining members.</p>"
    )
    panel += html_table(
        ["Step", "Members"],
        [
            ["Run-wide eligible members", f"{ex['eligible_members']:,}"],
            ["Domain slice failed parity", f"{ex['domain_parity_failed']:,}"],
            ["Missing full sequence", f"{ex['missing_full_sequence']:,}"],
            ["Full-length warning", f"{ex['full_length_warning']:,}"],
            ["In groups that kept ≥10 members", f"{stats['analyzed']['members']:,}"],
        ],
    )
    panel += html_table(
        ["Property", "Groups", "Median ρ", "Groups with ρ < 0.5", "Tail retained", "Flagged tail"],
        [
            [
                LABELS[k],
                f"{p['evaluable_groups']:,}",
                f"{p['spearman']['0.5']:.2f}",
                f"{p['spearman_below_half']:,}",
                f"{p['tail']['retained']:,} / {p['tail']['members']:,}",
                f"{p['tail']['flagged_retained']:,} / {p['tail']['flagged_members']:,}",
            ]
            for k, p in stats["properties"].items()
        ],
    )
    svg = root / "figures" / figure_filename(FIGURE, "svg")
    encoded = base64.b64encode(svg.read_bytes()).decode()
    caption = CAPTION.format(
        n_members=stats["analyzed"]["members"],
        pi_og=pi_pair["og"],
        pi_identity=pi_pair["evidence"]["shorter_identity"],
        gravy_og=context["og"],
        gravy_identity=context["evidence"]["shorter_identity"],
    )
    panel += (
        f'<figure style="margin:24px 0"><img style="width:100%;height:auto" alt="{FIGURE}" '
        f'src="data:image/svg+xml;base64,{encoded}">'
        f"<figcaption>{html.escape(caption)}</figcaption></figure><p>"
    )
    for suffix, mime in [
        ("svg", "image/svg+xml"),
        ("pdf", "application/pdf"),
        ("png", "image/png"),
    ]:
        p = root / "figures" / figure_filename(FIGURE, suffix)
        panel += download(p.name, p.read_bytes(), mime, suffix.upper()) + " · "
    panel += "</p><p>"
    # The per-member table (~35 MB) stays a local file; embedding it would double the report.
    p = root / "exports" / exports[0]
    panel += download(exports[0], p.read_bytes(), "application/gzip", exports[0]) + " · "
    panel += f"per-member table: <code>pub/exports/{html.escape(exports[1])}</code> · "
    for name, directory in [
        ("fullcontext.json", "stats"),
        ("fullcontext_figures.json", "manifests"),
        ("fullcontext_sources.json", "manifests"),
    ]:
        p = root / directory / name
        panel += download(name, p.read_bytes(), "application/json", name) + " · "
    panel += "</p></section>"
    return {"figure_manifest_sha256": sha256(root / "manifests/fullcontext_figures.json")}, panel


def load_members(root):
    return pd.read_csv(root / "exports/fullcontext-members.csv.gz", float_precision="round_trip")
