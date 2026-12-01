"""Cohort denominators and effect sizes for domain/full-protein context changes."""

from __future__ import annotations
import base64
import importlib.metadata
import inspect
from pathlib import Path

import numpy as np
from asp_core.artifacts import sha256

from .case_sources import explorer_module
from .context_summary import PROPERTIES, analyze
from .noveltree_figures import save
from .plot_export import figure_provenance
from .sources import write_json
from .style import arcadia_style, contrast_text

FIGURE = "domain-full-cohort-summary"
LABELS = ("Sequence hydrophobicity (GRAVY)", "Predicted isoelectric point (pI)")


def make_figure(root, stats):
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib.colors import to_rgba

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-context-summary-v1",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "font.size": 15,
            "axes.titlesize": 15,
            "axes.labelsize": 15,
            "xtick.labelsize": 14.5,
            "ytick.labelsize": 14.5,
            "legend.fontsize": 15,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8), gridspec_kw={"width_ratios": [1.25, 1]})
    colors = [style["low"], style["bound_line"], style["high"]]
    labels = [
        f"{g['og']} / {g['domain']}\n{g['counts']['analyzed_pairs']:,} pairs"
        for g in stats["groups"]
    ]
    positions = np.arange(len(labels))
    for row, (key, label) in enumerate(zip(PROPERTIES, LABELS, strict=True)):
        groups = [g["properties"][key] for g in stats["groups"]]
        left = np.zeros(len(groups))
        ax = axes[row, 0]
        for category, color, name in zip(
            ("smaller", "tied", "larger"),
            colors,
            ("Smaller gap", "Numerical tie", "Larger gap"),
            strict=True,
        ):
            values = np.array([100 * (g["magnitude_fractions"][category] or 0) for g in groups])
            ax.barh(
                positions,
                values,
                left=left,
                height=0.56,
                color=color,
                label=name,
                hatch="//" if category == "tied" else None,
            )
            for y, x, width in zip(positions, left, values, strict=True):
                if width >= 8:
                    ax.text(
                        x + width / 2,
                        y,
                        f"{width:.0f}%",
                        va="center",
                        ha="center",
                        color=contrast_text(to_rgba(color)),
                        bbox=dict(facecolor=color, edgecolor="none", pad=0.4),
                    )
            left += values
        ax.set(
            yticks=positions,
            yticklabels=labels,
            xlim=(0, 100),
            xticks=[0, 25, 50, 75, 100],
            ylim=(-0.5, len(groups) - 0.5),
            xlabel="Pairs (%)",
            title=f"{'AC'[row]}  {label}: gap size",
        )
        ax.invert_yaxis()
        if row == 0:
            ax.legend(
                loc="upper left",
                bbox_to_anchor=(-0.02, -0.22),
                ncol=3,
                frameon=False,
                columnspacing=0.9,
                handlelength=1.3,
            )
        ax = axes[row, 1]
        ax.axvline(0, color=style["bound_line"], linestyle="--", linewidth=1)
        for y, g in enumerate(groups):
            d = g["change_in_absolute_difference"]
            if d["median"] is not None:
                ax.plot([d["p05"], d["p95"]], [y, y], color=style["nonoutlier"], linewidth=3)
                ax.plot(d["median"], y, "o", color=style["neutral_dark"], markersize=6)
        ax.set(
            yticks=positions,
            yticklabels=[],
            ylim=(-0.5, len(groups) - 0.5),
            xlabel="|Full-protein difference| − |Domain difference|",
            title=f"{'BD'[row]}  Raw change: median and 5th–95th percentiles",
        )
        ax.invert_yaxis()
        ax.margins(x=0.12)
    fig.text(
        0.5,
        0.015,
        "Each family is shown separately. Bars count related pairs; intervals describe the "
        "pair distribution,\nnot uncertainty. Negative raw change = smaller gap; "
        "positive = larger. No biological effect-size cutoff.",
        ha="center",
        fontsize=15,
    )
    fig.tight_layout(h_pad=4.5, w_pad=2.5, rect=(0, 0.08, 1, 1))
    files = save(fig, root / "figures", FIGURE)
    plt.close(fig)
    return files


def build_context_summary(root):
    stats, exports = analyze(root)
    return render_context_summary(root, stats, exports, redraw=True)


def render_context_summary(root, stats, exports, *, redraw=False):
    from .report import download, html_table

    if redraw:
        from aspergillus_bioutility.lib import domain_properties

        files = make_figure(root, stats)
        style = figure_provenance()
        manifest = dict(
            schema_version=1,
            inputs=stats["inputs"],
            config_sha256=sha256(root / "config/contextsummary.json"),
            stats_sha256=sha256(root / "stats/contextsummary.json"),
            code={
                p.name: sha256(p)
                for p in sorted((root / "src").glob("*.py"))
                if not p.name.startswith("repeated_taxa")
            },
            shared_code={
                m.__name__: sha256(Path(inspect.getfile(m)))
                for m in (explorer_module(), domain_properties)
            },
            environment={
                **style["environment"],
                **{n: importlib.metadata.version(n) for n in ("pandas", "scipy", "biopython")},
            },
            font_sha256=style["font_sha256"],
            shared_style_sha256=style["shared_style_sha256"],
            style_assets=style["style_assets"],
            figure_files={p.name: dict(sha256=sha256(p), bytes=p.stat().st_size) for p in files},
            exports={n: sha256(root / "exports" / n) for n in exports},
        )
        write_json(root / "manifests/contextsummary_figures.json", manifest)
    panel = '<section id="context-summary"><h2>How do the example families behave as a whole?</h2>'
    panel += (
        "<p>These three exact-domain cohorts were chosen for the preceding examples. Here every "
        "eligible observed pair enters, regardless of sequence/TM similarity or its earlier "
        "pair-pattern flag. Members retain the broad-screen eligibility rules; full-length "
        "warnings and missing properties exclude pairs. Both properties use the same pairs. "
        "These are selected-family summaries, not run-wide estimates. Full-model confidence "
        "was checked for the example endpoints, not every member summarized here.</p>"
    )
    encoded = base64.b64encode((root / "figures" / f"{FIGURE}.svg").read_bytes()).decode()
    caption = (
        "Each bar partitions all analyzed pairs within one family into smaller, numerically tied "
        "or larger absolute property gaps in full proteins than in domains. A gap is the absolute "
        "difference between two proteins, not a within-protein change. The right panels show the "
        "median change in that gap and its 5th–95th percentile interval; "
        "the outer 10% are not drawn. "
        "Intervals describe related pairs, not confidence intervals. GRAVY and pI have different "
        "units and independent horizontal scales. Numerical tolerance is 1e-9, not a biochemical "
        "equivalence threshold. Direction reversals are reported separately below."
    )
    panel += (
        f'<figure style="margin:24px 0"><img alt="{FIGURE}" style="width:100%;height:auto" '
        f'src="data:image/svg+xml;base64,{encoded}"><figcaption>{caption}'
        "</figcaption></figure><p>"
    )
    for suffix, mime in (
        ("svg", "image/svg+xml"),
        ("pdf", "application/pdf"),
        ("png", "image/png"),
    ):
        p = root / "figures" / f"{FIGURE}.{suffix}"
        panel += download(p.name, p.read_bytes(), mime, suffix.upper()) + " · "
    panel += "</p>"
    panel += html_table(
        [
            "Exact-domain cohort",
            "Broad eligible members",
            "Observed eligible pairs",
            "Length-warning pairs excluded",
            "Missing-property pairs excluded",
            "Analyzed pairs / represented members",
        ],
        [
            [
                g["og"] + " / " + g["domain"],
                g["counts"]["eligible_members"],
                g["counts"]["observed_eligible_pairs"],
                g["counts"]["pairs_excluded_length_warning"],
                g["counts"]["pairs_excluded_missing_property"],
                f"{g['counts']['analyzed_pairs']:,} / {g['counts']['represented_members']:,}",
            ]
            for g in stats["groups"]
        ],
    )
    panel += "<h3>Order reversals are a separate question</h3><p>A reversal means A &gt; B in one "
    panel += (
        "sequence context and A &lt; B in the other. It can occur while the gap grows or shrinks. "
    )
    panel += "The denominator excludes pairs tied within 1e-9 on either context. This describes "
    panel += "pair ordering; it does not require a large rank jump or a meaningful effect size.</p>"
    panel += html_table(
        [
            "Cohort",
            "Property",
            "Reversals / untied pairs",
            "Domain-only ties",
            "Full-only ties",
            "Tied on both",
        ],
        [
            [
                g["og"],
                label,
                f"{r['reversed']:,} / {r['comparable']:,}",
                r["domain_tie_only"],
                r["full_tie_only"],
                r["both_tied"],
            ]
            for g in stats["groups"]
            for key, label in zip(PROPERTIES, ("GRAVY", "pI"), strict=True)
            for r in [g["properties"][key]["order_counts"]]
        ],
    )
    panel += "<details><summary>Exact counts and pair availability</summary>"
    panel += html_table(
        ["Cohort", "Property", "Smaller gap", "Numerical tie", "Larger gap"],
        [
            [
                g["og"],
                label,
                *[
                    g["properties"][key]["magnitude_counts"][c]
                    for c in ("smaller", "tied", "larger")
                ],
            ]
            for g in stats["groups"]
            for key, label in zip(PROPERTIES, ("GRAVY", "pI"), strict=True)
        ],
    )
    panel += html_table(
        ["Cohort", "Possible eligible pairs", "Absent pairs", "Observed with missing similarity"],
        [
            [
                g["og"],
                *[
                    g["counts"][k]
                    for k in ("possible_pairs", "absent_pairs", "missing_similarity_pairs")
                ],
            ]
            for g in stats["groups"]
        ],
    )
    panel += "<p>Full-length bounds are inherited from the explorer's finite-score exact-domain "
    panel += (
        "cohort (mean ± two sample SD plus five residues); "
        "they are not recomputed after exclusions. "
    )
    panel += "Original full sequences and assigned slices reproduce saved sequence properties. "
    panel += (
        "Missing similarities are excluded before length warnings; warnings are excluded before "
    )
    panel += "property availability. Absent pairs are counted separately, never filled in. "
    panel += (
        "Normal lengths and matching sequences do not "
        "establish complete annotations.</p></details><p>"
    )
    for name, directory, mime in [(n, "exports", "application/gzip") for n in exports] + [
        ("contextsummary.json", "stats", "application/json"),
        ("contextsummary_figures.json", "manifests", "application/json"),
    ]:
        panel += download(name, (root / directory / name).read_bytes(), mime, name) + " · "
    return dict(
        figure_manifest_sha256=sha256(root / "manifests/contextsummary_figures.json")
    ), panel + "</p></section>"
