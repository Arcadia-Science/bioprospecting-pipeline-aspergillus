"""Standalone figures and a local report panel for the repeated-taxa audit."""

from __future__ import annotations
import base64
import html
import inspect

from asp_core.artifacts import sha256
from aspergillus_bioutility.lib import peripherality_common, structural_peripherality

from .plot_export import figure_provenance, save
from .repeated_taxa import PROPERTIES, analyze
from .sources import write_json
from .style import arcadia_style

FIGURES = ("repeated-taxa-agreement", "repeated-taxa-sampling")
DISPLAY = {
    "domain_gravy_kyte_doolittle": "Domain hydropathy",
    "domain_isoelectric_point": "Domain pI",
    "full_gravy_kyte_doolittle": "Full-protein hydropathy",
    "full_isoelectric_point": "Full-protein pI",
}


def captions(stats):
    sections = ", ".join(map(html.escape, stats["agreement"]["strata_by_section"]))
    return (
        "Rows show the assemblies used out of those sampled, distinct proteins, within-species "
        "pairs and matched domain groups for each species. "
        f"In A, matched pairs come from taxonomic section <i>{sections}</i>. The plot compares "
        "the median absolute difference between members of the focal species with the "
        "difference between the focal species and other species in the same exact domain groups. "
        "In B, the range is the maximum minus minimum property value within each group. "
        "The reference includes all eligible group members across sections. "
        "Points show medians of the group-level values.",
        "A, median absolute property differences within species and across species in "
        f"section <i>{sections}</i>. Points are medians of matched group-level medians. "
        "B, family coverage and structural flag changes after keeping one assembly per "
        "species or randomly removing the same number of assemblies per section. "
        "Dots mark trial medians and lines span the minimum to maximum. The structural "
        "pilot includes domains scored both before and after each trial.",
    )


def draw_agreement(fig, stats, style):
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    agreement = stats["agreement"]
    species = sorted(agreement["by_taxon"].items())
    samples = stats["taxonomy"]["repeated_taxa"]
    within_color, reference_color = style["neutral_dark"], style["neutral_mid"]
    separators = range(3, 3 * len(species), 3)
    y_limits = (3 * len(species), 0)
    top, bottom = 0.79, 0.13

    sample_ax = fig.add_axes([0.032, bottom, 0.29, top - bottom])
    sample_ax.set(xlim=(0, 1), ylim=y_limits)
    sample_ax.set_axis_off()
    sample_ax.set_title("Within-species sample", loc="left", weight="semibold")
    for i, (name, row) in enumerate(species):
        y = 3 * i
        sample_ax.text(
            0,
            y + 0.55,
            name.replace("Aspergillus ", "A. ", 1),
            fontstyle="italic",
            weight="semibold",
            va="center",
        )
        sample_ax.text(
            0,
            y + 1.45,
            f'{row["within_assemblies"]}/{samples[name]} assemblies · '
            f'{row["within_proteins"]:,} proteins',
            va="center",
        )
        sample_ax.text(
            0,
            y + 2.35,
            f'{row["within_pairs"]:,} pairs · {row["strata"]:,} groups',
            va="center",
        )
        sample_ax.text(1, y + 0.9, "Domain", ha="right", va="center")
        sample_ax.text(1, y + 2.1, "Full protein", ha="right", va="center")

    comparisons = (
        (
            "A",
            0.345,
            "Median pairwise difference",
            "Reference: other species in the same section",
            "within_medians",
            "anchored_between_medians",
        ),
        (
            "B",
            0.675,
            "Median property range (max − min)",
            "Reference: all eligible group members",
            "within_ranges",
            "whole_group_ranges",
        ),
    )
    plot_axes = [sample_ax]
    for letter, left, heading, reference, within_key, reference_key in comparisons:
        fig.text(left, 0.923, letter, fontsize=38)
        fig.text(left + 0.038, 0.923, heading, weight="semibold")
        fig.text(left, 0.874, reference)
        for col, (domain_prop, full_prop, label) in enumerate(
            zip(
                PROPERTIES[:2],
                PROPERTIES[2:],
                ("Hydropathy (GRAVY)", "Isoelectric point (pI)"),
                strict=True,
            )
        ):
            ax = fig.add_axes([left + 0.16 * col, bottom, 0.131, top - bottom])
            plot_axes.append(ax)
            points = [
                (3 * i + offset, row[within_key][prop], row[reference_key][prop])
                for i, (_, row) in enumerate(species)
                for offset, prop in ((0.9, domain_prop), (2.1, full_prop))
            ]
            x_max = max((max(a, b) for _, a, b in points), default=0)
            ax.set(
                title=label,
                xlim=(0, 1.16 * x_max if x_max else 1),
                ylim=y_limits,
                yticks=[],
            )
            ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
            ax.xaxis.set_major_formatter("{x:g}")
            ax.spines["left"].set_visible(False)
            for y, within, compare in points:
                ax.plot([within, compare], [y, y], color=reference_color, ls=":", lw=1.4)
                ax.plot(
                    compare, y, marker="s", ms=6, mfc="white", color=reference_color, clip_on=False
                )
                ax.plot(within, y, marker="o", ms=6, color=within_color, clip_on=False)

    for ax in plot_axes:
        for y in separators:
            ax.axhline(y, color=style["grid_muted"], alpha=0.65, lw=0.7, zorder=0)

    fig.legend(
        handles=[
            Line2D(
                [], [], marker="o", color=within_color, linestyle="none", label="Within species"
            ),
            Line2D(
                [],
                [],
                marker="s",
                mfc="white",
                color=reference_color,
                linestyle="none",
                label="Reference (see panel headings)",
            ),
        ],
        loc="lower left",
        bbox_to_anchor=(0.027, 0.025),
        ncol=2,
        frameon=False,
    )


def draw_sampling(fig, stats, style):
    from matplotlib.lines import Line2D

    agreement = stats["agreement"]["properties"]
    baseline = stats["coverage"]["resolved_baseline"]
    coverage = stats["coverage"]["one_per_species"]
    start = baseline["proteomes"]["min"]
    kept = coverage["proteomes"]["min"]
    pilot = stats["structural_pilot"]
    ink, light = style["neutral_dark"], style["neutral_mid"]

    for x, letter, title, subtitle in (
        (0.04, "A", "Median property differences", "Within and between species in section Nigri"),
        (
            0.54,
            "B",
            "Effect of keeping one assembly per species",
            f"Both designs retain {kept} of {start} assemblies",
        ),
    ):
        fig.text(x, 0.965, letter, fontsize=38, va="top")
        fig.text(x + 0.042, 0.925, title, weight="semibold")
        fig.text(x + 0.042, 0.864, subtitle)
    fig.text(0.082, 0.816, f"{stats['agreement']['counts']['strata']:,} matched domain groups")
    fig.text(0.582, 0.816, "Random removals match the number removed per section")

    for bottom, key, title, ticks in (
        (0.58, "gravy_kyte_doolittle", "Hydropathy (GRAVY)", (0, 0.02, 0.04)),
        (0.22, "isoelectric_point", "Isoelectric point (pI)", (0, 0.1, 0.2)),
    ):
        ax = fig.add_axes([0.14, bottom, 0.35, 0.165])
        ax.set(
            xlim=(0, 1.17 * ticks[-1]),
            xticks=ticks,
            ylim=(-0.5, 1.6),
            yticks=[1, 0],
            yticklabels=["Domain", "Full protein"],
        )
        ax.set_title(title, loc="left")
        ax.xaxis.set_major_formatter("{x:g}")
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        for y, scale in ((1, "domain"), (0, "full")):
            row = agreement[f"{scale}_{key}"]
            within = row["within_stratum_median"]["0.5"]
            between = row["between_stratum_median"]["0.5"]
            ax.plot([within, between], [y, y], color=light, lw=1.5)
            ax.plot(within, y, marker="o", color=ink, clip_on=False)
            ax.plot(between, y, marker="s", mfc="white", color=ink, clip_on=False)
            for value in (within, between):
                ax.annotate(
                    f"{value:.3f}",
                    (value, y),
                    xytext=(0, 6),
                    textcoords="offset points",
                    ha="center",
                    fontsize=12,
                )
    fig.legend(
        handles=[
            Line2D([], [], marker="o", color=ink, linestyle="none", label="Within species"),
            Line2D(
                [],
                [],
                marker="s",
                mfc="white",
                color=ink,
                linestyle="none",
                label="Different species",
            ),
        ],
        loc="lower left",
        bbox_to_anchor=(0.135, 0.026),
        ncol=2,
        frameon=False,
    )

    arms = ("one_per_species", "matched_removals")
    for bottom, title, values, limits, ticks, formatter, median_format in (
        (
            0.58,
            "Families passing the domain gate",
            [
                tuple(
                    stats["coverage"][arm]["gate_passing_orthogroups"][k]
                    for k in ("min", "median", "max")
                )
                for arm in arms
            ],
            (7_400, 7_610),
            (7_400, 7_500, 7_600),
            "{x:,.0f}",
            ",.0f",
        ),
        (
            0.22,
            "Structural flags that changed",
            [
                tuple(pilot["scenarios"][arm]["flag_change_fraction"][k] for k in ("0", "0.5", "1"))
                for arm in arms
            ],
            (0, 0.032),
            (0, 0.01, 0.02, 0.03),
            "{x:.0%}",
            ".1%",
        ),
    ):
        ax = fig.add_axes([0.69, bottom, 0.28, 0.165])
        ax.set(
            xlim=limits,
            xticks=ticks,
            ylim=(-0.5, 1.6),
            yticks=[1, 0],
            yticklabels=["One per species", "Matched random"],
        )
        ax.set_title(title, loc="left")
        ax.xaxis.set_major_formatter(formatter)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        for y, (lo, median, hi) in zip((1, 0), values, strict=True):
            ax.plot([lo, hi], [y, y], color=light, lw=2)
            ax.plot(median, y, marker="o", color=ink)
            ax.annotate(
                format(median, median_format),
                (median, y),
                xytext=(0, 6),
                textcoords="offset points",
                ha="center",
                fontsize=12,
            )
        if bottom > 0.5:
            before = baseline["gate_passing_orthogroups"]["median"]
            ax.axvline(before, color=light, ls=":", lw=1, zorder=0)
            ax.text(before - 4, 0.57, f"Baseline {before:,.0f}", ha="right", fontsize=12)

    fig.text(0.68, 0.056, "Dots show medians. Lines show trial ranges.", fontsize=13)


def draw_figures(root, stats):
    import matplotlib.pyplot as plt

    style = arcadia_style()
    plt.rcParams.update({"svg.hashsalt": "aspergillus-repeated-taxa-v2"})
    files = []
    for name, draw in zip(FIGURES, (draw_agreement, draw_sampling), strict=True):
        fig = plt.figure(figsize=(1000 / 72, 420 / 72))
        draw(fig, stats, style)
        files += save(fig, root / "figures", name)
        plt.close(fig)
    return files


def build_repeated_taxa(root):
    stats = analyze(root)
    record, panel = render_repeated_taxa(root, stats, redraw=True)
    return stats, record, panel


def unmatched_species_note(stats):
    assemblies = stats["taxonomy"]["repeated_taxa"]
    by_taxon = stats["agreement"]["by_taxon"]
    missing = []
    for name, count in sorted(assemblies.items()):
        if name in by_taxon:
            continue
        label = html.escape(name.replace("Aspergillus ", "A. ", 1))
        info = stats["taxonomy"]["repeated_species_eligibility"][name]
        eligible = stats["agreement"]["within_only_by_taxon"].get(name, {})
        assigned = info["assigned_assemblies"]
        if assigned < 2:
            reason = (
                f"Saved domain assignments were available for {assigned} of {count} sampled "
                "assemblies. A within-species pair requires two assemblies with assignments."
            )
        elif info["other_species_in_section"] == 0:
            section = html.escape(info["section"])
            reason = (
                f"It is the only sampled species in section <i>{section}</i>, "
                "so there is no same-section reference from a different species."
            )
        else:
            reason = "No exact domain group contained eligible pairs of both kinds."
        if eligible:
            reason += (
                f" The section has {eligible['pairs']:,} eligible within-species pairs "
                f"for this species in {eligible['groups']:,} groups."
            )
        missing.append(f"<li><i>{label}</i>. {reason}</li>")
    if not missing:
        return ""
    return (
        "<details><summary>Repeated species outside the matched comparison</summary>"
        "<p>A matched domain group needs both a within-species pair and a pair from "
        "different species in the same section.</p><ul>" + "".join(missing) + "</ul></details>"
    )


def render_repeated_taxa(root, stats, *, redraw=False):
    from .report import download, html_table

    manifest = root / "manifests/repeatedtaxa_figures.json"
    if redraw:
        files = draw_figures(root, stats)
        write_json(
            manifest,
            {
                "schema_version": 1,
                "stats_sha256": sha256(root / "stats/repeatedtaxa.json"),
                "inputs": stats["inputs"],
                "exports": stats["exports"],
                "code": {
                    name: sha256(root / "src" / name)
                    for name in (
                        "repeated_taxa.py",
                        "repeated_taxa_pilot.py",
                        "repeated_taxa_report.py",
                        "coverage.py",
                        "coverage_sources.py",
                        "cohort.py",
                        "cohort_sources.py",
                        "outliers.py",
                        "sources.py",
                        "plot_export.py",
                        "style.py",
                    )
                },
                "shared_code": {
                    mod.__name__: sha256(inspect.getfile(mod))
                    for mod in (peripherality_common, structural_peripherality)
                },
                **figure_provenance(),
                "figure_files": {
                    p.name: {"bytes": p.stat().st_size, "sha256": sha256(p)} for p in files
                },
            },
        )

    panel = '<section id="repeated-taxa-audit"><h2>Repeated-taxa audit</h2>'
    for name, caption in zip(FIGURES, captions(stats), strict=True):
        svg = base64.b64encode((root / "figures" / f"{name}.svg").read_bytes()).decode()
        if name == FIGURES[0]:
            caption += unmatched_species_note(stats)
        panel += (
            f'<figure><img alt="{name}" src="data:image/svg+xml;base64,{svg}">'
            f"<figcaption>{caption}</figcaption></figure><p>"
        )
        for suffix, mime in (
            ("svg", "image/svg+xml"),
            ("pdf", "application/pdf"),
            ("png", "image/png"),
        ):
            path = root / "figures" / f"{name}.{suffix}"
            panel += download(path.name, path.read_bytes(), mime, suffix.upper()) + " · "
        panel += "</p>"
    panel += html_table(
        ["Sampling design", "Trials", "Proteomes", "Gate-passing OGs, median (range)"],
        [
            [
                name.replace("_", " "),
                row["trials"],
                row["proteomes"]["min"],
                f"{row['gate_passing_orthogroups']['median']:,.1f} "
                f"({row['gate_passing_orthogroups']['min']:,}–"
                f"{row['gate_passing_orthogroups']['max']:,})",
            ]
            for name, row in stats["coverage"].items()
        ],
    )
    panel += html_table(
        ["Screen", "Pair class", "Jointly scored", "Both flagged", "Exactly one flagged"],
        [
            [screen, kind, values["jointly_scored"], values["both_flagged"], values["one_flagged"]]
            for screen, comparisons in stats["agreement"]["flags"].items()
            for kind, values in comparisons.items()
        ],
    )
    panel += html_table(
        [
            "Repeated taxon",
            "Strata",
            "Predicted property",
            "Within-species median",
            "Matched between-species median",
        ],
        [
            [
                taxon,
                row["strata"],
                DISPLAY[p],
                f"{row['within_medians'][p]:.4f}",
                f"{row['anchored_between_medians'][p]:.4f}",
            ]
            for taxon, row in stats["agreement"]["by_taxon"].items()
            for p in PROPERTIES
        ],
    )
    panel += (
        "<p>In the per-taxon summaries, a between-species pair has one endpoint in the focal "
        "taxon.</p>"
    )
    panel += "<p>"
    for name in stats["exports"]:
        path = root / "exports" / name
        panel += download(name, path.read_bytes(), "application/gzip", name) + " · "
    panel += "</p></section>"
    return {"figure_manifest_sha256": sha256(manifest)}, panel
