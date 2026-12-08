"""Standalone figures and a local report panel for the repeated-taxa audit."""

from __future__ import annotations
import html
import inspect

from asp_core.artifacts import sha256
from aspergillus_bioutility.lib import peripherality_common, structural_peripherality

from .plot_export import (
    AGREEMENT_BODY_TOP,
    AGREEMENT_LEGEND_HEIGHT,
    HEIGHTS,
    figure_provenance,
    save,
)
from .repeated_taxa import LENGTH_MEASURES, PROPERTIES, analyze
from .sources import write_json
from .style import BASE_DPI, arcadia_style

FIGURE = "repeated-taxa-agreement"
DISPLAY = {
    "domain_gravy_kyte_doolittle": "Domain hydropathy",
    "domain_isoelectric_point": "Domain pI",
    "full_gravy_kyte_doolittle": "Full-protein hydropathy",
    "full_isoelectric_point": "Full-protein pI",
}


def agreement_caption(stats):
    agreement = stats["agreement"]
    sections = ", ".join(map(html.escape, agreement["strata_by_section"]))
    counts = ", ".join(
        f"<i>{html.escape(name.replace('Aspergillus ', 'A. ', 1))}</i> "
        f"({row['within_pairs']:,} within-species pairs in {row['strata']:,} matched groups)"
        for name, row in sorted(agreement["by_taxon"].items())
    )
    return (
        "Rows show the assemblies used out of those sampled and the number of distinct proteins. "
        "Filled grey markers show domain values and hollow markers show full-protein values. "
        "GRAVY differences and ranges are unitless. "
        "Circles denote within-species comparisons, squares denote the same-section "
        "between-species reference, and triangles denote all eligible group members. "
        f"The matched comparison includes {counts}. "
        "Pairs can share proteins, and exact domain groups can contribute to multiple species. "
        f"Matched pairs come from taxonomic section <i>{sections}</i>. "
        "The pairwise columns compare the median absolute difference between members of the focal "
        "species with the "
        "difference between the focal species and other species in the same exact domain groups. "
        "The range columns show the maximum minus minimum property value within each group. "
        "The reference includes all eligible group members across sections. "
        "Points show medians of the group-level values."
    )


def draw_agreement(fig, stats, style):
    from matplotlib.lines import Line2D
    from matplotlib.ticker import MaxNLocator

    agreement = stats["agreement"]
    species = sorted(agreement["by_taxon"].items())
    samples = stats["taxonomy"]["repeated_taxa"]
    marker_color = style["neutral_mid"]
    marker_size = 8
    separators = range(3, 3 * len(species), 3)
    y_limits = (3 * len(species), 0)
    height = HEIGHTS[FIGURE]
    top = 1 - (AGREEMENT_BODY_TOP + 69) / height
    bottom = 1 - (AGREEMENT_BODY_TOP + 426) / height
    heading_y = 1 - (AGREEMENT_BODY_TOP + 42) / height

    sample_ax = fig.add_axes([0.032, bottom, 0.29, top - bottom])
    sample_ax.set(xlim=(0, 1), ylim=y_limits)
    sample_ax.set_axis_off()
    fig.text(0.032, heading_y, "Within-species sample", weight="semibold")
    for i, (name, row) in enumerate(species):
        y = 3 * i
        sample_ax.text(
            0,
            y + 0.55,
            name.replace("Aspergillus ", "A. ", 1),
            fontstyle="italic",
            weight="regular",
            va="center",
        )
        sample_ax.text(
            0,
            y + 1.45,
            f'{row["within_assemblies"]}/{samples[name]} assemblies',
            weight="light",
            va="center",
        )
        sample_ax.text(
            0,
            y + 2.35,
            f'{row["within_proteins"]:,} proteins',
            weight="light",
            va="center",
        )
        sample_ax.text(1, y + 0.9, "Domain", ha="right", va="center")
        sample_ax.text(1, y + 2.1, "Full protein", ha="right", va="center")

    comparisons = (
        (
            0.345,
            "Median pairwise difference",
            "within_medians",
            "anchored_between_medians",
            "s",
            "Other species in the same section",
        ),
        (
            0.675,
            "Median property range (max − min)",
            "within_ranges",
            "whole_group_ranges",
            "^",
            "All eligible group members",
        ),
    )
    plot_axes = [sample_ax]
    for left, heading, within_key, reference_key, reference_marker, _ in comparisons:
        fig.text(left, heading_y, heading, weight="semibold")
        for col, (domain_prop, full_prop, label) in enumerate(
            zip(
                PROPERTIES[:2],
                PROPERTIES[2:],
                ("Hydropathy (GRAVY)", "pH at zero net charge\n(pI, pH units)"),
                strict=True,
            )
        ):
            ax = fig.add_axes([left + 0.16 * col, bottom, 0.131, top - bottom])
            plot_axes.append(ax)
            points = [
                (3 * i + offset, row[within_key][prop], row[reference_key][prop], fill)
                for i, (_, row) in enumerate(species)
                for offset, prop, fill in (
                    (0.9, domain_prop, marker_color),
                    (2.1, full_prop, "none"),
                )
            ]
            x_max = max((max(a, b) for _, a, b, _ in points), default=0)
            ax.set(
                xlabel=label,
                xlim=(0, 1.16 * x_max if x_max else 1),
                ylim=y_limits,
                yticks=[],
            )
            ax.xaxis.set_major_locator(MaxNLocator(nbins=3))
            ax.xaxis.set_major_formatter("{x:g}")
            ax.spines["left"].set_visible(False)
            for y, within, compare, fill in points:
                ax.annotate(
                    "",
                    xy=(compare, y),
                    xytext=(within, y),
                    arrowprops={
                        "arrowstyle": "-",
                        "shrinkA": marker_size / 2,
                        "shrinkB": marker_size / 2,
                        "color": marker_color,
                        "linestyle": ":",
                        "linewidth": 1.4,
                    },
                    zorder=1,
                )
                for value, marker in ((within, "o"), (compare, reference_marker)):
                    ax.plot(
                        value,
                        y,
                        marker=marker,
                        ms=marker_size,
                        mfc=fill,
                        mew=1.05,
                        color=marker_color,
                        clip_on=False,
                    )

    for ax in plot_axes:
        for y in separators:
            ax.axhline(y, color=style["grid_muted"], alpha=0.65, lw=0.7, zorder=0)

    fig.legend(
        handles=[
            Line2D(
                [],
                [],
                marker=marker,
                ms=marker_size,
                color=marker_color,
                linestyle="none",
                label=label,
            )
            for marker, label in (("o", "Within species"), *(row[-2:] for row in comparisons))
        ],
        loc="center",
        bbox_to_anchor=(0.5, 1 - AGREEMENT_LEGEND_HEIGHT / (2 * height)),
        ncol=3,
        frameon=False,
    )


def draw_figures(root, stats):
    import matplotlib.pyplot as plt

    style = arcadia_style()
    plt.rcParams.update({"svg.hashsalt": "aspergillus-repeated-taxa-v2"})
    fig = plt.figure(figsize=(1000 / BASE_DPI, HEIGHTS[FIGURE] / BASE_DPI))
    draw_agreement(fig, stats, style)
    files = save(
        fig,
        root / "figures",
        FIGURE,
        description=(
            "Median pairwise differences and property ranges for four repeatedly sampled species. "
            "Filled grey marks show domains and hollow marks show full proteins. Circles show "
            "within-species values, squares show other species in the same section, and "
            "triangles show all eligible group members."
        ),
    )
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


def length_summary(stats):
    from .report import html_table

    analysis = stats["agreement"]["length_differences"]
    rows = []
    for prop in PROPERTIES:
        for key, name in (("upper_tail", "Upper tail"), ("other", "Other pairs")):
            counts = analysis["properties"][prop][key]
            n = counts["pairs"]
            values = [f"{counts[k]:,} ({counts[k] / n:.1%})" if n else "—" for k in LENGTH_MEASURES]
            rows.append([DISPLAY[prop], name, f"{n:,}", *values])
    return (
        "<details><summary>Length differences in matched within-species pairs</summary>"
        f"<p>The upper tail starts above each species’ "
        f"{analysis['property_gap_quantile']:.0%} property-gap quantile. "
        f"Counts use a length difference of at least {analysis['minimum_residues']} residues.</p>"
        + html_table(
            ["Property", "Pair class", "Pairs", "Full protein", "Domain", "Either flank"], rows
        )
        + "</details>"
    )


def render_repeated_taxa(root, stats, *, redraw=False):
    from .report import download, figure_panel, html_table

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
    panel += figure_panel(root, FIGURE, agreement_caption(stats) + unmatched_species_note(stats))
    panel += length_summary(stats)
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
