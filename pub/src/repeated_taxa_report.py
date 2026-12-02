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
        f"Pairs are matched by exact domain group and taxonomic section (<i>{sections}</i>). "
        "Within each matched group and pair class, we take the median absolute difference in "
        "each predicted property. Each bar is the median of those group medians. Domain and "
        "full-protein values use the same eligible pairs, and pairs can share proteins. "
        "For ranges, we calculate the max minus min within each repeated species, then take "
        "the median of those species ranges in each matched group. The all-member range uses "
        "every eligible protein in that exact domain group across sections, including the focal "
        "species and its own section. Bars show the median over matched groups. The all-member "
        "spans describe larger samples, "
        "and the matched-pair comparison is shown separately in A.",
        "Family counts come from all choices of one assembly per resolved species and one "
        "random control per choice, matched by the number of removals in each section. "
        "The structural pilot reuses the saved model comparisons and length decisions. "
        "Flag changes use the scores available both before and after each trial. "
        "Ranges are the minimum and maximum across trials.",
    )


def draw_agreement(fig, stats, style):
    from matplotlib.lines import Line2D
    from matplotlib.patches import Rectangle

    agreement = stats["agreement"]
    counts = agreement["counts"]
    sections = ", ".join(agreement["strata_by_section"])
    colors = (style["neutral_dark"], style["neutral_mid"])
    fig.text(
        0.034,
        0.944,
        "How does within-species variation compare with all eligible group members?",
        weight="semibold",
    )
    fig.text(
        0.034,
        0.876,
        f'{counts["domain_groups"]:,} matched exact-domain groups · pair reference from '
        f'{counts["proteomes"]} proteomes in section {sections}',
    )
    fig.add_artist(
        Line2D(
            [0.502, 0.502],
            [0.15, 0.815],
            color=style["axis_zero"],
            lw=0.8,
            transform=fig.transFigure,
        )
    )
    comparisons = (
        (
            0.034,
            "A  Median pairwise difference",
            ("within_stratum_median", "between_stratum_median"),
            (
                f'Same species · {counts["within_proteins"]:,} proteins / '
                f'{counts["within_pairs"]:,} pairs',
                f'Different species · {counts["between_proteins"]:,} proteins / '
                f'{counts["between_pairs"]:,} pairs',
            ),
        ),
        (
            0.535,
            "B  Median property range (max − min)",
            ("within_species_range", "whole_group_range"),
            (
                f'Same species · {counts["within_proteins"]:,} proteins',
                f'All eligible members · {counts["whole_group_proteins"]:,} proteins / '
                f'{counts["whole_group_proteomes"]} proteomes',
            ),
        ),
    )
    for left, heading, keys, labels in comparisons:
        fig.text(left, 0.79, heading, weight="semibold")
        for y, color, label in zip((0.728, 0.677), colors, labels, strict=True):
            fig.add_artist(
                Rectangle((left, y - 0.01), 0.014, 0.033, color=color, transform=fig.transFigure)
            )
            fig.text(left + 0.022, y, label)
        for index, (prop, label) in enumerate(
            zip(PROPERTIES[:2], ("Hydropathy (GRAVY)", "Isoelectric point (pI)"), strict=True)
        ):
            full = "full_" + prop.removeprefix("domain_")
            ax = fig.add_axes([left + 0.088 + 0.185 * index, 0.153, 0.171, 0.421])
            values = [
                agreement["properties"][key][measure]["0.5"]
                for key in (prop, full)
                for measure in keys
            ]
            positions = (3.00, 2.15, 0.85, 0.00)
            ax.barh(positions, values, height=0.58, color=colors * 2)
            span = max(values) or 1
            for y, value in zip(positions, values, strict=True):
                ax.text(value + span * 0.033, y, f"{value:.3f}", va="center")
            ax.set(
                title=label,
                yticks=[0.425, 2.575] if index == 0 else [],
                yticklabels=["Full protein", "Domain"] if index == 0 else [],
                ylim=(-0.57, 3.60),
                xlim=(0, span * 1.52),
            )
            ax.xaxis.set_visible(False)
            ax.spines["bottom"].set_visible(False)
            ax.tick_params(axis="y", length=0, pad=8)
    fig.text(
        0.034,
        0.033,
        "Bars show medians across the same matched groups. Each plot has its own scale.\n"
        "All-member ranges use proteins across sections and tend to grow with sample size.",
        va="bottom",
        linespacing=1.25,
    )


def draw_sampling(fig, stats, style):
    baseline = stats["coverage"]["resolved_baseline"]
    trials = stats["coverage"]["one_per_species"]["trials"]
    start = baseline["proteomes"]["min"]
    kept = stats["coverage"]["one_per_species"]["proteomes"]["min"]
    pilot = stats["structural_pilot"]
    fig.text(0.04, 0.925, "What changes when we keep one assembly per species?", weight="semibold")
    fig.text(
        0.04,
        0.853,
        f"Both designs keep {kept} of {start} proteomes. Random removals match the number "
        "removed from each section.",
    )
    ax = fig.add_axes([0.04, 0.13, 0.92, 0.665])
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.set_axis_off()
    columns = (0.0, 0.36, 0.69)
    for x, heading, sample in zip(
        columns,
        ("Sampling design", "Families passing the domain gate", "Structural flags that changed"),
        (
            "",
            f"{trials} trials per design",
            f"{pilot['groups_replayed']} domain groups · "
            f"{pilot['trials_per_arm']} trials per design",
        ),
        strict=True,
    ):
        ax.text(x, 0.95, heading, weight="semibold")
        ax.text(x, 0.875, sample)
    ax.hlines((0.82, 0.635, 0.363), 0, 1, color=style["axis_zero"], linewidth=0.8)

    before = baseline["gate_passing_orthogroups"]["median"]
    scored = pilot["original_to_resolved"]["comparable_scored"]
    ax.text(columns[0], 0.71, "Before removal")
    ax.text(columns[1], 0.71, f"{before:,.0f}")
    ax.text(columns[2], 0.71, f"{scored:,} scored protein domains")

    arms = ("one_per_species", "matched_removals")
    for y, arm, name in zip(
        (0.54, 0.265),
        arms,
        ("One assembly per species", "Random removals matched by section"),
        strict=True,
    ):
        families = stats["coverage"][arm]["gate_passing_orthogroups"]
        scores = pilot["scenarios"][arm]
        flags = scores["flag_change_fraction"]
        comparable = scores["comparable_scored"]
        ax.text(columns[0], y, name, weight="semibold")
        ax.text(columns[1], y, f"{families['median']:,.0f}")
        ax.text(columns[1], y - 0.069, f"{families['min']:,}–{families['max']:,} across trials")
        ax.text(columns[2], y, f"{flags['0.5']:.1%}")
        ax.text(columns[2], y - 0.069, f"{100 * flags['0']:.1f}–{flags['1']:.1%} across trials")
        ax.text(
            columns[2],
            y - 0.138,
            f"{comparable['0']:,.0f}–{comparable['1']:,.0f} domains had both scores",
        )
    fig.text(
        0.04,
        0.05,
        "Values show trial medians and ranges. Flag rates use protein domains scored before "
        "and after each trial.",
    )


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


def taxon_comparison_tables(stats):
    from .report import html_table

    assemblies = stats["taxonomy"]["repeated_taxa"]
    by_taxon = stats["agreement"]["by_taxon"]
    species = [(name, name.replace("Aspergillus ", "A. ", 1)) for name in sorted(by_taxon)]
    sample_table = html_table(
        [
            "Species",
            "Assemblies sampled",
            "Assemblies used",
            "Distinct proteins",
            "Within-species pairs",
            "Matched domain groups",
        ],
        [
            [
                name.replace("Aspergillus ", "A. ", 1),
                assemblies[name],
                row["within_assemblies"],
                f"{row['within_proteins']:,}",
                f"{row['within_pairs']:,}",
                f"{row['strata']:,}",
            ]
            for name, row in sorted(by_taxon.items())
        ],
    )
    range_table = html_table(
        [
            "Species",
            "Sequence",
            "GRAVY within species",
            "GRAVY all group members",
            "pI within species",
            "pI all group members",
        ],
        [
            [
                label,
                level,
                *[
                    f"{by_taxon[name][range_key][property_key]:.3f}"
                    for property_key in properties
                    for range_key in ("within_ranges", "whole_group_ranges")
                ],
            ]
            for name, label in species
            for level, properties in (("Domain", PROPERTIES[:2]), ("Full protein", PROPERTIES[2:]))
        ],
    )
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
    omission_note = ""
    if missing:
        omission_note = (
            "<p><strong>Repeated species without a matched comparison</strong></p>"
            "<p>A matched domain group needs both a within-species pair and a pair from "
            "different species in the same section.</p><ul>" + "".join(missing) + "</ul>"
        )
    return (
        '<div class="taxon-spans" id="repeated-species-spans">'
        "<p><strong>Observations by repeated species</strong></p>"
        + sample_table
        + "<p>Assemblies used and distinct proteins contributed to at least one matched "
        "within-species pair. Pairs are counted within each domain group. A group can "
        "contribute to multiple species.</p>"
        "<p><strong>Median hydropathy and pI spans by repeated species</strong></p>"
        "<p>A span is the highest minus the lowest value within one exact domain group. "
        "Within-species columns use eligible proteins from the focal species. All-group "
        "columns use every eligible protein in that group across the dataset, including "
        "the focal species and its own section. Each column shows the median of these spans "
        "across the matched groups for that species.</p>" + range_table + omission_note + "</div>"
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
            caption = (
                taxon_comparison_tables(stats)
                + "<details><summary>How the comparisons were calculated</summary>"
                + f"<p>{caption}</p></details>"
            )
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
