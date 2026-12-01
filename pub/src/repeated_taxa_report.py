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
    coverage = stats["coverage"]
    baseline = coverage["resolved_baseline"]["proteomes"]["min"]
    choices = coverage["one_per_species"]["trials"]
    pilot = stats["structural_pilot"]
    return (
        "Absolute predicted property differences between pairs from the same or different species. "
        "Pairs are matched by exact-domain group and taxonomic section. Sections contributing "
        f"matched strata are <i>{sections}</i>. Each matched stratum contributes one median per "
        "pair class and property. Points show medians across strata and lines show the 5th to 95th "
        "percentiles of stratum medians. Domain and full-protein values come from the same "
        "eligible pairs. Pairs share proteins. Only strata with both pair classes contribute.",
        f"A, decline from the {baseline}-proteome baseline in the number of orthogroups "
        f"passing the carrier gate across {choices} choices with one assembly per species and "
        "their section-matched random removals. The base-domain assignments and gate threshold "
        "are held fixed. B, the share of structural flags changing among members still scored "
        f"in {pilot['groups_replayed']} selected exact-domain groups, across "
        f"{pilot['trials_per_arm']} paired trials. The pilot holds model comparisons and the "
        "saved length decisions fixed. Points and lines show medians and full ranges across "
        "trials. The ranges describe trial variation in the selected domains.",
    )


def interval(ax, y, center, left, right, color, marker, label=None):
    ax.hlines(y, left, right, color=color, lw=1.7)
    ax.plot(
        center, y, marker=marker, color=color, linestyle="none", ms=8, label=label, clip_on=False
    )


def draw_figures(root, stats):
    import matplotlib.pyplot as plt

    style = arcadia_style()
    plt.rcParams.update({"svg.hashsalt": "aspergillus-repeated-taxa-v1"})
    colors = (style["neutral_dark"], style["neutral_mid"])
    fig, axes = plt.subplots(1, 2, figsize=(14, 5))
    for i, (ax, key, label) in enumerate(
        zip(
            axes, PROPERTIES[:2], ("Hydropathy (GRAVY)", "Predicted isoelectric point"), strict=True
        )
    ):
        full = "full_" + key.removeprefix("domain_")
        for j, prop in enumerate((key, full)):
            for k, (kind, name) in enumerate(
                (("within", "Same species"), ("between", "Different species"))
            ):
                q = stats["agreement"]["properties"][prop][f"{kind}_stratum_median"]
                interval(
                    ax,
                    1 - j + (0.14 if k == 0 else -0.14),
                    q["0.5"],
                    q["0.05"],
                    q["0.95"],
                    colors[k],
                    "o" if k == 0 else "s",
                    name if j == 0 else None,
                )
        ax.set(
            title=f"{'AB'[i]}  {label}",
            xlabel="Absolute difference",
            yticks=[0, 1],
            yticklabels=["Full protein", "Domain"],
            ylim=(-0.5, 1.5),
        )
        ax.set_xlim(left=0)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=2, frameon=False)
    fig.subplots_adjust(left=0.14, right=0.97, top=0.79, bottom=0.24, wspace=0.54)
    files = save(fig, root / "figures", FIGURES[0])
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
    base = stats["coverage"]["resolved_baseline"]["gate_passing_orthogroups"]["median"]
    arms = ("one_per_species", "matched_removals")
    for y, name, color in zip((1, 0), arms, colors, strict=True):
        coverage = stats["coverage"][name]["gate_passing_orthogroups"]
        pilot = stats["structural_pilot"]["scenarios"][name]["flag_change_fraction"]
        interval(
            axes[0],
            y,
            base - coverage["median"],
            base - coverage["max"],
            base - coverage["min"],
            color,
            "o",
        )
        interval(axes[1], y, 100 * pilot["0.5"], 100 * pilot["0"], 100 * pilot["1"], color, "o")
    axes[0].set(
        title="A  Family gate coverage",
        xlabel="Orthogroups that stop passing the gate",
        yticks=[0, 1],
        yticklabels=["Matched random removals", "One assembly per species"],
        ylim=(-0.45, 1.45),
    )
    axes[1].set(
        title="B  Structural scoring pilot",
        xlabel="Retained scored members with a changed flag (%)",
    )
    for ax in axes:
        ax.set_xlim(left=0)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
    fig.subplots_adjust(left=0.25, right=0.97, top=0.79, bottom=0.23, wspace=0.36)
    files += save(fig, root / "figures", FIGURES[1])
    plt.close(fig)
    return files


def build_repeated_taxa(root):
    stats = analyze(root)
    record, panel = render_repeated_taxa(root, stats, redraw=True)
    return stats, record, panel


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
    for name, caption in zip(FIGURES, captions(stats), strict=True):
        svg = base64.b64encode((root / "figures" / f"{name}.svg").read_bytes()).decode()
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
            "Domain property",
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
            for p in PROPERTIES[:2]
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
