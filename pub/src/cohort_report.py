"""Run-wide saved-table comparison figures and the private audit panel."""

from __future__ import annotations
import importlib.metadata
import json

from asp_core.artifacts import sha256

from .cohort import analyze
from .plot_export import HEIGHTS, figure_provenance, save
from .sources import write_json
from .style import COLORS, INK, arcadia_style, positive_count_colormap

FIGURE = "pair-decoupling"
# Ordered from highest to lowest similarity to match the plot legends.
TM_BANDS = (
    ("at_least_0.8", 0.8, 1, "TM-score ≥0.8"),
    ("0.5_to_0.8", 0.5, 0.8, "0.5 ≤ TM-score <0.8"),
    ("below_0.5", 0, 0.5, "TM-score <0.5"),
)
PROPERTY_LABELS = (
    (
        "Sequence",
        (
            ("gravy_kyte_doolittle", "GRAVY"),
            ("isoelectric_point", "pI"),
            ("cys_fraction", "Cysteine fraction"),
            ("glyc_sequon_density", "Glycosylation motifs"),
        ),
    ),
    (
        "Structure",
        (
            ("surface_gravy", "Surface hydropathy"),
            ("frac_charged_surface", "Charged surface"),
        ),
    ),
)


def make_figures(root):
    style = arcadia_style()
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import PercentFormatter

    plt.rcParams.update({"svg.hashsalt": "aspergillus-cohort-v1"})
    baseline = json.loads((root / "stats/similarity.json").read_text())
    grid = baseline["similarity_grid"]
    profile = baseline["identity_profile"]
    minimum = profile["minimum_pairs"]
    edges = np.asarray(grid["edges"])
    midpoints = (edges[:-1] + edges[1:]) / 2
    ticks = np.linspace(0, 1, 6)
    height = HEIGHTS[FIGURE]
    panel_height, panel_bottom = 220, 112
    fig = plt.figure(figsize=(1000 / 72, height / 72))
    axes = []
    for letter, left, width in zip("ABC", (0.065, 0.382, 0.69), (0.22, 0.27, 0.27), strict=True):
        ax = fig.add_axes([left, panel_bottom / height, width, panel_height / height])
        fig.text(left - 0.04, 1 - 8 / height, letter, fontsize=38, va="top")
        ax.set(xlim=(0, 1), xticks=ticks, xlabel="Sequence identity (%)")
        ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0, symbol=""))
        axes.append(ax)
    heatmap, similarity, properties = axes
    properties.sharey(similarity)
    properties.tick_params(axis="y", labelleft=False)
    for ax in (similarity, properties):
        ax.set_xticks(np.linspace(0, 1, 11), minor=True)
    counts = np.asarray(grid["pairs"], dtype=float)
    image = heatmap.pcolormesh(
        edges,
        edges,
        np.ma.masked_equal(counts.T, 0),
        cmap=positive_count_colormap(),
        norm=LogNorm(),
    )
    symbol_edge = 1.045
    cutoffs = sorted(lo for _, lo, _, _ in TM_BANDS if lo > 0)
    heatmap.hlines(
        cutoffs, 0, symbol_edge, colors=style["neutral_alt"], linewidths=2.3, clip_on=False
    )
    heatmap.set(ylim=(0, 1), yticks=[0, *cutoffs, 1], ylabel="Structural similarity (TM-score)")
    heatmap.yaxis.set_major_formatter("{x:g}")
    heatmap.set_aspect("equal")
    count_bar = fig.colorbar(
        image,
        cax=heatmap.inset_axes([0, -0.29, 1, 0.055]),
        orientation="horizontal",
    )
    count_bar.set_label("Pairs per cell", labelpad=3)
    band_styles = ((style["hist_kept"], "o"), (style["neutral_mid"], "s"), (style["neutral"], "^"))
    for (band, lo, hi, label), (color, marker) in zip(TM_BANDS, band_styles, strict=True):
        heatmap.plot(
            symbol_edge,
            (lo + hi) / 2,
            linestyle="none",
            marker=marker,
            color=color,
            markersize=7,
            clip_on=False,
        )
        values = np.array(
            [
                1 - c["mean_distance"] if c["pairs"] >= minimum else np.nan
                for c in profile["bands"][band]
            ]
        )
        similarity.plot(midpoints, values, marker=marker, color=color, lw=1.6, ms=4.5, label=label)
        shown = np.flatnonzero(np.isfinite(values))
        for i in np.flatnonzero(np.diff(shown) > 1):
            endpoints = shown[i : i + 2]
            similarity.plot(
                midpoints[endpoints], values[endpoints], color=color, lw=1.6, linestyle=(0, (2, 2))
            )
    similarity.set(ylabel="Mean property similarity\n(1 − rank distance)")
    similarity.legend(
        frameon=False, loc="upper left", bbox_to_anchor=(0, -0.21), borderaxespad=0, fontsize=13
    )

    high_tm = profile["bands"]["at_least_0.8"]
    plot_properties(properties, high_tm, midpoints, minimum, panel_height, style)
    files = save(
        fig,
        root / "figures",
        FIGURE,
        description=(
            "A shows the density of domain pairs by sequence identity and TM-score. "
            "B shows mean property similarity by sequence identity in three TM-score bands. "
            "C shows each of the six properties and their mean for pairs with TM-score ≥0.8. "
            "Higher positions indicate greater similarity in every panel."
        ),
    )
    plt.close(fig)
    return files


def plot_properties(ax, bins, midpoints, minimum, panel_height, style):
    import numpy as np

    usable = [i for i, row in enumerate(bins) if row["pairs"] >= minimum]
    ax.set_title("TM-score ≥0.8", loc="left", pad=10)
    if not usable:
        ax.set_ylim(0.5, 1)
        return
    labels = {key: label for _, group in PROPERTY_LABELS for key, label in group}
    last = usable[-1]
    distances = bins[last]["property_distances"]
    numbers = {key: i for i, key in enumerate(sorted(labels, key=distances.__getitem__), start=1)}
    highlights = {
        "gravy_kyte_doolittle": COLORS["Canary"],
        "isoelectric_point": style["property_alt"],
    }
    endpoints = []
    for key in labels:
        color = highlights.get(key, style["neutral_mid"])
        values = [
            1 - row["property_distances"][key] if i in usable else np.nan
            for i, row in enumerate(bins)
        ]
        ax.plot(midpoints, values, color=color, lw=1.6, zorder=2)
        endpoints.append((values[last], key))
    composite = [1 - row["mean_distance"] if i in usable else np.nan for i, row in enumerate(bins)]
    ax.plot(midpoints, composite, color=COLORS["Black"], marker="o", ms=4.5, lw=2.2, zorder=5)
    low = min(0.5, min(np.nanmin(line.get_ydata()) for line in ax.lines))
    lower = np.floor(low * 10 + 1e-9) / 10
    ax.set_ylim(lower, 1)

    key_y = 0.98
    for heading, group in PROPERTY_LABELS:
        ax.text(
            0.035, key_y, heading, transform=ax.transAxes, va="top", weight="semibold", color=INK
        )
        key_y -= 0.075
        for key, label in sorted(group, key=lambda item: numbers[item[0]]):
            ax.text(
                0.052,
                key_y - 0.033,
                str(numbers[key]),
                transform=ax.transAxes,
                ha="center",
                va="center",
                color=INK,
            )
            ax.text(0.082, key_y, label, transform=ax.transAxes, va="top", color=INK)
            key_y -= 0.075

    endpoints.sort()
    spacing = 19 / panel_height * (1 - lower)
    levels = np.array([y for y, _ in endpoints])
    for i in range(1, len(levels)):
        levels[i] = max(levels[i], levels[i - 1] + spacing)
    levels[-1] = min(levels[-1], 1 - spacing / 2)
    for i in range(len(levels) - 2, -1, -1):
        levels[i] = min(levels[i], levels[i + 1] - spacing)
    for (y, key), level in zip(endpoints, levels, strict=True):
        ax.plot(
            [midpoints[last], 1, 1.025],
            [y, y, level],
            color=COLORS["Marine"],
            linestyle=":",
            lw=1.1,
            clip_on=False,
        )
        ax.text(1.055, level, str(numbers[key]), ha="center", va="center", clip_on=False, color=INK)


def build_cohort(root):
    stats, _, exports = analyze(root)
    return render_cohort(root, stats, exports, redraw=True)


def render_cohort(root, stats, exports, *, redraw=False):
    from .report import download, figure_panel, html_table

    if redraw:
        files = make_figures(root)
        style = figure_provenance()
        manifest = dict(
            schema_version=1,
            inputs=stats["inputs"],
            config_sha256=sha256(root / "config/cohort.json"),
            stats_sha256=sha256(root / "stats/cohort.json"),
            similarity_stats_sha256=sha256(root / "stats/similarity.json"),
            code={
                n: sha256(root / "src" / n)
                for n in (
                    "cohort.py",
                    "cohort_sources.py",
                    "cohort_report.py",
                    "coverage_sources.py",
                    "sources.py",
                    "outliers.py",
                    "style.py",
                    "plot_export.py",
                )
            },
            environment={
                **style["environment"],
                **{n: importlib.metadata.version(n) for n in ("pandas", "scipy")},
            },
            font_sha256=style["font_sha256"],
            shared_style_sha256=style["shared_style_sha256"],
            style_assets=style["style_assets"],
            figure_files={p.name: dict(sha256=sha256(p), bytes=p.stat().st_size) for p in files},
            exports={n: sha256(root / "exports" / n) for n in exports},
        )
        write_json(root / "manifests/cohort_figures.json", manifest)
    panel = (
        '<section id="cohort-comparisons"><h2>Run-wide comparisons from saved domain tables</h2>'
    )
    panel += (
        "<p>Similarity uses saved sequence identities, structural comparisons and six domain "
        "properties. The candidate export uses both the six-property and sequence-only distances "
        "on the same members and pairs to select checked examples for the domain and full-protein "
        "figure.</p>"
    )
    panel += html_table(
        ["Accounting unit", "Count"],
        [
            ["Exact-domain groups with either saved table", stats["inventory"]["contexts"]],
            [
                "OGs with either table / gate-passed OGs",
                f"{stats['inventory']['ogs']:,} / {stats['inventory']['gate_passed_ogs']:,}",
            ],
            [
                "Analyzed exact-domain groups / OGs",
                f"{stats['analyzed']['groups']:,} / {stats['analyzed']['ogs']:,}",
            ],
            ["Eligible member-domains in analyzed groups", stats["analyzed"]["eligible_members"]],
            [
                "Eligible pairs with both similarity scores / possible endpoint pairs",
                f"{stats['analyzed']['eligible_pairs']:,} / "
                f"{stats['analyzed']['expected_eligible_pairs']:,}",
            ],
            [
                "Absent pairs / observed pairs with missing similarities",
                f"{stats['analyzed']['absent_eligible_pairs']:,} / "
                f"{stats['analyzed']['missing_similarity_pairs']:,}",
            ],
        ],
    )
    caption = (
        f"The figure summarizes {stats['analyzed']['eligible_pairs']:,} within-group domain pairs. "
        "A shows pair density by sequence identity and TM-score. B shows the six-property mean "
        "within five-point identity bins for three TM-score bands. C shows the six individual "
        "profiles and their mean in the TM-score ≥0.8 band. Similarity is one minus the "
        "absolute difference in within-group ranks scaled to [0, 1]. Each value in B and C "
        "averages at least 100 pairs. Dashed segments in B bridge bins below that minimum."
    )
    panel += figure_panel(root, FIGURE, caption) + "<p>"
    for n, directory, mime in [(n, "exports", "application/gzip") for n in exports] + [
        ("cohort.json", "stats", "application/json"),
        ("similarity.json", "stats", "application/json"),
        ("cohort_figures.json", "manifests", "application/json"),
    ]:
        panel += download(n, (root / directory / n).read_bytes(), mime, n) + " · "
    return {
        "figure_manifest_sha256": sha256(root / "manifests/cohort_figures.json")
    }, panel + "</p></section>"
