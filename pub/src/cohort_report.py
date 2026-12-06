"""Run-wide saved-table comparison figures and the private audit panel."""

from __future__ import annotations
import base64
import importlib.metadata
import json

from asp_core.artifacts import sha256

from .cohort import analyze
from .noveltree_figures import save
from .plot_export import figure_provenance
from .sources import write_json
from .style import arcadia_style, positive_count_colormap

FIGURE = "pair-decoupling"
# Ordered from highest to lowest similarity to match the plot legends.
TM_BANDS = (
    ("at_least_0.8", 0.8, 1, "TM-score ≥0.8"),
    ("0.5_to_0.8", 0.5, 0.8, "0.5 ≤ TM-score <0.8"),
    ("below_0.5", 0, 0.5, "TM-score <0.5"),
)
IDENTITY_BANDS = (
    (0.9, 1, "Identity ≥90%"),
    (0.5, 0.9, "50% ≤ identity <90%"),
    (0, 0.5, "Identity <50%"),
)


def make_figures(root, stats):
    style = arcadia_style()
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-cohort-v1",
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
    baseline = json.loads((root / "stats/cohortbaseline.json").read_text())
    return decoupling(fig_style=style, stats=stats, root=root, baseline=baseline)


def structure_profile(grid, minimum_pairs):
    """Pool the saved cell means by pair count within sequence-identity bands."""
    import numpy as np

    lower = np.asarray(grid["edges"][:-1])
    counts = np.asarray(grid["pairs"])
    means = np.asarray(grid["mean_six_property_distance"], dtype=float)
    if not np.isfinite(means[counts > 0]).all():
        raise ValueError("Populated similarity cells must have a mean property distance")
    distance_sums = np.multiply(counts, means, where=counts > 0, out=np.zeros_like(means))
    profiles = []
    for lo, hi, label in IDENTITY_BANDS:
        rows = (lower >= lo - 1e-9) & (lower < hi - 1e-9)
        n = counts[rows].sum(axis=0)
        distance = np.divide(
            distance_sums[rows].sum(axis=0),
            n,
            where=n >= minimum_pairs,
            out=np.full(n.shape, np.nan),
        )
        profiles.append((label, distance))
    return profiles


def decoupling(fig_style, stats, root, baseline):
    """Main figure: how property differences change with sequence and structural similarity."""
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import LogNorm
    from matplotlib.ticker import PercentFormatter

    style = fig_style
    band_styles = (
        (style["hist_kept"], "o"),
        (style["neutral_mid"], "s"),
        (style["neutral"], "^"),
    )
    grid = baseline["similarity_grid"]
    edges = np.asarray(grid["edges"])
    counts = np.asarray(grid["pairs"], dtype=float)
    fig = plt.figure(figsize=(14, 7.5))
    panels = fig.add_gridspec(
        1,
        3,
        left=0.07,
        right=0.984,
        top=0.83,
        bottom=0.33,
        wspace=0.40,
        width_ratios=[1.2, 1, 1],
    )
    ax = fig.add_subplot(panels[0, 0])
    masked = np.ma.masked_equal(counts.T, 0)
    image = ax.pcolormesh(edges, edges, masked, cmap=positive_count_colormap(), norm=LogNorm())
    symbol_edge = 1.045
    tm_cutoffs = sorted(lo for _, lo, _, _ in TM_BANDS if lo > 0)
    seq_cutoffs = sorted(lo for lo, _, _ in IDENTITY_BANDS if lo > 0)
    cutoff_style = dict(colors=style["neutral_alt"], linewidths=2.3, clip_on=False)
    ax.hlines(tm_cutoffs, 0, symbol_edge, **cutoff_style)
    ax.vlines(seq_cutoffs, 0, symbol_edge, **cutoff_style)
    for (_, tm_low, tm_high, _), (seq_low, seq_high, _), (color, marker) in zip(
        TM_BANDS, IDENTITY_BANDS, band_styles, strict=True
    ):
        ax.plot(
            [(seq_low + seq_high) / 2, symbol_edge],
            [symbol_edge, (tm_low + tm_high) / 2],
            linestyle="none",
            marker=marker,
            color=color,
            markersize=7,
            clip_on=False,
        )
    ax.set(
        xlim=(0, 1),
        ylim=(0, 1),
        xticks=[0, *seq_cutoffs, 1],
        yticks=[0, *tm_cutoffs, 1],
        xlabel="Sequence identity (%)",
        ylabel="Structural similarity (TM-score)",
    )
    ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0, symbol=""))
    ax.yaxis.set_major_formatter("{x:g}")
    ax.set_aspect("equal")
    fig.colorbar(
        image,
        cax=ax.inset_axes([0, -0.29, 1, 0.055]),
        orientation="horizontal",
        label="Pairs per cell",
    )
    identity_ax = fig.add_subplot(panels[0, 1])
    # Allow more room for the y-axis label next to the heatmap's band symbols.
    identity_ax.set_position(identity_ax.get_position().translated(0.024, 0))
    profile = baseline["identity_profile"]
    minimum_pairs = profile["minimum_pairs"]
    midpoints = (edges[:-1] + edges[1:]) / 2
    for (band, _, _, label), (color, marker) in zip(TM_BANDS, band_styles, strict=True):
        distances = np.array(
            [
                c["mean_distance"] if c["pairs"] >= minimum_pairs else np.nan
                for c in profile["bands"][band]
            ]
        )
        identity_ax.plot(
            midpoints,
            distances,
            marker=marker,
            color=color,
            lw=1.6,
            ms=4.5,
            label=label,
        )
        shown = np.flatnonzero(np.isfinite(distances))
        for i in np.flatnonzero(np.diff(shown) > 1):
            endpoints = shown[i : i + 2]
            identity_ax.plot(
                midpoints[endpoints],
                distances[endpoints],
                color=color,
                linestyle=(0, (2, 2)),
                lw=1.6,
            )
    identity_ax.set(
        xlim=(0, 1),
        ylim=(0, 0.5),
        xticks=seq_cutoffs,
        xlabel="Sequence identity (%)",
        ylabel="Average property difference\n(rank distance, 0–1)",
    )
    identity_ax.xaxis.set_major_formatter(PercentFormatter(1, decimals=0, symbol=""))
    structure_ax = fig.add_subplot(panels[0, 2], sharey=identity_ax)
    for (label, distance), (color, marker) in zip(
        structure_profile(grid, minimum_pairs), band_styles, strict=True
    ):
        structure_ax.plot(
            midpoints, distance, marker=marker, color=color, lw=1.6, ms=4.5, label=label
        )
    structure_ax.set(xlim=(0, 1), xticks=tm_cutoffs, xlabel="TM-score")
    structure_ax.xaxis.set_major_formatter("{x:g}")
    structure_ax.tick_params(axis="y", labelleft=False)
    for profile_ax in (identity_ax, structure_ax):
        profile_ax.set_xticks(np.linspace(0, 1, 11), minor=True)
        profile_ax.legend(
            frameon=False, loc="upper left", bbox_to_anchor=(0, -0.21), borderaxespad=0, fontsize=13
        )
    for letter, panel_ax in zip("ABC", (ax, identity_ax, structure_ax), strict=True):
        panel_left = panel_ax.get_position(original=True).x0
        fig.text(panel_left - 0.04, 0.925, letter, fontsize=38, va="top")
    files = save(
        fig,
        root / "figures",
        FIGURE,
        description=(
            "A shows the number of same-group domain pairs by sequence identity and TM-score. "
            "B shows mean property differences by sequence identity for three TM-score ranges. "
            "C shows mean property differences by TM-score for three sequence identity ranges."
        ),
    )
    plt.close(fig)
    return files


def build_cohort(root):
    stats, _, exports = analyze(root)
    return render_cohort(root, stats, exports, redraw=True)


def render_cohort(root, stats, exports, *, redraw=False):
    from .report import download, html_table

    if redraw:
        files = make_figures(root, stats)
        style = figure_provenance()
        manifest = dict(
            schema_version=1,
            inputs=stats["inputs"],
            config_sha256=sha256(root / "config/cohort.json"),
            stats_sha256=sha256(root / "stats/cohort.json"),
            baseline_sha256=sha256(root / "stats/cohortbaseline.json"),
            code={
                n: sha256(root / "src" / n)
                for n in (
                    "cohort.py",
                    "cohort_sources.py",
                    "cohort_report.py",
                    "coverage_sources.py",
                    "sources.py",
                    "outliers.py",
                    "noveltree_figures.py",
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
                "Observed eligible pairs / possible endpoint pairs",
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
        f"How property differences change with sequence and structural similarity, across "
        f"{stats['analyzed']['eligible_pairs']:,} pairs of domains from the same domain group. "
        "A, each pair placed by its sequence identity and its structural similarity (TM-score, "
        "where 1 means identical structures). Darker cells hold more pairs. Pale lines mark "
        "the sequence-identity and TM-score cutoffs, also labeled on the x-axes of B and C, "
        "respectively. Symbols along the right edge match the TM-score bands in B. "
        "Symbols along the top edge match the sequence-identity bands in C. "
        "B, the pair-weighted mean difference in "
        "predicted properties by sequence identity, separately for three TM-score bands. "
        "C, the same comparison by TM-score, separately for three sequence-identity bands. "
        "The difference is the average gap between the two "
        "domains' rankings within their group across six properties (hydrophobicity, pI, "
        "surface hydrophobicity, surface charge, cysteines and glycosylation motifs), from 0 "
        "(same rank) to 1 (opposite ends). Points represent bins 5 percentage points wide in B "
        "and 0.05 TM-score units wide in C. Each point requires at least "
        "100 pairs. Dashed segments in B bridge bins that fall below this minimum. Pairs share "
        "proteins, so they are not independent."
    )
    encoded = base64.b64encode((root / "figures" / f"{FIGURE}.svg").read_bytes()).decode()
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
        path = root / "figures" / f"{FIGURE}.{suffix}"
        panel += download(path.name, path.read_bytes(), mime, suffix.upper()) + " · "
    panel += "</p><p>"
    for n, directory, mime in [(n, "exports", "application/gzip") for n in exports] + [
        ("cohort.json", "stats", "application/json"),
        ("cohort_figures.json", "manifests", "application/json"),
    ]:
        panel += download(n, (root / directory / n).read_bytes(), mime, n) + " · "
    return {
        "figure_manifest_sha256": sha256(root / "manifests/cohort_figures.json")
    }, panel + "</p></section>"
