"""Run-wide saved-table comparison figures and the private audit panel."""

from __future__ import annotations
import base64
import importlib.metadata
import json

from asp_core.artifacts import sha256

from .cohort import METRICS, PATTERNS, analyze
from .noveltree_figures import save
from .plot_export import figure_provenance
from .sources import write_json
from .style import arcadia_style, positive_count_colormap

FIGURES = ("cohort-comparison-coverage", "pair-decoupling", "pair-rule-checks")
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
METRIC_LABELS = {
    "six_properties": "Sequence + surface (6)",
    "sequence_only": "Sequence only (4)",
}
PATTERN_LABELS = {
    "contrast": "Similar sequences, larger property differences",
    "retention": "Divergent sequences, smaller property differences",
}
STATUS_LABELS = {
    "analyzed": "Analyzed (≥{minimum} eligible members)",
    "no_pair_table": "No saved pair table",
    "no_properties": "No raw properties",
    "missing_eligibility_table": "Missing eligibility table",
    "too_few_eligible_members": "Fewer than {minimum} eligible members",
    "no_eligible_pairs": "No eligible pairs",
}


def make_figures(root, stats):
    style = arcadia_style()
    import matplotlib.pyplot as plt
    import numpy as np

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
    files = []
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw={"width_ratios": [1.15, 1]})
    states = [k for k in STATUS_LABELS if stats["statuses"].get(k, 0)]
    values = [stats["statuses"][k] for k in states]
    axes[0].barh(range(len(states)), values, color=style["nonoutlier"])
    for i, value in enumerate(values):
        axes[0].text(value + max(values) * 0.02, i, f"{value:,}", va="center")
    axes[0].set(
        yticks=range(len(states)),
        yticklabels=[
            STATUS_LABELS[k].format(minimum=stats["rules"]["minimum_members"]) for k in states
        ],
        xlabel="Exact-domain groups (exclusive states)",
        xlim=(0, max(values) * 1.23),
        title="A  Availability of saved comparisons",
    )
    axes[0].invert_yaxis()
    colors = [style["neutral_dark"], style["neutral"]]
    maximum = max(stats["patterns"][m][p]["groups"] for m in METRICS for p in PATTERNS)
    for i, metric in enumerate(METRICS):
        vals = [stats["patterns"][metric][p]["groups"] for p in PATTERNS]
        y = np.arange(2) + (i - 0.5) * 0.34
        axes[1].barh(y, vals, height=0.30, label=METRIC_LABELS[metric], color=colors[i])
        for pos, value in zip(y, vals, strict=True):
            axes[1].text(value + max(maximum, 1) * 0.02, pos, f"{value:,}", va="center")
    axes[1].set(
        yticks=range(2),
        yticklabels=[PATTERN_LABELS[k].replace(", ", ",\n") for k in PATTERNS],
        xlabel="Groups with ≥1 qualifying pair",
        xlim=(0, max(maximum, 1) * 1.25),
        title=f"B  Same {stats['analyzed']['groups']:,} analyzed groups; two metrics",
    )
    axes[1].invert_yaxis()
    axes[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), frameon=False)
    fig.tight_layout(w_pad=3)
    files.extend(save(fig, root / "figures", FIGURES[0]))
    plt.close(fig)
    baseline = json.loads((root / "stats/cohortbaseline.json").read_text())
    files.extend(decoupling(fig_style=style, stats=stats, root=root, baseline=baseline))
    return files


def quantile_box(ax, x, q, color, width=0.32):
    import matplotlib.pyplot as plt

    ax.add_patch(
        plt.Rectangle((x - width / 2, q["0.25"]), width, q["0.75"] - q["0.25"], color=color, lw=0)
    )
    ax.plot([x, x], [q["0.05"], q["0.25"]], color=color, lw=1)
    ax.plot([x, x], [q["0.75"], q["0.95"]], color=color, lw=1)
    ax.plot([x - width / 2, x + width / 2], [q["0.5"]] * 2, color="black", lw=1.2)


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
        FIGURES[1],
        description=(
            "A shows the number of same-group domain pairs by sequence identity and TM-score. "
            "B shows mean property differences by sequence identity for three TM-score ranges. "
            "C shows mean property differences by TM-score for three sequence identity ranges."
        ),
    )
    plt.close(fig)
    files += rule_checks(style, stats, root, baseline)
    return files


def rule_checks(style, stats, root, baseline):
    """Summarize raw property differences after applying the two pair rules."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    fig = plt.figure(figsize=(14, 5.6))
    bottom = fig.add_gridspec(1, 3, left=0.08, right=0.97, top=0.88, bottom=0.3, wspace=0.9)
    for col, (key, label) in enumerate(
        (("gravy_kyte_doolittle", "GRAVY"), ("isoelectric_point", "pI"))
    ):
        ax = fig.add_subplot(bottom[0, col])
        for i, pattern in enumerate(PATTERNS):
            p = {
                **stats["patterns"]["six_properties"][pattern],
                **baseline["patterns"]["six_properties"][pattern],
            }
            for j, (field, color) in enumerate(
                (
                    (
                        "group_median_abs_differences",
                        style["high"] if pattern == "contrast" else style["low"],
                    ),
                    ("group_background_median_abs_differences", style["nonoutlier"]),
                )
            ):
                quantile_box(ax, i * 1.5 + j * 0.6, p[field][key], color)
        ax.set(
            xticks=[0.3, 1.8],
            xticklabels=["Identity\n≥80%", "Identity\n≤30%"],
            xlim=(-0.4, 2.5),
            ylabel=f"Difference in {label}\n(group median)",
            title=f"{'AB'[col]}  {label} differences",
        )
        ax.set_ylim(0, None)
    fig.legend(
        handles=[
            Patch(color=style["high"], label="Selected: similar sequences,\nlarger differences"),
            Patch(color=style["low"], label="Selected: different sequences,\nsmaller differences"),
            Patch(
                color=style["nonoutlier"],
                label="All pairs meeting the same\nidentity and TM criteria",
            ),
        ],
        frameon=False,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.0),
        ncol=3,
    )
    ax = fig.add_subplot(bottom[0, 2])
    rows = []
    for pattern in PATTERNS:
        shift = baseline["patterns"]["six_properties"][pattern]["group_median_minus_background"]
        for key, label in (("gravy_kyte_doolittle", "GRAVY"), ("isoelectric_point", "pI")):
            s = shift[key]
            n = s["groups_above"] + s["groups_equal"] + s["groups_below"]
            good = s["groups_above"] if pattern == "contrast" else s["groups_below"]
            rows.append(
                (
                    f"Identity {'≥80%' if pattern == 'contrast' else '≤30%'} · {label}",
                    100 * good / n,
                )
            )
    ax.barh(range(len(rows)), [r[1] for r in rows], color=[style["high"]] * 2 + [style["low"]] * 2)
    for i, (_, v) in enumerate(rows):
        ax.text(v + 1.5, i, f"{v:.0f}%", va="center", fontsize=13)
    ax.set(
        yticks=range(len(rows)),
        yticklabels=[r[0] for r in rows],
        xlim=(0, 115),
        xlabel="Groups where it holds (%)",
        title="C  Agreement with ranks",
    )
    ax.invert_yaxis()
    files = save(fig, root / "figures", FIGURES[2])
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
    panel += "<p>This broader screen uses raw saved domain properties and saved pair similarities. "
    panel += "It does not apply the four worked examples’ model-confidence or full-protein checks. "
    panel += (
        "Surface properties include all modeled residues passing the original surface criterion. "
    )
    panel += (
        "The sequence-only sensitivity analysis uses exactly the same members and pairs, excluding "
    )
    panel += (
        "the two surface features from the distance. Missing surface values still exclude a member "
    )
    panel += "from both metrics; this isolates metric choice rather than expanding coverage.</p>"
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
    captions = [
        "Left: exclusive availability and eligibility states for every exact-domain context with "
        "a raw property or pair table. Right: groups with at least one qualifying pair under each "
        "metric; groups may appear in both pattern categories. Both metrics use the same eligible "
        "members and observed pairs. Bars count domain groups, not independent "
        "discoveries or functions. Sequence only (4) uses domain hydrophobicity (GRAVY), "
        "predicted isoelectric point (pI), cysteine fraction and predicted N-glycosylation motif "
        "density. Sequence + surface (6) also includes surface hydrophobicity and the charged "
        "fraction of the surface. This sensitivity comparison tests the effect of including "
        "surface properties without changing the member or pair cohort.",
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
        "proteins, so they are not independent.",
        "The two pair rules select pairs by their rank within each domain group. This check asks "
        "how the selected pairs compare in original units. A–B, the typical difference in "
        "hydrophobicity (GRAVY) and predicted pI for selected pairs (red, blue) and for all pairs "
        "in the same groups with the same identity and TM-score range (grey). Boxes span the "
        "middle half of groups and whiskers the 5th–95th percentiles. C, the share of groups in "
        "which the selected pairs differ more (red) or less (blue) than that background. "
        "Selected pairs are part of the background. GRAVY and pI also contribute to the score "
        "used to select the pairs, so these comparisons describe the output of the rules.",
    ]
    for name, caption in zip(FIGURES, captions, strict=True):
        encoded = base64.b64encode((root / "figures" / f"{name}.svg").read_bytes()).decode()
        panel += (
            f'<figure style="margin:24px 0"><img alt="{name}" style="width:100%;height:auto" '
            f'src="data:image/svg+xml;base64,{encoded}"><figcaption>{caption}'
            "</figcaption></figure><p>"
        )
        for suffix, mime in (
            ("svg", "image/svg+xml"),
            ("pdf", "application/pdf"),
            ("png", "image/png"),
        ):
            p = root / "figures" / f"{name}.{suffix}"
            panel += download(p.name, p.read_bytes(), mime, suffix.upper()) + " · "
        panel += "</p>"
    panel += html_table(
        [
            "Metric",
            "Pattern",
            "Pairs / sequence-structure eligible pairs",
            "Member-domains",
            "Domain groups",
            "OGs",
        ],
        [
            [
                METRIC_LABELS[m],
                PATTERN_LABELS[p],
                f"{r['pairs']:,} / {r['sequence_structure_pairs']:,}",
                r["member_domains"],
                r["groups"],
                r["ogs"],
            ]
            for m in METRICS
            for p in PATTERNS
            for r in [stats["patterns"][m][p]]
        ],
    )
    panel += (
        "<p>Member-domains count distinct endpoints within exact groups, summed across groups; "
    )
    panel += "one protein may contribute multiple domains. Pair counts share endpoints and are not "
    panel += (
        "independent samples. The same pair need not pass both metrics "
        "even when its group does.</p>"
    )
    panel += html_table(
        ["Pattern", "Same pairs passing both metrics", "Groups with ≥1 shared pair", "OGs"],
        [
            [
                PATTERN_LABELS[p],
                stats["overlap"][p]["pairs"],
                stats["overlap"][p]["groups"],
                stats["overlap"][p]["ogs"],
            ]
            for p in PATTERNS
        ],
    )
    panel += "<details><summary>Eligibility, distance rules and TM sensitivity</summary>"
    panel += (
        "<p>Exact domain labels (including copy suffixes), raw-property IDs and spans must match "
    )
    panel += (
        "the assignment manifest. Members must have an unambiguous structured assignment, finite "
    )
    panel += (
        "physicochemical and rescaled structural scores, no structural length-filter flag, and "
    )
    panel += (
        f"finite values for all six properties. Groups require at least "
        f"{stats['rules']['minimum_members']} eligible members. "
    )
    panel += (
        "Scores are eligibility evidence, not requirements to be an outlier. This does not screen "
    )
    panel += (
        "full-protein lengths or confidence. Saved identity is MSA matches " "divided by shorter "
    )
    panel += (
        "ungapped length; it is not independently recomputed from alignments "
        "in this broad analysis. "
    )
    panel += "TM is checked against the mean of both chain normalizations. Missing similarities or "
    panel += "absent pairs are excluded, not imputed.</p>"
    cfg = stats["rules"]
    panel += (
        "<p>Six features: sequence GRAVY, pI, surface GRAVY, surface charged fraction, cysteine "
    )
    panel += (
        "fraction and N-glycosylation sequon density. Each feature uses tied midranks normalized "
    )
    panel += "as (rank−1)/(N−1) among eligible members. Distance is mean absolute rank difference. "
    panel += "Constants contribute zero; all-constant metrics cannot produce either pattern. "
    panel += (
        f"{PATTERN_LABELS['contrast']}: identity ≥{cfg['similar_sequence_min']}, "
        f"TM ≥{cfg['similar_structure_min']}, positive distance "
        f"≥within-group quantile {cfg['property_far_quantile']}. "
    )
    panel += (
        f"{PATTERN_LABELS['retention']}: identity ≤{cfg['divergent_sequence_max']}, "
        f"TM ≥{cfg['similar_structure_min']}, "
        f"distance ≤quantile {cfg['property_close_quantile']}. "
    )
    panel += (
        "Quantiles use all observed eligible pairs per group (linear interpolation), with tied "
    )
    panel += (
        "boundary values included. These relative cutoffs do not impose an absolute effect size "
    )
    panel += "or establish function, conservation or convergence.</p>"
    panel += html_table(
        ["Metric", "Pattern", "Minimum TM", "Pairs", "Domain groups"],
        [
            [METRIC_LABELS[m], PATTERN_LABELS[p], tm, row["pairs"], row["groups"]]
            for m in METRICS
            for p in PATTERNS
            for tm, row in stats["patterns"][m][p]["tm_sensitivity"].items()
        ],
    )
    panel += (
        "</details><p>Downloads include every context’s eligibility/status and pattern counts, "
    )
    panel += "plus one illustrative pair per group, metric and pattern (largest property distance "
    panel += (
        "for similar sequences or smallest for divergent sequences; identifier order breaks ties). "
    )
    panel += "These examples are not an experimentally vetted shortlist.</p><p>"
    for n, directory, mime in [(n, "exports", "application/gzip") for n in exports] + [
        ("cohort.json", "stats", "application/json"),
        ("cohort_figures.json", "manifests", "application/json"),
    ]:
        panel += download(n, (root / directory / n).read_bytes(), mime, n) + " · "
    return {
        "figure_manifest_sha256": sha256(root / "manifests/cohort_figures.json")
    }, panel + "</p></section>"
