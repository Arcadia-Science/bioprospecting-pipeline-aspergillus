"""Run-wide saved-table comparison figures and the private audit panel."""

from __future__ import annotations
import base64
import importlib.metadata
import json

from asp_core.artifacts import sha256

from .cohort import METRICS, PATTERNS, analyze
from .noveltree_figures import save
from .sources import write_json
from .style import arcadia_style

FIGURES = ("cohort-comparison-coverage", "cohort-comparison-effects")
METRIC_LABELS = {
    "six_properties": "Six saved properties",
    "sequence_only": "Four sequence properties",
}
PATTERN_LABELS = {"contrast": "Property contrast", "retention": "Property retention"}
STATUS_LABELS = {
    "analyzed": "Analyzed (≥{minimum} eligible members)",
    "no_pair_table": "No saved pair table",
    "no_properties": "No raw properties",
    "missing_eligibility_table": "Missing eligibility table",
    "too_few_eligible_members": "Fewer than {minimum} eligible members",
    "no_eligible_pairs": "No eligible pairs",
}


def make_figures(root, stats, groups):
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
    colors = [style["tm_kept"], style["nonoutlier"]]
    maximum = max(stats["patterns"][m][p]["groups"] for m in METRICS for p in PATTERNS)
    for i, metric in enumerate(METRICS):
        vals = [stats["patterns"][metric][p]["groups"] for p in PATTERNS]
        y = np.arange(2) + (i - 0.5) * 0.34
        axes[1].barh(y, vals, height=0.30, label=METRIC_LABELS[metric], color=colors[i])
        for pos, value in zip(y, vals, strict=True):
            axes[1].text(value + max(maximum, 1) * 0.02, pos, f"{value:,}", va="center")
    axes[1].set(
        yticks=range(2),
        yticklabels=[PATTERN_LABELS[k] for k in PATTERNS],
        xlabel="Groups with ≥1 qualifying pair",
        xlim=(0, max(maximum, 1) * 1.25),
        title=f"B  Same {stats['analyzed']['groups']:,} analyzed groups; two metrics",
    )
    axes[1].invert_yaxis()
    axes[1].legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), frameon=False)
    fig.tight_layout(w_pad=3)
    files.extend(save(fig, root / "figures", FIGURES[0]))
    plt.close(fig)
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, key, title in zip(
        axes,
        ("gravy_kyte_doolittle", "isoelectric_point"),
        ("A  Domain sequence hydrophobicity (GRAVY)", "B  Domain isoelectric point (pI)"),
        strict=True,
    ):
        arrays = [
            [
                r["six_properties"][p]["median_abs_differences"][key]
                for r in groups
                if r["status"] == "analyzed" and r["six_properties"][p]["pairs"]
            ]
            for p in PATTERNS
        ]
        for i, values in enumerate(arrays):
            if values:
                ax.boxplot(
                    [values],
                    positions=[i],
                    widths=0.45,
                    whis=(5, 95),
                    showfliers=False,
                    patch_artist=True,
                    boxprops={"facecolor": colors[0]},
                    medianprops={"color": "black"},
                )
        ax.set(
            xticks=[0, 1],
            xticklabels=[
                f"{PATTERN_LABELS[p]}\n{len(a):,} groups"
                for p, a in zip(PATTERNS, arrays, strict=True)
            ],
            ylabel="Within-group median absolute pair difference",
            title=title,
            ylim=(0, None),
        )
    fig.text(
        0.5,
        0.01,
        "Six-property rule. Boxes: middle 50% of group medians; whiskers: 5th–95th percentiles.\n"
        "Each qualifying domain group contributes once; these are descriptive "
        "distributions, not confidence intervals.",
        ha="center",
        fontsize=15,
    )
    fig.tight_layout(rect=(0, 0.10, 1, 1), w_pad=3)
    files.extend(save(fig, root / "figures", FIGURES[1]))
    plt.close(fig)
    return files


def build_cohort(root):
    from .report import download, html_table

    stats, groups, exports = analyze(root)
    files = make_figures(root, stats, groups)
    style = json.loads((root / "manifests/noveltree_figures.json").read_text())
    manifest = dict(
        schema_version=1,
        inputs=stats["inputs"],
        config_sha256=sha256(root / "config/cohort.json"),
        stats_sha256=sha256(root / "stats/cohort.json"),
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
        "discoveries or functions.",
        "Raw effects for pairs satisfying the six-property contrast or retention rule. Each domain "
        "group contributes its median absolute pair difference once, so large groups "
        "do not dominate "
        "by contributing many more pairs. Boxes show the middle 50% of group medians, lines their "
        "median, and whiskers the 5th–95th percentiles; extremes outside whiskers are not drawn. "
        "The categories contain different, potentially overlapping groups. "
        "These summaries describe model-derived properties, without biological importance "
        "thresholds.",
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
        f"Contrast: identity ≥{cfg['similar_sequence_min']}, "
        f"TM ≥{cfg['similar_structure_min']}, positive distance "
        f"≥within-group quantile {cfg['property_far_quantile']}. "
    )
    panel += (
        f"Retention: identity ≤{cfg['divergent_sequence_max']}, "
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
    panel += "plus one illustrative pair per group, metric and pattern (largest contrast distance "
    panel += "or smallest retention distance; identifier order breaks ties). These examples are "
    panel += "not an experimentally vetted shortlist.</p><p>"
    for n, directory, mime in [(n, "exports", "application/gzip") for n in exports] + [
        ("cohort.json", "stats", "application/json"),
        ("cohort_figures.json", "manifests", "application/json"),
    ]:
        panel += download(n, (root / directory / n).read_bytes(), mime, n) + " · "
    return {
        "figure_manifest_sha256": sha256(root / "manifests/cohort_figures.json")
    }, panel + "</p></section>"
