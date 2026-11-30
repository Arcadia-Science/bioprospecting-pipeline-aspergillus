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

FIGURES = ("cohort-comparison-coverage", "pair-decoupling")
METRIC_LABELS = {
    "six_properties": "Sequence + surface (6)",
    "sequence_only": "Sequence only (4)",
}
MIN_GRID_PAIRS = 100  # sparser cells are shaded as not evaluable in the distance map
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


def decoupling(fig_style, stats, root, baseline):
    """Main figure: sequence/structure similarity versus property similarity, run-wide."""
    import matplotlib.pyplot as plt
    import numpy as np
    from matplotlib.colors import LogNorm, Normalize

    style = fig_style
    rules = stats["rules"]
    grid = baseline["similarity_grid"]
    edges = np.asarray(grid["edges"])
    counts = np.asarray(grid["pairs"], dtype=float)
    distance = np.array(
        [[np.nan if v is None else v for v in row] for row in grid["mean_six_property_distance"]]
    )
    distance[counts < MIN_GRID_PAIRS] = np.nan
    fig = plt.figure(figsize=(14, 11.5))
    outer = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.6, wspace=0.75)

    def rule_boxes(ax):
        lo, hi = rules["divergent_sequence_max"], rules["similar_sequence_min"]
        tm = rules["similar_structure_min"]
        for x0, x1, color, label in (
            (0, lo, style["low"], "Retention zone"),
            (hi, 1, style["high"], "Contrast zone"),
        ):
            ax.add_patch(
                plt.Rectangle((x0, tm), x1 - x0, 1 - tm, fill=False, ec=color, lw=1.8, label=label)
            )
        ax.set(
            xlim=(0, 1), ylim=(0, 1), xlabel="Domain sequence identity", ylabel="Pairwise TM-score"
        )
        ax.set_aspect("equal")

    ax = fig.add_subplot(outer[0, 0])
    masked = np.ma.masked_equal(counts.T, 0)
    image = ax.pcolormesh(edges, edges, masked, cmap=style["count_cmap"], norm=LogNorm())
    rule_boxes(ax)
    ax.set_title(f"A  Eligible pairs ({int(counts.sum()):,})")
    fig.colorbar(image, cax=ax.inset_axes([1.08, 0, 0.055, 1]), label="Pairs per cell")
    ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.34), ncol=1)
    ax = fig.add_subplot(outer[0, 1])
    from matplotlib.patches import Patch, Rectangle

    # Same neutral ramp as panel A; sparse cells are left empty over a hatched
    # background so "not evaluable" can't be read as a low distance.
    ax.add_patch(
        Rectangle(
            (0, 0),
            1,
            1,
            facecolor="none",
            edgecolor=style["neutral"],
            hatch="///",
            linewidth=0,
            zorder=0,
        )
    )
    cmap = style["count_cmap"].copy()
    cmap.set_bad((0, 0, 0, 0))
    image = ax.pcolormesh(
        edges,
        edges,
        np.ma.masked_invalid(distance.T),
        cmap=cmap,
        norm=Normalize(vmin=0, vmax=0.5),
        zorder=1,
    )
    rule_boxes(ax)
    ax.set_title("B  Mean property-rank distance")
    fig.colorbar(image, cax=ax.inset_axes([1.08, 0, 0.055, 1]), label="Mean absolute rank distance")
    ax.legend(
        handles=[
            Patch(
                facecolor="none",
                edgecolor=style["neutral"],
                hatch="///",
                label=f"Fewer than {MIN_GRID_PAIRS} pairs (not shown)",
            )
        ],
        frameon=False,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.34),
    )
    ax = fig.add_subplot(outer[0, 2])
    total = stats["analyzed"]["groups"]
    for pos, pattern, label, color in [
        (0, "contrast", "Similar proteins,\ncontrasting properties", style["high"]),
        (1.25, "retention", "Divergent sequences,\nretained properties", style["low"]),
    ]:
        count = stats["patterns"]["six_properties"][pattern]["groups"]
        value = 100 * count / total
        ax.barh(pos, value, height=0.24, color=color)
        ax.text(0, pos - 0.25, label, ha="left", va="bottom")
        ax.text(value + 2, pos, f"{value:.0f}%", va="center")
    ax.set(
        yticks=[],
        xlim=(0, 100),
        xlabel=f"Domain groups (%)\n(n = {total:,})",
        title="C  How common are these patterns?",
    )
    ax.spines["left"].set_visible(False)
    ax.set_box_aspect(1)
    ax.set_ylim(1.65, -0.9)
    for col, (key, label) in enumerate(
        (("gravy_kyte_doolittle", "GRAVY"), ("isoelectric_point", "pI"))
    ):
        ax = fig.add_subplot(outer[1, col])
        positions = []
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
                x = i * 1.5 + j * 0.6
                quantile_box(ax, x, p[field][key], color)
                positions.append(x)
        ax.set(
            xticks=[0.3, 1.8],
            xticklabels=["Contrast", "Retention"],
            xlim=(-0.4, 2.5),
            ylabel=f"Within-group median |Δ {label}|",
            title=f"{'DE'[col]}  Raw {label} differences",
        )
        if col == 0:
            from matplotlib.patches import Patch

            ax.legend(
                handles=[
                    Patch(color=style["high"], label="Contrast pairs"),
                    Patch(color=style["low"], label="Retention pairs"),
                    Patch(color=style["nonoutlier"], label="Matched pairs (same sequence/TM rule)"),
                ],
                frameon=False,
                loc="upper center",
                bbox_to_anchor=(1.25, -0.12),
                ncol=3,
                fontsize=13,
            )
        ax.set_ylim(0, None)
    ax = fig.add_subplot(outer[1, 2])
    rows = []
    for pattern in PATTERNS:
        shift = baseline["patterns"]["six_properties"][pattern]["group_median_minus_background"]
        for key, label in (("gravy_kyte_doolittle", "GRAVY"), ("isoelectric_point", "pI")):
            s = shift[key]
            n = s["groups_above"] + s["groups_equal"] + s["groups_below"]
            good = s["groups_above"] if pattern == "contrast" else s["groups_below"]
            rows.append(
                (f"{PATTERN_LABELS[pattern].split()[1].capitalize()} · {label}", 100 * good / n)
            )
    ax.barh(
        range(len(rows)),
        [r[1] for r in rows],
        color=[style["high"]] * 2 + [style["low"]] * 2,
    )
    for i, (_, v) in enumerate(rows):
        ax.text(v + 1.5, i, f"{v:.0f}%", va="center", fontsize=13)
    ax.set(
        yticks=range(len(rows)),
        yticklabels=[r[0] for r in rows],
        xlim=(0, 115),
        xlabel="Groups in expected direction (%)",
        title="F  Selected vs matched medians",
    )
    ax.invert_yaxis()
    fig.subplots_adjust(left=0.08, right=0.97, top=0.95, bottom=0.08)
    files = save(fig, root / "figures", FIGURES[1])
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
        "Run-wide comparison of 30.6 million eligible pairs in 10,647 exact-domain groups. "
        "A, eligible pairs by domain sequence identity (MSA matches / shorter domain) and "
        "pairwise TM-score (mean of both normalizations), 0.05-wide cells; boxes mark the "
        "contrast (identity ≥0.8, TM ≥0.8) and retention (identity ≤0.3, TM ≥0.8) zones. "
        "B, mean six-property rank distance per cell, using within-group midranks, on the same "
        "neutral palette as A (darker cells are more different; scale capped at 0.5); "
        "hatched cells have fewer than 100 pairs. C, percentage of analyzed domain groups "
        "containing at least one qualifying pair, using all six properties: domain hydrophobicity "
        "(GRAVY), predicted isoelectric point (pI), cysteine fraction, predicted N-glycosylation "
        "motif density, surface hydrophobicity and the charged fraction of the surface. "
        "Similar proteins, contrasting properties: similar sequences and structures with "
        "different predicted properties. Divergent sequences, retained properties: divergent "
        "sequences with similar structures and predicted properties. Groups can contain both "
        "patterns, so the percentages must not be added. These are domain-level comparisons, "
        "not full-protein measurements or validated functional differences. The supplementary "
        "cohort-coverage figure compares the four- and six-property results on the same cohort. "
        "D–E, per-group median absolute GRAVY and pI differences for rule-selected pairs "
        "and for all pairs in the same group that pass the rule's sequence and structure "
        "criteria; boxes span the 25th–75th percentiles of groups, whiskers the 5th–95th. "
        "F, share of groups in which the rule-selected median exceeds (contrast) or falls below "
        "(retention) the matched median. Selected pairs are included in the background; "
        "these descriptive contrasts are conditioned on property-based selection, not "
        "independent validation. Pairs share proteins and are not independent.",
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
