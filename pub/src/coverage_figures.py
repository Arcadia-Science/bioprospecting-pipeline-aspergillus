"""Arcadia standalone figures for cohort accounting, domains and score availability."""

from __future__ import annotations
from pathlib import Path

import numpy as np

from .coverage import MODALITIES
from .noveltree_figures import save
from .style import arcadia_style

FIGURES = ("coverage-cohort-flow", "coverage-domain-organization", "coverage-analysis-availability")
LABELS = {
    "physchem": "Physicochemical",
    "patristic": "Evolutionary distance",
    "structural": "Structural",
}


def make_coverage_figures(
    directory: Path, stats: dict, ledger: list[dict], audit: dict
) -> list[Path]:
    style = arcadia_style()
    import matplotlib.pyplot as plt
    from matplotlib.ticker import StrMethodFormatter

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-coverage-v1",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "font.size": 15,
            "axes.labelsize": 15,
            "axes.titlesize": 15,
            "xtick.labelsize": 14.5,
            "ytick.labelsize": 14.5,
            "legend.fontsize": 15,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    files = []
    fig, ax = plt.subplots(figsize=(12, 5.5))
    ax.set(xlim=(0, 1), ylim=(0, 1))
    ax.axis("off")
    c = audit["counts"]

    def box(x, y, title, n, color):
        ax.text(
            x,
            y,
            f"{title}\n{n:,} families",
            ha="center",
            va="center",
            fontsize=15,
            bbox={
                "boxstyle": "round,pad=0.6",
                "facecolor": "white",
                "edgecolor": color,
                "linewidth": 2,
            },
        )

    def arrow(a, b):
        ax.annotate(
            "",
            xy=b,
            xytext=a,
            arrowprops={"arrowstyle": "->", "color": style["axis_zero"], "linewidth": 1.5},
        )

    box(0.11, 0.80, "Inferred", c["noveltree_families"], style["nonoutlier"])
    box(0.35, 0.80, "Submitted", c["submitted"], style["nonoutlier"])
    box(0.59, 0.80, "Domain gate passed", c["gate_passed"], style["tm_kept"])
    arrow((0.20, 0.80), (0.26, 0.80))
    arrow((0.45, 0.80), (0.48, 0.80))
    ax.text(
        0.10,
        0.49,
        f"Not submitted\n{c['outside_core']:,} fail ≥4 proteins / ≥2 species\n"
        f"{c['excluded_oversized']:,} alignments exceed 700 members",
        va="top",
        fontsize=15,
    )
    ax.text(
        0.46,
        0.49,
        "Gate excluded\n"
        + "\n".join(
            f"{label}: {audit['gate_exclusion_reasons'].get(key, 0):,}"
            for key, label in [
                ("no_hits", "No CATH hits"),
                ("no_clusters", "No retained domains"),
                ("skip(too_few_structures)", "Too few structures"),
                (
                    "below_domain_member_threshold",
                    f"No domain shared by ≥{stats['gate_minimum_members']} members",
                ),
            ]
        ),
        va="top",
        fontsize=15,
    )
    for m, y in zip(MODALITIES, [0.82, 0.54, 0.26], strict=True):
        n = sum(row[m + "_scored_memberships"] > 0 for row in ledger)
        box(0.89, y, LABELS[m], n, style["tm_kept"])
        arrow((0.70, 0.76), (0.79, y))
    ax.set_title(
        "A  Family accounting · right-hand branches have at least one finite score",
        loc="left",
        pad=18,
    )
    files += save(fig, directory, FIGURES[0])
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    hist = stats["histograms"]
    for name, label, color in [
        ("domains_per_annotated_protein", "All assigned copies", style["nonoutlier"]),
        ("unambiguous_domains_per_annotated_protein", "Unambiguous copies", style["tm_kept"]),
    ]:
        h = hist[name]
        x = sorted(map(int, h))
        y = [h[str(k)] for k in x]
        axes[0, 0].step(
            x,
            y,
            where="mid",
            label=label,
            color=color,
            linestyle="--" if "unambiguous" in name else "-",
        )
    axes[0, 0].set(
        xlabel="Domain copies per annotated protein",
        ylabel="Protein memberships (log)",
        yscale="log",
        title="B  Domain organization",
    )
    axes[0, 0].legend(frameon=False)
    h = hist["members_per_base_domain"]
    x = sorted(map(int, h))
    y = [h[str(k)] for k in x]
    axes[0, 1].hist(
        x, weights=y, bins=np.geomspace(0.8, max(x) * 1.05, 30), color=style["nonoutlier"]
    )
    minimum = stats["gate_minimum_members"]
    axes[0, 1].axvline(
        minimum, color=style["axis_zero"], linestyle="--", label=f"OG gate: ≥{minimum} members"
    )
    axes[0, 1].set(
        xlabel="Distinct unambiguous members / base domain",
        ylabel="Domain groups (log)",
        xscale="log",
        yscale="log",
        title="C  Comparable group sizes",
    )
    axes[0, 1].legend(frameon=False)
    cov = stats["residue_coverage"]
    for name, label, color in [
        ("all_domains", "All assigned domains", style["nonoutlier"]),
        ("unambiguous_domains", "Unambiguous domains", style["tm_kept"]),
    ]:
        counts = np.array(cov[name])
        values = 100 * counts / counts.sum()
        axes[1, 0].stairs(
            values,
            np.array(cov["bin_edges"]) * 100,
            color=color,
            label=f"{label} (n = {counts.sum():,})",
            linestyle="--" if "unambiguous" in name else "-",
            linewidth=1.7,
        )
    axes[1, 0].set(
        xlabel="Structure-chain residues covered (%)",
        ylabel="Annotated protein memberships (%)",
        title="D  Domain coverage of annotated proteins",
        xlim=(0, 100),
    )
    axes[1, 0].legend(frameon=False)
    top = sorted(hist["cath_labels"].items(), key=lambda pair: (-pair[1], pair[0]))[:10][::-1]
    axes[1, 1].barh([k for k, _ in top], [v for _, v in top], color=style["nonoutlier"])
    axes[1, 1].set(
        xlabel="Assigned domain instances", title="E  Most frequent CATH assignment labels"
    )
    axes[1, 1].xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    files += save(fig, directory, FIGURES[1])
    plt.close(fig)

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), layout="constrained")
    groups = [
        ("Scored", ["scored"], style["tm_kept"]),
        ("Length filtered", ["length_filtered"], style["qc_hist_b"]),
        ("Ambiguous only", ["ambiguous_only"], style["qc_hist_c"]),
        ("Gate closed", ["gate_closed"], style["axis_zero"]),
        (
            "Other unavailable",
            [
                "reported_unscored",
                "absent_from_score_table",
                "score_table_missing",
                "no_scoring_group",
            ],
            style["nonoutlier"],
        ),
    ]
    denominator = stats["counts"]["parent_domain_memberships"]
    left = np.zeros(3)
    for label, states, color in groups:
        values = np.array([sum(stats["availability"][m][s] for s in states) for m in MODALITIES])
        axes[0, 0].barh(range(3), 100 * values / denominator, left=left, label=label, color=color)
        left += 100 * values / denominator
    axes[0, 0].set(
        yticks=range(3),
        yticklabels=[LABELS[m] for m in MODALITIES],
        xlim=(0, 100),
        xlabel=f"Annotated protein–domain memberships (%) · n = {denominator:,}",
        title="F  Score availability",
    )
    axes[0, 0].legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=2)
    edges = [0, 10, 20, 50, 100, 200, np.inf]
    bins = [[] for _ in range(6)]
    for row in ledger:
        bins[np.searchsorted(edges, row["original_proteins"], side="right") - 1].append(row)
    denominators = [len(b) for b in bins]
    for key, label, color in [
        ("gate_open", "Domain gate passed", style["axis_zero"]),
        *[
            (m + "_scored_memberships", LABELS[m], style[k])
            for m, k in zip(MODALITIES, ["tm_kept", "qc_hist_b", "qc_hist_c"], strict=True)
        ],
    ]:
        values = [100 * sum(bool(r[key]) for r in b) / len(b) if b else np.nan for b in bins]
        axes[0, 1].plot(
            range(6),
            values,
            marker={"domain_gate_passed": "o"}.get(
                key,
                {"Physicochemical": "s", "Evolutionary distance": "^", "Structural": "D"}.get(
                    label, "o"
                ),
            ),
            linestyle={
                "Physicochemical": "--",
                "Evolutionary distance": ":",
                "Structural": "-.",
            }.get(label, "-"),
            label=label,
            color=color,
            markersize=5,
        )
    axes[0, 1].set(
        xticks=range(6),
        xticklabels=[
            f"{label}\nn={n:,}"
            for label, n in zip(
                ["4–9", "10–19", "20–49", "50–99", "100–199", "≥200"], denominators, strict=True
            )
        ],
        xlabel="Original NovelTree proteins per submitted family",
        ylabel="Families in size bin (%)",
        ylim=(0, 103),
        title="G  Availability by family size",
    )
    axes[0, 1].legend(frameon=False, fontsize=15)
    species = stats["per_species"]
    for m, color in zip(
        MODALITIES, [style["tm_kept"], style["qc_hist_b"], style["qc_hist_c"]], strict=True
    ):
        x = [r["original_parent_memberships"] for r in species]
        y = [
            100 * r.get(m + "_scored_parent_memberships", 0) / r["original_parent_memberships"]
            for r in species
        ]
        axes[1, 0].scatter(
            x,
            y,
            label=LABELS[m],
            color=color,
            marker={"physchem": "s", "patristic": "^", "structural": "D"}[m],
            s=22,
            alpha=0.65,
        )
    axes[1, 0].set(
        xlabel="Original submitted-cohort parent memberships / species",
        ylabel="Parents with ≥1 scored domain (%)",
        title="H  Availability across species",
        ylim=(0, 103),
    )
    axes[1, 0].xaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    axes[1, 0].legend(frameon=False, fontsize=15)
    axes[1, 1].axis("off")
    counts = stats["counts"]
    known = counts["structure_counts_known_ogs"]
    axes[1, 1].text(0, 0.95, "Structure-count provenance", fontsize=15, va="top")
    axes[1, 1].text(
        0,
        0.81,
        f"Full input/structure counts recorded for {known:,} OGs.\n\n"
        f"With structure: {counts['with_structure_in_count_known_ogs']:,}\n"
        f"Without structure: {counts['without_structure_in_count_known_ogs']:,}\n"
        f"Denominator: {counts['members_in_structure_count_known_ogs']:,} members\n\n"
        f"The other {len(ledger)-known:,} OGs lack equivalent counts.\n"
        "Early-stop zeros do not establish structure absence.\n\n"
        "Score availability uses actual finite values;\n"
        "different modalities may score different copies.",
        va="top",
        linespacing=1.6,
    )
    files += save(fig, directory, FIGURES[2])
    plt.close(fig)
    return files
