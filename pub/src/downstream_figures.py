"""Arcadia family UpSet and pairwise cross-level views."""

from __future__ import annotations

from .noveltree_figures import save
from .style import arcadia_style

FIGURES = ("family-domain-upset", "case-cross-level-pairs")


def make_figures(root, stats, pairs):
    style = arcadia_style()
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-downstream-v1",
            "svg.fonttype": "path",
            "pdf.fonttype": 42,
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    files = []
    families = stats["families"]
    fig = plt.figure(figsize=(15, 7))
    gs = fig.add_gridspec(
        2, 2, width_ratios=[1, 1.8], height_ratios=[2, 1], wspace=0.5, hspace=0.15
    )
    ax = fig.add_subplot(gs[:, 0])
    states = [
        ("not_eligible", "Below NovelTree eligibility"),
        ("oversized", "Oversized; not submitted"),
        ("gate_excluded", "Did not pass domain gate"),
        ("passed_no_scores", "Gate passed; no scores"),
        ("scored_no_flags", "Scored; no recorded flags"),
        ("has_flags", "At least one recorded flag"),
    ]
    values = [families["states"].get(k, 0) for k, _ in states]
    ax.barh(range(len(states)), values, color=style["nonoutlier"])
    for i, n in enumerate(values):
        ax.text(n + 100, i, f"{n:,}", va="center", fontsize=9)
    ax.set(
        yticks=range(len(states)),
        yticklabels=[v for _, v in states],
        xlabel="OGs (exclusive states)",
        title=f"A  All {families['total']:,} inferred OGs",
        xlim=(0, max(values) * 1.23),
    )
    ax.invert_yaxis()
    bars = fig.add_subplot(gs[0, 1])
    dots = fig.add_subplot(gs[1, 1], sharex=bars)
    patterns = sorted(
        (p for p in families["patterns"] if p != "0000"),
        key=lambda p: (-families["patterns"][p], p),
    )
    counts = [families["patterns"][p] for p in patterns]
    bars.bar(range(len(patterns)), counts, color=style["tm_kept"])
    for i, n in enumerate(counts):
        bars.text(i, n + max(counts) * 0.025, f"{n:,}", ha="center", fontsize=8)
    bars.set(
        ylabel="OGs per exact combination",
        ylim=(0, max(counts) * 1.18),
        title="B  Domain-group contents of the same OGs",
    )
    bars.tick_params(axis="x", bottom=False, labelbottom=False)
    labels = [
        "Physicochemical flag",
        "Evolutionary flag",
        "Structural flag",
        "Scored domain; no flags",
    ]
    for i, pattern in enumerate(patterns):
        active = [j for j, bit in enumerate(pattern) if bit == "1"]
        dots.scatter([i] * 4, range(4), s=28, color=style["grid_muted"])
        dots.plot([i] * len(active), active, color=style["hist_kept"], linewidth=1.5)
        dots.scatter([i] * len(active), active, s=28, color=style["hist_kept"])
    dots.set(yticks=range(4), yticklabels=labels, xticks=[], ylim=(3.6, -0.6))
    none = families["patterns"].get("0000", 0)
    breakdown = "; ".join(
        f"{k.replace('_',' ')} {v:,}" for k, v in families["zero_pattern_states"].items()
    )
    fig.text(
        0.5,
        0.015,
        f"Outside all four sets: {none:,} OGs ({breakdown}).\n"
        "Sets indicate domain-group contents; sets can refer to different domains or proteins.",
        ha="center",
        fontsize=9,
    )
    fig.subplots_adjust(bottom=0.15, left=0.16, right=0.98, top=0.92)
    files += save(fig, root / "figures", FIGURES[0])
    plt.close(fig)
    fig, axes = plt.subplots(2, 2, figsize=(12, 10), layout="constrained")
    cfg = stats["rules"]
    for ax, case in zip(axes.flat, stats["cases"], strict=True):
        table = pairs[pairs.orthogroup.eq(case["og"]) & pairs.domain_label.eq(case["domain"])]
        points = ax.scatter(
            table.shorter_identity,
            table.tm_avg,
            c=table.property_rank_distance,
            cmap=style["perip_cmap"],
            vmin=0,
            vmax=1,
            s=18,
            alpha=0.8,
            linewidth=0,
        )
        for name, color, marker in [
            ("divergent_properties", style["outlier_z"], "s"),
            ("retained_properties", style["outlier_secondary"], "D"),
        ]:
            selected = table[table[name]]
            label = "Property contrast" if name == "divergent_properties" else "Property retention"
            ax.scatter(
                selected.shorter_identity,
                selected.tm_avg,
                s=40,
                facecolors="none",
                edgecolors=color,
                marker=marker,
                linewidth=0.8,
                label=f"{label}: {len(selected)} pairs",
            )
        ax.axhline(cfg["similar_structure_min"], color=style["axis_zero"], ls="--", lw=0.8)
        for x in (cfg["similar_sequence_min"], cfg["divergent_sequence_max"]):
            ax.axvline(x, color=style["axis_zero"], ls="--", lw=0.8)
        ax.set(
            xlim=(0, 1.02),
            ylim=(0, 1.02),
            xlabel="MSA matches / shorter domain length",
            ylabel="Mean pairwise TM-score",
            title=(
                f"{case['og']} / {case['domain']}\n{case['eligible_pairs']:,} pairs "
                f"from {case['eligible_members']} quality-checked members"
            ),
        )
        ax.set_aspect("equal")
        ax.legend(frameon=False, loc="lower left", fontsize=8)
    fig.colorbar(
        points,
        ax=list(axes.flat),
        label="Mean absolute domain-property rank difference (0–1)",
        shrink=0.65,
    )
    files += save(fig, root / "figures", FIGURES[1])
    plt.close(fig)
    return files
