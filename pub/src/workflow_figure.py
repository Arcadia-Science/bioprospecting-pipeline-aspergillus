"""Render the pipeline workflow schematic as a standalone 72 DPI PNG."""

from .style import BACKGROUND, BODY_SIZE, COLORS, INK, arcadia_style

WIDTH, HEIGHT = 1058, 1027
EXPORT_WIDTH = 1000


def card(ax, x, y, width, height, title, lines, *, tint=None, spacing=22):
    from matplotlib.patches import FancyBboxPatch, Rectangle

    ax.add_patch(
        FancyBboxPatch(
            (x, y),
            width,
            height,
            boxstyle="round,pad=0,rounding_size=8",
            facecolor=COLORS["White"],
            edgecolor=COLORS["Bark"],
            linewidth=0.85,
            zorder=2,
        )
    )
    if tint:
        ax.add_patch(Rectangle((x + 1, y + 10), 4, height - 20, color=COLORS[tint], lw=0, zorder=3))
    ax.text(
        x + 15, y + 11, title, fontsize=BODY_SIZE, weight="semibold", va="top", color=INK, zorder=4
    )
    for index, line in enumerate(lines):
        ax.text(
            x + 15,
            y + 38 + index * spacing,
            line,
            fontsize=BODY_SIZE,
            va="top",
            color=INK,
            zorder=4,
        )


def database(ax, x, y, width, title, records):
    from matplotlib.patches import Ellipse, Rectangle

    center = x + width / 2
    top, bottom = y + 8, y + 56
    edge = COLORS["Bark"]
    fill = COLORS["Shell"]
    ax.add_patch(Ellipse((center, bottom), width, 16, fc=fill, ec=edge, lw=0.85, zorder=2))
    ax.add_patch(Rectangle((x, top), width, bottom - top, fc=fill, ec="none", zorder=3))
    for side in (x, x + width):
        ax.plot([side, side], [top, bottom], color=edge, lw=0.85, zorder=3)
    ax.add_patch(Ellipse((center, top), width, 16, fc=COLORS["Taupe"], ec=edge, lw=0.85, zorder=4))
    ax.text(
        center,
        y + 19,
        title,
        fontsize=BODY_SIZE,
        weight="semibold",
        ha="center",
        va="top",
        zorder=5,
    )
    ax.text(center, y + 39, records, fontsize=BODY_SIZE, ha="center", va="top", zorder=5)


def method_rows(ax, x, y, rows):
    for index, (heading, *lines) in enumerate(rows):
        top = y + index * 63
        ax.text(
            x, top, heading, fontsize=BODY_SIZE, weight="semibold", va="top", color=INK, zorder=4
        )
        for line_index, line in enumerate(lines):
            ax.text(
                x,
                top + 19 + line_index * 17,
                line,
                fontsize=BODY_SIZE,
                va="top",
                color=INK,
                zorder=4,
            )


def connector(ax, *points, arrow=True):
    from matplotlib.patches import FancyArrowPatch

    if len(points) > 2 or not arrow:
        line_points = points[:-1] if arrow else points
        x, y = zip(*line_points, strict=True)
        ax.plot(x, y, color=COLORS["Forest"], lw=1.25, solid_capstyle="round", zorder=1)
    if arrow:
        ax.add_patch(
            FancyArrowPatch(
                points[-2],
                points[-1],
                arrowstyle="-|>",
                mutation_scale=11,
                shrinkA=0,
                shrinkB=0,
                color=COLORS["Forest"],
                linewidth=1.25,
                zorder=1,
            )
        )


def draw_workflow(path):
    arcadia_style()
    import matplotlib.pyplot as plt

    export_height = round(HEIGHT * EXPORT_WIDTH / WIDTH)
    fig, ax = plt.subplots(figsize=(EXPORT_WIDTH / 72, export_height / 72), dpi=72)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    ax.set(xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    ax.set_axis_off()
    database(ax, 28, 89, 175, "UniProt", "Reference proteomes")
    database(ax, 28, 174, 175, "AlphaFold DB", "Predicted structures")
    database(ax, 786, 20, 244, "TimeTree", "Estimated species split times")
    card(ax, 245, 91, 190, 60, "Choose protein sets", ["One set per sample"])
    card(ax, 481, 91, 255, 60, "NovelTree", ["Group proteins and build trees"])
    card(ax, 481, 176, 255, 60, "Get protein structures", ["Look up models by protein ID"])
    card(ax, 786, 102, 244, 59, "Date trees in NovelTree", ["Date species and family trees"])
    card(
        ax,
        786,
        176,
        244,
        60,
        "Gather each family’s data",
        ["Sequences, models and trees"],
    )
    connector(ax, (203, 121), (245, 121))
    connector(ax, (435, 121), (481, 121))
    connector(ax, (340, 151), (340, 206), arrow=False)
    connector(ax, (203, 206), (481, 206))
    connector(ax, (908, 84), (908, 102))
    connector(ax, (736, 121), (786, 121))
    connector(ax, (759, 121), (759, 206), arrow=False)
    connector(ax, (736, 206), (786, 206))
    connector(ax, (908, 161), (908, 176))

    database(ax, 28, 267, 175, "CATH50", "Reference domains")
    card(
        ax,
        250,
        257,
        516,
        98,
        "Find comparable domains",
        [
            "Match domains with Foldseek and group similar shapes",
            "Tell repeated copies apart within each protein",
            "Continue if 10 or more proteins clearly share one domain type",
        ],
        tint="Lapis",
        spacing=18,
    )
    card(
        ax,
        803,
        269,
        227,
        77,
        "Skip this family",
        ["Too few matching proteins", "Keep the counts for review"],
        spacing=17,
    )
    connector(ax, (908, 236), (908, 246), (532, 246), (532, 257))
    connector(ax, (203, 299), (250, 299))
    connector(ax, (766, 307), (803, 307))
    connector(ax, (532, 355), (532, 377), arrow=False)
    connector(ax, (188, 377), (869, 377), arrow=False)
    branch_top = 397
    branch_height = 260
    branch_bottom = branch_top + branch_height
    for x in (188, 528, 869):
        connector(ax, (x, 377), (x, branch_top))
    ax.text(544, 357, "Enough proteins", fontsize=BODY_SIZE, va="top", color=COLORS["Charcoal"])

    card(ax, 28, branch_top, 320, branch_height, "Compare protein domains", [], tint="Lapis")
    method_rows(
        ax,
        43,
        branch_top + 42,
        [
            (
                "Sequence differences",
                "MAFFT alignment and IQ-TREE tree",
                "Unusual if far from peers on the tree",
            ),
            (
                "Physical and chemical traits",
                "Isolation Forest scores traits together",
                "Unusual profiles separate in fewer splits",
            ),
            (
                "Shape differences",
                "Compare every pair with TM-align",
                "Unusual if the average TM-score is low",
            ),
        ],
    )
    card(
        ax,
        366,
        branch_top,
        324,
        branch_height,
        "Compare whole proteins",
        ["Full run only"],
        tint="Forest",
    )
    method_rows(
        ax,
        381,
        branch_top + 64,
        [
            (
                "Physical and chemical traits",
                "Isolation Forest scores whole proteins",
                "Repeat for proteins with all domain types",
            ),
            (
                "Shape and sequence similarity",
                "TM-align gives TM-scores for every pair",
                "Compare sequences using the alignment",
            ),
            (
                "Changes in tree distances",
                "Compare original and dated family trees",
                "Find pairs off the overall trend",
            ),
        ],
    )
    card(
        ax,
        707,
        branch_top,
        323,
        branch_height,
        "Extra checks",
        [
            "Compare domain trees with family trees",
            "Check how complex each alignment is",
            "Find sites where domain sequences differ",
            "Overlay domain and full-protein shapes",
        ],
        tint="Bark",
        spacing=32,
    )

    results_top = branch_bottom + 40
    results_bottom = results_top + 82
    database(ax, 28, results_top + 9, 176, "UniProt", "Gene & protein names")
    card(
        ax,
        214,
        results_top,
        320,
        82,
        "Combine domain results",
        ["Flag unusual scores (modified z ≥ 3.5)", "Keep scores and note gaps"],
        tint="Lapis",
    )
    card(
        ax,
        550,
        results_top,
        480,
        82,
        "Save results for review",
        [
            "Keep whole-protein results and extra checks",
            "Track what the pipeline could measure",
        ],
        tint="Forest",
    )
    fork = branch_bottom + 18
    connector(ax, (188, branch_bottom), (188, fork), (374, fork), (374, results_top))
    connector(ax, (204, results_top + 41), (214, results_top + 41))
    connector(ax, (528, branch_bottom), (528, fork), (790, fork), (790, results_top))
    connector(ax, (869, branch_bottom), (869, fork), (790, fork), arrow=False)

    review_top = results_bottom + 32
    card(
        ax,
        267,
        review_top,
        524,
        64,
        "Review and reporting",
        ["Browse the figures or ask questions with the MCP server"],
        tint="Bark",
    )
    merge = results_bottom + 15
    connector(ax, (374, results_bottom), (374, merge), (529, merge), (529, review_top))
    connector(ax, (790, results_bottom), (790, merge), (529, merge), arrow=False)

    follow_up_top = review_top + 102
    card(
        ax,
        28,
        follow_up_top,
        491,
        82,
        "Download family data",
        [
            "Use the orthogroup bundle downloader for saved results",
            "Export sequences, scores and available structures",
        ],
        tint="Bark",
    )
    card(
        ax,
        539,
        follow_up_top,
        491,
        82,
        "Prepare for experimental validation",
        [
            "Compare and select candidates in the Validation OG Explorer",
            "Export selections and build candidate briefs",
        ],
        tint="Bark",
    )
    fork = follow_up_top - 18
    connector(ax, (529, review_top + 64), (529, fork), arrow=False)
    connector(ax, (274, fork), (784, fork), arrow=False)
    for x in (274, 784):
        connector(ax, (x, fork), (x, follow_up_top))

    fig.savefig(path, dpi=72, facecolor=BACKGROUND, transparent=False)
    plt.close(fig)
