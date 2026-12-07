"""Render the pipeline workflow schematic as a standalone 72 DPI PNG."""

from .style import BACKGROUND, BASE_DPI, BODY_FONT, BODY_SIZE, COLORS, INK, arcadia_style

WIDTH, HEIGHT = 1000, 860
ANALYSIS_ROW_SPACING = 52
WORKFLOW_EXPORT = "figures/WORKFLOW.png"
WORKFLOW_MANIFEST = "manifests/workflow_figures.json"


def build_workflow_figure(root):
    from pathlib import Path

    from asp_core.artifacts import sha256

    from .plot_export import figure_provenance
    from .sources import write_json

    path = root / WORKFLOW_EXPORT
    path.parent.mkdir(parents=True, exist_ok=True)
    draw_workflow(path)
    source = Path(__file__)
    write_json(
        root / WORKFLOW_MANIFEST,
        {
            "schema_version": 1,
            "code": {source.name: sha256(source)},
            "figure_files": {path.name: {"sha256": sha256(path), "bytes": path.stat().st_size}},
            **figure_provenance(),
        },
    )


def card_background(ax, x, y, width, height):
    from matplotlib.patches import FancyBboxPatch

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


def card(ax, x, y, width, height, title, lines=(), *, spacing=22, title_at_top=False):
    card_background(ax, x, y, width, height)
    title_at_top = title_at_top or bool(lines)
    title_y = y + 11 if title_at_top else y + height / 2
    ax.text(
        x + (15 if title_at_top else width / 2),
        title_y,
        title,
        fontsize=BODY_SIZE,
        weight="semibold",
        ha="left" if title_at_top else "center",
        va="top" if title_at_top else "center",
        color=INK,
        zorder=4,
    )
    for index, line in enumerate(lines):
        ax.text(
            x + 15,
            y + 38 + title.count("\n") * 18 + index * spacing,
            line,
            fontsize=BODY_SIZE,
            va="top",
            color=INK,
            zorder=4,
        )


def database(ax, x, y, width, title):
    from matplotlib.patches import Ellipse, Rectangle

    card_background(ax, x, y, width, 46)
    x += 12
    icon_width = 18
    center = x + icon_width / 2
    top, bottom = y + 13, y + 33
    edge = COLORS["Bark"]
    fill = COLORS["Shell"]
    ax.add_patch(Ellipse((center, bottom), icon_width, 7, fc=fill, ec=edge, lw=0.85, zorder=3))
    ax.add_patch(Rectangle((x, top), icon_width, bottom - top, fc=fill, ec="none", zorder=3))
    for side in (x, x + icon_width):
        ax.plot([side, side], [top, bottom], color=edge, lw=0.85, zorder=3)
    ax.add_patch(
        Ellipse((center, top), icon_width, 7, fc=COLORS["Taupe"], ec=edge, lw=0.85, zorder=4)
    )
    ax.text(
        x + icon_width + 9,
        y + 23,
        title,
        fontsize=BODY_SIZE,
        weight="semibold",
        va="center",
        color=INK,
        zorder=5,
    )


def stage_label(ax, top, bottom, title):
    ax.plot([164, 164], [top, bottom], color=COLORS["Chateau"], lw=1.3)
    ax.text(
        18, (top + bottom) / 2, title, fontsize=BODY_SIZE, weight="semibold", va="center", color=INK
    )


def screen_pills(ax, x, y, width, style):
    from matplotlib.patches import FancyBboxPatch

    for index, (label, tool, role) in enumerate(
        (
            ("Evolutionary distance", "MAFFT and IQ-TREE", "screen_patristic"),
            ("Physicochemical properties", "Isolation Forest", "screen_physchem"),
            ("Structural similarity", "TM-align", "screen_structural"),
        )
    ):
        top = y + ANALYSIS_ROW_SPACING * index
        ax.add_patch(
            FancyBboxPatch(
                (x, top),
                width,
                27,
                boxstyle="round,pad=0,rounding_size=13.5",
                facecolor=style[role],
                alpha=0.65,
                edgecolor="none",
                zorder=3,
            )
        )
        ax.text(
            x + width / 2,
            top + 13.5,
            label,
            ha="center",
            va="center",
            weight="medium",
            color=COLORS["Black"],
            zorder=4,
        )
        ax.text(x + width / 2, top + 40, tool, ha="center", va="center", color=INK, zorder=4)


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
    style = arcadia_style()
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(WIDTH / BASE_DPI, HEIGHT / BASE_DPI), dpi=BASE_DPI)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    ax.set(xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    ax.set_axis_off()

    stage_label(ax, 18, 126, "Proteome selection\nand NovelTree")
    stage_label(ax, 151, 662, "Bioprospecting\npipeline")
    stage_label(ax, 686, 839, "Data exploration\nand export")

    database(ax, 185, 76, 158, "UniProt\nproteomes")
    card(ax, 365, 76, 145, 46, "Select proteomes")
    card(ax, 533, 76, 195, 46, "NovelTree families\nand trees")
    database(ax, 792, 18, 149, "TimeTree")
    card(ax, 753, 76, 227, 46, "Date species and family trees")

    database(ax, 365, 162, 145, "AlphaFold DB")
    card(ax, 533, 162, 205, 46, "Retrieve protein structures")
    card(ax, 753, 162, 227, 46, "Gather family inputs")
    connector(ax, (343, 99), (365, 99))
    connector(ax, (510, 99), (533, 99))
    connector(ax, (728, 99), (753, 99))
    connector(ax, (866.5, 64), (866.5, 76))
    connector(ax, (437.5, 122), (437.5, 162))
    connector(ax, (510, 185), (533, 185))
    connector(ax, (738, 185), (753, 185))
    connector(ax, (630.5, 122), (630.5, 141), (800, 141), (800, 162))
    connector(ax, (866.5, 122), (866.5, 162))

    database(ax, 185, 256, 150, "CATH50")
    card(
        ax,
        374,
        231,
        510,
        102,
        "Find comparable domains",
        (
            "• Match domains with Foldseek and group similar shapes",
            "• Tell repeated copies apart within each protein",
            "• Continue if 10 or more proteins clearly share one domain type",
        ),
        spacing=19,
    )
    connector(ax, (866.5, 208), (866.5, 219), (629, 219), (629, 231))
    connector(ax, (335, 279), (374, 279))

    branch_top = 370
    branch_bottom = 570
    branch_height = branch_bottom - branch_top
    first_row = branch_top + 38
    connector(ax, (629, 333), (629, 351), arrow=False)
    connector(ax, (311.5, 351), (852, 351), arrow=False)
    for x in (311.5, 580.5, 852):
        connector(ax, (x, 351), (x, branch_top))
    card(ax, 185, branch_top, 253, branch_height, "Compare protein domains", title_at_top=True)
    screen_pills(ax, 202.5, first_row, 218, style)
    for left, width, title, analyses in (
        (
            453,
            255,
            "Compare whole proteins\n(full mode)",
            (
                "Original and dated\ntree distances",
                "Physicochemistry\n(Isolation Forest)",
                "Structural and sequence\nsimilarity",
            ),
        ),
        (
            724,
            256,
            "Additional analyses",
            (
                "Compare domain trees with\nfamily trees",
                "Check alignment complexity",
                "Find variable residues across\ndomains",
            ),
        ),
    ):
        card(ax, left, branch_top, width, branch_height, title, title_at_top=True)
        for index, label in enumerate(analyses):
            ax.text(
                left + 15,
                first_row + 24 + ANALYSIS_ROW_SPACING * index,
                label,
                va="center",
                color=INK,
                zorder=4,
            )

    database(ax, 185, 610, 158, "UniProt\nannotations")
    card(ax, 357, 610, 293, 46, r"Join domain flags (modified $\mathbfit{z}$ ≥ 3.5)")
    card(ax, 670, 610, 310, 46, "Save analyses and coverage")
    connector(ax, (311.5, 570), (311.5, 590), (503.5, 590), (503.5, 610))
    connector(ax, (343, 633), (357, 633))
    connector(ax, (580.5, 570), (580.5, 590), (825, 590), (825, 610))
    connector(ax, (852, 570), (852, 590), (825, 590), arrow=False)

    card(ax, 340, 696, 485, 46, "Review results in figures or through MCP")
    connector(ax, (503.5, 656), (503.5, 676), (582.5, 676), (582.5, 696))
    connector(ax, (825, 656), (825, 676), (582.5, 676), arrow=False)

    card(ax, 185, 789, 375, 48, "Download orthogroup bundles")
    card(ax, 580, 789, 400, 48, "Select candidates in the Validation OG Explorer")
    connector(ax, (582.5, 742), (582.5, 765), arrow=False)
    connector(ax, (372.5, 765), (780, 765), arrow=False)
    for x in (372.5, 780):
        connector(ax, (x, 765), (x, 789))

    with plt.rc_context({"mathtext.bfit": f"{BODY_FONT}:style=italic:weight=semibold"}):
        fig.savefig(path, dpi=BASE_DPI, facecolor=BACKGROUND, transparent=False)
    plt.close(fig)
