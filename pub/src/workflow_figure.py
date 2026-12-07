"""Render the pipeline workflow schematic as a standalone 72 DPI PNG."""

from .style import BACKGROUND, BASE_DPI, BODY_SIZE, COLORS, INK, arcadia_style

WIDTH, HEIGHT = 1058, 790
EXPORT_WIDTH = 1000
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


def card(ax, x, y, width, height, title, lines=(), *, tint=None, spacing=22):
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
    title_y = y + 11 if lines else y + height / 2
    ax.text(
        x + 15,
        title_y,
        title,
        fontsize=BODY_SIZE,
        weight="semibold",
        va="top" if lines else "center",
        color=INK,
        zorder=4,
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


def database(ax, x, y, width, title):
    from matplotlib.patches import Ellipse, Rectangle

    center = x + width / 2
    top, bottom = y + 8, y + 40
    edge = COLORS["Bark"]
    fill = COLORS["Shell"]
    ax.add_patch(Ellipse((center, bottom), width, 16, fc=fill, ec=edge, lw=0.85, zorder=2))
    ax.add_patch(Rectangle((x, top), width, bottom - top, fc=fill, ec="none", zorder=3))
    for side in (x, x + width):
        ax.plot([side, side], [top, bottom], color=edge, lw=0.85, zorder=3)
    ax.add_patch(Ellipse((center, top), width, 16, fc=COLORS["Taupe"], ec=edge, lw=0.85, zorder=4))
    ax.text(
        center,
        y + 26,
        title,
        fontsize=BODY_SIZE,
        weight="semibold",
        ha="center",
        va="center",
        zorder=5,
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
    fig, ax = plt.subplots(
        figsize=(EXPORT_WIDTH / BASE_DPI, export_height / BASE_DPI), dpi=BASE_DPI
    )
    fig.subplots_adjust(left=0, right=1, bottom=0, top=1)
    ax.set(xlim=(0, WIDTH), ylim=(HEIGHT, 0))
    ax.set_axis_off()
    database(ax, 28, 70, 175, "UniProt proteomes")
    database(ax, 28, 139, 175, "AlphaFold DB")
    database(ax, 786, 12, 244, "TimeTree")
    card(ax, 245, 71, 190, 46, "Select proteomes")
    card(ax, 481, 71, 255, 46, "NovelTree families and trees")
    card(ax, 481, 140, 255, 46, "Retrieve protein structures")
    card(ax, 786, 71, 244, 46, "Date species and family trees")
    card(ax, 786, 140, 244, 46, "Gather family inputs")
    connector(ax, (203, 94), (245, 94))
    connector(ax, (435, 94), (481, 94))
    connector(ax, (340, 117), (340, 163), arrow=False)
    connector(ax, (203, 163), (481, 163))
    connector(ax, (908, 60), (908, 71))
    connector(ax, (736, 94), (786, 94))
    connector(ax, (759, 94), (759, 163), arrow=False)
    connector(ax, (736, 163), (786, 163))
    connector(ax, (908, 117), (908, 140))

    database(ax, 28, 238, 175, "CATH50")
    card(
        ax,
        250,
        213,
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
    card(ax, 803, 239, 227, 46, "Skip and record counts")
    connector(ax, (908, 186), (908, 199), (532, 199), (532, 213))
    connector(ax, (203, 262), (250, 262))
    connector(ax, (766, 262), (803, 262))
    connector(ax, (532, 311), (532, 335), arrow=False)
    connector(ax, (188, 335), (869, 335), arrow=False)
    branch_top = 353
    branch_height = 170
    branch_bottom = branch_top + branch_height
    for x in (188, 528, 869):
        connector(ax, (x, 335), (x, branch_top))
    ax.text(544, 313, "Enough proteins", fontsize=BODY_SIZE, va="top", color=COLORS["Charcoal"])

    card(
        ax,
        28,
        branch_top,
        320,
        branch_height,
        "Compare protein domains",
        [
            "Tree distance (MAFFT and IQ-TREE)",
            "Physicochemistry (Isolation Forest)",
            "Structural similarity (TM-align)",
        ],
        tint="Lapis",
        spacing=32,
    )
    card(
        ax,
        366,
        branch_top,
        324,
        branch_height,
        "Compare whole proteins (full mode)",
        [
            "Physicochemistry (Isolation Forest)",
            "Structural and sequence similarity",
            "Original and dated tree distances",
        ],
        tint="Forest",
        spacing=32,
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

    results_top = branch_bottom + 38
    results_height = 50
    results_bottom = results_top + results_height
    database(ax, 28, results_top + 1, 176, "UniProt annotations")
    card(
        ax,
        214,
        results_top,
        320,
        results_height,
        "Join domain flags (modified z ≥ 3.5)",
        tint="Lapis",
    )
    card(
        ax,
        550,
        results_top,
        480,
        results_height,
        "Save analyses and coverage",
        tint="Forest",
    )
    fork = branch_bottom + 18
    connector(ax, (188, branch_bottom), (188, fork), (374, fork), (374, results_top))
    connector(ax, (204, results_top + 25), (214, results_top + 25))
    connector(ax, (528, branch_bottom), (528, fork), (790, fork), (790, results_top))
    connector(ax, (869, branch_bottom), (869, fork), (790, fork), arrow=False)

    review_top = results_bottom + 32
    review_height = 46
    card(
        ax,
        267,
        review_top,
        524,
        review_height,
        "Review results in figures or through MCP",
        tint="Bark",
    )
    merge = results_bottom + 15
    connector(ax, (374, results_bottom), (374, merge), (529, merge), (529, review_top))
    connector(ax, (790, results_bottom), (790, merge), (529, merge), arrow=False)

    follow_up_top = review_top + review_height + 36
    card(ax, 28, follow_up_top, 491, 48, "Download orthogroup bundles", tint="Bark")
    card(
        ax,
        539,
        follow_up_top,
        491,
        48,
        "Select candidates in the Validation OG Explorer",
        tint="Bark",
    )
    fork = follow_up_top - 18
    connector(ax, (529, review_top + review_height), (529, fork), arrow=False)
    connector(ax, (274, fork), (784, fork), arrow=False)
    for x in (274, 784):
        connector(ax, (x, fork), (x, follow_up_top))

    fig.savefig(path, dpi=BASE_DPI, facecolor=BACKGROUND, transparent=False)
    plt.close(fig)
