"""Apply pycolor styles and the publication's scientific colour roles."""

import base64
import json
import re
from pathlib import Path

from arcadia_pycolor import Gradient, HexCode, style_defaults
from arcadia_pycolor import colors as arcadia_colors
from arcadia_pycolor import mpl as pycolor_mpl

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "assets"
_GUIDE_COLORS = json.loads((ASSETS / "style-guide-reference.json").read_text())["core_colours"]
COLORS = {name: str(getattr(arcadia_colors, name.lower())) for name in _GUIDE_COLORS}
BACKGROUND = COLORS["Parchment"]
INK = COLORS["Slate"]
CHATEAU = COLORS["Chateau"]
BASE_DPI = style_defaults.BASE_DPI
BODY_FONT = style_defaults.DEFAULT_FONT
NUMBER_FONT = style_defaults.MONOSPACE_FONT
BODY_SIZE = style_defaults.BASE_FONT_SIZE
NUMBER_SIZE = style_defaults.MONOSPACE_FONT_SIZE
SCREEN_PILL_WIDTH = 218
SCREEN_PILL_HEIGHT = 27
SCREEN_PILL_LABELS = {
    "screen_patristic": "Evolutionary distance",
    "screen_physchem": "Physicochemical properties",
    "screen_structural": "Structural similarity",
}
FONT_SPECS = [
    ("AtkinsonHyperlegibleNext-ExtraLight.ttf", BODY_FONT, 200, "normal"),
    ("AtkinsonHyperlegibleNext-Regular.ttf", BODY_FONT, 400, "normal"),
    ("AtkinsonHyperlegibleNext-Medium.ttf", BODY_FONT, 500, "normal"),
    ("AtkinsonHyperlegibleNext-SemiBold.ttf", BODY_FONT, 600, "normal"),
    ("AtkinsonHyperlegibleNext-Italic.ttf", BODY_FONT, 400, "italic"),
    ("AtkinsonHyperlegibleNext-MediumItalic.ttf", BODY_FONT, 500, "italic"),
    ("AtkinsonHyperlegibleNext-SemiBoldItalic.ttf", BODY_FONT, 600, "italic"),
    ("AtkinsonHyperlegibleMono-Regular.ttf", NUMBER_FONT, 400, "normal"),
]


def font_css():
    """Embed licensed fonts so the report remains portable and offline."""
    rules = []
    for filename, family, weight, style in FONT_SPECS:
        data = base64.b64encode((ASSETS / "fonts" / filename).read_bytes()).decode("ascii")
        rules.append(
            f'@font-face{{font-family:"{family}";font-style:{style};font-weight:{weight};'
            f'font-display:swap;src:url(data:font/ttf;base64,{data}) format("truetype")}}'
        )
    return "\n".join(rules)


def render_colors(markup):
    """Resolve named guide colors in SVG/CSS; unknown names fail the build."""
    return re.sub(r"@@([A-Za-z]+)@@", lambda m: COLORS[m[1]], markup)


def numeric_label(value):
    """Standalone values use Mono; descriptions containing numbers use Next."""
    number = r"[−+\-]?(?:\d{1,3}(?:,\d{3})+|\d+)(?:\.\d+)?"
    if re.fullmatch(r"\$\\mathdefault\{.*\}\$", value.strip()):
        return True
    # Open-ended bins such as "<25" and "≥90" are numbers too.
    return bool(re.fullmatch(rf"[<>≤≥]?{number}(?:[–—/]{number})?%?", value.strip()))


def true_minus(value):
    """Typeset negative numbers with U+2212, matching Matplotlib's tick labels."""
    return re.sub(r"(?<![\w.])-(?=\d)", "−", value)


def apply_plot_style():
    import matplotlib as mpl
    from matplotlib import font_manager

    # Matplotlib otherwise picks the first equally matching font, which can be
    # a machine-installed variable font with different metrics. Keep only our
    # bundled versions of these families. addfont invalidates its lookup cache.
    font_manager.fontManager.ttflist[:] = [
        entry
        for entry in font_manager.fontManager.ttflist
        if entry.name not in {BODY_FONT, NUMBER_FONT}
    ]
    pycolor_mpl.setup(font_dirpath=str(ASSETS / "fonts"))
    mpl.rcParams.update(
        {
            "text.color": INK,
            "figure.facecolor": BACKGROUND,
            "figure.frameon": True,
            "axes.facecolor": BACKGROUND,
            "savefig.facecolor": BACKGROUND,
            "savefig.transparent": False,
            "savefig.bbox": None,
            "text.parse_math": True,
            "mathtext.fontset": "custom",
            "mathtext.rm": NUMBER_FONT,
            "mathtext.it": BODY_FONT + ":italic",
            "mathtext.bf": BODY_FONT + ":bold",
            "mathtext.fallback": None,
            "grid.color": CHATEAU,
            "grid.linewidth": 0.6,
            "figure.constrained_layout.w_pad": 0.25,
            "figure.constrained_layout.h_pad": 0.25,
        }
    )


def style_plot_text(fig):
    """Set native point sizes before export; resize the canvas instead of type."""
    from matplotlib.text import Text

    fig.canvas.draw()
    legend_titles = {
        legend.get_title()
        for legend in fig.legends + [ax.get_legend() for ax in fig.axes if ax.get_legend()]
    }
    for i, text in enumerate(fig.findobj(Text)):
        value = text.get_text().strip()
        if not value:
            continue
        if text in legend_titles:
            role = "legendtitle"
        elif len(value) == 1 and value.isupper() and text.get_fontsize() >= 20:
            role = "panel"
        else:
            role = "number" if numeric_label(value) else "body"
        if role == "number" and not value.startswith("$"):
            text.set_text(true_minus(text.get_text()))
        text.set_fontfamily(NUMBER_FONT if role == "number" else BODY_FONT)
        if role == "panel":
            # Original Arcadia 2026 style guide, page 5: regular, Chateau.
            text.set_color(COLORS["Chateau"])
            text.set_fontweight("normal")
        text.set_fontsize(
            {
                "number": NUMBER_SIZE,
                "body": BODY_SIZE,
                "legendtitle": style_defaults.TITLE_FONT_SIZE,
                "panel": 38,
            }[role]
        )
        text.set_fontweight("normal" if role == "number" else text.get_fontweight())
        text.set_gid(f"publication-{role}-{i}")
    fig.canvas.draw()


def positive_count_colormap(high: HexCode = arcadia_colors.forest):
    """Keep the smallest populated bins visible on the figure background."""
    gradient = Gradient("count", [arcadia_colors.parchment, high])
    [low] = gradient.map_values([0.24], min_value=0, max_value=1)
    return Gradient("positive-count", [low, high]).to_mpl_cmap()


def screen_pill(canvas, x, y, role, color, transform, *, outlined=False):
    """Draw a matching screen label in a workflow or a plot header."""
    from matplotlib.patches import FancyBboxPatch

    radius = SCREEN_PILL_HEIGHT / 2
    canvas.add_artist(
        FancyBboxPatch(
            (x, y),
            SCREEN_PILL_WIDTH,
            SCREEN_PILL_HEIGHT,
            boxstyle=f"round,pad=0,rounding_size={radius}",
            transform=transform,
            facecolor="none" if outlined else color,
            alpha=1 if outlined else 0.65,
            edgecolor=color if outlined else "none",
            linewidth=1.5 if outlined else 0,
            zorder=3,
        )
    )
    canvas.text(
        x + SCREEN_PILL_WIDTH / 2,
        y + radius,
        SCREEN_PILL_LABELS[role],
        transform=transform,
        ha="center",
        va="center",
        weight="medium",
        color=COLORS["Black"],
        zorder=4,
    )


def arcadia_style():
    """Strict bundled publication defaults; preserve this project's scientific roles."""
    import matplotlib

    matplotlib.use("Agg")
    apply_plot_style()

    roles = {
        "nonoutlier": "Chateau",
        "outlier_z": "Dragon",
        "outlier_secondary": "Aegean",
        "outlier_both": "Aster",
        "hist_kept": "Slate",
        "hist_excluded": "Marine",
        "bound_line": "Chateau",
        "tm_kept": "Seaweed",
        "tm_length": "Marine",
        "regression": "Dragon",
        "status_ok": "Lime",
        "status_skip": "Taupe",
        "status_skip2": "Taupe",
        "status_bad": "Dragon",
        "axis_zero": "Chateau",
        "grid_muted": "Chateau",
        "bar_bg": "Gray",
        "bar_edge": "Chateau",
        "bar_edge_nostruct": "Bark",
        "label_outlier": "Dragon",
        "qc_hist_a": "Aegean",
        "qc_hist_b": "Amber",
        "qc_hist_c": "Aster",
        "qc_hist_d": "Vital",
        "qc_hist_e": "Dragon",
        "qc_hist_f": "Lime",
    }
    # Semantic roles. Screen hues mean a screen and nothing else; red/blue mean
    # direction (high, larger, contrast vs low, smaller, retention); all other
    # series are neutral and are separated by shade, marker or line style.
    semantic = {
        "screen_physchem": "Seaweed",
        "screen_patristic": "Amber",
        "screen_structural": "Aster",
        "high": "Dragon",
        "low": "Aegean",
        "neutral": "Chateau",
        "neutral_mid": "Bark",
        "neutral_dark": "Forest",
        "neutral_alt": "Taupe",
        "focal": "Lime",
        "warning": "Canary",
    }
    return {
        **{k: COLORS[v] for k, v in roles.items()},
        **{k: COLORS[v] for k, v in semantic.items()},
        "property_alt": str(arcadia_colors.candy),
    }


def asset_hashes():
    import hashlib

    return {
        str(p.relative_to(ASSETS)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(ASSETS.rglob("*"))
        if p.is_file()
    }
