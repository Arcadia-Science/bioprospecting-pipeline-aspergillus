"""Arcadia publication style adapted from 2026-twilight-zone-explorer.

Palette values live in the copied guide reference. HTML-only builds use the
standard library; Matplotlib is imported only when building scientific figures.
See pub/assets/upstream-style-guide.md for the reference specification.
Scientific color roles below belong to the Aspergillus case study.
"""

import base64
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ASSETS = ROOT / "assets"
COLORS = json.loads((ASSETS / "style-guide-reference.json").read_text())["core_colours"]
BACKGROUND = COLORS["Parchment"]
INK = COLORS["Slate"]
MUTED = COLORS["Charcoal"]
LAPIS = COLORS["Lapis"]
CINNABAR = COLORS["Cinnabar"]
TERRACOTTA = COLORS["Terracotta"]
LILAC = COLORS["Lilac"]
CHATEAU = COLORS["Chateau"]
WHITE = COLORS["White"]
BODY_FONT = "Atkinson Hyperlegible Next"
NUMBER_FONT = "Atkinson Hyperlegible Mono"
BODY_SIZE = 15
NUMBER_SIZE = 14.5
FONT_SPECS = [
    ("AtkinsonHyperlegibleNext-Regular.ttf", BODY_FONT, 400, "normal"),
    ("AtkinsonHyperlegibleNext-Medium.ttf", BODY_FONT, 500, "normal"),
    ("AtkinsonHyperlegibleNext-SemiBold.ttf", BODY_FONT, 600, "normal"),
    ("AtkinsonHyperlegibleNext-Italic.ttf", BODY_FONT, 400, "italic"),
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
    return bool(re.fullmatch(rf"{number}(?:[–—/]{number})?%?", value.strip()))


def apply_plot_style():
    import matplotlib as mpl
    from cycler import cycler
    from matplotlib import font_manager

    # Matplotlib otherwise picks the first equally matching font, which can be
    # a machine-installed variable font with different metrics. Keep only our
    # bundled versions of these families. addfont invalidates its lookup cache.
    font_manager.fontManager.ttflist[:] = [
        entry
        for entry in font_manager.fontManager.ttflist
        if entry.name not in {BODY_FONT, NUMBER_FONT}
    ]
    for filename, *_ in FONT_SPECS:
        font_manager.fontManager.addfont(str(ASSETS / "fonts" / filename))
    mpl.rcParams.update(
        {
            "font.family": BODY_FONT,
            "font.size": BODY_SIZE,
            "axes.labelsize": BODY_SIZE,
            "axes.titlesize": BODY_SIZE,
            "axes.titleweight": "medium",
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.edgecolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "axes.linewidth": 0.75,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "xtick.major.size": 3.6,
            "ytick.major.size": 3.6,
            "xtick.major.width": 0.75,
            "ytick.major.width": 0.75,
            "axes.unicode_minus": True,
            "axes.prop_cycle": cycler(color=[LAPIS, LILAC, TERRACOTTA]),
            "legend.frameon": False,
            "legend.fontsize": BODY_SIZE,
            "figure.facecolor": BACKGROUND,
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
            "figure.dpi": 72,
            "savefig.dpi": 72,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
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
        text.set_fontfamily(NUMBER_FONT if role == "number" else BODY_FONT)
        if role == "panel":
            # Original Arcadia 2026 style guide, page 5: regular, Chateau.
            text.set_color(COLORS["Chateau"])
            text.set_fontweight("normal")
        if text.get_color() in ("black", "k", "#000000"):
            text.set_color(INK)
        text.set_fontsize(
            {"number": NUMBER_SIZE, "body": BODY_SIZE, "legendtitle": 17, "panel": 38}[role]
        )
        text.set_fontweight("normal" if role == "number" else text.get_fontweight())
        text.set_gid(f"publication-{role}-{i}")
    fig.canvas.draw()


def colormaps():
    from matplotlib.colors import LinearSegmentedColormap

    return (
        LinearSegmentedColormap.from_list("arcadia_recovery", [BACKGROUND, LAPIS]),
        LinearSegmentedColormap.from_list("arcadia_gain", [CINNABAR, BACKGROUND, LAPIS]),
    )


def positive_count_colormap(high=COLORS["Forest"]):
    """Keep the smallest populated bins visible on the figure background."""
    from matplotlib.colors import LinearSegmentedColormap, to_rgb

    low = tuple(
        0.76 * bg + 0.24 * fg for bg, fg in zip(to_rgb(BACKGROUND), to_rgb(high), strict=True)
    )
    return LinearSegmentedColormap.from_list("positive-count", [low, high])


def contrast_text(rgba):
    """Pick dark or white cell labels using relative luminance."""

    def luminance(rgb):
        channels = [v / 12.92 if v <= 0.04045 else ((v + 0.055) / 1.055) ** 2.4 for v in rgb[:3]]
        return sum(v * w for v, w in zip(channels, (0.2126, 0.7152, 0.0722), strict=False))

    bg = luminance(rgba)
    dark = luminance([int(COLORS["Black"][i : i + 2], 16) / 255 for i in (1, 3, 5)])
    return COLORS["Black"] if (bg + 0.05) / (dark + 0.05) >= 1.05 / (bg + 0.05) else WHITE


def arcadia_style():
    """Strict bundled publication defaults; preserve this project's scientific roles."""
    import matplotlib

    matplotlib.use("Agg")
    apply_plot_style()
    from matplotlib.colors import LinearSegmentedColormap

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
        # Second member of a categorical pair (e.g. GRAVY vs pI); unused elsewhere.
        "property_alt": "Rose",
    }
    return {
        **{k: COLORS[v] for k, v in roles.items()},
        **{k: COLORS[v] for k, v in semantic.items()},
        "perip_cmap": LinearSegmentedColormap.from_list(
            "publication-count", [BACKGROUND, COLORS["Lapis"]]
        ),
        # Counts, densities and distances carry no direction, so they use a neutral ramp.
        "count_cmap": LinearSegmentedColormap.from_list(
            "publication-neutral-count", [BACKGROUND, COLORS["Forest"]]
        ),
    }


def asset_hashes():
    import hashlib

    return {
        str(p.relative_to(ASSETS)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in sorted(ASSETS.rglob("*"))
        if p.is_file()
    }
