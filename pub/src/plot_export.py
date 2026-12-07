"""Native-size, editable and offline-readable scientific figure exports."""

from __future__ import annotations
import base64
import importlib.metadata
import io
import platform
import re
import textwrap
from pathlib import Path
from xml.sax.saxutils import escape

from asp_core.artifacts import sha256

from . import style
from .style import ASSETS, BACKGROUND, BASE_DPI, FONT_SPECS, apply_plot_style, style_plot_text

FIGURE_STEMS = {
    "noveltree-species-sampling": "PHYLOGENY",
    "dataset-overview": "COVERAGE",
    "screens-overview": "SCREENS",
    "case-worked-example": "CANDIDATE",
    "domain-full-overview": "CONTEXT",
    "pair-decoupling": "SIMILARITY",
    "repeated-taxa-agreement": "AGREEMENT",
}

# Native point dimensions. Dense plots gain space rather than smaller labels.
HEIGHTS = {
    "dataset-overview": 1000,
    "noveltree-species-sampling": 1190,
    "case-worked-example": 1220,
    "screens-overview": 720,
    "domain-full-overview": 900,
    "pair-decoupling": 1060,
    "repeated-taxa-agreement": 550,
}
WIDTHS = {"pair-decoupling": 600}
GUTTER = 20

# Parchment panels on the native canvas, measured from its top-left corner.
# Shared legends stay with the panels they describe.
PANEL_BACKGROUNDS = {
    "noveltree-species-sampling": (
        (0, 0, 308, 1190),
        (308 + GUTTER, 0, 861, 1137),
        (861 + GUTTER, 0, 1000, 1137),
        (308 + GUTTER, 1137, 1000, 1190),
    ),
    "dataset-overview": (
        (0, 0, 490, 339),
        (490 + GUTTER, 0, 1000, 339),
        (0, 339 + GUTTER, 1000, 589),
        (0, 589 + GUTTER, 505, 1000),
        (505 + GUTTER, 589 + GUTTER, 1000, 1000),
    ),
    "screens-overview": (
        (0, 0, 426, 263),
        (0, 263 + GUTTER, 426, 720),
        (426 + GUTTER, 0, 1000, 720),
    ),
    "case-worked-example": (
        (0, 0, 322, 216),
        (322 + GUTTER, 0, 657, 216),
        (657 + GUTTER, 0, 1000, 216),
        (0, 216, 1000, 247),
        (0, 247 + GUTTER, 1000, 825),
        (0, 825 + GUTTER, 1000, 1220),
    ),
    "domain-full-overview": (
        (0, 0, 492, 284),
        (492 + GUTTER, 0, 1000, 284),
        (0, 284 + GUTTER, 1000, 616),
        (0, 616 + GUTTER, 492, 900),
        (492 + GUTTER, 616 + GUTTER, 1000, 900),
    ),
    "pair-decoupling": (
        (0, 0, 600, 380),
        (0, 380 + GUTTER, 600, 702),
        (0, 702 + GUTTER, 600, 1060),
    ),
}


def figure_filename(asset, suffix):
    return f"{FIGURE_STEMS.get(asset, asset)}.{suffix}"


def figure_provenance():
    """Describe the active renderer and assets when a figure is drawn."""
    environment = {
        name: importlib.metadata.version(name)
        for name in ("arcadia-pycolor", "matplotlib", "numpy", "biopython", "fonttools")
    }
    environment["python"] = platform.python_version()
    return {
        "environment": environment,
        "shared_style_sha256": sha256(Path(style.__file__)),
        "style_assets": style.asset_hashes(),
        "font_sha256": {path.name: sha256(path) for path in (style.ASSETS / "fonts").glob("*.ttf")},
    }


def embedded_svg_fonts(fig):
    """Subset licensed fonts to this figure's glyphs; preserve editable SVG text.

    Fonts inside an HTML page do not propagate into SVG img documents. Embedding
    subsets makes those images readable offline without machine-installed fonts.
    """
    from fontTools import subset
    from matplotlib.text import Text

    chars = "".join(t.get_text() for t in fig.findobj(Text)) + "0123456789−−.×"
    rules = []
    for filename, family, weight, slant in FONT_SPECS:
        options = subset.Options()
        options.recalc_timestamp = False
        font = subset.load_font(str(ASSETS / "fonts" / filename), options)
        sub = subset.Subsetter(options=options)
        sub.populate(text=chars)
        sub.subset(font)
        output = io.BytesIO()
        subset.save_font(font, output, options)
        encoded = base64.b64encode(output.getvalue()).decode("ascii")
        rules.append(
            f'@font-face{{font-family:"{family}";font-style:{slant};font-weight:{weight};'
            f'src:url(data:font/ttf;base64,{encoded}) format("truetype");}}'
        )
    return "\n".join(rules)


def prepare(fig, name):
    from matplotlib.patches import Rectangle
    from matplotlib.ticker import AutoLocator, MaxNLocator

    apply_plot_style()
    width, height = WIDTHS.get(name, 1000), HEIGHTS.get(name, 700)
    fig.set_size_inches(width / BASE_DPI, height / BASE_DPI, forward=True)
    panels = PANEL_BACKGROUNDS.get(name, ())
    fig.set_facecolor("none" if panels else BACKGROUND)
    for left, top, right, bottom in panels:
        fig.add_artist(
            Rectangle(
                (left / width, 1 - bottom / height),
                (right - left) / width,
                (bottom - top) / height,
                transform=fig.transFigure,
                facecolor=BACKGROUND,
                edgecolor="none",
                zorder=-1,
            )
        )
    panel_axes = []
    for ax in fig.axes:
        # Keep panel letters separate from descriptive titles so they receive
        # the guide's 38-point typography, rather than the 15-point body role.
        match = re.match(r"^([A-Z])\s{2,}(.+)$", ax.get_title(), re.DOTALL)
        if match:
            ax.set_title(match[2])
            ax._publication_panel_letter = match[1]
        if hasattr(ax, "_publication_panel_letter"):
            panel_axes.append(ax)
        ax.set_facecolor("none" if panels else BACKGROUND)
        axis_width = ax.get_position().width * width
        if ax.get_xscale() == "linear" and isinstance(ax.xaxis.get_major_locator(), AutoLocator):
            ax.xaxis.set_major_locator(MaxNLocator(nbins=max(3, int(axis_width / 100))))
        if name == "coverage-analysis-availability" and not ax.axison:
            for text in ax.texts:
                text.set_text(
                    "\n".join(
                        textwrap.fill(line, 43, break_long_words=False)
                        for line in text.get_text().split("\n")
                    )
                )
        for text in (ax.title, ax.xaxis.label):
            value = text.get_text()
            if value:
                text.set_text(
                    "\n".join(
                        textwrap.fill(line, max(22, int(axis_width / 7.5)), break_long_words=False)
                        for line in value.split("\n")
                    )
                )
    style_plot_text(fig)
    fig.canvas.draw()
    # Position after layout: square plots can occupy less than their grid cell,
    # but letters in the same row should still share the grid's upper edge.
    for text in list(fig.texts):
        if getattr(text, "_publication_panel_letter", False):
            text.remove()
    width, height = fig.get_size_inches() * BASE_DPI
    renderer = fig.canvas.get_renderer()
    for ax in panel_axes:
        bounds = ax.get_position()
        spec = ax.get_subplotspec()
        row_top = spec.get_position(fig).y1 if spec is not None else bounds.y1
        title_top = ax.title.get_window_extent(renderer).y1 * BASE_DPI / fig.dpi
        top = min(height - 8, max(row_top * height + 34, title_top))
        if name == "domain-full-overview":
            top = min(height - 4, top + 5)
        letter = fig.text(
            max(8, bounds.x0 * width - 40) / width,
            top / height,
            ax._publication_panel_letter,
            fontsize=38,
            fontweight="normal",
            ha="left",
            va="top",
        )
        letter._publication_panel_letter = True
    style_plot_text(fig)


def save(fig, directory: Path, name: str, *, description: str | None = None) -> list[Path]:
    prepare(fig, name)
    directory.mkdir(parents=True, exist_ok=True)
    paths = []
    title = name.replace("-", " ").capitalize()
    if description is None:
        description = "; ".join(
            ax.get_title().replace("\n", " ") for ax in fig.axes if ax.get_title()
        )
    for suffix in ("svg", "pdf", "png"):
        path = directory / figure_filename(name, suffix)
        metadata = {"Title": title}
        if suffix == "svg":
            metadata = {"Date": None, "Description": description}
        elif suffix == "pdf":
            metadata.update(CreationDate=None, ModDate=None)
        fig.savefig(path, dpi=BASE_DPI, facecolor=fig.get_facecolor(), metadata=metadata)
        if suffix == "svg":
            svg = path.read_text()
            start = svg.index(">", svg.index("<svg"))
            svg = (
                svg[:start]
                + ' role="img" aria-labelledby="figure-title figure-description"'
                + svg[start:]
            )
            start = svg.index(">", svg.index("<svg")) + 1
            svg = (
                svg[:start] + f'<title id="figure-title">{escape(title)}</title>'
                f'<desc id="figure-description">{escape(description)}</desc>'
                f'<defs><style type="text/css">{escape(embedded_svg_fonts(fig))}</style></defs>'
                + svg[start:]
            )
            path.write_text(svg)
        paths.append(path)
    return paths
