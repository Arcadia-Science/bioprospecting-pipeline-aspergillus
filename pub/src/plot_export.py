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

CANDIDATE_LEGEND_HEIGHT = 96
GUTTER = 20
CANDIDATE_SCREEN_TOP = CANDIDATE_LEGEND_HEIGHT + GUTTER
CANDIDATE_SCREEN_BOTTOM = CANDIDATE_SCREEN_TOP + 216
CANDIDATE_TREE_TOP = CANDIDATE_SCREEN_BOTTOM + GUTTER
CANDIDATE_PROPERTY_TOP = CANDIDATE_TREE_TOP + 558 + GUTTER
AGREEMENT_LEGEND_HEIGHT = 64
AGREEMENT_BODY_TOP = AGREEMENT_LEGEND_HEIGHT + GUTTER
CONTEXT_TOP_ROW_EXTRA = 50
SIMILARITY_A_BOTTOM = 380
SIMILARITY_B_BOTTOM = 722

# Native point dimensions. Dense plots gain space rather than smaller labels.
HEIGHTS = {
    "dataset-overview": 952,
    "noveltree-species-sampling": 1250,
    "case-worked-example": CANDIDATE_PROPERTY_TOP + 375,
    "screens-overview": 720,
    "domain-full-overview": 900 + CONTEXT_TOP_ROW_EXTRA,
    "pair-decoupling": 1080,
    "repeated-taxa-agreement": AGREEMENT_BODY_TOP + 516,
}
WIDTHS = {"pair-decoupling": 600}
LETTER_INSET = (10, 8)

# Parchment panels on the native canvas, measured from its top-left corner.
# Shared legends stay with the panels they describe.
PANEL_BACKGROUNDS = {
    "noveltree-species-sampling": (
        ("A", 0, 0, 308, HEIGHTS["noveltree-species-sampling"]),
        ("B", 308 + GUTTER, 0, 1000, HEIGHTS["noveltree-species-sampling"]),
    ),
    "dataset-overview": (
        ("A", 0, 0, 490, 339),
        ("B", 490 + GUTTER, 0, 1000, 339),
        ("C", 0, 339 + GUTTER, 1000, 589),
        ("D", 0, 589 + GUTTER, 505, HEIGHTS["dataset-overview"]),
        ("E", 505 + GUTTER, 589 + GUTTER, 1000, HEIGHTS["dataset-overview"]),
    ),
    "screens-overview": (
        ("A", 0, 0, 426, 263),
        ("B", 0, 263 + GUTTER, 426, 720),
        ("C", 426 + GUTTER, 0, 1000, 720),
    ),
    "case-worked-example": (
        (None, 0, 0, 1000, CANDIDATE_LEGEND_HEIGHT),
        ("A", 0, CANDIDATE_SCREEN_TOP, 322, CANDIDATE_SCREEN_BOTTOM),
        ("B", 322 + GUTTER, CANDIDATE_SCREEN_TOP, 657, CANDIDATE_SCREEN_BOTTOM),
        ("C", 657 + GUTTER, CANDIDATE_SCREEN_TOP, 1000, CANDIDATE_SCREEN_BOTTOM),
        ("D", 0, CANDIDATE_TREE_TOP, 1000, CANDIDATE_PROPERTY_TOP - GUTTER),
        ("E", 0, CANDIDATE_PROPERTY_TOP, 1000, HEIGHTS["case-worked-example"]),
    ),
    "domain-full-overview": (
        ("A", 0, 0, 492, 284 + CONTEXT_TOP_ROW_EXTRA),
        ("B", 492 + GUTTER, 0, 1000, 284 + CONTEXT_TOP_ROW_EXTRA),
        ("C", 0, 284 + CONTEXT_TOP_ROW_EXTRA + GUTTER, 1000, 616 + CONTEXT_TOP_ROW_EXTRA),
        ("D", 0, 616 + CONTEXT_TOP_ROW_EXTRA + GUTTER, 492, HEIGHTS["domain-full-overview"]),
        (
            "E",
            492 + GUTTER,
            616 + CONTEXT_TOP_ROW_EXTRA + GUTTER,
            1000,
            HEIGHTS["domain-full-overview"],
        ),
    ),
    "pair-decoupling": (
        ("A", 0, 0, 600, SIMILARITY_A_BOTTOM),
        ("B", 0, SIMILARITY_A_BOTTOM + GUTTER, 600, SIMILARITY_B_BOTTOM),
        ("C", 0, SIMILARITY_B_BOTTOM + GUTTER, 600, HEIGHTS["pair-decoupling"]),
    ),
    "repeated-taxa-agreement": (
        (None, 0, 0, 1000, AGREEMENT_LEGEND_HEIGHT),
        (None, 0, AGREEMENT_BODY_TOP, 1000, HEIGHTS["repeated-taxa-agreement"]),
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


def embedded_svg_fonts(fig, svg):
    """Subset licensed fonts to this figure's glyphs; preserve editable SVG text.

    Fonts inside an HTML page do not propagate into SVG img documents. Embedding
    subsets makes those images readable offline without machine-installed fonts.
    """
    from fontTools import subset
    from matplotlib.text import Text

    chars = "".join(t.get_text() for t in fig.findobj(Text)) + "0123456789−−.×"
    styles = re.findall(r'<(?:text|tspan)\b[^>]*style="([^"]+)"', svg)
    rules = []
    for filename, family, weight, slant in FONT_SPECS:
        if ((slant == "italic" and weight > 400) or weight < 400) and not any(
            ("italic" in declaration) == (slant == "italic")
            and re.search(rf"\b{weight}\b", declaration)
            for declaration in styles
        ):
            continue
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
    for letter, left, top, right, bottom in panels:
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
        if letter:
            dx, dy = LETTER_INSET
            fig.text((left + dx) / width, 1 - (top + dy) / height, letter, fontsize=38, va="top")
    panel_axes = []
    for ax in fig.axes:
        # Keep panel letters separate from descriptive titles so they receive
        # the guide's 38-point typography, rather than the 15-point body role.
        match = re.match(r"^([A-Z])\s{2,}(.+)$", ax.get_title(), re.DOTALL)
        if match:
            ax.set_title(match[2])
            if not panels:
                panel_axes.append((ax, match[1]))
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
            if value and "$" not in value:
                text.set_text(
                    "\n".join(
                        textwrap.fill(line, max(22, int(axis_width / 7.5)), break_long_words=False)
                        for line in value.split("\n")
                    )
                )
    if panel_axes:
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        for ax, letter in panel_axes:
            bounds = ax.get_position()
            spec = ax.get_subplotspec()
            row_top = spec.get_position(fig).y1 if spec is not None else bounds.y1
            title_top = ax.title.get_window_extent(renderer).y1 * BASE_DPI / fig.dpi
            top = min(height - 8, max(row_top * height + 34, title_top))
            fig.text(
                max(8, bounds.x0 * width - 40) / width,
                top / height,
                letter,
                fontsize=38,
                va="top",
            )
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
            fonts = escape(embedded_svg_fonts(fig, svg))
            svg = (
                svg[:start] + f'<title id="figure-title">{escape(title)}</title>'
                f'<desc id="figure-description">{escape(description)}</desc>'
                f'<defs><style type="text/css">{fonts}</style></defs>' + svg[start:]
            )
            path.write_text(svg)
        paths.append(path)
    return paths
