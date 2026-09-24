"""Figure styling — the single source of truth for the figures' colours and fonts.

Shared by the figures library and the interactive notebook so switching styles is
a one-flag change and there is no duplicated palette. Selected by the
``FIGURE_STYLE`` value (``"default"`` | ``"arcadia"``), which the caller reads
(e.g. from the ``FIGURE_STYLE`` env var) and passes to :func:`build_style`.

``default`` reproduces the legacy notebook colours/fonts exactly. ``arcadia`` uses
the Arcadia Science style guide via ``arcadia_pycolor`` and degrades gracefully —
it logs a warning and falls back to ``default`` if ``arcadia_pycolor`` or the
Atkinson fonts are missing — so figure generation never breaks.

All figure code reads colours from the returned semantic ``STY`` dict rather than
hardcoding them; the two palettes share the same keys so a plot never KeyErrors
under either style.
"""

from __future__ import annotations
import logging

import matplotlib.colors as _mcolors
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap as _ListedCmap

logger = logging.getLogger(__name__)


def _build_default_sty() -> dict:
    """The legacy palette: the EXACT colours the notebook used before, so
    ``default`` output is unchanged. Keys are semantic roles referenced across
    the figure functions."""
    return {
        "nonoutlier": "lightsteelblue",
        "outlier_z": "red",
        "outlier_secondary": "tab:blue",
        "outlier_both": "purple",
        "hist_kept": "black",
        "hist_excluded": "0.6",
        "bound_line": "0.55",
        "tm_kept": "teal",
        "tm_length": "tab:gray",
        "regression": "crimson",
        "status_ok": "tab:green",
        "status_skip": "tab:gray",
        "status_skip2": "lightgray",
        "status_bad": "tab:red",
        "axis_zero": "gray",
        "grid_muted": "lightgray",
        "bar_bg": "#eee",
        "bar_edge": "#bbb",
        "bar_edge_nostruct": "#999",
        "label_outlier": "red",
        "perip_cmap": "coolwarm",
        "domain_palette": list(plt.get_cmap("Set2").colors),
        "domain_count_cmap": plt.get_cmap("tab10"),
        "qc_hist_a": "tab:blue",
        "qc_hist_b": "tab:orange",
        "qc_hist_c": "tab:purple",
        "qc_hist_d": "tab:cyan",
        "qc_hist_e": "tab:red",
        "qc_hist_f": "tab:green",
    }


def _build_arcadia_sty() -> dict:
    """Set up arcadia_pycolor (fonts + rcParams) and return the STY palette.
    Raises on any failure so the caller can fall back to the default palette."""
    import glob
    import os
    import warnings

    warnings.filterwarnings("ignore")

    import arcadia_pycolor as apc
    import arcadia_pycolor.mpl as _apcmpl
    from matplotlib import font_manager as _fm

    apc.mpl.setup()  # registers palettes/gradients (apc:* cmaps) + rcParams
    # Register Atkinson fonts via glob (not the mpl cache, which may predate install).
    for _fp in [
        p
        for d in ("~/Library/Fonts", "/Library/Fonts")
        for p in glob.glob(os.path.join(os.path.expanduser(d), "*Hyperlegible*.ttf"))
    ]:
        _fm.fontManager.addfont(_fp)
    plt.rcParams["font.sans-serif"] = [
        "Atkinson Hyperlegible Next",
        "Atkinson Hyperlegible",
        "sans-serif",
    ]
    plt.rcParams["font.monospace"] = ["Atkinson Hyperlegible Mono", "monospace"]
    if hasattr(_apcmpl, "MONOSPACE_FONT"):
        _apcmpl.MONOSPACE_FONT = "Atkinson Hyperlegible Mono"
    if hasattr(_apcmpl, "DEFAULT_FONT"):
        _apcmpl.DEFAULT_FONT = "Atkinson Hyperlegible Next"
    plt.rcParams["axes.unicode_minus"] = True

    def _h(c):
        return str(c)

    prim = [_h(c) for c in apc.palettes.primary]
    return {
        "nonoutlier": _h(apc.denim),
        "outlier_z": _h(apc.dragon),
        "outlier_secondary": _h(apc.aegean),
        "outlier_both": _h(apc.aster),
        "hist_kept": _h(apc.black),
        "hist_excluded": _h(apc.marine),
        "bound_line": _h(apc.chateau),
        "tm_kept": _h(apc.seaweed),
        "tm_length": _h(apc.marine),
        "regression": _h(apc.dragon),
        "status_ok": _h(apc.lime),
        "status_skip": _h(apc.taupe),
        "status_skip2": _h(apc.taupe),
        "status_bad": _h(apc.dragon),
        "axis_zero": _h(apc.chateau),
        "grid_muted": _h(apc.chateau),
        "bar_bg": _h(apc.gray),
        "bar_edge": _h(apc.chateau),
        "bar_edge_nostruct": _h(apc.bark),
        "label_outlier": _h(apc.dragon),
        "perip_cmap": "apc:sunset_r",  # reversed: high peripherality = saturated end
        "domain_palette": [_mcolors.to_rgb(c) for c in prim],
        "domain_count_cmap": _ListedCmap(prim),
        "qc_hist_a": _h(apc.aegean),
        "qc_hist_b": _h(apc.amber),
        "qc_hist_c": _h(apc.aster),
        "qc_hist_d": _h(apc.vital),
        "qc_hist_e": _h(apc.dragon),
        "qc_hist_f": _h(apc.lime),
    }


def build_style(figure_style: str) -> tuple[dict, str]:
    """Return ``(STY, effective_style)`` for ``figure_style``.

    ``effective_style`` is ``"arcadia"`` only when the arcadia palette built
    successfully; a failed ``arcadia`` request falls back to ``("<default>",
    "default")`` after logging a warning. Styling must never break figures.
    """
    style = (figure_style or "default").strip().lower()
    if style == "arcadia":
        try:
            return _build_arcadia_sty(), "arcadia"
        except Exception as exc:  # noqa: BLE001 — styling must never break figures
            logger.warning(
                "style: arcadia requested but unavailable (%s: %s); falling back to default",
                type(exc).__name__,
                exc,
            )
            return _build_default_sty(), "default"
    return _build_default_sty(), "default"
