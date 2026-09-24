"""Tests for the extracted figure styling (`lib/figures/style.py`).

These pin the `default` palette to its exact legacy values (drift guard for the
notebook->library extraction) and verify the `arcadia` path degrades gracefully
and shares the default's keys so no plot can KeyError under either style.
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")  # headless

from aspergillus_bioutility.lib.figures import style as fig_style

#: The exact plain-string entries the notebook's legacy palette used. cmap/list
#: entries (domain_palette, domain_count_cmap) are checked separately by type.
_LEGACY_DEFAULT_STRINGS = {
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
    "qc_hist_a": "tab:blue",
    "qc_hist_b": "tab:orange",
    "qc_hist_c": "tab:purple",
    "qc_hist_d": "tab:cyan",
    "qc_hist_e": "tab:red",
    "qc_hist_f": "tab:green",
}


def test_default_palette_matches_legacy_values_exactly():
    sty, effective = fig_style.build_style("default")
    assert effective == "default"
    for key, expected in _LEGACY_DEFAULT_STRINGS.items():
        assert sty[key] == expected, f"default palette drifted at {key!r}"
    # The two non-string entries exist with the expected shapes.
    assert isinstance(sty["domain_palette"], list) and sty["domain_palette"]
    assert hasattr(sty["domain_count_cmap"], "colors")


def test_unknown_style_falls_back_to_default():
    sty, effective = fig_style.build_style("does-not-exist")
    assert effective == "default"
    assert sty["nonoutlier"] == "lightsteelblue"


def test_none_and_case_insensitive():
    assert fig_style.build_style(None)[1] == "default"
    assert fig_style.build_style("  DEFAULT  ")[1] == "default"


def test_arcadia_failure_degrades_to_default(monkeypatch):
    def _boom():
        raise RuntimeError("arcadia_pycolor missing")

    monkeypatch.setattr(fig_style, "_build_arcadia_sty", _boom)
    sty, effective = fig_style.build_style("arcadia")
    assert effective == "default"
    assert sty == fig_style._build_default_sty()


def test_arcadia_palette_shares_default_keys():
    # Whatever arcadia resolves to (real palette or graceful fallback), the
    # returned palette must carry every semantic key the plots reference.
    default_keys = set(fig_style._build_default_sty())
    sty, _ = fig_style.build_style("arcadia")
    assert set(sty) == default_keys
