"""Tests for the shared vocabulary/contract package.

These lock the pieces that every consumer (pipeline, MCP, briefs) now shares:
the signature codec round-trip, the classifier, the feature registry, and the
sibling-context builder. If any of these change, a consumer's output changes.
"""

from __future__ import annotations

import asp_core as ac


def test_modality_order_and_glyphs_are_fixed():
    assert ac.MODALITY_ORDER == ("patristic", "physchem", "structural")
    assert (ac.OUTLIER_GLYPH, ac.CLEAN_GLYPH, ac.UNSCORED_GLYPH) == ("o", "-", "·")


def test_classify_signature_covers_every_class():
    assert ac.classify_signature(False, False, False) == "none"
    assert ac.classify_signature(True, True, True) == "all_three"
    assert ac.classify_signature(False, True, False) == "physchem_only"
    assert ac.classify_signature(False, False, True) == "structural_only"
    assert ac.classify_signature(True, False, False) == "patristic_only"
    assert ac.classify_signature(True, True, False) == "patristic+physchem"
    assert ac.classify_signature(False, True, True) == "physchem+structural"
    assert ac.classify_signature(True, False, True) == "patristic+structural"


def test_every_signature_class_has_a_note():
    classes = {
        ac.classify_signature(p, c, s)
        for p in (True, False)
        for c in (True, False)
        for s in (True, False)
    }
    assert classes <= set(ac.SIGNATURE_NOTES)


def test_signature_codec_round_trips():
    sig = "domain1:o-·|domain2:-oo|domain10:···"
    states = ac.parse_protein_signature(sig)
    assert states["domain2"] == {"patristic": "-", "physchem": "o", "structural": "o"}
    reencoded = ac.encode_protein_signature(states)
    assert ac.parse_protein_signature(reencoded) == states
    assert reencoded == "domain1:o-·|domain2:-oo|domain10:···"


def test_parse_pads_short_glyph_runs_with_unscored():
    states = ac.parse_protein_signature("domainA:o")
    assert states["domainA"] == {"patristic": "o", "physchem": "·", "structural": "·"}


def test_domain_sort_key_is_natural():
    assert sorted(["domain10", "domain2", "domain1"], key=ac.domain_sort_key) == [
        "domain1",
        "domain2",
        "domain10",
    ]


def test_feature_registry_derivations_agree():
    assert len(ac.PHYS_DRIVER_FEATURES) == 14
    assert ac.PHYS_FEATURE_KEYS == tuple(k for k, _s, _l in ac.PHYS_DRIVER_FEATURES)
    assert ac.PHYS_FEATURE_LABELS == tuple((k, label) for k, _s, label in ac.PHYS_DRIVER_FEATURES)
    assert ac.PHYS_FEATURE_KEYS[0] == "charge_at_pH_7"


def test_build_sibling_context_same_vs_different():
    states = ac.parse_protein_signature("domain1:o-·|domain2:oo-")
    ctx = ac.build_sibling_context(states, "domain1")
    assert ctx["n_protein_domains"] == 2
    assert ctx["has_flagged_sibling"] is True
    assert ctx["same_modalities"] == ["patristic"]
    assert ctx["different_modalities"] == ["physchem"]


def test_signature_label_renders_every_class():
    assert ac.signature_label("all_three") == "all three modalities"
    assert ac.signature_label("physchem_only") == "physicochemical only"
    assert ac.signature_label("patristic_only") == "sequence-tree only"
    assert ac.signature_label("patristic+structural") == "sequence-tree + structural"
    assert ac.signature_label("") == ""
    assert ac.signature_label(None) == ""


def test_color_ramps_match_the_gallery_formulas():
    """z ramp = 0.15 + 0.85*min(1,|z|/vmax); attr ramp = 0.12 + 0.88*min(1,s/vmax)."""
    assert ac.z_fill_rgba(3.0, 5.0) == "rgba(214,39,40,0.66)"
    assert ac.z_fill_rgba(-3.0, 5.0) == "rgba(31,119,180,0.66)"
    assert ac.attr_fill_rgba(0.3, 0.6) == "rgba(70,70,70,0.56)"


def test_build_sibling_context_keeps_clean_distinct_from_unscored():
    states = ac.parse_protein_signature("domain1:-·o")
    ctx = ac.build_sibling_context(states, "domain1")
    d1 = ctx["protein_domains"][0]
    assert d1["is_patristic_scored"] is True and d1["is_patristic_outlier"] is False
    assert d1["is_physchem_scored"] is False
    assert d1["is_structural_outlier"] is True


# --------------------------------------------------------------------------- #
# The property-class partition must cover the registry it partitions. Without
# this, adding a 15th feature would silently make its class "other" and quietly
# weaken every literature query derived from it.
# --------------------------------------------------------------------------- #
def test_property_class_covers_every_feature():
    from asp_core.features import PHYS_FEATURE_KEYS, PROPERTY_CLASS

    missing = set(PHYS_FEATURE_KEYS) - set(PROPERTY_CLASS)
    extra = set(PROPERTY_CLASS) - set(PHYS_FEATURE_KEYS)
    assert not missing, f"features with no property class: {sorted(missing)}"
    assert not extra, f"property classes for unknown features: {sorted(extra)}"


def test_property_class_vocabulary_is_derived_not_copied():
    from asp_core.features import PROPERTY_CLASS, PROPERTY_CLASSES, property_class

    assert set(PROPERTY_CLASSES) == set(PROPERTY_CLASS.values())
    assert property_class("cys_fraction") == "disulfides"
    assert property_class("not_a_feature") == "other"
