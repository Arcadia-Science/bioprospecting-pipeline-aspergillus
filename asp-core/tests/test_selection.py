"""Contracts shared by the gallery, query tools and brief builder."""

import pytest
from asp_core.selection import is_probability_field, ranking_key, selection_fields


def test_original_selection_ignores_conflicting_legacy_probability_fields():
    row = {
        "physchem_z": 4.0,
        "is_physchem_outlier": True,
        "patristic_z": 1.0,
        "is_patristic_outlier": False,
        "is_patristic_outlier_fdr": True,
        "is_physchem_outlier_fdr": False,
        "signature": "patristic_only",
        "n_mod": 3,
    }
    selected = selection_fields(row)
    assert selected["signature"] == "physchem_only"
    assert selected["n_mod"] == 1
    assert selected["max_selected_z"] == 4.0


@pytest.mark.parametrize("missing", [None, float("nan"), float("inf")])
def test_rescaled_selection_never_substitutes_original_scores(missing):
    row = {
        "score_basis": "z_rescaled",
        "structural_z": 900,
        "is_structural_outlier": True,
        "structural_z_rescaled": missing,
        "is_structural_outlier_rescaled": True,
    }
    assert selection_fields(row)["n_mod"] == 0
    assert selection_fields(row)["max_selected_z"] is None


def test_effect_order_uses_effect_percentile_ahead_of_flag_count():
    flagged = {
        "sort_by": "effect",
        "physchem_z": 100,
        "is_physchem_outlier": True,
        "max_effect_pct": 0.1,
    }
    large = {
        "sort_by": "effect",
        "physchem_z": 1,
        "is_physchem_outlier": False,
        "max_effect_pct": 0.9,
    }
    assert ranking_key(large) > ranking_key(flagged)


def test_probability_field_detection_preserves_unrelated_coverage():
    assert is_probability_field("structural_p_censored")
    assert is_probability_field("is_physchem_outlier_fdr")
    assert not is_probability_field("human_qcov")
    assert not is_probability_field("structural_effect_pct")


def test_unknown_basis_fails_explicitly():
    with pytest.raises(ValueError, match="score_basis"):
        selection_fields({"score_basis": "typo"})
