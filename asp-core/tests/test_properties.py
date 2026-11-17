"""Shared scientific explanations must cover existing drivers and respect run cutoffs."""

from asp_core.features import PHYS_FEATURE_KEYS
from asp_core.properties import FEATURES, feature_definitions


def test_all_driver_keys_have_definitions_and_units():
    definitions = {item["key"]: item for item in feature_definitions()}
    assert len(definitions) == len(FEATURES) == 21
    for key in PHYS_FEATURE_KEYS:
        assert definitions[key]["description"]
        assert definitions[key]["unit"]


def test_cutoffs_come_from_the_run_or_are_explicitly_unspecified():
    configured = {
        item["key"]: item["description"]
        for item in feature_definitions(surface_rel_sasa=0.4, salt_bridge_cutoff=5.0)
    }
    assert "SASA ≥0.4" in configured["surface_gravy"]
    assert "within 5 Å" in configured["n_salt_bridges_per100"]
    unknown = {item["key"]: item["description"] for item in feature_definitions()}
    assert "configured" in unknown["surface_gravy"]
    assert "configured" in unknown["n_salt_bridges_per100"]
    # Calls must not mutate the registry used by other consumers.
    assert next(item for item in FEATURES if item["key"] == "surface_gravy")[
        "description"
    ].endswith("SASA ≥0.25.")
