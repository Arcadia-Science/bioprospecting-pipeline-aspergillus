"""Missingness, copy identity and explanations must survive landscape reduction."""

from __future__ import annotations
import importlib
import inspect
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from asp_core.artifacts import sha256

from pub.src.outliers import (
    MODALITIES,
    booleans,
    property_counts,
    reproduce_sampled_scores,
    summarize,
    summarize_drivers,
)


@pytest.fixture
def cross():
    frame = pd.DataFrame(
        {"orthogroup": ["OG1"] * 4, "domain": ["domain1"] * 4, "accession": ["A", "B", "C", "D"]}
    )
    scores = {
        "physchem": [3.5, 0, 4, np.nan],
        "patristic": [4, 0, np.nan, np.nan],
        "structural": [0, 4, np.nan, np.nan],
    }
    for m in MODALITIES:
        frame[m + "_z"] = scores[m]
        frame[m + "_z_rescaled"] = scores[m]
        frame["is_" + m + "_outlier"] = frame[m + "_z"].ge(3.5)
        frame["is_" + m + "_outlier_rescaled"] = frame[m + "_z"].ge(3.5)
        frame[m + "_degenerate_scale"] = [True, False, False, False]
        frame[m + "_source_domain"] = "domain1"
        frame[m + "_rescaled_source_domain"] = "domain1"
        frame[m + "_effect"] = [0.1, 0, 0.2, np.nan]
    return frame


CONFIG = {"primary_threshold": 3.5, "thresholds": [3.0, 3.5, 4.0]}


def test_missing_is_not_negative_and_denominators_are_scored(cross):
    stats, ledger = summarize(cross, CONFIG)
    assert stats["complete_case_flags"]["110"] == 1
    assert stats["complete_case_flags"]["001"] == 1
    assert sum(stats["complete_case_flags"].values()) == 2
    assert stats["partial_case_flags"]["100"] == 1
    assert stats["screen_overlap"] == {
        "jointly_scored_flagged": 2,
        "jointly_scored_single_flag": 1,
        "single_flag_percent": 50.0,
    }
    assert stats["availability_patterns"]["000"] == 1
    assert stats["any_flagged"]["memberships"] == 3
    assert stats["any_flagged"]["families"] == 1
    assert stats["modalities"]["physchem"]["scored"]["memberships"] == 3
    assert stats["modalities"]["physchem"]["sensitivity"]["4.0"]["flagged"] == 1
    assert (
        stats["modalities"]["physchem"]["sensitivity"]["3.5"]["flagged_without_low_dispersion"] == 1
    )
    assert ledger.n_flags.tolist() == [2, 1, 1, 0]


def test_multiple_flags_need_same_copy_and_effect_tracks_original(cross):
    cross.loc[0, "patristic_rescaled_source_domain"] = "domain1_copy2"
    stats, _ = summarize(cross, CONFIG)
    assert stats["multi_flag"] == {
        "collapsed_memberships": 1,
        "same_copy": 0,
        "different_copies": 1,
    }
    assert stats["modalities"]["patristic"]["original_rescaled_copy_changes"] == 1
    assert stats["modalities"]["patristic"]["flagged_effect_available_same_copy"] == 0
    assert stats["modalities"]["patristic"]["flagged_effect_quantiles"]["0.5"] is None


def test_reject_duplicate_keys_wrong_saved_flags_and_invalid_booleans(cross):
    with pytest.raises(ValueError, match="duplicate"):
        summarize(pd.concat([cross, cross.iloc[[0]]]), CONFIG)
    cross.loc[3, "is_physchem_outlier_rescaled"] = True
    with pytest.raises(ValueError, match="threshold"):
        summarize(cross, CONFIG)
    with pytest.raises(ValueError, match="boolean"):
        booleans(pd.Series([True, "maybe"]))


def test_scale_changes_use_only_common_availability(cross):
    cross.loc[2, "physchem_z_rescaled"] = np.nan
    cross.loc[2, "is_physchem_outlier_rescaled"] = False
    cross.loc[1, "structural_z"] = 0
    cross.loc[1, "is_structural_outlier"] = False
    stats, _ = summarize(cross, CONFIG)
    assert stats["modalities"]["physchem"]["scale_comparison"]["only_original_scored"] == 1
    assert stats["modalities"]["physchem"]["scale_comparison"]["original_only"] == 0
    assert stats["modalities"]["structural"]["scale_comparison"]["rescaled_only"] == 1


def test_driver_denominators_keep_absent_features_and_attributions_missing():
    table = pd.DataFrame(
        {
            "charge_at_pH_7_z": [2, -2, np.nan, 0],
            "aromaticity_z": [0, 2.5, 0, 0],
            "charge_at_pH_7_attr": [3, np.nan, 0, -1],
            "aromaticity_attr": [1, 1, 0, -1],
        }
    )
    result = property_counts(table, pd.Series([True, True, False, False]))
    charge = result["charge_at_pH_7"]
    assert charge["flagged_available"] == 2
    assert charge["flagged_high"] == charge["flagged_low"] == 1
    assert charge["flagged_attr_available"] == charge["flagged_attr_driver"] == 1
    assert charge["all_attr_available"] == 1  # incomplete, zero and negative mass excluded
    assert result["surface_gravy"]["all_available"] == 0
    assert result["surface_gravy"]["all_attr_available"] == 0


def test_driver_inventory_requires_every_exact_scored_slice(tmp_path):
    path = tmp_path / "driver.tsv"
    pd.DataFrame(
        {
            "protein_id": ["A|domain1|x|1-10"],
            "iso_score": [0.8],
            "flagged": [True],
            "aromaticity_z": [2.1],
        }
    ).to_csv(path, sep="\t", index=False)
    cross = pd.DataFrame(
        {
            "orthogroup": ["OG1"],
            "domain": ["domain1"],
            "physchem_source_protein_id": ["A|domain1|x|1-10"],
            "physchem_z": [4],
            "physchem_raw": [0.8],
        }
    )
    result = summarize_drivers({"OG1_domain1": path}, cross, 3.5)
    assert result["scored_slices"] == 1
    with pytest.raises(ValueError, match="omits"):
        summarize_drivers({}, cross, 3.5)
    cross.loc[0, "physchem_source_protein_id"] = "A|domain1|x|2-11"
    with pytest.raises(ValueError, match="identities"):
        summarize_drivers({"OG1_domain1": path}, cross, 3.5)


def test_independent_modified_z_including_zero_mad_fallback():
    frame = pd.DataFrame(
        {
            "orthogroup": ["OG1"] * 3,
            "domain": ["domain1"] * 3,
            "physchem_raw": [0, 0, 3],
            "physchem_z": [0, 0, 3 / np.sqrt(2)],
            "physchem_z_rescaled": [0, 0, 3 / np.sqrt(2)],
        }
    )
    assert reproduce_sampled_scores(frame, "physchem") == 1
    frame.loc[2, "physchem_z"] = 100
    with pytest.raises(ValueError, match="Independent"):
        reproduce_sampled_scores(frame, "physchem")


def test_production_outlier_artifacts_reconcile_without_downloads():
    from pub.src.outlier_sources import read_lock

    root = Path(__file__).parents[1]
    manifest = json.loads((root / "manifests/outlier_figures.json").read_text())
    lock, records = read_lock(root)
    assert len(records) == lock["object_count"]
    assert sha256(root / "manifests/outlier_sources.json") == manifest["source_lock_sha256"]
    assert sha256(root / "stats/outliers.json") == manifest["stats_sha256"]
    for name, digest in manifest["code"].items():
        assert sha256(root / "src" / name) == digest, "Rebuild outlier figures after code changes"
    for name, digest in manifest["shared_code"].items():
        assert sha256(Path(inspect.getfile(importlib.import_module(name)))) == digest
    for name, record in manifest["figure_files"].items():
        assert Path(name).name == name and Path(name).suffix in {".svg", ".pdf", ".png"}
        assert sha256(root / "figures" / name) == record["sha256"]
    stats = json.loads((root / "stats/outliers.json").read_text())
    assert sum(stats["availability_patterns"].values()) == stats["triage_rows"]
    assert sum(stats["complete_case_flags"].values()) == stats["jointly_scored"]["memberships"]
    overlap = stats["screen_overlap"]
    assert overlap["jointly_scored_flagged"] == sum(
        n for pattern, n in stats["complete_case_flags"].items() if "1" in pattern
    )
    assert overlap["jointly_scored_single_flag"] == sum(
        n for pattern, n in stats["complete_case_flags"].items() if pattern.count("1") == 1
    )
    assert overlap["single_flag_percent"] == pytest.approx(
        100 * overlap["jointly_scored_single_flag"] / overlap["jointly_scored_flagged"]
    )
    assert sum(stats["partial_case_flags"].values()) == stats["partially_scored"]["memberships"]
    assert stats["multi_flag"]["collapsed_memberships"] == (
        stats["multi_flag"]["same_copy"] + stats["multi_flag"]["different_copies"]
    )
    assert (
        stats["drivers"]["scored_slices"]
        == stats["modalities"]["physchem"]["scored"]["memberships"]
    )
    for data in stats["modalities"].values():
        assert sum(b["scored"] for b in data["group_size_bins"]) == data["scored"]["memberships"]
        assert sum(b["flagged"] for b in data["group_size_bins"]) == data["flagged"]["memberships"]
        counts = [data["sensitivity"][str(t)]["flagged"] for t in stats["threshold_sensitivity"]]
        assert counts == sorted(counts, reverse=True)
    for data in stats["drivers"]["features"].values():
        for prefix in ("all_", "flagged_"):
            assert data[prefix + "high"] + data[prefix + "low"] <= data[prefix + "available"]
            assert data[prefix + "attr_driver"] <= data[prefix + "attr_available"]
