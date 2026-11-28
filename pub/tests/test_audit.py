"""Small adversarial cohorts test accounting without AWS or production outputs."""

from __future__ import annotations
import json

import pytest

from pub.src.audit import audit, table
from pub.src.sources import write_json


def test_partition_and_overlapping_core_lists(cohort):
    stats, ledger = audit(*cohort)
    assert stats["counts"]["core_union"] == 4
    assert stats["counts"]["core_overlap"] == 1
    assert [r["cohort"] for r in ledger] == [
        "excluded_oversized",
        "gate_passed",
        "gate_excluded",
        "gate_excluded",
        "outside_core",
    ]
    assert stats["gate_exclusion_reasons"] == {
        "below_domain_member_threshold": 1,
        "skip(too_few_structures)": 1,
    }
    assert ledger[-1]["stage_status"] == "not_scheduled"
    assert stats["stages"]["stage"]["observed_ogs"] == 1


@pytest.mark.parametrize("source", ["families", "samples", "domains", "stage"])
def test_duplicate_keys_are_not_silently_collapsed(cohort, source):
    _, paths = cohort
    p = paths[source]
    p.write_text(p.read_text() + p.read_text().splitlines()[1] + "\n")
    with pytest.raises(ValueError, match="Duplicate"):
        audit(*cohort)


def test_submission_duplicate_rejected(cohort):
    cohort[1]["submitted"].write_text("OG1\nOG1\nOG2\nOG3\n")
    with pytest.raises(ValueError, match="duplicate"):
        audit(*cohort)


def test_input_manifest_checksum_is_checked(cohort):
    cohort[1]["submitted"].write_text("OG3\nOG2\nOG1\n")
    with pytest.raises(ValueError, match="checksum"):
        audit(*cohort)


@pytest.mark.parametrize("value", ["FALSE", "unknown"])
def test_gate_disagreement_and_invalid_boolean(cohort, value):
    path = cohort[1]["domains"]
    path.write_text(path.read_text().replace("True", value))
    with pytest.raises(ValueError, match="Gate disagrees|Invalid boolean"):
        audit(*cohort)


def test_missing_stage_is_not_unflagged_or_excluded(cohort):
    path = cohort[1]["stage"]
    path.write_text("orthogroup,status,skipped\n")
    stats, ledger = audit(*cohort)
    assert stats["stages"]["stage"]["missing_ogs"] == 1
    assert ledger[1]["stage_status"] == "missing_summary"
    assert any("lack summary rows" in s for s in stats["open_items"])


def test_no_status_schema_is_explicit(cohort):
    cohort[1]["stage"].write_text("orthogroup,skipped\nOG1,False\n")
    stats, ledger = audit(*cohort)
    assert stats["stages"]["stage"]["status_counts"] == {"status_not_recorded": 1}
    assert ledger[1]["stage_status"] == "status_not_recorded"


def test_nonpassed_og_cannot_enter_downstream(cohort):
    cohort[1]["stage"].write_text("orthogroup,status,skipped\nOG2,ok,False\n")
    with pytest.raises(ValueError, match="non-gate-passed"):
        audit(*cohort)


def test_validation_count_disagreement(cohort):
    path = cohort[1]["run_validation"]
    value = json.loads(path.read_text())
    value["gate_passed"] = 2
    write_json(path, value)
    with pytest.raises(ValueError, match="validation counts"):
        audit(*cohort)


def test_unpinned_source_patch_rejected(cohort):
    path = cohort[1]["run_manifest"]
    value = json.loads(path.read_text())
    value["code_changes"] = True
    write_json(path, value)
    with pytest.raises(ValueError, match="unreviewed code changes"):
        audit(*cohort)


def test_malformed_csv_rejected(tmp_path):
    p = tmp_path / "bad.csv"
    p.write_text("orthogroup,status\nOG1\n")
    with pytest.raises(ValueError, match="malformed"):
        table(p)
