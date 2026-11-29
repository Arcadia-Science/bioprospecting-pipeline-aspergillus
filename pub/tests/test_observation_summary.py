from __future__ import annotations
import json
from pathlib import Path

import pandas as pd
import pytest

from pub.src.observation_summary import pair_summary, screen_summary


def test_overlap_uses_jointly_scored_denominator_not_partial_negatives():
    rows = []
    for i, (scores, flags) in enumerate(
        [
            ((True, True, True), (True, False, False)),
            ((True, True, True), (True, True, False)),
            ((True, False, False), (True, False, False)),
            ((False, False, False), (False, False, False)),
        ]
    ):
        row = dict(orthogroup="OG1", domain="domain1", accession=str(i))
        for s, scored, flag in zip(
            ("physchem", "patristic", "structural"), scores, flags, strict=True
        ):
            row.update({s + "_scored": scored, s + "_flagged": flag})
        rows.append(row)
    summary = screen_summary(pd.DataFrame(rows))
    assert summary["jointly_scored_flagged"] == 2
    assert summary["jointly_scored_single_flag"] == 1
    assert summary["single_flag_percent"] == 50
    assert summary["screens"]["physchem"] == {"scored": 3, "flagged": 3, "flagged_percent": 100}
    assert screen_summary(pd.DataFrame(rows[3:]))["single_flag_percent"] is None


def test_pair_counts_do_not_multiply_endpoints_or_collapse_distinct_domains():
    rows = [
        dict(
            orthogroup="OG1",
            domain_label=domain,
            acc_a=a,
            acc_b=b,
            tm_avg=0.95,
            shorter_identity=0.9,
            divergent_properties=True,
            retained_properties=False,
            value_abs_difference=v,
        )
        for domain, a, b, v in [
            ("domain1", "A", "B", 1),
            ("domain1", "A", "C", 3),
            ("domain2", "A", "B", 8),
        ]
    ]
    rows.append(
        dict(rows[0], acc_a="D", acc_b="E", divergent_properties=False, value_abs_difference=0.1)
    )
    config = dict(
        property_keys=["value"],
        similar_structure_min=0.8,
        similar_sequence_min=0.8,
        divergent_sequence_max=0.3,
    )
    table = pd.DataFrame(rows)
    result = pair_summary(table, config)
    contrast = result["divergent_properties"]
    assert contrast["pairs"] == 3 and contrast["eligible_sequence_structure_pairs"] == 4
    assert contrast["member_domains"] == 5 and contrast["families"] == 1
    assert contrast["absolute_differences"]["value"] == dict(min=1, median=3, max=8)
    retention = result["retained_properties"]
    assert retention["pairs"] == retention["eligible_sequence_structure_pairs"] == 0
    assert retention["absolute_differences"]["value"]["median"] is None
    with pytest.raises(ValueError, match="Duplicate"):
        pair_summary(
            pd.concat([table, table.iloc[:1].rename(columns={"acc_a": "acc_b", "acc_b": "acc_a"})]),
            config,
        )
    table.loc[0, "shorter_identity"] = 0.5
    with pytest.raises(ValueError, match="eligibility"):
        pair_summary(table, config)
    table.loc[0, "shorter_identity"] = 0.9
    table.loc[0, "value_abs_difference"] = float("nan")
    with pytest.raises(ValueError, match="finite"):
        pair_summary(table, config)


def test_saved_summary_reconciles_with_existing_screen_and_case_totals():
    root = Path(__file__).resolve().parents[1]
    stats = json.loads((root / "stats/downstream.json").read_text())
    outliers = json.loads((root / "stats/outliers.json").read_text())
    summary = stats["observation_summary"]
    for screen, counts in summary["screening"]["screens"].items():
        for field in ("flagged", "scored"):
            assert counts[field] == outliers["modalities"][screen][field]["memberships"]
    patterns = outliers["complete_case_flags"]
    assert summary["screening"]["jointly_scored_flagged"] == sum(
        n for pattern, n in patterns.items() if "1" in pattern
    )
    assert summary["screening"]["jointly_scored_single_flag"] == sum(
        n for pattern, n in patterns.items() if pattern.count("1") == 1
    )
    for key, counts in summary["pair_patterns"].items():
        assert counts["pairs"] == sum(c[key] for c in stats["cases"])
        assert counts["families"] == sum(c[key] > 0 for c in stats["cases"])
        assert counts["pairs"] <= counts["eligible_sequence_structure_pairs"]
        assert counts["member_domains"] <= 2 * counts["pairs"]
