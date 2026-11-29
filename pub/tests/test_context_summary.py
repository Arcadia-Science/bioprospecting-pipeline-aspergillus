"""Magnitude, direction, and missingness must remain separate in context comparisons."""

from __future__ import annotations
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from asp_core.artifacts import sha256

from pub.src.context_summary import PROPERTIES, analyze_group, configuration, summarize_values


def test_gap_size_and_reversal_are_distinct_and_invariant_to_endpoint_order():
    rows = pd.DataFrame(
        [
            [3, 1, 2, 1],  # smaller, same order
            [3, 1, 0, 3],  # larger, reversed
            [3, 1, 0, 1],  # smaller, reversed
            [3, 1, 1, 3],  # same gap, reversed
            [1, 1, 2, 1],  # domain-only tie
            [2, 1, 1, 1],  # full-only tie
            [1, 1, 1, 1],  # both tied
        ],
        columns=["domain_a", "domain_b", "full_a", "full_b"],
    )
    table, stats = summarize_values(rows, 1e-9)
    assert stats["magnitude_counts"] == dict(smaller=3, tied=2, larger=2)
    assert stats["order_counts"] == dict(
        comparable=4, reversed=3, same=1, domain_tie_only=1, full_tie_only=1, both_tied=1
    )
    assert stats["reversal_fraction_of_comparable"] == 0.75
    assert table.change_in_absolute_difference.tolist() == [-1, 1, -1, 0, 1, -1, 0]
    swapped = rows.rename(
        columns={
            "domain_a": "domain_b",
            "domain_b": "domain_a",
            "full_a": "full_b",
            "full_b": "full_a",
        }
    )
    assert summarize_values(swapped, 1e-9)[1] == stats


def test_tolerance_empty_and_nonfinite_values():
    table = pd.DataFrame(
        [[1, 1 + 1e-12, 1, 1 - 1e-12]], columns=["domain_a", "domain_b", "full_a", "full_b"]
    )
    _, stats = summarize_values(table, 1e-9)
    assert stats["magnitude_counts"]["tied"] == stats["order_counts"]["both_tied"] == 1
    assert stats["reversal_fraction_of_comparable"] is None
    _, empty = summarize_values(table.iloc[:0], 1e-9)
    assert empty["pairs"] == 0
    assert all(x is None for x in empty["magnitude_fractions"].values())
    assert all(x is None for x in empty["change_in_absolute_difference"].values())
    table.loc[0, "full_a"] = np.nan
    with pytest.raises(ValueError, match="finite"):
        summarize_values(table, 1e-9)


def inputs():
    eligible = pd.DataFrame(index=list("ABCDE"))
    pairs = pd.DataFrame(dict(acc_a=list("AAAABBCD"), acc_b=list("BCDECDEE")))
    # Missing C-D and B-E; missing similarity C-E; warn D; missing pI E.
    valid = pd.Series([True, True, True, True, True, True, False, True])
    records = [
        dict(
            accession=a,
            full_length_outlier=a == "D",
            values={
                "domain": dict(zip(PROPERTIES, [i, 2 * i], strict=True)),
                "full": dict(zip(PROPERTIES, [i / 2, None if a == "E" else 3 * i], strict=True)),
            },
        )
        for i, a in enumerate("ABCDE")
    ]
    return eligible, pairs, valid, records, dict(numerical_tolerance=1e-9)


def test_pair_accounting_keeps_missing_length_and_property_exclusions_separate():
    counts, properties, table, ledger = analyze_group(*inputs())
    assert counts == dict(
        eligible_members=5,
        possible_pairs=10,
        absent_pairs=2,
        missing_similarity_pairs=1,
        observed_eligible_pairs=7,
        members_with_length_warning=1,
        pairs_excluded_length_warning=3,
        pairs_excluded_missing_property=1,
        analyzed_pairs=3,
        represented_members=3,
    )
    assert ledger.status.value_counts().to_dict() == dict(
        analyzed=3, length_warning=3, missing_property=1, missing_similarity=1
    )
    assert len(table) == 6
    assert set(zip(table.acc_a, table.acc_b, strict=True)) == {("A", "B"), ("A", "C"), ("B", "C")}
    assert properties[PROPERTIES[0]]["magnitude_counts"]["smaller"] == 3
    assert properties[PROPERTIES[1]]["magnitude_counts"]["larger"] == 3


def test_missing_or_duplicate_sequence_record_fails():
    args = list(inputs())
    args[3] = args[3][1:]
    with pytest.raises(ValueError, match="Duplicate or missing"):
        analyze_group(*args)
    args = list(inputs())
    args[3].append(args[3][0])
    with pytest.raises(ValueError, match="Duplicate or missing"):
        analyze_group(*args)


@pytest.mark.parametrize("tolerance", [True, 0, -1, float("nan"), 1e-8, 0.1])
def test_no_biological_threshold_can_silently_replace_numeric_tolerance(tmp_path, tolerance):
    cfg = json.loads(
        (Path(__file__).resolve().parents[1] / "config/contextsummary.json").read_text()
    )
    cfg["numerical_tolerance"] = tolerance
    (tmp_path / "config").mkdir()
    (tmp_path / "config/contextsummary.json").write_text(json.dumps(cfg))
    with pytest.raises(ValueError, match="rules"):
        configuration(tmp_path)


def test_committed_context_summary_reconciles():
    root = Path(__file__).resolve().parents[1]
    stats = json.loads((root / "stats/contextsummary.json").read_text())
    parent = json.loads((root / "manifests/pair_sources.json").read_text())
    assert [(g["og"], g["domain"], g["selection_role"]) for g in stats["groups"]] == [
        (g["og"], g["domain"], g["role"]) for g in parent["selection"]
    ]
    for name, digest in stats["inputs"].items():
        assert sha256(root / "manifests" / name) == digest
    for g in stats["groups"]:
        c = g["counts"]
        assert (
            c["possible_pairs"]
            == c["observed_eligible_pairs"] + c["missing_similarity_pairs"] + c["absent_pairs"]
        )
        assert (
            c["observed_eligible_pairs"]
            == c["pairs_excluded_length_warning"]
            + c["pairs_excluded_missing_property"]
            + c["analyzed_pairs"]
        )
        assert c["represented_members"] <= c["eligible_members"] - c["members_with_length_warning"]
        for p in g["properties"].values():
            assert p["pairs"] == c["analyzed_pairs"] == sum(p["magnitude_counts"].values())
            o = p["order_counts"]
            assert o["same"] + o["reversed"] == o["comparable"]
            assert (
                o["comparable"] + o["domain_tie_only"] + o["full_tie_only"] + o["both_tied"]
                == p["pairs"]
            )
            assert sum(p["magnitude_fractions"].values()) == pytest.approx(1)
    manifest = json.loads((root / "manifests/contextsummary_figures.json").read_text())
    assert manifest["stats_sha256"] == sha256(root / "stats/contextsummary.json")
    assert manifest["config_sha256"] == sha256(root / "config/contextsummary.json")
    for name, digest in manifest["code"].items():
        assert sha256(root / "src" / name) == digest
    for name, record in manifest["figure_files"].items():
        path = root / "figures" / name
        assert sha256(path) == record["sha256"] and path.stat().st_size == record["bytes"]
