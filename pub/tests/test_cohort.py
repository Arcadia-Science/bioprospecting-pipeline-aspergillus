"""Cohort comparisons: exact copies, ties, missing evidence and same-cohort sensitivity."""

from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pub.src.cohort import compare, configuration, members, validate_pairs


@pytest.fixture
def cfg():
    return configuration(Path(__file__).resolve().parents[1])


def tables(cfg):
    ids = list("abcd")
    raw = pd.DataFrame(
        {
            "protein_id": [f"{a}|domain1_copy2|foldseek_cath|2-11" for a in ids],
            "length": 10,
            **{k: [0.0, 0.0, 1.0, 2.0] for k in cfg["property_keys"]},
        }
    )
    manifest = pd.DataFrame(
        dict(
            accession=ids,
            domain_label="domain1_copy2",
            start=2,
            end=11,
            length=10,
            source="foldseek_cath",
            ambiguous=False,
            has_structure=True,
        )
    )
    phys = pd.DataFrame(
        dict(
            orthogroup="OG0000001",
            domain="domain1_copy2",
            parent_protein=ids,
            protein_id=raw.protein_id,
            physchem_peripherality_z=0.0,
        )
    )
    struct = pd.DataFrame(
        dict(
            orthogroup="OG0000001",
            domain="domain1_copy2",
            accession=ids,
            structural_peripherality_z_rescaled=0.0,
            length_filtered=False,
        )
    )
    return raw, manifest, phys, struct


def test_exact_copy_eligibility_and_span_checks(cfg):
    raw, manifest, phys, struct = tables(cfg)
    args = dict(og="OG0000001", domain="domain1_copy2", cfg=cfg)
    eligible, counts = members(raw, manifest, phys, struct, **args)
    assert list(eligible.index) == list("abcd")
    assert counts["eligible_members"] == 4
    manifest.loc[0, "ambiguous"] = True
    phys.loc[1, "physchem_peripherality_z"] = np.nan
    struct.loc[2, "length_filtered"] = True
    raw.loc[3, cfg["property_keys"][0]] = np.nan
    eligible, counts = members(raw, manifest, phys, struct, **args)
    assert eligible.empty
    assert (
        sum(
            counts[k]
            for k in (
                "ambiguous_or_no_structure",
                "no_finite_physchem_score",
                "no_finite_structural_score_or_length_filtered",
                "missing_raw_property",
            )
        )
        == 4
    )
    manifest.loc[0, "start"] = 1
    with pytest.raises(ValueError, match="coordinates"):
        members(raw, manifest, phys, struct, **args)
    manifest.loc[0, "start"] = 2
    struct.loc[1, "domain"] = "domain1"
    # A score from another copy does not transfer to this copy.
    raw, manifest, phys, _ = tables(cfg)
    eligible, counts = members(raw, manifest, phys, struct, **args)
    assert list(eligible.index) == ["a", "d"]


def pair_table():
    pairs = pd.DataFrame(combinations("abcd", 2), columns=["acc_a", "acc_b"])
    pairs["shorter_identity"] = [0.2, 0.9, 0.9, 0.9, 0.9, 0.5]
    pairs["tm_avg"] = 0.85
    pairs["tm_norm_chain1"] = 0.8
    pairs["tm_norm_chain2"] = 0.9
    pairs["orthogroup"] = "OG0000001"
    pairs["domain_label"] = "domain1_copy2"
    return pairs


def test_midrank_distances_ties_and_same_cohort_sensitivity(cfg):
    raw, manifest, phys, struct = tables(cfg)
    eligible, _ = members(raw, manifest, phys, struct, "OG0000001", "domain1_copy2", cfg)
    pairs = pair_table()
    stats, result = compare(pairs, eligible, cfg)
    # Tied a/b have midrank 1.5; d has rank 4: normalized distance = 2.5/3.
    assert result.loc[2, "six_properties_distance"] == pytest.approx(2.5 / 3)
    assert result.loc[0, "six_properties_distance"] == 0
    for metric in ("six_properties", "sequence_only"):
        assert stats[metric]["contrast"]["pairs"] == 2  # a-d and b-d
        assert stats[metric]["retention"]["pairs"] == 1  # tied a-b
        assert stats[metric]["tm_0.9"] == {"contrast": 0, "retention": 0}
        # Matched background: all four high-identity/TM pairs (|diff| 1, 2, 1, 2).
        key = cfg["sequence_property_keys"][0]
        contrast = stats[metric]["contrast"]
        assert contrast["background_median_abs_differences"][key] == pytest.approx(1.5)
        assert contrast["median_abs_differences"][key] == pytest.approx(2.0)
        assert stats[metric]["retention"]["background_median_abs_differences"][key] == 0
    # Surface-only variation can drive the six-property rule on the same pairs.
    eligible[cfg["sequence_property_keys"]] = 1.0
    stats, result = compare(pairs, eligible, cfg)
    assert stats["six_properties"]["contrast"]["pairs"] == 2
    assert stats["sequence_only"]["contrast"]["pairs"] == 0
    assert stats["sequence_only"]["retention"]["pairs"] == 0
    assert (
        stats["six_properties"]["contrast"]["sequence_structure_pairs"]
        == (stats["sequence_only"]["contrast"]["sequence_structure_pairs"])
    )
    # Constant properties contribute zero; all-constant groups do not imply retention.
    eligible[cfg["property_keys"]] = 1.0
    stats, result = compare(pairs, eligible, cfg)
    assert stats["six_properties"]["variable_properties"] == 0
    assert not result.six_properties_retention.any()
    assert not result.six_properties_contrast.any()


def test_pair_validation_missing_is_not_negative_and_duplicates_fail():
    pairs = pair_table()
    args = ("OG0000001", "domain1_copy2", set("abcd"))
    assert validate_pairs(pairs, *args).all()
    pairs.loc[0, "shorter_identity"] = np.nan
    assert validate_pairs(pairs, *args).sum() == 5
    pairs.loc[0, "tm_avg"] = 0.2
    with pytest.raises(ValueError, match="TM average"):
        validate_pairs(pairs, *args)
    pairs = pair_table()
    extra = pairs.iloc[[0]].rename(columns={"acc_a": "acc_b", "acc_b": "acc_a"})
    with pytest.raises(ValueError, match="Duplicate"):
        validate_pairs(pd.concat([pairs, extra]), *args)
    pairs.loc[0, "domain_label"] = "domain1"
    with pytest.raises(ValueError, match="context"):
        validate_pairs(pairs, *args)


def test_end_to_end_accounting_exports_and_missing_pairs(tmp_path, monkeypatch, cfg):
    import json

    from asp_core.artifacts import sha256

    from pub.src import cohort
    from pub.src.sources import write_json

    cfg = {**cfg, "minimum_members": 3}
    root = tmp_path
    write_json(root / "config/cohort.json", cfg)
    for name in ("cohort_sources.json", "coverage_sources.json"):
        write_json(root / "manifests" / name, {})
    (root / "exports").mkdir()
    pd.DataFrame({"orthogroup": ["OG0000001", "OG0000002"], "cohort": "gate_passed"}).to_csv(
        root / "exports/og-ledger.csv.gz", index=False
    )
    records, coverage = [], []

    def add(frame, kind, domain=None):
        payload = frame.to_csv(
            index=False, sep="\t" if kind in ("properties", "manifest") else ","
        ).encode()
        temporary = root / "source"
        temporary.write_bytes(payload)
        record = dict(kind=kind, og="OG0000001", sha256=sha256(temporary), bytes=len(payload))
        path = cohort.cache_path(root, record)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)
        if domain:
            record["domain"] = domain
            records.append(record)
        else:
            coverage.append(record)

    raw, manifest, phys, struct = tables(cfg)
    add(raw, "properties", "domain1_copy2")
    # A context with no pairs remains distinct from an analyzed negative.
    add(raw, "properties", "domain2")
    pairs = pair_table().iloc[:-1].copy()  # One absent pair.
    pairs.loc[0, "shorter_identity"] = np.nan  # One observed incomplete pair.
    add(pairs, "pairs", "domain1_copy2")
    for frame, kind in ((manifest, "manifest"), (phys, "physchem"), (struct, "structural")):
        add(frame, kind)
    lock = dict(object_count=len(records), total_source_bytes=sum(r["bytes"] for r in records))
    monkeypatch.setattr(cohort.cohort_sources, "read_lock", lambda root: (lock, records))
    monkeypatch.setattr(cohort.coverage_sources, "read_lock", lambda root: ({}, coverage))
    stats, groups, exports = cohort.analyze(root)
    assert stats["statuses"] == {"analyzed": 1, "no_pair_table": 1}
    assert stats["inventory"]["gate_passed_without_tables"] == 1
    assert stats["analyzed"]["eligible_pairs"] == 4
    assert stats["analyzed"]["expected_eligible_pairs"] == 6
    assert stats["analyzed"]["missing_similarity_pairs"] == 1
    assert stats["analyzed"]["absent_eligible_pairs"] == 1
    assert stats["patterns"]["six_properties"]["retention"]["pairs"] == 0
    assert stats["patterns"]["six_properties"]["contrast"]["groups"] == 1
    assert stats["patterns"]["six_properties"]["contrast"]["member_domains"] == 3
    assert all((root / "exports" / n).exists() for n in exports)
    assert json.loads((root / "stats/cohort.json").read_text()) == stats
    baseline = json.loads((root / "stats/cohortbaseline.json").read_text())
    assert baseline["inputs"]["cohort_stats"] == sha256(root / "stats/cohort.json")
    assert np.asarray(baseline["similarity_grid"]["pairs"]).sum() == 4
    counts = np.asarray(baseline["similarity_grid"]["pairs"])
    means = baseline["similarity_grid"]["mean_six_property_distance"]
    assert all(means[i][j] is None for i, j in zip(*np.where(counts == 0), strict=True))
    for metric in baseline["patterns"].values():
        assert metric["retention"]["groups"] == 0
        for pattern in metric.values():
            for shift in pattern["group_median_minus_background"].values():
                assert (
                    sum(shift[k] for k in ("groups_above", "groups_equal", "groups_below"))
                    == (pattern["groups"])
                )
    first = [(root / "exports" / n).read_bytes() for n in exports]
    cohort.analyze(root)
    assert first == [(root / "exports" / n).read_bytes() for n in exports]


def test_committed_snapshot_statistics_and_figures_reconcile():
    import json

    from asp_core.artifacts import sha256

    from pub.src.cohort_sources import read_lock

    root = Path(__file__).resolve().parents[1]
    lock, records = read_lock(root)
    stats = json.loads((root / "stats/cohort.json").read_text())
    assert stats["rules"] == configuration(root)
    assert stats["inputs"]["cohort_sources"] == sha256(root / "manifests/cohort_sources.json")
    assert stats["inputs"]["coverage_sources"] == sha256(root / "manifests/coverage_sources.json")
    assert stats["inventory"]["contexts"] == len({(r["og"], r["domain"]) for r in records})
    assert stats["inventory"]["source_files"] == lock["object_count"]
    assert stats["inventory"]["source_bytes"] == lock["total_source_bytes"]
    assert sum(stats["statuses"].values()) == stats["inventory"]["contexts"]
    analyzed = stats["analyzed"]
    assert stats["statuses"]["analyzed"] == analyzed["groups"]
    assert analyzed["expected_eligible_pairs"] == sum(
        analyzed[k] for k in ("eligible_pairs", "missing_similarity_pairs", "absent_eligible_pairs")
    )
    for patterns in stats["patterns"].values():
        for pattern, row in patterns.items():
            assert row["ogs"] <= row["groups"] <= analyzed["groups"]
            assert row["pairs"] <= row["sequence_structure_pairs"] <= analyzed["eligible_pairs"]
            assert row["member_domains"] <= min(analyzed["eligible_members"], 2 * row["pairs"])
            assert stats["overlap"][pattern]["pairs"] <= row["pairs"]
            assert stats["overlap"][pattern]["groups"] <= row["groups"]
            for value in ("pairs", "groups"):
                sensitivity = [
                    r[value]
                    for _, r in sorted(row["tm_sensitivity"].items(), key=lambda kv: float(kv[0]))
                ]
                assert sensitivity == sorted(sensitivity, reverse=True)
    figure = json.loads((root / "manifests/cohort_figures.json").read_text())
    assert figure["stats_sha256"] == sha256(root / "stats/cohort.json")
    for name, digest in figure["code"].items():
        assert digest == sha256(root / "src" / name)
    for name, record in figure["figure_files"].items():
        assert sha256(root / "figures" / name) == record["sha256"]
