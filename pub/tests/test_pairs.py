"""Rank before quality inspection, preserve rejections, and check both endpoints."""

from pathlib import Path

import pandas as pd
import pytest

from pub.src.pair_selection import candidate_pools, quality_reasons
from pub.src.pairs import configuration


@pytest.fixture
def cfg():
    return configuration(Path(__file__).resolve().parents[1])


def test_rankings_shared_pairs_and_retention_median_filters(cfg):
    rows = []
    for og, pattern, hyd, pi, identity in (
        ("OG0000001", "contrast", 0.3, 1.0, 0.85),
        ("OG0000002", "contrast", 0.2, 4.0, 0.9),
        ("OG0000003", "retention", 0.01, 0.1, 0.2),
        ("OG0000004", "retention", 0.2, 0.9, 0.1),
        ("OG0000005", "retention", 0.05, 0.3, 0.25),
    ):
        for metric in ("six_properties", "sequence_only"):
            rows.append(
                dict(
                    og=og,
                    domain="domain1_copy2",
                    pattern=pattern,
                    metric=metric,
                    acc_a="a",
                    acc_b="b",
                    gravy_kyte_doolittle_abs_difference=hyd,
                    isoelectric_point_abs_difference=pi,
                    shorter_identity=identity,
                    tm_avg=0.9,
                )
            )
    frame = pd.DataFrame(rows)
    pools, audit = candidate_pools(frame, set(), cfg)
    assert list(pools["hydrophobicity_contrast"].og) == ["OG0000001", "OG0000002"]
    assert list(pools["pi_contrast"].og) == ["OG0000002", "OG0000001"]
    # The most divergent sequence is excluded because both raw effects exceed the medians.
    assert list(pools["property_retention"].og) == ["OG0000003", "OG0000005"]
    assert audit["retention_effect_bounds"]["gravy_kyte_doolittle_abs_difference"] == 0.05
    pools, _ = candidate_pools(frame, {"OG0000001"}, cfg)
    assert list(pools["hydrophobicity_contrast"].og) == ["OG0000002"]
    altered = frame[~(frame.og.eq("OG0000002") & frame.metric.eq("sequence_only"))]
    pools, _ = candidate_pools(altered, set(), cfg)
    assert list(pools["pi_contrast"].og) == ["OG0000001"]
    with pytest.raises(ValueError, match="Duplicate"):
        candidate_pools(pd.concat([frame, frame.iloc[[0]]]), set(), cfg)


def test_both_endpoints_need_sequence_model_and_confidence_checks(cfg):
    def record(acc):
        return dict(
            accession=acc,
            sequence="A" * 100,
            start=21,
            end=80,
            full_length_outlier=False,
            structure_status="Matched sequence; saved measurements reproduced",
            confidence=dict(
                domain_mean_plddt=80, full_mean_plddt=75, domain_confident_fraction=0.8
            ),
        )

    records = [record("a"), record("b")]
    alignment = {"a": "A" * 60, "b": "A" * 60}
    evidence = dict(aligned_fraction_of_longer=0.9)
    assert quality_reasons(records, alignment, evidence, cfg) == []
    records[1]["confidence"]["domain_mean_plddt"] = 65
    records[0]["full_length_outlier"] = True
    alignment["b"] = "A" * 59 + "C"
    evidence["aligned_fraction_of_longer"] = 0.7
    reasons = quality_reasons(records, alignment, evidence, cfg)
    assert len(reasons) == 4
    assert any("b: domain_mean" in x for x in reasons)
    assert any("a: full-length" in x for x in reasons)
    assert any("alignment differs" in x for x in reasons)
    assert any("aligned coverage" in x for x in reasons)


def test_fresh_export_bootstrap_and_corruption_rejection(tmp_path, monkeypatch):
    import gzip
    import hashlib
    from types import SimpleNamespace

    from pub.src import audit, cohort
    from pub.src.pairs import candidate_export
    from pub.src.report import ledger_bytes
    from pub.src.sources import write_json

    payload = gzip.compress(b"og,metric\nOG0000001,six_properties\n", mtime=0)
    write_json(
        tmp_path / "manifests/cohort_figures.json",
        {"exports": {"cohort-examples.csv.gz": hashlib.sha256(payload).hexdigest()}},
    )
    ledger = [{"orthogroup": "OG0000001", "cohort": "gate_passed"}]
    monkeypatch.setattr(audit, "audit", lambda config, paths: ({}, ledger))
    calls = []

    def rebuild(root):
        assert (root / "exports/og-ledger.csv.gz").read_bytes() == ledger_bytes(ledger)
        calls.append(root)
        (root / "exports/cohort-examples.csv.gz").write_bytes(payload)

    monkeypatch.setattr(cohort, "analyze", rebuild)
    source = SimpleNamespace(base_config={}, base={})
    path, frame = candidate_export(tmp_path, source)
    assert frame.og.tolist() == ["OG0000001"] and calls == [tmp_path]
    candidate_export(tmp_path, source)
    assert len(calls) == 1
    path.write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="differs"):
        candidate_export(tmp_path, source)
    assert len(calls) == 1


def test_pair_source_reuses_parent_bytes_and_negative_records(tmp_path):
    from asp_core.artifacts import sha256

    from pub.src.pair_sources import PairSources
    from pub.src.sources import cache_path

    source = PairSources.__new__(PairSources)
    source.root = tmp_path
    source.client = None
    source.frozen = True
    file = tmp_path / "file"
    file.write_bytes(b"abc")
    record = {"uri": "s3://test/pinned", "sha256": sha256(file), "bytes": 3}
    path = cache_path(tmp_path, record)
    path.parent.mkdir(parents=True)
    path.write_bytes(b"abc")
    source.known = {record["uri"]: record}
    source.known_missing = {"s3://test/absent"}
    source.data = {"objects": {}, "missing": {}, "selection": [{"og": "OG0000001"}]}
    assert source.get("parent", record["uri"]) == path
    assert source.get("absent", "s3://test/absent", optional=True) is None
    with pytest.raises(ValueError, match="absent"):
        source.get("absent", "s3://test/absent")
    with pytest.raises(ValueError, match="Unpinned"):
        source.get("new", "s3://test/new")
    with pytest.raises(ValueError, match="differs"):
        source.freeze([{"og": "OG0000002"}])


def test_outside_composition_reconstructs_full_gravy():
    from pub.src.context import outside_domain

    r = dict(
        sequence="AAII",
        start=1,
        end=2,
        values={"domain": {"gravy_kyte_doolittle": 1.8}, "full": {"gravy_kyte_doolittle": 3.15}},
        confidence={"domain_mean_plddt": 90.0, "full_mean_plddt": 70.0},
    )
    result = outside_domain(r)
    assert result["residues"] == 2
    assert result["gravy"] == 4.5
    assert result["reconstructed_full_gravy"] == pytest.approx(3.15)
    assert result["mean_plddt"] == 50
    r["values"]["full"]["gravy_kyte_doolittle"] = 0
    with pytest.raises(ValueError, match="reconstruct"):
        outside_domain(r)


def test_context_search_requires_similar_domains_and_normal_full_lengths(monkeypatch):
    from types import SimpleNamespace

    from pub.src import context

    records = [
        dict(
            accession=a, full_length_outlier=a == "d", values={"full": {"gravy_kyte_doolittle": v}}
        )
        for a, v in zip("abcd", [0.0, 1.0, 3.0, 5.0], strict=True)
    ]
    pairs = pd.DataFrame(
        dict(
            acc_a=["a"] * 3,
            acc_b=list("bcd"),
            shorter_identity=0.95,
            tm_avg=0.99,
            six_properties_distance=[0.1, 0.4, 0.1],
            sequence_only_distance=[0.1, 0.4, 0.1],
            gravy_kyte_doolittle_abs_difference=0.1,
        )
    )
    monkeypatch.setattr(
        context,
        "cohort_configuration",
        lambda root: dict(similar_sequence_min=0.8, similar_structure_min=0.8),
    )
    monkeypatch.setattr(context, "PairBundle", lambda *a: None)
    monkeypatch.setattr(
        context,
        "explorer_module",
        lambda: SimpleNamespace(prepare=lambda *a: dict(records=records)),
    )
    monkeypatch.setattr(
        context,
        "group_comparisons",
        lambda *a: (
            {},
            {m: dict(close_cutoff=0.2) for m in ("six_properties", "sequence_only")},
            pairs,
        ),
    )
    pool, cohorts = context.context_pool(
        SimpleNamespace(root=Path("/unused")),
        [dict(og="OG0000001", domain="domain1")],
        dict(rank_property="gravy_kyte_doolittle"),
    )
    assert len(pool) == 1 and pool.iloc[0].acc_b == "b"
    assert pool.iloc[0].amplification == pytest.approx(0.9)
    assert cohorts[0]["eligible_pairs"] == 3 and cohorts[0]["similar_domain_pairs"] == 1


def test_committed_pair_snapshots_evidence_and_figures_reconcile():
    import json

    import numpy as np
    from asp_core.artifacts import sha256

    from pub.src.pair_sources import identities

    root = Path(__file__).resolve().parents[1]
    for stage in ("pair", "context"):
        lock = json.loads((root / "manifests" / f"{stage}_sources.json").read_text())
        assert all(lock[k] == v for k, v in identities(root, stage).items())
    stats = json.loads((root / "stats/pairs.json").read_text())
    opposite = json.loads((root / "stats/context.json").read_text())
    attempts = stats["selection"]["attempts"]
    assert stats["selection"]["attempt_count"] == len(attempts)
    assert stats["selection"]["rejected_count"] == sum(bool(a["reasons"]) for a in attempts)
    assert len(stats["examples"]) == 3
    assert len({(e["og"], e["domain"]) for e in stats["examples"]}) == 3
    for ex in [*stats["examples"], opposite["example"]]:
        assert not ex["reasons"] and len(ex["records"]) == 2
        assert ex["evidence"]["aligned_fraction_of_longer"] >= 0.8
        for r in ex["records"]:
            assert "sequence" not in r
            assert len(r["sequence_sha256"]) == 64
            assert len(r["full_plddt"]) == r["full_length"]
            assert r["domain_plddt"] == r["full_plddt"][r["start"] - 1 : r["end"]]
            assert np.mean(r["domain_plddt"]) == pytest.approx(r["confidence"]["domain_mean_plddt"])
            assert np.mean(r["full_plddt"]) == pytest.approx(r["confidence"]["full_mean_plddt"])
            assert not r["full_length_outlier"]
        for scope in ("domain", "full"):
            for key, value in ex["absolute_differences"][scope].items():
                assert value == pytest.approx(
                    abs(
                        ex["records"][0]["values"][scope][key]
                        - ex["records"][1]["values"][scope][key]
                    )
                )
    for r in opposite["example"]["records"]:
        outside = r["outside_domain"]
        n = r["end"] - r["start"] + 1
        assert n + outside["residues"] == r["full_length"]
        assert outside["reconstructed_full_gravy"] == pytest.approx(
            r["values"]["full"]["gravy_kyte_doolittle"]
        )
    manifest = json.loads((root / "manifests/pair_figures.json").read_text())
    assert manifest["stats_sha256"] == sha256(root / "stats/pairs.json")
    assert manifest["context_stats_sha256"] == sha256(root / "stats/context.json")
    for name, digest in manifest["code"].items():
        assert sha256(root / "src" / name) == digest
    for name, record in manifest["figure_files"].items():
        assert sha256(root / "figures" / name) == record["sha256"]


def test_context_exports_properties_once_and_enforces_parent_cohorts(tmp_path, monkeypatch):
    import copy
    from types import SimpleNamespace

    from pub.src import context
    from pub.src.sources import write_json

    write_json(
        tmp_path / "config/context.json",
        dict(
            schema_version=1,
            rank_property="gravy_kyte_doolittle",
            maximum_attempts=30,
            scope="three_selected_pair_cohorts",
        ),
    )
    base = [dict(role=f"r{i}", og=f"OG000000{i}", domain="domain1") for i in (1, 2, 3)]
    write_json(tmp_path / "manifests/pair_sources.json", dict(selection=base))
    write_json(tmp_path / "manifests/context_sources.json", {})
    (tmp_path / "exports").mkdir()
    frozen = []
    monkeypatch.setattr(
        context, "PairSources", lambda *a, **kw: SimpleNamespace(freeze=frozen.append)
    )
    monkeypatch.setattr(context, "pair_configuration", lambda root: {})
    pool = pd.DataFrame(
        [dict(og="OG0000001", domain="domain1", acc_a="a", acc_b="b", amplification=1.35)]
    )
    monkeypatch.setattr(context, "context_pool", lambda *a: (pool, []))
    records = [
        dict(
            accession=acc,
            sequence=seq,
            start=1,
            end=2,
            stats={},
            confidence=dict(domain_mean_plddt=90.0, full_mean_plddt=70.0),
            values={
                "domain": dict(length=2, gravy_kyte_doolittle=1.8),
                "full": dict(length=4, gravy_kyte_doolittle=gravy),
            },
        )
        for acc, seq, gravy in [("a", "AAII", 3.15), ("b", "AAAA", 1.8)]
    ]
    monkeypatch.setattr(
        context,
        "check_pair",
        lambda *a: dict(
            og="OG0000001",
            domain="domain1",
            records=copy.deepcopy(records),
            reasons=[],
            alignment={"a": "AA", "b": "AA"},
        ),
    )
    _, _, names = context.analyze_context(tmp_path, base)
    assert len(frozen) == 1
    csv = pd.read_csv(tmp_path / "exports/context-checked-properties.csv.gz")
    assert csv.full_length.tolist() == [4, 4]
    assert csv.domain_length.tolist() == [2, 2]
    assert len(csv.columns) == len(set(csv.columns))
    assert all((tmp_path / "exports" / n).is_file() for n in names)
    with pytest.raises(ValueError, match="frozen parent"):
        context.analyze_context(tmp_path, [{**base[0], "og": "OG9999999"}, *base[1:]])
