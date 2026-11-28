from __future__ import annotations
import json

import pytest

from pub.src.case_sources import CaseSources, model_confidence


def test_frozen_sources_reject_changed_uri_and_unpinned_objects(tmp_path):
    source = CaseSources.__new__(CaseSources)
    source.root = tmp_path
    source.client = None
    source.frozen = True
    source.data = {
        "objects": {"a": {"uri": "s3://bucket/key"}},
        "missing": {"b": "s3://bucket/b"},
        "selection": [{"og": "OG1"}],
    }
    with pytest.raises(ValueError, match="URI changed"):
        source.get("a", "s3://other/key")
    with pytest.raises(ValueError, match="Unpinned"):
        source.get("new", "s3://bucket/new", optional=True)
    assert source.get("b", "s3://bucket/b", optional=True) is None
    with pytest.raises(ValueError, match="Inconsistent"):
        source.get("b", "s3://bucket/b")
    source.freeze([{"og": "OG1"}])
    with pytest.raises(ValueError, match="differs"):
        source.freeze([{"og": "OG2"}])


def test_confidence_uses_exact_domain_span_and_rejects_numbering(tmp_path):
    path = tmp_path / "model.pdb"

    def write(numbers=(1, 2, 3)):
        path.write_text(
            "".join(
                f"ATOM  {i:5d}  CA  ALA A{n:4d}    {i:8.3f}{0:8.3f}{0:8.3f}"
                f"{1:6.2f}{b:6.2f}           C\n"
                for i, (n, b) in enumerate(zip(numbers, (40, 80, 90), strict=True), 1)
            )
            + "END\n"
        )

    write()
    values = model_confidence(path, "AAA", 2, 3)
    assert values["domain_mean_plddt"] == 85
    assert values["domain_confident_fraction"] == 1
    assert values["full_mean_plddt"] == 70
    assert model_confidence(None, "AAA", 2, 3)["domain_mean_plddt"] is None
    with pytest.raises(ValueError, match="span"):
        model_confidence(path, "AAA", 2, 4)
    with pytest.raises(ValueError, match="sequence"):
        model_confidence(path, "AAG", 2, 3)
    write((2, 3, 4))
    with pytest.raises(ValueError, match="numbering"):
        model_confidence(path, "AAA", 2, 3)


def test_committed_source_snapshot_and_compact_statistics_reconcile():
    from pathlib import Path

    from asp_core.artifacts import sha256

    root = Path(__file__).resolve().parents[1]
    lock = json.loads((root / "manifests/case_sources.json").read_text())
    config = root / "config/cases.json"
    assert lock["config_sha256"] == sha256(config)
    for name, digest in lock["source_locks"].items():
        assert sha256(root / "manifests" / name) == digest
    stats = json.loads((root / "stats/cases.json").read_text())
    assert stats["selection"]["selected"] == lock["selection"]
    assert len(stats["cases"]) == 4
    assert len({c["og"] for c in stats["cases"]}) == 4
    for c in stats["cases"]:
        assert c["quality_checked_n"] <= c["cohort_n"] <= c["original_og_n"]
        assert len(c["members"]) == 3
        assert set(c["selected"].values()) == {r["accession"] for r in c["members"]}
        for r in c["members"]:
            assert 1 <= r["start"] <= r["end"] <= r["full_length"]
            assert "sequence" not in r
            assert len(r["sequence_sha256"]) == 64
            assert r["screen_flags"] == {
                m: v is not None and v >= 3.5 for m, v in r["screen_z"].items()
            }
    manifest = json.loads((root / "manifests/case_figures.json").read_text())
    assert manifest["stats_sha256"] == sha256(root / "stats/cases.json")
    for name, digest in manifest["code"].items():
        assert digest == sha256(root / "src" / name)
    for name, record in manifest["figure_files"].items():
        assert record["sha256"] == sha256(root / "figures" / name)
