"""Resolver tests. Uses moto + the config's noveltree_msa_prefix overridden
to point at the mock bucket."""

from __future__ import annotations
import logging
from pathlib import Path

import boto3
import fsspec
import pytest
import yaml
from aspergillus_bioutility import orthogroups
from aspergillus_bioutility.config import load_config

MOCK_BUCKET = "mock-noveltree"


@pytest.fixture
def mock_s3(moto_endpoint):
    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket=MOCK_BUCKET)
    return moto_endpoint


@pytest.fixture
def cfg_with_mock_prefix(mock_s3, tmp_path):
    """Build a Config whose noveltree_msa_prefix points at our mock bucket."""
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["noveltree"]["msa_prefix"] = f"s3://{MOCK_BUCKET}/alignments/original/"
    # Send the cache to tmp_path so each test starts cold.
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    base["local"]["results_dir"] = str(tmp_path / "data")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    return load_config(p)


def _seed_msas(ogs: list[str]) -> None:
    """Create empty MSA files in the mock bucket so list_all_orthogroups finds them."""
    for og in ogs:
        with fsspec.open(f"s3://{MOCK_BUCKET}/alignments/original/{og}_famsa.fa", mode="wb") as f:
            f.write(b"")


def test_list_all_orthogroups_parses_filenames(cfg_with_mock_prefix):
    _seed_msas(["OG0000001", "OG0000002", "OG0000003"])
    ogs = orthogroups.list_all_orthogroups(cfg_with_mock_prefix)
    assert ogs == ["OG0000001", "OG0000002", "OG0000003"]


def test_list_all_orthogroups_uses_cache(cfg_with_mock_prefix, monkeypatch):
    _seed_msas(["OG0000001", "OG0000002"])
    first = orthogroups.list_all_orthogroups(cfg_with_mock_prefix)
    # Add another file. Without cache invalidation, the next call should still
    # see only the originally cached set.
    _seed_msas(["OG0000003"])
    second = orthogroups.list_all_orthogroups(cfg_with_mock_prefix)
    assert first == second == ["OG0000001", "OG0000002"]


def test_refresh_bypasses_cache(cfg_with_mock_prefix):
    _seed_msas(["OG0000001"])
    orthogroups.list_all_orthogroups(cfg_with_mock_prefix)
    _seed_msas(["OG0000002"])
    refreshed = orthogroups.list_all_orthogroups(cfg_with_mock_prefix, refresh=True)
    assert refreshed == ["OG0000001", "OG0000002"]


def test_resolve_all(cfg_with_mock_prefix):
    _seed_msas(["OG0000001", "OG0000002"])
    assert orthogroups.resolve_orthogroups("all", cfg=cfg_with_mock_prefix) == [
        "OG0000001",
        "OG0000002",
    ]


def test_resolve_from_file_skips_blanks_and_comments(cfg_with_mock_prefix, tmp_path):
    _seed_msas(["OG0000001", "OG0000002", "OG0000003"])
    list_path = tmp_path / "ogs.txt"
    list_path.write_text("# header comment\nOG0000002\n\nOG0000001\nOG0000002\n")
    out = orthogroups.resolve_orthogroups(list_path, cfg=cfg_with_mock_prefix)
    # de-duplicated, order preserved
    assert out == ["OG0000002", "OG0000001"]


def test_resolve_from_file_warns_on_missing(cfg_with_mock_prefix, tmp_path, caplog):
    _seed_msas(["OG0000001"])
    list_path = tmp_path / "ogs.txt"
    list_path.write_text("OG0000001\nOG9999999\n")
    with caplog.at_level(logging.WARNING):
        out = orthogroups.resolve_orthogroups(list_path, cfg=cfg_with_mock_prefix)
    assert out == ["OG0000001", "OG9999999"]  # warn but keep
    assert any("not found in canonical listing" in r.message for r in caplog.records)


def test_resolve_from_empty_file_raises(cfg_with_mock_prefix, tmp_path):
    _seed_msas(["OG0000001"])
    list_path = tmp_path / "empty.txt"
    list_path.write_text("# nothing here\n\n")
    with pytest.raises(ValueError, match="no orthogroups"):
        orthogroups.resolve_orthogroups(list_path, cfg=cfg_with_mock_prefix)


def test_resolve_from_file_with_bad_id_raises(cfg_with_mock_prefix, tmp_path):
    _seed_msas(["OG0000001"])
    list_path = tmp_path / "bad.txt"
    list_path.write_text("OG0000001\nnot-an-og\n")
    with pytest.raises(ValueError, match="invalid OG identifier"):
        orthogroups.resolve_orthogroups(list_path, cfg=cfg_with_mock_prefix)


def test_resolve_missing_file_raises(cfg_with_mock_prefix, tmp_path):
    with pytest.raises(FileNotFoundError):
        orthogroups.resolve_orthogroups(tmp_path / "nope.txt", cfg=cfg_with_mock_prefix)


# ---------- CLI ----------


def test_cli_writes_csv(cfg_with_mock_prefix, tmp_path):
    _seed_msas(["OG0000001", "OG0000002"])
    out_csv = tmp_path / "ogs.csv"
    config_path = tmp_path / "pipeline.yaml"  # cfg_with_mock_prefix already wrote this
    rc = orthogroups.main(
        ["--orthogroups", "all", "--config", str(config_path), "--out", str(out_csv)]
    )
    assert rc == 0
    lines = out_csv.read_text().splitlines()
    assert lines == ["orthogroup", "OG0000001", "OG0000002"]


# ---------- size ceiling pre-flight ----------


def test_assert_og_sizes_within_limit(monkeypatch):
    """The pre-flight raises iff some OG exceeds MAX_OG_MEMBERS (700, boundary
    inclusive). _count_members is mocked (it early-exits at ceiling+1, so the
    mock caps the same way) — no S3 needed."""
    sizes = {"OG0000001": 100, "OG0000002": 800, "OG0000003": 700}
    monkeypatch.setattr(
        orthogroups,
        "_count_members",
        lambda og, cfg, *, ceiling: min(sizes[og], ceiling + 1),
    )
    with pytest.raises(ValueError, match="exceed the 700-member ceiling"):
        orthogroups.assert_og_sizes_within_limit(list(sizes), cfg=None)
    # 700 is allowed (boundary), 100 too -> no raise.
    orthogroups.assert_og_sizes_within_limit(["OG0000001", "OG0000003"], cfg=None)
