"""Tests for the patristic_distances lib + CLI."""

from __future__ import annotations
from pathlib import Path

import boto3
import fsspec
import numpy as np
import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import patristic_distances as lib

MOCK_BUCKET = "mock-noveltree"
MOCK_TREE_PREFIX = "gene_family_trees"


# ---------------------------------------------------------------------------
# Unit tests for the small helpers
# ---------------------------------------------------------------------------


def test_patristic_distances_long_format():
    # A tiny 3-leaf tree
    nwk = "((a:1.0,b:1.0):0.5,c:2.0);"
    df = lib.patristic_distances(nwk, "OG0000999")
    assert set(df.columns) == {"orthogroup", "gene_a", "gene_b", "patristic_distance"}
    assert len(df) == 3  # C(3,2) = 3 pairs
    assert (df["orthogroup"] == "OG0000999").all()
    # Pairs are unordered with gene_a < gene_b
    assert (df["gene_a"] < df["gene_b"]).all()
    # a-b distance is 1.0 + 1.0 = 2.0
    ab = df[(df["gene_a"] == "a") & (df["gene_b"] == "b")]
    assert np.isclose(ab["patristic_distance"].iloc[0], 2.0)


def test_patristic_distances_empty_tree_returns_empty_df():
    # A single-leaf tree has no pairs
    df = lib.patristic_distances("(a:1.0);", "OG0000001")
    assert df.empty
    assert list(df.columns) == ["orthogroup", "gene_a", "gene_b", "patristic_distance"]


# ---------------------------------------------------------------------------
# S3 tree-listing + per-OG processing via moto
# ---------------------------------------------------------------------------


@pytest.fixture
def cfg_with_mock_trees(moto_endpoint, tmp_path):
    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket=MOCK_BUCKET)
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["noveltree"]["tree_prefix"] = f"s3://{MOCK_BUCKET}/{MOCK_TREE_PREFIX}/"
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    base["local"]["results_dir"] = str(tmp_path / "data")
    # Use moto for the pipeline's output bucket too
    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket=base["s3"]["bucket"])
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    return load_config(p)


def _put_newick(uri: str, nwk: str) -> None:
    with fsspec.open(uri, "w") as f:
        f.write(nwk)


def test_find_tree_uri_prefers_iqt(cfg_with_mock_trees):
    prefix = f"s3://{MOCK_BUCKET}/{MOCK_TREE_PREFIX}/original/"
    _put_newick(prefix + "OG0000005_ft.newick", "((x:1,y:1):1,z:2);")
    _put_newick(prefix + "OG0000005_iqt.newick", "((a:1,b:1):1,c:2);")
    uri = lib._find_tree_uri("OG0000005", "original", cfg=cfg_with_mock_trees)
    assert uri is not None
    assert uri.endswith("OG0000005_iqt.newick")


def test_find_tree_uri_missing_returns_none(cfg_with_mock_trees):
    prefix = f"s3://{MOCK_BUCKET}/{MOCK_TREE_PREFIX}/original/"
    _put_newick(prefix + "OG0000001_iqt.newick", "(a:1,b:1);")
    assert lib._find_tree_uri("OG9999999", "original", cfg=cfg_with_mock_trees) is None


def test_process_one_tree_set_round_trips_through_s3(cfg_with_mock_trees):
    prefix = f"s3://{MOCK_BUCKET}/{MOCK_TREE_PREFIX}/original/"
    _put_newick(prefix + "OG0000010_iqt.newick", "((a:1.0,b:1.0):0.5,c:2.0);")
    df = lib.process_one_tree_set("OG0000010", "original", cfg=cfg_with_mock_trees)
    assert len(df) == 3
    assert (df["orthogroup"] == "OG0000010").all()


def test_process_orthogroup_writes_both_tree_sets(cfg_with_mock_trees):
    cfg = cfg_with_mock_trees
    p_orig = f"s3://{MOCK_BUCKET}/{MOCK_TREE_PREFIX}/original/"
    p_time = f"s3://{MOCK_BUCKET}/{MOCK_TREE_PREFIX}/time_calibrated/"
    _put_newick(p_orig + "OG0000020_iqt.newick", "((a:0.1,b:0.1):0.05,c:0.2);")
    _put_newick(p_time + "OG0000020_dated.newick", "((a:30.0,b:30.0):20.0,c:60.0);")

    result = lib.process_orthogroup("OG0000020", cfg=cfg)
    assert result["status"] == "ok"
    assert set(result["n_pairs_by_set"]) == {"original", "time_calibrated"}
    assert result["n_pairs_by_set"]["original"] == 3
    assert result["n_pairs_by_set"]["time_calibrated"] == 3
    assert len(result["paths_written"]) == 2

    # Re-run hits skip path
    result2 = lib.process_orthogroup("OG0000020", cfg=cfg)
    assert result2["skipped"] is True


# ---------------------------------------------------------------------------
# Cross-tree-set discordance aggregation
# ---------------------------------------------------------------------------


def test_aggregate_discordance_fits_slope_and_writes_summary(cfg_with_mock_trees):
    cfg = cfg_with_mock_trees
    p_orig = f"s3://{MOCK_BUCKET}/{MOCK_TREE_PREFIX}/original/"
    p_time = f"s3://{MOCK_BUCKET}/{MOCK_TREE_PREFIX}/time_calibrated/"

    # OG0000100: original ≈ 0.01 × time. 4 leaves → 6 pairs.
    _put_newick(p_orig + "OG0000100_iqt.newick", "((a:0.1,b:0.1):0.05,(c:0.1,d:0.1):0.05);")
    _put_newick(
        p_time + "OG0000100_dated.newick",
        "((a:10.0,b:10.0):5.0,(c:10.0,d:10.0):5.0);",
    )

    lib.process_orthogroup("OG0000100", cfg=cfg)
    result = lib.aggregate_discordance(["OG0000100"], cfg=cfg)

    assert result["n_ogs_scored"] == 1
    assert result["n_pairs"] >= 1

    from aspergillus_bioutility import paths

    summary = pd.read_csv(paths.og_discordance_summary_local(cfg=cfg))
    assert len(summary) == 1
    row = summary.iloc[0]
    assert row["orthogroup"] == "OG0000100"
    assert 0.005 < row["slope"] < 0.015  # original/time ratio is ~0.01 across pairs
    assert row["n_pairs"] == 6
    # Perfect proportional relationship → r² near 1
    assert row["r_squared"] > 0.99


def test_aggregate_discordance_handles_no_overlap(cfg_with_mock_trees):
    # No per-OG CSVs exist for OG0999999 — aggregator returns gracefully
    result = lib.aggregate_discordance(["OG0999999"], cfg=cfg_with_mock_trees)
    assert result["n_pairs"] == 0
    assert result["n_ogs_scored"] == 0


def test_aggregate_discordance_accepts_nextflow_output_path(cfg_with_mock_trees, tmp_path):
    from aspergillus_bioutility import io, paths

    cfg = cfg_with_mock_trees
    output = tmp_path / "nextflow_task" / "og_discordance_summary.csv"
    summary_uri = paths.result_s3("summaries", output.name, cfg=cfg)
    with io.open_for_write(paths.pair_discordance(cfg=cfg), mode="wb") as stale:
        stale.write(b"stale data")
    lib.aggregate_discordance(["OG0999999"], cfg=cfg, output_path=output)
    summary = pd.read_csv(output)
    assert summary.empty
    assert "r_squared" in summary
    assert not paths.og_discordance_summary_local(cfg=cfg).exists()
    with io.open_for_read(summary_uri, mode="r") as mirrored:
        assert mirrored.read() == output.read_text()
    with io.open_for_read(paths.pair_discordance(cfg=cfg), mode="rb") as pairs:
        frame = pd.read_csv(pairs, compression="gzip")
    assert frame.empty and "residual" in frame.columns
