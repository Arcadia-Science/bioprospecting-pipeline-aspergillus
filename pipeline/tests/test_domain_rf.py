"""Tests for the domain_rf lib + CLI."""

from __future__ import annotations
import shutil
from pathlib import Path

import boto3
import numpy as np
import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import domain_rf as lib
from ete3 import Tree

# ---------------------------------------------------------------------------
# Completion and retry behavior (without external tools)
# ---------------------------------------------------------------------------


def test_execution_failure_does_not_publish_completion(tmp_path, monkeypatch):
    cfg = load_config(run_id_override="2026_09_test")
    summary = tmp_path / "rf.csv"
    monkeypatch.setattr(lib.paths, "domain_rf_summary", lambda *a, **kw: str(summary))
    monkeypatch.setattr(lib, "find_domain_fastas", lambda *a, **kw: [(1, "unused.fa")])

    def fail(*args, **kwargs):
        raise RuntimeError("IQ-TREE interrupted")

    monkeypatch.setattr(lib, "process_one_domain", fail)
    with pytest.raises(RuntimeError, match="IQ-TREE interrupted"):
        lib.process_orthogroup("OG0000001", cfg=cfg)
    assert not summary.exists()


@pytest.mark.parametrize("prior_status", ["error:RuntimeError", "ok", "skip(<5 seqs)"])
def test_existing_summary_retries_execution_errors_only(tmp_path, monkeypatch, prior_status):
    cfg = load_config(run_id_override="2026_09_test")
    summary = tmp_path / "rf.csv"
    pd.DataFrame([{"orthogroup": "OG0000001", "domain": "domain1", "status": prior_status}]).to_csv(
        summary, index=False
    )
    monkeypatch.setattr(lib.paths, "domain_rf_summary", lambda *a, **kw: str(summary))
    monkeypatch.setattr(lib, "find_domain_fastas", lambda *a, **kw: [(1, "unused.fa")])
    calls = []

    def succeed(*args, **kwargs):
        calls.append(args)
        return {"orthogroup": "OG0000001", "domain": "domain1", "status": "ok"}

    monkeypatch.setattr(lib, "process_one_domain", succeed)
    result = lib.process_orthogroup("OG0000001", cfg=cfg)
    should_retry = prior_status.startswith("error:")
    assert result["skipped"] is not should_retry
    assert len(calls) == int(should_retry)
    assert pd.read_csv(summary).iloc[0]["status"] == ("ok" if should_retry else prior_status)
    # A repaired summary now supports the ordinary completion skip.
    assert lib.process_orthogroup("OG0000001", cfg=cfg)["skipped"]
    assert len(calls) == int(should_retry)


# ---------------------------------------------------------------------------
# Unit tests for the pure helpers
# ---------------------------------------------------------------------------


def test_header_to_gene_strips_leading_gt_and_takes_first_field():
    assert lib.header_to_gene(">A0A1L9R541|domain4|TED_high|541-640") == "A0A1L9R541"
    assert lib.header_to_gene("A0A1L9R541|x|y") == "A0A1L9R541"


def test_leaf_to_gene_returns_middle_field():
    assert (
        lib.leaf_to_gene("Aspergillus-aculeatinus_tr|A0ACD1H1R3|A0ACD1H1R3-9EURO") == "A0ACD1H1R3"
    )


def test_leaf_to_gene_handles_no_pipes():
    assert lib.leaf_to_gene("bare_name") == "bare_name"


def test_parse_fasta_name_extracts_og_and_int_domain():
    assert lib.parse_fasta_name("OG0000742_domain4.fasta") == ("OG0000742", 4)
    assert lib.parse_fasta_name("OG0001778_domain1.fa") == ("OG0001778", 1)


def test_parse_fasta_name_raises_on_bad_input():
    with pytest.raises(ValueError):
        lib.parse_fasta_name("notarealname.fasta")


def test_relabel_fasta_dedups_and_strips_to_gene(tmp_path):
    src = tmp_path / "src.fasta"
    src.write_text(
        ">A0A1|domain1|TED|1-100\nAAAA\n"
        ">A0A2|domain1|TED|1-100\nBBBB\n"
        ">A0A1|domain1|TED|50-150\nCCCC\n"  # duplicate gene id; should be dropped
    )
    dst = tmp_path / "out.fasta"
    n = lib.relabel_fasta(src, dst)
    assert n == 2
    text = dst.read_text()
    # headers should be bare gene IDs
    assert ">A0A1\n" in text
    assert ">A0A2\n" in text
    # duplicate content should be dropped (CCCC -> not present)
    assert "CCCC" not in text


# ---------------------------------------------------------------------------
# rf_vs_og with manually-constructed trees
# ---------------------------------------------------------------------------


def test_rf_vs_og_identical_topology_gives_zero_rf():
    # Same topology, same leaf names (post-leaf_to_gene reduction).
    d_tree = Tree("((a,b),(c,d));")
    # OG tree leaves use pipe-delimited names; leaf_to_gene picks the middle field.
    og_tree = Tree("((x|a|y,x|b|y),(x|c|y,x|d|y));")
    out = lib.rf_vs_og(d_tree, og_tree, 4)
    assert out["status"] == "ok"
    assert out["n_shared"] == 4
    assert out["rf"] == 0
    assert out["norm_rf"] == 0.0


def test_rf_vs_og_different_topology_gives_positive_rf():
    d_tree = Tree("((a,b),(c,d));")
    og_tree = Tree("((x|a|y,x|c|y),(x|b|y,x|d|y));")  # different split
    out = lib.rf_vs_og(d_tree, og_tree, 4)
    assert out["status"] == "ok"
    assert out["rf"] > 0
    assert 0 < out["norm_rf"] <= 1.0


def test_rf_vs_og_too_few_shared_leaves_returns_skip():
    d_tree = Tree("((a,b),(c,d));")
    # Only one leaf overlaps after pipe parsing
    og_tree = Tree("((x|a|y,x|e|y),(x|f|y,x|g|y));")
    out = lib.rf_vs_og(d_tree, og_tree, 4)
    assert out["status"].startswith("skip(<")
    assert np.isnan(out["rf"])


# ---------------------------------------------------------------------------
# patristic_from_tree
# ---------------------------------------------------------------------------


def test_patristic_from_tree_returns_symmetric_matrix():
    tree = Tree("((a:1.0,b:1.0):0.5,(c:0.5,d:1.5):0.5);")
    long_df, matrix_df = lib.patristic_from_tree(tree, "OG0000001", "domain1")
    # Matrix is symmetric and 0 on the diagonal
    arr = matrix_df.values
    assert np.allclose(arr, arr.T)
    assert (np.diag(arr) == 0).all()
    # Long form has N choose 2 rows for N=4 → 6
    assert len(long_df) == 6
    assert set(long_df.columns) == {
        "orthogroup",
        "domain",
        "gene_a",
        "gene_b",
        "patristic_distance",
    }


# ---------------------------------------------------------------------------
# Reference-tree lookup against a mock S3 prefix
# ---------------------------------------------------------------------------


@pytest.fixture
def cfg_with_mock_tree_prefix(moto_endpoint, tmp_path):
    """Config whose noveltree_tree_prefix points at our mock bucket's tree prefix."""
    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket="mock-noveltree")
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["noveltree"]["tree_prefix"] = "s3://mock-noveltree/gene_family_trees/"
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    base["local"]["results_dir"] = str(tmp_path / "data")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    lib._clear_ref_cache_for_tests()
    return load_config(p)


def _put_tree(uri: str, newick: str) -> None:
    import fsspec

    with fsspec.open(uri, mode="w") as f:
        f.write(newick)


def test_get_og_tree_prefers_iqt_when_multiple_methods_exist(cfg_with_mock_tree_prefix):
    cfg = cfg_with_mock_tree_prefix
    prefix = cfg.noveltree_tree_prefix.rstrip("/") + "/original/"
    # Two reference files for the same OG; _iqt should win.
    _put_tree(prefix + "OG0000001_ft.newick", "((a|p1|x,a|p2|x),a|p3|x);")
    _put_tree(prefix + "OG0000001_iqt.newick", "((a|p4|x,a|p5|x),a|p6|x);")
    t = lib.get_og_tree("OG0000001", cfg=cfg)
    assert t is not None
    # The iqt tree should have p4/p5/p6 leaf names (not p1/p2/p3)
    leaves = {leaf.name for leaf in t.get_leaves()}
    assert "a|p4|x" in leaves


def test_get_og_tree_missing_og_returns_none(cfg_with_mock_tree_prefix):
    cfg = cfg_with_mock_tree_prefix
    prefix = cfg.noveltree_tree_prefix.rstrip("/") + "/original/"
    _put_tree(prefix + "OG0000001_iqt.newick", "((a|p1|x,a|p2|x),a|p3|x);")
    assert lib.get_og_tree("OG9999999", cfg=cfg) is None


# ---------------------------------------------------------------------------
# Optional integration test — exercises real MAFFT + IQ-TREE.
# Skipped unless explicitly opted in via `pytest -m slow`.
# ---------------------------------------------------------------------------


@pytest.mark.slow
def test_run_mafft_and_iqtree_on_tiny_fasta(tmp_path):
    if shutil.which("mafft") is None or (
        shutil.which("iqtree") is None and shutil.which("iqtree2") is None
    ):
        pytest.skip("mafft/iqtree not installed")
    in_fasta = tmp_path / "in.fasta"
    in_fasta.write_text(
        ">a\nMKTIIALSYIFCLVFA\n"
        ">b\nMKTIIALSYIFCLVFA\n"
        ">c\nMKVIIALSYIFCLVYA\n"
        ">d\nMRTIIALSYIFCLVFA\n"
        ">e\nMKTIIALSYIFCLIYA\n"
    )
    aln = tmp_path / "aln.fasta"
    tree = tmp_path / "tree.nwk"
    lib.run_mafft(in_fasta, aln, threads=1)
    assert aln.stat().st_size > 0
    lib.run_iqtree(aln, tree, threads=1)
    assert tree.stat().st_size > 0
    parsed = Tree(str(tree), format=1)
    assert len(parsed.get_leaves()) == 5
