"""Tests for the domain_properties lib + CLI."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import domain_properties as lib


# ---------------------------------------------------------------------------
# Unit tests for small helpers
# ---------------------------------------------------------------------------

def test_clean_sequence_uppercases_and_strips_gaps():
    assert lib.clean_sequence("acdef-G.H*ik") == "ACDEFGHIK"


def test_clean_sequence_drops_non_standard():
    # X, B, Z, U, O, J are non-standard
    assert lib.clean_sequence("ACDXBZUOJK") == "ACDK"


def test_clean_sequence_handles_empty():
    assert lib.clean_sequence("") == ""
    assert lib.clean_sequence("---***") == ""


def test_mad_z_zero_variance_returns_zeros():
    out = lib._mad_z(np.ones(5))
    assert np.allclose(out, 0)


def test_mad_z_symmetric_input_gives_symmetric_output():
    # Values symmetric around zero -> z scores symmetric around zero
    out = lib._mad_z(np.array([-3.0, -1.0, 0.0, 1.0, 3.0]))
    assert out[0] == -out[-1]
    assert out[1] == -out[-2]
    assert out[2] == 0.0


def test_mad_z_falls_back_to_sd_when_mad_is_zero():
    # All but one value identical -> MAD = 0, but SD > 0
    out = lib._mad_z(np.array([1.0, 1.0, 1.0, 1.0, 2.0]))
    assert out[-1] > 0  # outlier got a positive z


def test_parse_parent_protein_id_pipe_uniprot():
    assert lib.parse_parent_protein_id("tr|P12345|P12345_ASPNG") == "P12345"


def test_parse_parent_protein_id_no_uniprot_in_pipe_returns_first_field():
    assert lib.parse_parent_protein_id("foo|bar|baz") == "foo"


def test_parse_parent_protein_id_strips_domain_suffix():
    assert lib.parse_parent_protein_id("AAAAA_domain2") == "AAAAA"
    assert lib.parse_parent_protein_id("P12345.domain1") == "P12345"


def test_parse_parent_protein_id_strips_coord_range():
    assert lib.parse_parent_protein_id("P12345_45-180") == "P12345"


def test_format_drivers_returns_empty_when_nothing_above_threshold():
    z = pd.Series({"a": 0.5, "b": -1.0, "c": 1.9})
    assert lib._format_drivers(z, top_n=3, z_threshold=2.0) == ""


def test_format_drivers_sorts_by_abs_z_and_shows_arrows():
    z = pd.Series({"a": 3.0, "b": -2.5, "c": 2.1})
    out = lib._format_drivers(z, top_n=2, z_threshold=2.0)
    # 'a' has |z|=3, 'b' has |z|=2.5 -> a first, b second
    assert out.startswith("a↑")
    assert "b↓" in out


# ---------------------------------------------------------------------------
# compute_properties — validate against a known short sequence
# ---------------------------------------------------------------------------

def test_compute_properties_returns_none_below_min_length():
    assert lib.compute_properties("x", "ACD") is None  # below MIN_LENGTH=10


def test_compute_properties_basic_fields_present():
    seq = "ACDEFGHIKLMNPQRSTVWY"  # all 20 standard AAs, length 20
    r = lib.compute_properties("test", seq)
    assert r is not None
    assert r["protein_id"] == "test"
    assert r["length"] == 20
    # Every core property must be present
    for col in lib.CORE_PROPERTIES:
        assert col in r, col


# ---------------------------------------------------------------------------
# run_outlier_analysis — sanity check on a small synthetic table
# ---------------------------------------------------------------------------

def test_run_outlier_analysis_skips_below_min_n():
    df = pd.DataFrame({
        "protein_id": ["a", "b", "c"],
        "length": [100, 100, 100],
        "molecular_weight": [10.0, 10.0, 10.0],
    })
    assert lib.run_outlier_analysis(df, label="tiny") is None


def test_run_outlier_analysis_ranks_obvious_outlier_highest():
    """The MAD threshold (k=3.5) is conservative — small N may not flag, but
    the obvious outlier should still rank #1 by iso_score and Mahalanobis."""
    rng = np.random.default_rng(0)
    n = 20
    typical = pd.DataFrame({
        "protein_id": [f"t{i}" for i in range(n)],
        "length": [100] * n,
        "feat_a": rng.normal(0, 1, n),
        "feat_b": rng.normal(0, 1, n),
        "feat_c": rng.normal(0, 1, n),
    })
    outlier = pd.DataFrame({
        "protein_id": ["outlier"],
        "length": [100],
        "feat_a": [50.0],
        "feat_b": [0.0],
        "feat_c": [0.0],
    })
    df = pd.concat([typical, outlier], ignore_index=True)
    result = lib.run_outlier_analysis(df, label="synthetic")
    assert result is not None
    table = result["table"]
    # Outlier should have the highest iso_score and Mahalanobis distance
    top_iso = table.sort_values("iso_score", ascending=False).iloc[0]
    top_maha = table.sort_values("mahalanobis", ascending=False).iloc[0]
    assert top_iso["protein_id"] == "outlier"
    assert top_maha["protein_id"] == "outlier"
    # And Mahalanobis (which uses chi² not MAD) should flag it as a reference
    assert bool(top_maha["maha_outlier_ref"])


# ---------------------------------------------------------------------------
# process_orthogroup — tiny integration test on synthetic FASTAs
# ---------------------------------------------------------------------------

@pytest.fixture
def og_with_two_domains(tmp_path):
    """Synthesize OG0009999 with two domains, 8 proteins each."""
    og = "OG0009999"
    fasta_dir = tmp_path / "domain_fastas"
    fasta_dir.mkdir()
    # Two domains. Most proteins identical, one chemically extreme per domain.
    domain1 = [
        ("p1", "MKILVLLVALAVFTMLVQGEKLF" * 3),
        ("p2", "MKILVLLVALAVFTMLVQGEKLF" * 3),
        ("p3", "MKILVLLVALAVFTMLVQGEKLF" * 3),
        ("p4", "MKILVLLVALAVFTMLVQGEKLF" * 3),
        ("p5", "MKILVLLVALAVFTMLVQGEKLF" * 3),
        ("p6", "MKILVLLVALAVFTMLVQGEKLF" * 3),
        ("p7", "MKILVLLVALAVFTMLVQGEKLF" * 3),
        ("p8", "DDDDEEEEKKKKRRRRDDDDEEEE" * 3),  # extreme charge
    ]
    domain2 = [
        ("p1", "GAGAGAGAGAGAGAGAGAGAGAGA" * 3),
        ("p2", "GAGAGAGAGAGAGAGAGAGAGAGA" * 3),
        ("p3", "GAGAGAGAGAGAGAGAGAGAGAGA" * 3),
        ("p4", "GAGAGAGAGAGAGAGAGAGAGAGA" * 3),
        ("p5", "GAGAGAGAGAGAGAGAGAGAGAGA" * 3),
        ("p6", "GAGAGAGAGAGAGAGAGAGAGAGA" * 3),
        ("p7", "GAGAGAGAGAGAGAGAGAGAGAGA" * 3),
        ("p8", "WWWWWWWWWWWWWWWWWWWWWWWW" * 3),  # extreme aromaticity
    ]

    def _write(path: Path, items: list[tuple[str, str]]) -> None:
        with open(path, "w") as f:
            for pid, seq in items:
                f.write(f">{pid}\n{seq}\n")

    _write(fasta_dir / f"{og}_domain1.fasta", domain1)
    _write(fasta_dir / f"{og}_domain2.fasta", domain2)
    return og, fasta_dir


@pytest.fixture
def cfg_local(tmp_path):
    """A Config with local-only paths (no S3) so process_orthogroup writes locally."""
    base_yaml = Path(__file__).parent.parent / "pipeline.yaml"
    base = yaml.safe_load(base_yaml.read_text())
    # Re-point S3 outputs at a local file:// URL via fsspec? Simpler: keep
    # S3 paths but install moto for the test. For now we'll instead just
    # use the real config but redirect local paths to tmp_path so we don't
    # try to write to real S3.
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    return load_config(p)


def test_find_domain_fastas_local(og_with_two_domains):
    og, fasta_dir = og_with_two_domains
    found = lib.find_domain_fastas(og, fasta_dir=fasta_dir)
    assert [d for d, _ in found] == [1, 2]
    assert all(str(fasta_dir) in u for _, u in found)


def test_process_orthogroup_local_integration(og_with_two_domains, cfg_local, monkeypatch, moto_endpoint):
    """End-to-end on tiny fixtures. S3 outputs land in moto's mock bucket."""
    import boto3

    og, fasta_dir = og_with_two_domains
    # Create the output bucket in moto so the S3-writing branches succeed.
    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket=cfg_local.s3_bucket)

    result = lib.process_orthogroup(og, cfg=cfg_local, fasta_dir=fasta_dir)
    assert result["orthogroup"] == og
    assert result["n_domains"] == 2
    assert result["skipped"] is False
    # At minimum we expect: 2 properties.tsv, 2 outliers.tsv, 1 presence.csv,
    # 1 cross_outliers.tsv (if any flagged), 1 peripherality.csv + 1 by_domain.csv
    assert len(result["paths_written"]) >= 5
    # Re-run hits the skip path
    result2 = lib.process_orthogroup(og, cfg=cfg_local, fasta_dir=fasta_dir)
    assert result2["skipped"] is True
