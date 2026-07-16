"""Tests for the whole-protein properties_outliers step."""

from __future__ import annotations
from pathlib import Path

import boto3
import fsspec
import numpy as np
import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import properties_outliers as lib

# ---------------------------------------------------------------------------
# Unit tests for accession extraction
# ---------------------------------------------------------------------------


def test_accession_from_seq_id_pipe_form():
    assert (
        lib._accession_from_seq_id("Aspergillus-foo_tr|A0A1B2C3D4|A0A1B2C3D4-FOOSP") == "A0A1B2C3D4"
    )


def test_accession_from_seq_id_no_pipes():
    assert lib._accession_from_seq_id("A0A1B2C3D4") == "A0A1B2C3D4"


def test_accession_from_seq_id_falls_back_to_last_underscore_token():
    assert lib._accession_from_seq_id("Aspergillus-foo_A0A1B2C3D4") == "A0A1B2C3D4"


# ---------------------------------------------------------------------------
# load_property_table — feed a small in-memory CSV via moto
# ---------------------------------------------------------------------------


@pytest.fixture
def cfg_with_mock_properties(moto_endpoint, tmp_path):
    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket="mock-noveltree")
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["noveltree"]["properties_prefix"] = "s3://mock-noveltree/properties/"
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    base["local"]["results_dir"] = str(tmp_path / "data")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    return load_config(p)


def _put_csv(uri: str, df: pd.DataFrame) -> None:
    with fsspec.open(uri, "w") as f:
        df.to_csv(f, index=False)


def test_load_property_table_drops_banned_and_constant_cols(cfg_with_mock_properties):
    cfg = cfg_with_mock_properties
    df = pd.DataFrame(
        {
            "Unnamed: 0": range(5),  # banned
            "id": ["a", "b", "c", "d", "e"],  # ID col
            "feat1": [1.0, 2.0, 3.0, 4.0, 5.0],
            "feat2": [10.0, 20.0, 30.0, 40.0, 50.0],
            "const": [7.0, 7.0, 7.0, 7.0, 7.0],  # zero-variance → drop
            "letters": ["x", "y", "z", "x", "y"],  # non-numeric → drop
        }
    )
    _put_csv("s3://mock-noveltree/properties/OG0000001_summary_statistics.csv", df)
    out = lib.load_property_table("OG0000001", cfg=cfg)
    assert "Unnamed: 0" not in out.columns
    assert "const" not in out.columns
    assert "letters" not in out.columns
    assert "id" not in out.columns
    assert "protein_id" in out.columns
    assert list(out.columns) == ["protein_id", "feat1", "feat2"]
    assert len(out) == 5


def test_load_property_table_imputes_nans(cfg_with_mock_properties):
    cfg = cfg_with_mock_properties
    df = pd.DataFrame(
        {
            "id": list("abcde"),
            "feat1": [1.0, 2.0, np.nan, 4.0, 5.0],
            "feat2": [10.0, 20.0, 30.0, 40.0, 50.0],
        }
    )
    _put_csv("s3://mock-noveltree/properties/OG0000002_summary_statistics.csv", df)
    out = lib.load_property_table("OG0000002", cfg=cfg)
    # Median of [1, 2, 4, 5] is 3.0 → that's what should backfill row 2
    assert out.loc[out["protein_id"] == "c", "feat1"].iloc[0] == 3.0


# ---------------------------------------------------------------------------
# process_orthogroup — end-to-end on synthetic data via moto
# ---------------------------------------------------------------------------


def test_process_orthogroup_flags_obvious_outlier(cfg_with_mock_properties):
    cfg = cfg_with_mock_properties
    rng = np.random.default_rng(0)
    n = 30
    typical = pd.DataFrame(
        {
            "id": [f"p{i:03d}" for i in range(n)] + ["outlier"],
            "feat1": np.concatenate([rng.normal(0, 1, n), [50.0]]),
            "feat2": np.concatenate([rng.normal(0, 1, n), [0.0]]),
            "feat3": np.concatenate([rng.normal(0, 1, n), [0.0]]),
        }
    )
    _put_csv(
        "s3://mock-noveltree/properties/OG0000099_summary_statistics.csv",
        typical,
    )
    # The pipeline writes per-OG outliers to its own S3 bucket — create it
    # in moto (the moto endpoint env var is set by the cfg_with_mock_properties fixture).
    boto3.client("s3").create_bucket(Bucket=cfg.s3_bucket)

    result = lib.process_orthogroup("OG0000099", cfg=cfg)
    assert result["status"] == "ok"
    assert result["n_proteins"] == n + 1
    # Outlier should sit at the top of the table by Mahalanobis distance
    out_df = pd.read_csv(result["paths_written"][0], sep="\t")
    top = out_df.iloc[0]
    assert top["id"] == "outlier"
    assert bool(top["maha_outlier"]) is True


# ---------------------------------------------------------------------------
# Parity: whole-protein modality gains the same new features as the domain stage
# ---------------------------------------------------------------------------


def test_enrich_adds_sequence_features_from_full_proteins(monkeypatch):
    import aspergillus_bioutility.lib.domain_splitting as ds

    seqs = {
        "A0A1B2C3D4": "NQSHHHAAAACCAAAAAAAAA",  # 1 sequon, 2 Cys, 3 His
        "P12345": "AAAAAAAAAAAAAAAAAAAA",        # no sequon, no Cys
    }
    monkeypatch.setattr(ds, "load_og_full_sequences", lambda og, *, cfg=None: seqs)
    df = pd.DataFrame(
        {
            "protein_id": [
                "foo_tr|A0A1B2C3D4|A0A1B2C3D4-FOOSP",
                "bar_tr|P12345|P12345-BARSP",
            ],
            "novel_feat": [1.0, 2.0],
        }
    )
    out = lib._enrich_with_new_features(
        "OG0000001", df, cfg=None, with_structure=False, workdir=None
    )
    for col in lib.dp_lib.SEQUENCE_EXTRA_PROPERTIES:
        assert col in out.columns
    # structure features must NOT be added when with_structure=False
    assert "surface_charge_at_pH7" not in out.columns
    row = out[out["protein_id"].str.contains("A0A1B2C3D4")].iloc[0]
    assert row["cys_fraction"] == pytest.approx(2 / 21)
    assert row["glyc_sequon_density"] == pytest.approx(1 / 21 * 100)
    assert row["acid_charge_shift"] > 0


def test_enrich_missing_sequences_yields_nan(monkeypatch):
    import aspergillus_bioutility.lib.domain_splitting as ds

    monkeypatch.setattr(ds, "load_og_full_sequences", lambda og, *, cfg=None: {})
    df = pd.DataFrame({"protein_id": ["foo_tr|A0A1B2C3D4|A0A1B2C3D4-FOOSP"], "novel_feat": [1.0]})
    out = lib._enrich_with_new_features(
        "OG0000001", df, cfg=None, with_structure=False, workdir=None
    )
    # columns present but NaN — run_outlier_analysis drops/imputes downstream
    assert out["acid_charge_shift"].isna().all()
