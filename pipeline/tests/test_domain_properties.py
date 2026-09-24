"""Tests for the domain_properties lib + CLI."""

from __future__ import annotations
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import domain_properties as lib


@pytest.fixture
def cfg():
    """The shipped pipeline config, for functions that read tunables from it."""
    return load_config()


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


def test_run_outlier_analysis_skips_below_min_n(cfg):
    df = pd.DataFrame(
        {
            "protein_id": ["a", "b", "c"],
            "length": [100, 100, 100],
            "molecular_weight": [10.0, 10.0, 10.0],
        }
    )
    assert lib.run_outlier_analysis(df, cfg=cfg, label="tiny") is None


def test_run_outlier_analysis_ranks_obvious_outlier_highest(cfg):
    """The MAD threshold (k=3.5) is conservative — small N may not flag, but
    the obvious outlier should still rank #1 by iso_score and Mahalanobis."""
    rng = np.random.default_rng(0)
    n = 20
    typical = pd.DataFrame(
        {
            "protein_id": [f"t{i}" for i in range(n)],
            "length": [100] * n,
            "feat_a": rng.normal(0, 1, n),
            "feat_b": rng.normal(0, 1, n),
            "feat_c": rng.normal(0, 1, n),
        }
    )
    outlier = pd.DataFrame(
        {
            "protein_id": ["outlier"],
            "length": [100],
            "feat_a": [50.0],
            "feat_b": [0.0],
            "feat_c": [0.0],
        }
    )
    df = pd.concat([typical, outlier], ignore_index=True)
    result = lib.run_outlier_analysis(df, cfg=cfg, label="synthetic")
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
# Added sequence features (acid_charge_shift, cys_fraction, glyc_sequon_density)
# ---------------------------------------------------------------------------


def test_compute_properties_new_sequence_features():
    # One N-Q-S sequon at index 0; two cysteines; three histidines (so the acid
    # charge shift is clearly positive — His protonates between pH 7 and pH 3).
    seq = "NQSHHHAAAACCAAAAAAAAA"  # length 21
    r = lib.compute_properties("seq", seq)
    assert r is not None
    assert r["cys_fraction"] == pytest.approx(2 / 21)
    assert r["glyc_sequon_density"] == pytest.approx(1 / 21 * 100)
    assert r["acid_charge_shift"] > 0  # more positive at acid pH


def test_n_glyc_sequons_excludes_proline_and_counts_overlaps():
    assert lib._n_glyc_sequons("NPS") == 0  # X = P → not a sequon
    assert lib._n_glyc_sequons("NQTNGS") == 2  # NQT and NGS
    assert lib._n_glyc_sequons("AAAA") == 0


def test_run_outlier_analysis_handles_nan_structure_columns(cfg):
    """Structure features are NaN when a member's PDB is missing. An all-NaN
    column must be dropped; a partial-NaN column median-imputed; the obvious
    outlier still ranks #1."""
    rng = np.random.default_rng(0)
    n = 20
    base = pd.DataFrame(
        {
            "protein_id": [f"t{i}" for i in range(n)],
            "length": [100] * n,
            "feat_a": rng.normal(0, 1, n),
            "surface_charge_at_pH7": rng.normal(0, 1, n),  # partial NaN below
            "struct_allnan": [np.nan] * n,  # entirely missing
        }
    )
    base.loc[0, "surface_charge_at_pH7"] = np.nan  # one member missing structure
    outlier = pd.DataFrame(
        {
            "protein_id": ["outlier"],
            "length": [100],
            "feat_a": [50.0],
            "surface_charge_at_pH7": [0.0],
            "struct_allnan": [np.nan],
        }
    )
    df = pd.concat([base, outlier], ignore_index=True)
    result = lib.run_outlier_analysis(df, cfg=cfg, label="nan")
    assert result is not None
    # all-NaN column dropped from scoring; partial-NaN column retained (imputed)
    assert "struct_allnan" not in result["feature_cols"]
    assert "surface_charge_at_pH7" in result["feature_cols"]
    assert "struct_allnan_z" not in result["table"].columns
    top = result["table"].sort_values("iso_score", ascending=False).iloc[0]
    assert top["protein_id"] == "outlier"


def test_driver_z_is_unweighted(cfg):
    """FEATURE_WEIGHTS scale PCA inputs, NOT the detector or reported
    per-feature z drivers — so a down-weighted feature's `_z` column must stay
    standardized (std ~ 1), not shrunk by sqrt(weight)."""
    assert lib.FEATURE_WEIGHTS.get("instability_index", 1.0) < 1.0
    rng = np.random.default_rng(3)
    n = 25
    df = pd.DataFrame(
        {
            "protein_id": [f"t{i}" for i in range(n)],
            "length": [100] * n,
            "instability_index": rng.normal(40, 8, n),  # a down-weighted feature
            "aromaticity": rng.normal(0.1, 0.02, n),
        }
    )
    result = lib.run_outlier_analysis(df, cfg=cfg, label="weights")
    assert result is not None
    z = result["table"]["instability_index_z"].to_numpy()
    # population std of a standardized column is ~1; if it were weighted it'd be ~0.707
    assert np.std(z) == pytest.approx(1.0, abs=0.05)


# ---------------------------------------------------------------------------
# IsolationForest per-feature attribution (the "true" drivers, alongside z)
# ---------------------------------------------------------------------------


def test_format_drivers_iforest_reports_share_percent():
    attr = pd.Series({"feat_a": 3.0, "feat_b": 1.0, "feat_c": -2.0})  # positive mass = 4.0
    out = lib._format_drivers_iforest(attr, top_n=3, share_threshold=0.15)
    # feat_a = 75%, feat_b = 25%; feat_c is negative (pulled toward bulk) → excluded
    assert out == "feat_a(75%), feat_b(25%)"


def test_format_drivers_iforest_empty_when_no_positive_attribution():
    attr = pd.Series({"feat_a": -1.0, "feat_b": -2.0})
    assert lib._format_drivers_iforest(attr, top_n=3, share_threshold=0.15) == ""


def test_run_outlier_analysis_emits_attr_columns_and_credits_true_driver(cfg):
    """SHAP attribution must (a) emit one `{feature}_attr` column per feature and
    (b) credit the feature the obvious outlier is actually extreme on. Needs shap
    (optional dep); the shap-missing fallback is covered separately below."""
    pytest.importorskip("shap")
    rng = np.random.default_rng(0)
    n = 20
    typical = pd.DataFrame(
        {
            "protein_id": [f"t{i}" for i in range(n)],
            "length": [100] * n,
            "feat_a": rng.normal(0, 1, n),
            "feat_b": rng.normal(0, 1, n),
            "feat_c": rng.normal(0, 1, n),
        }
    )
    outlier = pd.DataFrame(
        {
            "protein_id": ["outlier"],
            "length": [100],
            "feat_a": [50.0],
            "feat_b": [0.0],
            "feat_c": [0.0],
        }
    )
    df = pd.concat([typical, outlier], ignore_index=True)
    result = lib.run_outlier_analysis(df, cfg=cfg, label="attr")
    assert result is not None
    table = result["table"]
    for feat in ("feat_a", "feat_b", "feat_c"):
        assert f"{feat}_attr" in table.columns
    row = table[table["protein_id"] == "outlier"].iloc[0]
    # positive = toward-outlier; feat_a (the extreme axis) must carry the most credit
    attrs = {f: row[f"{f}_attr"] for f in ("feat_a", "feat_b", "feat_c")}
    assert attrs["feat_a"] > 0
    assert max(attrs, key=attrs.get) == "feat_a"
    assert "feat_a" in row["top_drivers_iforest"]


def test_run_outlier_analysis_attr_fallback_when_shap_missing(monkeypatch, cfg):
    """If shap import fails, `{feature}_attr` columns are present-but-NaN and the
    iForest driver string is blank — the flag and z drivers are unaffected."""
    monkeypatch.setattr(lib, "iforest_attributions", lambda *a, **k: None)
    rng = np.random.default_rng(1)
    n = 15
    df = pd.DataFrame(
        {
            "protein_id": [f"t{i}" for i in range(n)],
            "length": [100] * n,
            "feat_a": rng.normal(0, 1, n),
            "feat_b": rng.normal(0, 1, n),
        }
    )
    result = lib.run_outlier_analysis(df, cfg=cfg, label="fallback")
    assert result is not None
    table = result["table"]
    assert "feat_a_attr" in table.columns
    assert table["feat_a_attr"].isna().all()
    assert (table["top_drivers_iforest"] == "").all()
    assert "feat_a_z" in table.columns  # z drivers unaffected


# ---------------------------------------------------------------------------
# process_orthogroup — tiny integration test on synthetic FASTAs
# ---------------------------------------------------------------------------


@pytest.fixture
def og_with_two_domains(tmp_path):
    """Synthesize OG0009999 with two domains, 12 proteins each.

    Member count chosen to exceed the physchem min-members floor (10) so the
    outlier analysis exercises every code path end-to-end.
    """
    og = "OG0009999"
    fasta_dir = tmp_path / "domain_fastas"
    fasta_dir.mkdir()
    # Two domains. Most proteins identical, one chemically extreme per domain.
    domain1 = [(f"p{i}", "MKILVLLVALAVFTMLVQGEKLF" * 3) for i in range(1, 12)] + [
        ("p12", "DDDDEEEEKKKKRRRRDDDDEEEE" * 3),  # extreme charge
    ]
    domain2 = [(f"p{i}", "GAGAGAGAGAGAGAGAGAGAGAGA" * 3) for i in range(1, 12)] + [
        ("p12", "WWWWWWWWWWWWWWWWWWWWWWWW" * 3),  # extreme aromaticity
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


def test_process_orthogroup_local_integration(
    og_with_two_domains, cfg_local, monkeypatch, moto_endpoint
):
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


def test_pca_weights_do_not_enter_detector(cfg, monkeypatch):
    rng = np.random.default_rng(41)
    df = pd.DataFrame(
        {
            "protein_id": [f"P{i}" for i in range(80)],
            "instability_index": rng.normal(size=80),
            "aromaticity": rng.normal(size=80),
        }
    )
    monkeypatch.setattr(lib, "iforest_attributions", lambda *a: None)
    weighted = lib.run_outlier_analysis(df, cfg=cfg)["table"].set_index("protein_id")
    monkeypatch.setattr(lib, "FEATURE_WEIGHTS", {})
    unweighted = lib.run_outlier_analysis(df, cfg=cfg)["table"].set_index("protein_id")
    pd.testing.assert_series_equal(weighted.iso_score, unweighted.iso_score)
    assert not np.allclose(weighted.pc1, unweighted.pc1)


@pytest.mark.parametrize("value", [1.0, np.nan])
def test_no_features_remains_unscored(cfg, value):
    df = pd.DataFrame({"protein_id": [f"P{i}" for i in range(10)], "aromaticity": value})
    result = lib.run_outlier_analysis(df, cfg=cfg)
    assert result["table"].score_status.eq("no_feature_variation").all()
    assert result["table"].iso_score.isna().all()
    members, parents = lib.compute_physchem_peripherality({1: result}, "OG1")
    assert members.physchem_peripherality_z.isna().all()
    assert parents.n_domains_scored.eq(0).all()


def test_zero_mad_flags_match_rollup(cfg, monkeypatch):
    monkeypatch.setattr(lib, "iforest_attributions", lambda *a: None)
    df = pd.DataFrame(
        {"protein_id": [f"P{i}" for i in range(10)], "aromaticity": [0.1] * 9 + [0.8]}
    )
    result = lib.run_outlier_analysis(df, cfg=cfg)
    members, _ = lib.compute_physchem_peripherality({1: result}, "OG1")
    flags = result["table"].set_index("protein_id").flagged
    expected = (
        members.set_index("protein_id").physchem_peripherality_z
        >= cfg.analysis.thresholds.iforest_mad_k
    )
    pd.testing.assert_series_equal(flags, expected, check_names=False)
    assert not flags.any()
