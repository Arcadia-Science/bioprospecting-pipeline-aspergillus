"""Tests for the triage step (lib + CLI).

Covers:
  * `_parse_uniprot_tsv` round-trips a realistic UniProt TSV body
  * `fetch_uniprot_gene_names` caches results and only requests misses
  * `physchem_top` aggregates per-OG peripherality and ranks correctly
  * `rf_top` filters out short trees + non-ok statuses
  * `cross_modality` flags proteins flagged by ≥2 modalities
  * `triage()` writes all expected output CSVs
  * the CLI `main()` is invokable
"""

from __future__ import annotations
from pathlib import Path

import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import triage as lib
from aspergillus_bioutility.steps import triage_outliers as step

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture
def local_cfg(tmp_path):
    """A throwaway Config with local results_dir + cache_dir."""
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    cfg_path = tmp_path / "pipeline.yaml"
    cfg_path.write_text(yaml.safe_dump(base))
    cfg = load_config(cfg_path)
    cfg.local_results_dir.mkdir(parents=True, exist_ok=True)
    (cfg.local_results_dir / "summaries").mkdir(parents=True, exist_ok=True)
    return cfg


# ---------------------------------------------------------------------------
# UniProt TSV parser
# ---------------------------------------------------------------------------


def test_parse_uniprot_tsv_handles_typical_response():
    body = (
        "Entry\tGene Names (primary)\tGene Names\tProtein names\tOrganism\n"
        "A0A1L9R541\tgcvT\tgcvT yvbG\tGlycine cleavage T-protein\tAspergillus niger\n"
        "P00533\tEGFR\tEGFR ERBB1\tEpidermal growth factor receptor\tHomo sapiens\n"
    )
    out = lib._parse_uniprot_tsv(body)
    assert set(out.keys()) == {"A0A1L9R541", "P00533"}
    assert out["A0A1L9R541"]["gene_primary"] == "gcvT"
    assert out["A0A1L9R541"]["organism"] == "Aspergillus niger"
    assert out["P00533"]["protein_name"] == "Epidermal growth factor receptor"


def test_parse_uniprot_tsv_empty_input_returns_empty():
    assert lib._parse_uniprot_tsv("") == {}
    assert lib._parse_uniprot_tsv("Entry\tGene Names (primary)\n") == {}


# ---------------------------------------------------------------------------
# Gene-name fetch + cache
# ---------------------------------------------------------------------------


def test_fetch_uniprot_gene_names_caches_and_skips_known(local_cfg, monkeypatch):
    """First call hits the API; second call reads cache, no HTTP requests."""
    fake_response = type("R", (), {})()
    fake_response.text = (
        "Entry\tGene Names (primary)\tGene Names\tProtein names\tOrganism\n"
        "A1\tgcvT\tgcvT\tFake protein 1\tFake organism\n"
        "A2\t\t\tUncharacterized protein\tFake organism\n"
    )
    fake_response.raise_for_status = lambda: None
    calls = []

    def fake_get(self, *args, **kwargs):
        calls.append(kwargs.get("params"))
        return fake_response

    # Patch Session.get (the lib uses a session for connection pooling); this
    # is a bound method, so the fake takes `self` as the first positional arg.
    monkeypatch.setattr(lib.requests.Session, "get", fake_get)

    # First call: fetches both
    out1 = lib.fetch_uniprot_gene_names(["A1", "A2"], cfg=local_cfg)
    assert "A1" in out1 and "A2" in out1
    assert out1["A1"]["gene_primary"] == "gcvT"
    assert len(calls) == 1

    # Second call: cache hit — no new HTTP requests
    out2 = lib.fetch_uniprot_gene_names(["A1", "A2"], cfg=local_cfg)
    assert out2 == out1
    assert len(calls) == 1

    # Third call with a NEW accession: only fetches the missing one
    fake_response.text = (
        "Entry\tGene Names (primary)\tGene Names\tProtein names\tOrganism\n"
        "A3\tabc\tabc\tnew\torganism\n"
    )
    out3 = lib.fetch_uniprot_gene_names(["A1", "A2", "A3"], cfg=local_cfg)
    assert "A3" in out3
    assert len(calls) == 2


def test_fetch_uniprot_does_not_poison_cache_on_network_failure(local_cfg, monkeypatch):
    """Network errors leave the affected accessions OUT of the cache so the next
    call retries. (Previously a single failure cached every accession as empty,
    locking the user into blank gene names until --refresh-genes.)"""

    def boom(self, *_a, **_kw):
        raise lib.requests.ConnectionError("DNS lookup failed")

    monkeypatch.setattr(lib.requests.Session, "get", boom)
    out = lib.fetch_uniprot_gene_names(["X1", "X2"], cfg=local_cfg)
    # Cache must NOT contain X1/X2 — they weren't successfully attempted.
    assert "X1" not in out
    assert "X2" not in out


def test_fetch_uniprot_caches_real_misses_after_successful_batch(local_cfg, monkeypatch):
    """If the API returns successfully but doesn't include an accession, that
    *is* a real "UniProt doesn't know about it" — cache it as empty so we
    don't keep asking."""
    fake_response = type("R", (), {})()
    fake_response.text = (
        "Entry\tGene Names (primary)\tGene Names\tProtein names\tOrganism\n"
        "A1\tabc\tabc\tFound\torganism\n"
    )
    fake_response.raise_for_status = lambda: None

    def fake_get(self, *args, **kwargs):
        return fake_response

    monkeypatch.setattr(lib.requests.Session, "get", fake_get)
    # A2 was asked about but UniProt didn't return it → cached as empty.
    out = lib.fetch_uniprot_gene_names(["A1", "A2"], cfg=local_cfg)
    assert out["A1"]["gene_primary"] == "abc"
    assert out["A2"]["gene_primary"] == ""


# ---------------------------------------------------------------------------
# Per-modality aggregation
# ---------------------------------------------------------------------------


def _write_consensus(cfg, rows):
    df = pd.DataFrame(rows)
    df.to_csv(cfg.local_results_dir / "summaries" / "domain_consensus_outliers.csv", index=False)


def _write_rf(cfg, rows):
    df = pd.DataFrame(rows)
    df.to_csv(cfg.local_results_dir / "summaries" / "domain_vs_og_rf.csv", index=False)


def test_physchem_top_aggregates_per_og(local_cfg, monkeypatch):
    _write_consensus(
        local_cfg,
        [
            {"orthogroup": "OG0000001", "n_parent_proteins_flagged": 2},
            {"orthogroup": "OG0000002", "n_parent_proteins_flagged": 0},  # skipped
            {"orthogroup": "OG0000003", "n_parent_proteins_flagged": 1},
        ],
    )

    # Mock per-OG peripherality CSV reads
    fake_peripherality = {
        "OG0000001": pd.DataFrame(
            {
                "orthogroup": ["OG0000001"] * 3,
                "parent_protein": ["A1", "A2", "A3"],
                "physchem_peripherality_z": [3.5, -2.8, 0.5],
                "n_domains_scored": [2, 2, 2],
                "is_domain_poor": [False, False, False],
            }
        ),
        "OG0000003": pd.DataFrame(
            {
                "orthogroup": ["OG0000003"] * 2,
                "parent_protein": ["B1", "B2"],
                "physchem_peripherality_z": [4.1, 1.0],
                "n_domains_scored": [1, 1],
                "is_domain_poor": [True, False],
            }
        ),
    }

    real_read = lib._read_csv_uri

    def fake_read(uri, **kwargs):
        # Per-OG peripherality fetches go to S3 (mocked); other reads (the
        # local consensus CSV) fall through to the real reader.
        if "peripherality" in str(uri):
            for og, df in fake_peripherality.items():
                if og in str(uri):
                    return df
            return pd.DataFrame()
        return real_read(uri, **kwargs)

    monkeypatch.setattr(lib, "_read_csv_uri", fake_read)

    result = lib.physchem_top(local_cfg, n_top=10, z_threshold=2.0)
    # 3+2 = 5 rows total
    assert len(result) == 5
    # Top should be B1 (4.1), then A1 (3.5)
    assert result.iloc[0]["parent_protein"] == "B1"
    assert result.iloc[1]["parent_protein"] == "A1"
    # Outlier flag at |z| >= 2.0 → A1, A2, B1; not A3 or B2
    assert int(result["is_physchem_outlier"].sum()) == 3


def test_physchem_top_warns_when_no_summary(local_cfg, caplog):
    """No domain_consensus_outliers.csv on disk → returns empty + warns."""
    import logging

    with caplog.at_level(logging.WARNING, logger="aspergillus_bioutility.lib.triage"):
        result = lib.physchem_top(local_cfg)
    assert result.empty
    assert any("domain_consensus_outliers.csv" in r.message for r in caplog.records)


def test_rf_top_filters_short_trees_and_bad_status(local_cfg):
    _write_rf(
        local_cfg,
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "n_shared": 20,
                "rf": 6,
                "max_rf": 10,
                "norm_rf": 0.6,
                "status": "ok",
            },
            # Filtered out: too few shared leaves
            {
                "orthogroup": "OG2",
                "domain": "domain1",
                "n_shared": 3,
                "rf": 2,
                "max_rf": 4,
                "norm_rf": 0.5,
                "status": "ok",
            },
            # Filtered out: non-ok status
            {
                "orthogroup": "OG3",
                "domain": "domain1",
                "n_shared": 20,
                "rf": 8,
                "max_rf": 10,
                "norm_rf": 0.8,
                "status": "error:TimeoutExpired",
            },
            {
                "orthogroup": "OG4",
                "domain": "domain2",
                "n_shared": 50,
                "rf": 4,
                "max_rf": 10,
                "norm_rf": 0.4,
                "status": "ok",
            },
        ],
    )

    result = lib.rf_top(local_cfg, n_top=10, rf_threshold=0.5, min_shared_leaves=8)
    assert set(result["orthogroup"]) == {"OG1", "OG4"}
    # Only OG1 (norm_rf 0.6) clears the 0.5 threshold
    assert int(result["is_rf_outlier"].sum()) == 1


# ---------------------------------------------------------------------------
# Cross-modality join
# ---------------------------------------------------------------------------


def test_cross_modality_flags_proteins_in_two_modalities():
    physchem = pd.DataFrame(
        {
            "orthogroup": ["OG1", "OG1", "OG2"],
            "parent_protein": ["A1", "A2", "B1"],
            "physchem_z": [3.5, 2.5, 4.0],
            "n_domains_scored": [2, 2, 1],
            "is_domain_poor": [False, False, False],
            "is_physchem_outlier": [True, True, True],
        }
    )
    rf = pd.DataFrame(
        {
            "orthogroup": ["OG1", "OG1", "OG2"],
            "domain": ["domain1", "domain2", "domain1"],
            "norm_rf": [0.7, 0.2, 0.1],  # OG1 has a discordant domain, OG2 doesn't
        }
    )
    cross = lib.cross_modality(physchem, rf, rf_threshold=0.5)
    assert len(cross) == 3
    og1 = cross[cross["orthogroup"] == "OG1"]
    og2 = cross[cross["orthogroup"] == "OG2"]
    assert (og1["is_rf_outlier"] == True).all()  # noqa: E712
    assert (og2["is_rf_outlier"] == False).all()  # noqa: E712
    # Proteins in OG1 are cross-modality (both flags True → n=2)
    assert (og1["n_modalities_flagging"] == 2).all()
    assert (og2["n_modalities_flagging"] == 1).all()
    # Sorted: cross-modality first
    assert cross.iloc[0]["n_modalities_flagging"] == 2


def test_cross_modality_handles_missing_rf_table():
    physchem = pd.DataFrame(
        {
            "orthogroup": ["OG1"],
            "parent_protein": ["A1"],
            "physchem_z": [3.0],
            "n_domains_scored": [1],
            "is_domain_poor": [False],
            "is_physchem_outlier": [True],
        }
    )
    cross = lib.cross_modality(physchem, pd.DataFrame())
    assert len(cross) == 1
    assert bool(cross.iloc[0]["is_rf_outlier"]) is False
    assert cross.iloc[0]["n_modalities_flagging"] == 1


def test_cross_modality_empty_physchem_returns_empty():
    assert lib.cross_modality(pd.DataFrame(), pd.DataFrame()).empty


# ---------------------------------------------------------------------------
# End-to-end triage
# ---------------------------------------------------------------------------


def test_triage_writes_all_outputs(local_cfg, monkeypatch):
    """Full triage call writes physchem_top, rf_top, cross_modality, and summary."""
    _write_consensus(
        local_cfg,
        [
            {"orthogroup": "OG0000001", "n_parent_proteins_flagged": 2},
        ],
    )
    _write_rf(
        local_cfg,
        [
            {
                "orthogroup": "OG0000001",
                "domain": "domain1",
                "n_shared": 30,
                "rf": 8,
                "max_rf": 10,
                "norm_rf": 0.8,
                "status": "ok",
            },
        ],
    )
    monkeypatch.setattr(
        lib,
        "_read_csv_uri",
        lambda uri, **k: (
            pd.DataFrame(
                {
                    "orthogroup": ["OG0000001"] * 2,
                    "parent_protein": ["A1", "A2"],
                    "physchem_peripherality_z": [3.2, -2.4],
                    "n_domains_scored": [1, 1],
                    "is_domain_poor": [False, False],
                }
            )
            if "peripherality" in str(uri)
            else pd.read_csv(str(uri))
        ),
    )

    out_paths = lib.triage(local_cfg, skip_gene_lookup=True)
    for key in ("physchem_top", "rf_top", "cross_modality", "summary"):
        assert key in out_paths
        assert out_paths[key].exists(), f"{key} not written"

    summary = out_paths["summary"].read_text()
    assert "CROSS-MODALITY" in summary
    assert "physchem outliers" in summary


def test_triage_with_no_pipeline_outputs_does_not_crash(local_cfg):
    """Running triage before the pipeline has produced anything should noop cleanly."""
    out_paths = lib.triage(local_cfg, skip_gene_lookup=True)
    # All output files exist (some may be empty)
    for path in out_paths.values():
        assert path.exists()


# ---------------------------------------------------------------------------
# CLI driver smoke
# ---------------------------------------------------------------------------


def test_cli_help_exits_cleanly(capsys):
    with pytest.raises(SystemExit) as ei:
        step.main(["--help"])
    assert ei.value.code == 0
    assert "triage" in capsys.readouterr().out.lower()


def test_cli_runs_end_to_end_with_skip_gene_lookup(local_cfg, monkeypatch):
    _write_consensus(
        local_cfg,
        [
            {"orthogroup": "OG0000001", "n_parent_proteins_flagged": 1},
        ],
    )
    _write_rf(
        local_cfg,
        [
            {
                "orthogroup": "OG0000001",
                "domain": "domain1",
                "n_shared": 20,
                "rf": 4,
                "max_rf": 10,
                "norm_rf": 0.4,
                "status": "ok",
            },
        ],
    )
    monkeypatch.setattr(
        lib,
        "_read_csv_uri",
        lambda uri, **k: (
            pd.DataFrame(
                {
                    "orthogroup": ["OG0000001"],
                    "parent_protein": ["A1"],
                    "physchem_peripherality_z": [3.0],
                    "n_domains_scored": [1],
                    "is_domain_poor": [False],
                }
            )
            if "peripherality" in str(uri)
            else pd.read_csv(str(uri))
        ),
    )
    cfg_path = local_cfg.local_results_dir.parent / "pipeline.yaml"
    rc = step.main(["--config", str(cfg_path), "--skip-gene-lookup"])
    assert rc == 0
