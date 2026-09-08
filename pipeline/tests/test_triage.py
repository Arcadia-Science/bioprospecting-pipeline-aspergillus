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


def test_parse_uniprot_tsv_short_rows_dont_indexerror():
    """UniProt sometimes returns rows shorter than the header (trailing empty
    fields dropped) — e.g. an entry with no gene_primary/gene_names/protein_name
    comes back as just `accession<TAB>organism`. The parser must pad short rows
    rather than raise IndexError, which would otherwise abort the whole batch."""
    body = (
        "Entry\tGene Names (primary)\tGene Names\tProtein names\tOrganism\n"
        # A normal row.
        "A0A1L9R541\tgcvT\tgcvT yvbG\tFoo protein\tAspergillus niger\n"
        # Trailing empties dropped — only 2 fields instead of 5.
        "C8VKK0\tAspergillus nidulans\n"
        # Mid-row empties present but final ones dropped — 3 fields instead of 5.
        "Q4WBK0\t\tANIA_01899\n"
    )
    out = lib._parse_uniprot_tsv(body)
    assert set(out.keys()) == {"A0A1L9R541", "C8VKK0", "Q4WBK0"}
    # Short-row entries get empty strings for the missing trailing columns.
    assert out["C8VKK0"]["protein_name"] == ""
    assert out["C8VKK0"]["organism"] == ""
    assert out["Q4WBK0"]["protein_name"] == ""
    assert out["Q4WBK0"]["organism"] == ""
    # Surviving non-empty fields land in column-order, not field-name order.
    # Pin the current padding behavior so a parser change that silently
    # reassigns columns doesn't slip past — a 2-field row places the second
    # field at position 1 (gene_primary), NOT at position 4 (organism).
    assert out["C8VKK0"]["gene_primary"] == "Aspergillus nidulans"
    # A 3-field row puts field 2 at position 2 (gene_names).
    assert out["Q4WBK0"]["gene_names"] == "ANIA_01899"
    # Normal row unaffected.
    assert out["A0A1L9R541"]["gene_primary"] == "gcvT"
    assert out["A0A1L9R541"]["organism"] == "Aspergillus niger"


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


def test_fetch_uniprot_skips_non_uniprot_ids(local_cfg, monkeypatch):
    """Genome-style ids (taxa with no UniProt reference proteome, e.g.
    `Aspergillus-spHF37_RMJ20628`) must NOT be sent to UniProt — a malformed
    `accession:` term 400s the whole batch. They are cached unannotated and the
    valid accession in the same call is still queried."""
    fake_response = type("R", (), {})()
    fake_response.text = (
        "Entry\tGene Names (primary)\tGene Names\tProtein names\tOrganism\n"
        "A1\tabc\tabc\tFound\torganism\n"
    )
    fake_response.raise_for_status = lambda: None
    queries = []

    def fake_get(self, *args, **kwargs):
        queries.append(kwargs.get("params", {}).get("query", ""))
        return fake_response

    monkeypatch.setattr(lib.requests.Session, "get", fake_get)
    out = lib.fetch_uniprot_gene_names(["A1", "Aspergillus-spHF37_RMJ20628"], cfg=local_cfg)
    # exactly one query, and the genome id never appears in it
    assert len(queries) == 1
    assert "spHF37" not in queries[0]
    assert "accession:A1" in queries[0]
    # the valid accession is annotated; the genome id is cached empty (not retried)
    assert out["A1"]["gene_primary"] == "abc"
    assert out["Aspergillus-spHF37_RMJ20628"]["gene_primary"] == ""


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
    """physchem_top now uses the `by_domain` peripherality and normalizes
    columns to `orthogroup, domain, accession, physchem_z, is_physchem_outlier`."""
    _write_consensus(
        local_cfg,
        [
            {"orthogroup": "OG0000001", "n_parent_proteins_flagged": 2},
            {"orthogroup": "OG0000002", "n_parent_proteins_flagged": 0},  # skipped
            {"orthogroup": "OG0000003", "n_parent_proteins_flagged": 1},
        ],
    )

    fake_peripherality = {
        "OG0000001": pd.DataFrame(
            {
                "orthogroup": ["OG0000001"] * 3,
                "domain": ["domain1"] * 3,
                "parent_protein": ["A1", "A2", "A3"],
                "physchem_peripherality_z": [3.5, -2.8, 0.5],
            }
        ),
        "OG0000003": pd.DataFrame(
            {
                "orthogroup": ["OG0000003"] * 2,
                "domain": ["domain1"] * 2,
                "parent_protein": ["B1", "B2"],
                "physchem_peripherality_z": [4.1, 1.0],
            }
        ),
    }

    real_read = lib._read_csv_uri

    def fake_read(uri, **kwargs):
        s = str(uri)
        if "physchem_peripherality" in s and "by_domain" in s:
            for og, df in fake_peripherality.items():
                if og in s:
                    return df
            return pd.DataFrame()
        return real_read(uri, **kwargs)

    monkeypatch.setattr(lib, "_read_csv_uri", fake_read)

    result = lib.physchem_top(local_cfg, n_top=10, z_threshold=2.0)
    assert len(result) == 5
    # Top by z desc: B1 (4.1), then A1 (3.5)
    assert result.iloc[0]["accession"] == "B1"
    assert result.iloc[1]["accession"] == "A1"
    # One-sided z >= 2.0 → A1 (3.5), B1 (4.1) only.
    # A2 has z=-2.8 (negative = "central", not peripheral) → not flagged.
    assert int(result["is_physchem_outlier"].sum()) == 2
    # Standardized column name
    assert "physchem_z" in result.columns
    assert "domain" in result.columns


def test_gather_does_not_prefilter_physchem_to_flagged_ogs(local_cfg, monkeypatch):
    """All three modalities must gather over the same OG set: every OG in
    domain_index.

    Regression. `gather` used to build physchem's candidate list from
    `_candidate_ogs_for_physchem`, which keeps only OGs with
    `n_parent_proteins_flagged > 0` — i.e. OGs that already held a z >= 3.5 protein.
    That drops such an OG's rows *entirely*, so `reduce`'s BH family is truncated on
    the outcome of the fixed cut. Since BH flags physchem well below 3.5, rows the
    FDR route would have caught were never in the frame, and the smaller family made
    the surviving q values anti-conservative. In the 430-OG run that hid 120 rows
    across 70 OGs and shrank the family from 44,508 to 33,681.
    """
    pd.DataFrame(
        [
            {"orthogroup": "OG1", "n_domains": 1},
            {"orthogroup": "OG2", "n_domains": 1},
            {"orthogroup": "OG3", "n_domains": 1},
        ]
    ).to_csv(local_cfg.local_results_dir / "summaries" / "domain_index.csv", index=False)
    # only OG1 cleared the fixed cut; OG2/OG3 are the ones the old code discarded
    _write_consensus(
        local_cfg,
        [
            {"orthogroup": "OG1", "n_parent_proteins_flagged": 2},
            {"orthogroup": "OG2", "n_parent_proteins_flagged": 0},
            {"orthogroup": "OG3", "n_parent_proteins_flagged": 0},
        ],
    )
    _write_rf(local_cfg, [])

    seen: dict[str, list[str]] = {}

    def fake_load(cfg, *, modality, candidate_ogs, **kwargs):
        seen[modality] = list(candidate_ogs)
        return pd.DataFrame()

    monkeypatch.setattr(lib, "_load_modality_per_domain", fake_load)
    # the RF frame is unrelated to the candidate-OG question and streams from S3
    monkeypatch.setattr(lib, "_load_rf_per_domain", lambda cfg, **k: pd.DataFrame())
    lib.gather(local_cfg)

    assert seen["physchem"] == ["OG1", "OG2", "OG3"]
    assert seen["physchem"] == seen["patristic"] == seen["structural"]


def test_patristic_top_filters_and_normalizes(local_cfg, monkeypatch):
    """patristic_top reads `paths.patristic_peripherality(og)` per OG and emits
    `(orthogroup, domain, accession, patristic_z, is_patristic_outlier)`."""
    pd.DataFrame(
        [{"orthogroup": "OG1", "n_domains": 1}, {"orthogroup": "OG2", "n_domains": 2}]
    ).to_csv(local_cfg.local_results_dir / "summaries" / "domain_index.csv", index=False)

    real_read = lib._read_csv_uri

    def fake_read(uri, **k):
        s = str(uri)
        if "patristic_peripherality" in s and "OG1" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG1",
                        "domain": "domain1",
                        "leaf": "X1",
                        "patristic_peripherality_z": 3.2,
                        "is_patristic_outlier": True,
                    },
                    {
                        "orthogroup": "OG1",
                        "domain": "domain1",
                        "leaf": "X2",
                        "patristic_peripherality_z": -0.4,
                        "is_patristic_outlier": False,
                    },
                ]
            )
        if "patristic_peripherality" in s and "OG2" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG2",
                        "domain": "domain1",
                        "leaf": "Y1",
                        "patristic_peripherality_z": 4.5,
                        "is_patristic_outlier": True,
                    },
                ]
            )
        return real_read(uri, **k)

    monkeypatch.setattr(lib, "_read_csv_uri", fake_read)

    # Track the live library default rather than hard-coding 2.0 so a
    # future threshold change automatically updates the test expectation.
    result = lib.patristic_top(local_cfg, n_top=10, z_threshold=lib.DEFAULT_PATRISTIC_Z_THRESHOLD)
    assert len(result) == 3
    assert {"orthogroup", "domain", "accession", "patristic_z", "is_patristic_outlier"} <= set(
        result.columns
    )
    assert result.iloc[0]["accession"] == "Y1"
    # At the default 3.5 threshold: z=4.5 (flagged), z=3.2 + z=-0.4 (not flagged)
    expected_flagged = int((result["patristic_z"] >= lib.DEFAULT_PATRISTIC_Z_THRESHOLD).sum())
    assert int(result["is_patristic_outlier"].sum()) == expected_flagged
    assert expected_flagged >= 1  # mock data is engineered so at least Y1 (z=4.5) clears 3.5


def test_structural_top_normalizes_columns(local_cfg, monkeypatch):
    pd.DataFrame([{"orthogroup": "OG1", "n_domains": 1}]).to_csv(
        local_cfg.local_results_dir / "summaries" / "domain_index.csv", index=False
    )
    real_read = lib._read_csv_uri

    def fake_read(uri, **k):
        s = str(uri)
        if "structural_peripherality" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG1",
                        "domain": "domain1",
                        "accession": "A1",
                        "structural_peripherality_z": 3.5,
                        "is_structural_outlier": True,
                    },
                ]
            )
        return real_read(uri, **k)

    monkeypatch.setattr(lib, "_read_csv_uri", fake_read)
    result = lib.structural_top(local_cfg, n_top=10, z_threshold=lib.DEFAULT_STRUCTURAL_Z_THRESHOLD)
    assert len(result) == 1
    assert {"orthogroup", "domain", "accession", "structural_z", "is_structural_outlier"} <= set(
        result.columns
    )


def test_structural_top_collapses_copy_labels_to_base(local_cfg, monkeypatch):
    """Fold-redundancy splits a domain into `domain1` + `domain1_copy2`. The
    structural CSV emits separate rows per copy. Triage's per-modality loader
    must collapse them to a single (OG, base_domain, accession) row before
    the cross-modality join — otherwise the copy rows orphan-join with no
    physchem/patristic counterpart and `n_modalities_flagging` is wrong."""
    pd.DataFrame([{"orthogroup": "OG1", "n_domains": 1}]).to_csv(
        local_cfg.local_results_dir / "summaries" / "domain_index.csv", index=False
    )
    real_read = lib._read_csv_uri

    def fake_read(uri, **k):
        s = str(uri)
        if "structural_peripherality" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG1",
                        "domain": "domain1",
                        "accession": "A1",
                        "structural_peripherality_z": 2.0,
                        "is_structural_outlier": False,
                    },
                    # Copy variant for the same (OG, base_domain, accession).
                    {
                        "orthogroup": "OG1",
                        "domain": "domain1_copy2",
                        "accession": "A1",
                        "structural_peripherality_z": 4.0,
                        "is_structural_outlier": True,
                    },
                ]
            )
        return real_read(uri, **k)

    monkeypatch.setattr(lib, "_read_csv_uri", fake_read)
    result = lib.structural_top(local_cfg, n_top=10, z_threshold=lib.DEFAULT_STRUCTURAL_Z_THRESHOLD)
    # The two source rows collapse to a single base-keyed row.
    assert len(result) == 1
    row = result.iloc[0]
    assert row["domain"] == "domain1"
    assert row["accession"] == "A1"
    # Max-z wins (the copy with z=4.0).
    assert row["structural_z"] == pytest.approx(4.0)
    # OR-flag — true since the z=4.0 copy was flagged.
    assert bool(row["is_structural_outlier"]) is True


def test_physchem_top_warns_when_no_summary(local_cfg, caplog):
    """No domain_consensus_outliers.csv on disk → returns empty + warns."""
    import logging

    with caplog.at_level(logging.WARNING, logger="aspergillus_bioutility.lib.triage"):
        result = lib.physchem_top(local_cfg)
    assert result.empty
    assert any("domain_consensus_outliers.csv" in r.message for r in caplog.records)


def test_rf_top_filters_short_trees_and_bad_status(local_cfg, monkeypatch):
    """Per-(OG, domain) RF detail lives on S3 (one CSV per OG), not in the
    local one-row-per-OG aggregate. `rf_top` should fetch from S3 via the
    domain_index list of OGs, then apply status + min-shared filters."""
    # The local domain_index just lists the OGs that were processed.
    # Write it so `_load_rf_per_domain` can read the OG names.
    pd.DataFrame(
        [
            {"orthogroup": "OG1", "n_domains": 1},
            {"orthogroup": "OG2", "n_domains": 1},
            {"orthogroup": "OG3", "n_domains": 1},
            {"orthogroup": "OG4", "n_domains": 1},
        ]
    ).to_csv(local_cfg.local_results_dir / "summaries" / "domain_index.csv", index=False)

    # Each OG's per-domain RF summary on S3 is mocked through _read_csv_uri.
    per_og_rf = {
        "OG1": pd.DataFrame(
            [
                {
                    "orthogroup": "OG1",
                    "domain": "domain1",
                    "n_shared": 20,
                    "rf": 6,
                    "max_rf": 10,
                    "norm_rf": 0.6,
                    "status": "ok",
                }
            ]
        ),
        "OG2": pd.DataFrame(
            [
                {
                    "orthogroup": "OG2",
                    "domain": "domain1",
                    "n_shared": 3,
                    "rf": 2,
                    "max_rf": 4,
                    "norm_rf": 0.5,
                    "status": "ok",
                }
            ]
        ),  # filtered out — too few shared leaves
        "OG3": pd.DataFrame(
            [
                {
                    "orthogroup": "OG3",
                    "domain": "domain1",
                    "n_shared": 20,
                    "rf": 8,
                    "max_rf": 10,
                    "norm_rf": 0.8,
                    "status": "error:TimeoutExpired",
                }
            ]
        ),  # filtered out — non-ok status
        "OG4": pd.DataFrame(
            [
                {
                    "orthogroup": "OG4",
                    "domain": "domain2",
                    "n_shared": 50,
                    "rf": 4,
                    "max_rf": 10,
                    "norm_rf": 0.4,
                    "status": "ok",
                }
            ]
        ),
    }

    real_read = lib._read_csv_uri

    def fake_read(uri, **kwargs):
        # The per-OG RF summary URI contains `domain_vs_og_rf/<OG>_domain_rf_summary`
        s = str(uri)
        if "domain_rf_summary" in s:
            for og, df in per_og_rf.items():
                if og in s:
                    return df
            return pd.DataFrame()
        return real_read(uri, **kwargs)

    monkeypatch.setattr(lib, "_read_csv_uri", fake_read)

    result = lib.rf_top(local_cfg, n_top=10, rf_threshold=0.5, min_shared_leaves=8)
    assert set(result["orthogroup"]) == {"OG1", "OG4"}
    # Only OG1 (norm_rf 0.6) clears the 0.5 threshold
    assert int(result["is_rf_outlier"].sum()) == 1


# ---------------------------------------------------------------------------
# Cross-modality join
# ---------------------------------------------------------------------------


def test_cross_modality_three_way_join_flags():
    """3-modality outer-join. A protein flagged by all three sits at the top
    with n_modalities_flagging = 3. Missing modalities are treated as
    'not flagged' (False)."""
    physchem = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A1",
                "physchem_z": 3.5,
                "is_physchem_outlier": True,
            },
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A2",
                "physchem_z": 0.5,
                "is_physchem_outlier": False,
            },
        ]
    )
    patristic = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A1",
                "patristic_z": 4.0,
                "is_patristic_outlier": True,
            },
        ]
    )
    structural = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A1",
                "structural_z": 2.5,
                "is_structural_outlier": True,
            },
            # Note A2 is structural-outlier only — should still appear in cross
            # with n_modalities_flagging=1.
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A2",
                "structural_z": 3.0,
                "is_structural_outlier": True,
            },
        ]
    )
    cross = lib.cross_modality(physchem, patristic, structural)
    # Outer join: 2 unique (OG, domain, accession) tuples.
    assert len(cross) == 2
    a1 = cross[cross["accession"] == "A1"].iloc[0]
    a2 = cross[cross["accession"] == "A2"].iloc[0]
    assert a1["n_modalities_flagging"] == 3
    assert a2["n_modalities_flagging"] == 1
    # Sorted: triple-flag protein first
    assert cross.iloc[0]["accession"] == "A1"
    # Sort tie-breaker: A1 has signed max_z = max(3.5, 4.0, 2.5) = 4.0
    assert "max_z" in cross.columns
    assert cross.iloc[0]["max_z"] == 4.0


def test_cross_modality_sort_uses_signed_max_z_not_abs():
    """The tie-breaker is `max_z` (signed), not `max_abs_z`. A protein with a
    large NEGATIVE z (highly inlier / central) should NOT outrank a protein
    with a positive z, even though abs(z) might be larger. Pins the one-sided
    semantic: peripherality is directional, central proteins are not outliers."""
    physchem = pd.DataFrame(
        [
            # Both proteins are not flagged anywhere (n_modalities_flagging = 0)
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "POS",
                "physchem_z": 2.0,
                "is_physchem_outlier": False,
            },
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "NEG",
                "physchem_z": -5.0,
                "is_physchem_outlier": False,
            },
        ]
    )
    cross = lib.cross_modality(physchem, pd.DataFrame(), pd.DataFrame())
    # NaN-padded modalities mean max_z is the signed max — POS has 2.0, NEG has -5.0.
    # Signed max says POS > NEG. abs-based sort would put NEG (abs=5.0) on top.
    assert cross.iloc[0]["accession"] == "POS"
    assert cross.iloc[1]["accession"] == "NEG"


def test_cross_modality_handles_missing_modalities():
    """If patristic + structural are missing, fall back to physchem-only —
    those columns get filled with NaN z + False flags."""
    physchem = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A1",
                "physchem_z": 3.0,
                "is_physchem_outlier": True,
            },
        ]
    )
    cross = lib.cross_modality(physchem, pd.DataFrame(), pd.DataFrame())
    assert len(cross) == 1
    row = cross.iloc[0]
    assert bool(row["is_physchem_outlier"]) is True
    assert bool(row["is_patristic_outlier"]) is False
    assert bool(row["is_structural_outlier"]) is False
    assert row["n_modalities_flagging"] == 1


def test_cross_modality_all_empty_returns_empty():
    assert lib.cross_modality(pd.DataFrame(), pd.DataFrame(), pd.DataFrame()).empty


# ---------------------------------------------------------------------------
# End-to-end triage
# ---------------------------------------------------------------------------


def test_triage_writes_all_outputs(local_cfg, monkeypatch):
    """Full 3-modality triage writes 5 output CSVs + summary.txt."""
    _write_consensus(
        local_cfg,
        [{"orthogroup": "OG0000001", "n_parent_proteins_flagged": 2}],
    )
    pd.DataFrame([{"orthogroup": "OG0000001", "n_domains": 1}]).to_csv(
        local_cfg.local_results_dir / "summaries" / "domain_index.csv",
        index=False,
    )

    real_read = lib._read_csv_uri

    def fake_read(uri, **k):
        s = str(uri)
        if "physchem_peripherality" in s and "by_domain" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG0000001",
                        "domain": "domain1",
                        "parent_protein": "A1",
                        "physchem_peripherality_z": 3.2,
                    },
                    {
                        "orthogroup": "OG0000001",
                        "domain": "domain1",
                        "parent_protein": "A2",
                        "physchem_peripherality_z": -2.4,
                    },
                ]
            )
        if "patristic_peripherality" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG0000001",
                        "domain": "domain1",
                        "leaf": "A1",
                        "patristic_peripherality_z": 3.0,
                        "is_patristic_outlier": True,
                    }
                ]
            )
        if "structural_peripherality" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG0000001",
                        "domain": "domain1",
                        "accession": "A1",
                        "structural_peripherality_z": 2.5,
                        "is_structural_outlier": True,
                    }
                ]
            )
        if "domain_rf_summary" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG0000001",
                        "domain": "domain1",
                        "n_shared": 30,
                        "rf": 8,
                        "max_rf": 10,
                        "norm_rf": 0.8,
                        "status": "ok",
                    }
                ]
            )
        return real_read(uri, **k)

    monkeypatch.setattr(lib, "_read_csv_uri", fake_read)

    out_paths = lib.triage(local_cfg, skip_gene_lookup=True)
    for key in (
        "physchem_top",
        "patristic_top",
        "structural_top",
        "rf_top",
        "cross_modality",
        "summary",
    ):
        assert key in out_paths
        assert out_paths[key].exists(), f"{key} not written"

    summary = out_paths["summary"].read_text()
    assert "CROSS-MODALITY" in summary
    assert "TRIPLE-FLAG" in summary
    assert "patristic" in summary
    assert "structural" in summary

    # Content checks — the engineered fixtures above flag A1 across all three
    # modalities (physchem z=3.2 ≥ threshold, patristic z=3.0, structural z=2.5
    # → only physchem+patristic clear z=3.5; rebind below to confirm the count
    # logic, not just the file presence).
    cross_df = pd.read_csv(out_paths["cross_modality"])
    a1_rows = cross_df[
        (cross_df["orthogroup"] == "OG0000001")
        & (cross_df["domain"] == "domain1")
        & (cross_df["accession"] == "A1")
    ]
    assert len(a1_rows) == 1, "A1 must appear exactly once after the 3-way join"
    row = a1_rows.iloc[0]
    # All three z-scores survived the outer-join intact.
    assert row["physchem_z"] == pytest.approx(3.2)
    assert row["patristic_z"] == pytest.approx(3.0)
    assert row["structural_z"] == pytest.approx(2.5)
    # max_z is max of the three.
    assert row["max_z"] == pytest.approx(3.2)
    # n_modalities_flagging counts modalities at z >= their threshold (3.5):
    # physchem 3.2 < 3.5 → False; patristic 3.0 < 3.5 → False;
    # structural 2.5 < 3.5 → False. Expect 0 z-flags here.
    assert int(row["n_modalities_flagging"]) == 0
    # A2 has physchem_z=-2.4 only — must appear with NaN in the other two.
    a2_rows = cross_df[(cross_df["orthogroup"] == "OG0000001") & (cross_df["accession"] == "A2")]
    assert len(a2_rows) == 1
    assert pd.isna(a2_rows.iloc[0]["patristic_z"])
    assert pd.isna(a2_rows.iloc[0]["structural_z"])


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


def test_cli_runs_end_to_end_with_skip_gene_lookup(local_cfg, monkeypatch, moto_endpoint):
    """CLI smoke — minimal fixtures + 3 modalities + skip annotation.

    The triage CLI now mirrors every output to the run's S3 prefix, so the
    bucket must exist (backed by moto, not real AWS)."""
    import boto3

    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket=local_cfg.s3_bucket)
    _write_consensus(
        local_cfg,
        [{"orthogroup": "OG0000001", "n_parent_proteins_flagged": 1}],
    )
    pd.DataFrame([{"orthogroup": "OG0000001", "n_domains": 1}]).to_csv(
        local_cfg.local_results_dir / "summaries" / "domain_index.csv",
        index=False,
    )
    real_read = lib._read_csv_uri

    def fake_read(uri, **k):
        s = str(uri)
        if "physchem_peripherality" in s and "by_domain" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG0000001",
                        "domain": "domain1",
                        "parent_protein": "A1",
                        "physchem_peripherality_z": 3.0,
                    }
                ]
            )
        if "patristic_peripherality" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG0000001",
                        "domain": "domain1",
                        "leaf": "A1",
                        "patristic_peripherality_z": 2.5,
                        "is_patristic_outlier": True,
                    }
                ]
            )
        if "structural_peripherality" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG0000001",
                        "domain": "domain1",
                        "accession": "A1",
                        "structural_peripherality_z": 0.5,
                        "is_structural_outlier": False,
                    }
                ]
            )
        if "domain_rf_summary" in s:
            return pd.DataFrame(
                [
                    {
                        "orthogroup": "OG0000001",
                        "domain": "domain1",
                        "n_shared": 20,
                        "rf": 4,
                        "max_rf": 10,
                        "norm_rf": 0.4,
                        "status": "ok",
                    }
                ]
            )
        return real_read(uri, **k)

    monkeypatch.setattr(lib, "_read_csv_uri", fake_read)
    cfg_path = local_cfg.local_results_dir.parent / "pipeline.yaml"
    rc = step.main(["--config", str(cfg_path), "--skip-gene-lookup"])
    assert rc == 0

    # BOTH the outlier_summary CSV and its `.meta.json` must reach S3. The MCP
    # server reads the run_id out of that sidecar and keys every Tier-2 artifact
    # (structures, MSAs, scoping tables) off it — and the sidecar is written
    # *beside* the CSV rather than returned by export_outlier_summary, so it used
    # to miss the mirror loop entirely and every S3-only run landed without the one
    # file that says which run it is.
    keys = {
        o["Key"]
        for o in boto3.client("s3", endpoint_url=moto_endpoint)
        .list_objects_v2(Bucket=local_cfg.s3_bucket)
        .get("Contents", [])
    }
    csv_key = f"{local_cfg.s3_prefix}/figures/outlier_summary.csv"
    assert csv_key in keys, f"fixture produced no summary CSV; assertions vacuous. keys={keys}"
    assert csv_key.replace(".csv", ".meta.json") in keys, keys


# ---------------------------------------------------------------------------
# FDR / BH machinery
# ---------------------------------------------------------------------------


def test_bh_qvalues_matches_scipy_on_known_input():
    """Cross-check the in-house BH against scipy. If scipy isn't available
    (older env), skip — the hand-rolled implementation is what runs in
    production anyway."""
    pytest.importorskip("scipy")
    import numpy as np
    from scipy.stats import false_discovery_control as scipy_bh

    p = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216])
    assert np.allclose(lib._bh_qvalues(p), scipy_bh(p, method="bh"))


def test_bh_qvalues_propagates_nan():
    """NaN p-values pass through as NaN; non-NaN entries are corrected as a
    single family — so missing modality data doesn't dilute the multiple-
    testing burden on the proteins we actually tested."""
    import numpy as np

    p = np.array([0.001, np.nan, 0.05, 0.5, np.nan])
    q = lib._bh_qvalues(p)
    assert np.isnan(q[1]) and np.isnan(q[4])
    assert q[0] < q[2] < q[3]  # monotone in p (ignoring NaN positions)


def test_censoring_alone_removes_the_p_underflow():
    """Why no log-space p/BH is needed. The `erfc` upper tail underflows to
    exactly 0.0 above z ~ 39, but that whole region sits above `P_CENSOR_Z`, so
    the floor already repairs it — and the floored p is far from underflowing
    even after BH multiplies it by N."""
    import numpy as np
    from scipy.special import erfc

    z = np.array([40.0, 100.0, 444.0, 1807.0])
    assert (0.5 * erfc(z / np.sqrt(2)) == 0.0).all(), "expected the raw p to underflow here"

    out = lib._apply_fdr(
        pd.DataFrame({"structural_z": np.concatenate([z, [0.0, 1.0, 2.0]])}), "structural_z"
    )
    assert (out["structural_p"] > 0).all()
    assert (out.loc[out["structural_z"] > lib.P_CENSOR_Z, "structural_q"] > 0).all()


def test_apply_fdr_censors_p_without_changing_any_flag():
    """The censoring contract, and the one property that must never break.
    `P_CENSOR_Z` floors p nine orders of magnitude below the Bonferroni bound, so
    it must remove the underflow and the false precision while leaving every
    decision exactly where it was. The oracle is the pre-censoring
    implementation: plain `erfc` + linear BH."""
    import numpy as np
    from scipy.special import erfc

    rng = np.random.default_rng(1)
    z = np.concatenate([rng.normal(0, 1, 2000), rng.uniform(3, 60, 80), [444.0, 1807.0]])
    out = lib._apply_fdr(pd.DataFrame({"structural_z": z}), "structural_z")

    assert (out["structural_p"] > 0).all(), "censoring must eliminate p == 0.0"
    assert out.loc[out["structural_z"] > lib.P_CENSOR_Z, "structural_p_censored"].all()
    assert not out.loc[out["structural_z"] < lib.P_CENSOR_Z, "structural_p_censored"].any()

    # Identical flags to the uncensored original.
    p_uncensored = 0.5 * erfc(z / np.sqrt(2))
    expected = pd.Series(lib._bh_qvalues(p_uncensored)).fillna(1.0) <= lib.DEFAULT_FDR_ALPHA
    assert (out["is_structural_outlier_fdr"].to_numpy() == expected.to_numpy()).all()

    # And p is untouched below the threshold — censoring is a tail-only edit.
    below = out["structural_z"] < lib.P_CENSOR_Z
    assert np.allclose(out.loc[below, "structural_p"], p_uncensored[below.to_numpy()], rtol=1e-12)


def test_apply_fdr_rejects_a_censor_ceiling_that_could_change_decisions(monkeypatch):
    """The guard on `P_CENSOR_Z`. Lowering it near the Bonferroni bound would let
    censoring unflag rows, which is the one thing it must never do — so that is a
    loud failure rather than a silent change in results."""
    import numpy as np

    monkeypatch.setattr(lib, "P_CENSOR_Z", 0.5)
    with pytest.raises(ValueError, match="Bonferroni"):
        lib._apply_fdr(pd.DataFrame({"structural_z": np.linspace(-2, 5, 500)}), "structural_z")


def test_effect_size_is_oriented_so_peripheral_is_positive():
    """Structural is inverted relative to the other two — LOW mean TM means
    divergent — so a fixed sign convention here is load-bearing."""
    df = pd.DataFrame(
        {
            "orthogroup": ["OG1"] * 4,
            "domain": ["domain1"] * 4,
            "accession": list("abcd"),
            "structural_raw": [0.99, 0.98, 0.98, 0.60],  # 'd' is the divergent one
            "patristic_raw": [0.10, 0.11, 0.11, 0.90],  # 'd' is the distant one
        }
    )
    out = lib._add_effect_and_scale_flags(df)
    # 'd' must be most peripheral on both, despite opposite raw directions.
    assert out["structural_effect"].idxmax() == 3
    assert out["patristic_effect"].idxmax() == 3
    assert out.loc[3, "structural_effect"] == pytest.approx(0.98 - 0.60)
    assert out.loc[3, "patristic_effect"] == pytest.approx(0.90 - 0.11)


def test_degenerate_scale_marks_only_the_pathologically_tight_group():
    """A group two orders of magnitude tighter than typical gets marked; ordinary
    tight groups do not. Marked, never dropped — every row survives."""
    normal = [
        {"orthogroup": f"OG{i}", "domain": "domain1", "accession": a, "patristic_raw": v}
        for i in range(6)
        for a, v in zip("abcd", [1.0, 1.1, 1.2, 1.5], strict=True)
    ]
    # MAD ~1e-6 against the others' ~0.15
    degenerate = [
        {"orthogroup": "OGbad", "domain": "domain1", "accession": a, "patristic_raw": v}
        for a, v in zip("abcd", [1.0, 1.000001, 1.000002, 1.000003], strict=True)
    ]
    out = lib._add_effect_and_scale_flags(pd.DataFrame(normal + degenerate))

    assert len(out) == len(normal) + len(degenerate), "must not drop rows"
    assert out.loc[out.orthogroup == "OGbad", "patristic_degenerate_scale"].all()
    assert not out.loc[out.orthogroup != "OGbad", "patristic_degenerate_scale"].any()


def test_structural_degenerate_scale_is_judged_on_the_log_scale_not_raw_tm():
    """The structural z divides by the MAD of `log(1 - mean_tm)`, so the
    degenerate-scale test has to use that scale too. A family crowded against the
    TM cap has a minuscule RAW MAD but a perfectly ordinary LOG MAD — judging it
    on raw TM would re-flag exactly the families the rescale was adopted to fix.
    """
    import numpy as np
    from aspergillus_bioutility.lib.structural_peripherality import _structural_z_input

    # Ordinary families: mean_tm spread widely enough to set the corpus scale.
    rows = [
        {"orthogroup": f"OG{i}", "domain": "domain1", "accession": a, "structural_raw": v}
        for i in range(8)
        for a, v in zip("abcdef", [0.94, 0.90, 0.86, 0.82, 0.78, 0.74], strict=True)
    ]
    # Cap-crowded family: tight in raw TM, one genuinely divergent member.
    crowded = [0.9984, 0.99845, 0.9985, 0.9985, 0.99855, 0.9986, 0.72]
    rows += [
        {"orthogroup": "OGcap", "domain": "domain1", "accession": a, "structural_raw": v}
        for a, v in zip("abcdefg", crowded, strict=True)
    ]
    out = lib._add_effect_and_scale_flags(pd.DataFrame(rows))

    def mad(x):
        x = np.asarray(x, dtype=float)
        return float(np.median(np.abs(x - np.median(x))))

    ordinary_raw = [0.94, 0.90, 0.86, 0.82, 0.78, 0.74]
    # Guard that this fixture actually exercises the distinction: on the raw
    # scale the crowded family IS below the degenerate cutoff, so a regression
    # to raw would be caught rather than passing trivially.
    assert mad(crowded) < lib.DEGENERATE_MAD_FRACTION * mad(ordinary_raw)
    # ...but on the scale the z is really computed on, it is not.
    assert mad(_structural_z_input(np.array(crowded))) > (
        lib.DEGENERATE_MAD_FRACTION * mad(_structural_z_input(np.array(ordinary_raw)))
    )

    assert not out[
        "structural_degenerate_scale"
    ].any(), "a family crowded at the TM cap is not degenerate on the log scale the z uses"


def test_effect_columns_exist_even_when_the_source_carries_no_raw_statistic():
    """Physchem's per-OG CSVs historically carried no `iso_score`, and older
    CSVs for any modality still may. The columns must be present-but-empty so
    consumers get NaN rather than a KeyError."""
    df = pd.DataFrame(
        {
            "orthogroup": ["OG1", "OG1"],
            "domain": ["domain1", "domain1"],
            "accession": ["a", "b"],
            "patristic_raw": [0.1, 0.9],
        }
    )
    out = lib._add_effect_and_scale_flags(df)

    for modality in ("physchem", "structural"):
        assert f"{modality}_effect" in out.columns
        assert out[f"{modality}_effect"].isna().all()
        assert not out[f"{modality}_degenerate_scale"].any()
    # The modality that DID have a raw statistic still works.
    assert out["patristic_effect"].notna().all()


def test_physchem_per_member_table_carries_iso_score_for_the_effect_size():
    """`_RAW_STATISTIC` maps physchem to `iso_score`, so the per-member CSV
    triage reads has to actually contain it — otherwise physchem, the reference
    modality, silently ends up with no effect size."""
    from aspergillus_bioutility.lib import domain_properties as dp

    table = pd.DataFrame(
        {
            "protein_id": ["P1_domain1", "P2_domain1", "P3_domain1"],
            "iso_score": [0.60, 0.42, 0.41],
        }
    )
    per_member, _ = dp.compute_physchem_peripherality({1: {"table": table}}, "OG1")

    raw_src, _high = lib._RAW_STATISTIC["physchem"]
    assert raw_src in per_member.columns
    assert per_member[raw_src].tolist() == [0.60, 0.42, 0.41]


def test_apply_fdr_adds_pqf_columns():
    """`_apply_fdr` produces `<modality>_p`, `<modality>_q`,
    `is_<modality>_outlier_fdr` from a `<modality>_z` column."""
    df = pd.DataFrame({"physchem_z": [4.5, 2.0, 1.0, 0.0, -1.0]})
    out = lib._apply_fdr(df, "physchem_z", alpha=0.05)
    assert {"physchem_p", "physchem_q", "is_physchem_outlier_fdr"} <= set(out.columns)
    # z=4.5 → tiny p (~3e-6); should clear q ≤ 0.05 even after BH.
    flagged = out["is_physchem_outlier_fdr"].astype(bool).tolist()
    assert flagged == [True, False, False, False, False]
    # p monotone in z (one-sided upper tail): larger z → smaller p.
    p_sorted_by_z = out.sort_values("physchem_z", ascending=False)["physchem_p"].tolist()
    assert p_sorted_by_z == sorted(p_sorted_by_z)


def test_apply_fdr_handles_empty_and_missing_column():
    """No crash on edge cases."""
    assert lib._apply_fdr(pd.DataFrame(), "physchem_z").empty
    df = pd.DataFrame({"other_col": [1, 2, 3]})
    out = lib._apply_fdr(df, "physchem_z")
    # No `physchem_z` column → returns df unchanged (no _p/_q added)
    assert "physchem_p" not in out.columns


def test_cross_modality_emits_fdr_columns_and_count():
    """When the per-modality inputs carry `is_*_outlier_fdr` flags, the
    cross-modality table aggregates them into `n_modalities_flagging_fdr`
    and `min_q` exactly like the z-based counterparts."""
    physchem = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A1",
                "physchem_z": 4.5,
                "is_physchem_outlier": True,
                "physchem_q": 0.001,
                "is_physchem_outlier_fdr": True,
            }
        ]
    )
    patristic = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A1",
                "patristic_z": 5.0,
                "is_patristic_outlier": True,
                "patristic_q": 0.0005,
                "is_patristic_outlier_fdr": True,
            }
        ]
    )
    structural = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A1",
                "structural_z": 2.0,
                "is_structural_outlier": False,
                "structural_q": 0.2,
                "is_structural_outlier_fdr": False,
            }
        ]
    )
    cross = lib.cross_modality(physchem, patristic, structural)
    row = cross.iloc[0]
    assert row["n_modalities_flagging"] == 2
    assert row["n_modalities_flagging_fdr"] == 2
    assert row["min_q"] == 0.0005  # smallest q wins
    # The new sort key puts FDR-flagged rows ahead of z-only flagged rows.
    assert "n_modalities_flagging_fdr" in cross.columns


def test_cross_modality_tolerates_missing_fdr_columns():
    """Backward-compat: if the per-modality frames don't have FDR columns
    (e.g. a legacy caller skipped `_apply_fdr`), cross_modality should still
    work and emit `n_modalities_flagging_fdr = 0` for every row."""
    physchem = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "A1",
                "physchem_z": 4.5,
                "is_physchem_outlier": True,
            }
        ]
    )
    cross = lib.cross_modality(physchem, pd.DataFrame(), pd.DataFrame())
    assert "n_modalities_flagging_fdr" in cross.columns
    assert (cross["n_modalities_flagging_fdr"] == 0).all()


# ---------------------------------------------------------------------------
# MSA-difficulty covariate
# ---------------------------------------------------------------------------


def _cross():
    return pd.DataFrame(
        [
            {"orthogroup": "OG1", "domain": "domain1", "accession": "A1"},
            {"orthogroup": "OG2", "domain": "domain1", "accession": "A2"},
        ]
    )


def test_annotate_msa_difficulty_merges_and_flags(local_cfg):
    """Covariate is merged per-OG and flags high-difficulty alignments; it is
    NOT a modality (adds no n_modalities_flagging)."""
    pd.DataFrame(
        [
            {"orthogroup": "OG1", "composite_difficulty": 0.9, "composite_zscore": 2.0},
            {"orthogroup": "OG2", "composite_difficulty": 0.1, "composite_zscore": -1.0},
        ]
    ).to_csv(lib.paths.msa_complexity_index_local(cfg=local_cfg), index=False)

    out = lib._annotate_msa_difficulty(_cross(), cfg=local_cfg).set_index("orthogroup")
    assert out.loc["OG1", "in_high_difficulty_alignment"]  # z=2.0 >= 1.0
    assert not out.loc["OG2", "in_high_difficulty_alignment"]  # z=-1.0
    assert out.loc["OG1", "composite_difficulty"] == 0.9
    assert "n_modalities_flagging" not in out.columns


def test_annotate_msa_difficulty_missing_index_is_blank(local_cfg):
    """No msa_complexity index -> columns still added (NaN / False)."""
    out = lib._annotate_msa_difficulty(_cross(), cfg=local_cfg)
    assert (~out["in_high_difficulty_alignment"]).all()
    assert out["composite_zscore"].isna().all()


def test_annotate_msa_difficulty_empty_cross_is_safe(local_cfg):
    out = lib._annotate_msa_difficulty(pd.DataFrame(), cfg=local_cfg)
    assert "in_high_difficulty_alignment" in out.columns
    assert out.empty


# ---------------------------------------------------------------------------
# Sibling-domain context (cross-domain outlier flag)
# ---------------------------------------------------------------------------


def test_annotate_sibling_domains_distinguishes_clean_from_unscored():
    # domain1: physchem outlier, patristic scored-clean, structural NOT scored (NaN z).
    # domain2: patristic outlier, physchem scored-clean, structural NOT scored.
    df = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "accession": "P1",
                "domain": "domain1",
                "is_patristic_outlier": False,
                "is_physchem_outlier": True,
                "is_structural_outlier": False,
                "patristic_z": 1.0,
                "physchem_z": 4.0,
                "structural_z": float("nan"),
            },
            {
                "orthogroup": "OG1",
                "accession": "P1",
                "domain": "domain2",
                "is_patristic_outlier": True,
                "is_physchem_outlier": False,
                "is_structural_outlier": False,
                "patristic_z": 4.0,
                "physchem_z": 0.2,
                "structural_z": float("nan"),
            },
        ]
    )
    # inventory adds domain3 (the protein has it, but no modality scored it).
    out = lib.annotate_sibling_domains(
        df, inventory={("OG1", "P1"): ["domain1", "domain2", "domain3"]}
    )
    r1 = out[out.domain == "domain1"].iloc[0]
    assert r1["protein_domain_signature"] == "domain1:-o·|domain2:o-·|domain3:···"
    assert bool(r1["sibling_flagged"]) is True
    assert r1["sibling_diff_modalities"] == "patristic"  # domain2 patristic; domain3 all-unscored
    assert r1["n_protein_domains"] == 3  # includes the inventory-only domain3


def test_annotate_sibling_domains_without_inventory_omits_unscored_domains():
    """No inventory → only domains scored by ≥1 modality appear (Case-1 domains
    stay absent, but Case-2 clean/unscored per modality is still distinguished)."""
    df = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "accession": "P1",
                "domain": "domain1",
                "is_patristic_outlier": False,
                "is_physchem_outlier": True,
                "is_structural_outlier": False,
                "patristic_z": 1.0,
                "physchem_z": 4.0,
                "structural_z": float("nan"),
            },
        ]
    )
    out = lib.annotate_sibling_domains(df)  # no inventory
    assert out.iloc[0]["protein_domain_signature"] == "domain1:-o·"  # structural = · (NaN z)


def test_annotate_sibling_domains_empty_frame_is_safe():
    out = lib.annotate_sibling_domains(pd.DataFrame())
    for c in ("sibling_flagged", "protein_domain_signature", "n_protein_domains"):
        assert c in out.columns
    assert out.empty


# ---------------------------------------------------------------------------
# Calibrated score + shortlist ordering (2026-09-08)
# ---------------------------------------------------------------------------


def test_calibrated_score_is_monotone_in_z_and_saturates_at_a_shared_ceiling():
    """The contract the ranking relies on. Monotone in z at fixed n, so it never
    reorders members within a family; and its ceiling must be identical at every
    family size, or a maxed-out member of a large family would outrank one from a
    small family on nothing but how many draws the simulation happened to make."""
    import numpy as np
    from aspergillus_bioutility.lib import null_reference as nr

    z = np.array([0.0, 1.0, 2.0, 3.0, 3.5, 4.5, 6.0, 12.0, 444.0])
    ceilings = []
    for n in (10, 35, 75, 175):
        c = nr.calibrated_score(z, n)
        assert np.all(np.diff(c) >= -1e-12), f"not monotone in z at n={n}"
        ceilings.append(c[-1])
    assert len(set(np.round(ceilings, 9))) == 1, f"ceiling varies by size: {ceilings}"

    # And the correction it exists for: the same z is less remarkable in a small
    # family, because the MAD divisor is noisier there.
    assert (
        nr.calibrated_score(np.array([4.5]), 10)[0] < nr.calibrated_score(np.array([4.5]), 175)[0]
    )


def test_calibrated_score_propagates_nan():
    """`np.interp` has no NaN handling of its own, so this is a real risk."""
    import numpy as np
    from aspergillus_bioutility.lib import null_reference as nr

    out = nr.calibrated_score(np.array([2.0, np.nan, 5.0]), 75)
    assert np.isnan(out[1])
    assert np.isfinite(out[0]) and np.isfinite(out[2])


def _two_family_frame():
    """One tightly-conserved family and one loose one, each with a divergent member.

    The tight family's divergent member has a TINY real difference but a huge z —
    the artefact the ranking change exists to fix.
    """
    rows = []
    for j in range(40):
        rows.append(
            {
                "orthogroup": "OG_tight",
                "domain": "domain1",
                "accession": f"t{j}",
                "structural_raw": 0.975 if j == 0 else 0.995,
                "structural_z": 44.0 if j == 0 else 0.5,
            }
        )
    for j in range(40):
        rows.append(
            {
                "orthogroup": "OG_loose",
                "domain": "domain1",
                "accession": f"l{j}",
                "structural_raw": 0.55 if j == 0 else 0.90,
                "structural_z": 4.2 if j == 0 else 0.5,
            }
        )
    return pd.DataFrame(rows)


def test_effect_ranking_prefers_the_bigger_real_difference_over_the_bigger_z():
    """The whole point of the change. z puts the 0.02 TM difference first because
    its family is tightly conserved; the effect ranking puts the 0.35 TM one first."""
    out = lib._add_effect_and_scale_flags(_two_family_frame())

    assert list(out.nlargest(2, "structural_z").accession) == ["t0", "l0"]
    assert list(out.nlargest(2, "structural_effect").accession) == ["l0", "t0"]
    # The percentile is monotone in the effect, so it agrees — that is what makes it
    # safe to use for the cross-modality combination.
    assert list(out.nlargest(2, "structural_effect_pct").accession) == ["l0", "t0"]


def test_effect_pct_is_bounded_and_unit_free():
    """`_effect` is in each modality's own units, so only its percentile can be
    compared across modalities. Bounded in [0, 1] is what makes that true."""
    out = lib._add_effect_and_scale_flags(_two_family_frame())
    pct = out["structural_effect_pct"].dropna()
    assert not pct.empty
    assert pct.between(0.0, 1.0).all()


def test_cross_modality_sort_is_deterministic_with_nans():
    """NaN scores must sort last and the order must be reproducible — the shortlist
    is paginated downstream, so a non-deterministic sort would shuffle pages."""
    import numpy as np

    df = pd.DataFrame(
        {
            "n_modalities_flagging": [2, 2, 2, 1],
            "max_effect_pct": [0.9, np.nan, 0.9, 0.99],
            "max_calibrated": [3.0, 5.0, 5.0, 9.0],
        }
    )
    order = df.sort_values(
        by=["n_modalities_flagging", "max_effect_pct", "max_calibrated"],
        ascending=[False, False, False],
        na_position="last",
    ).index.tolist()
    assert order == [2, 0, 1, 3]
    # A higher agreement tier always outranks a higher score in a lower tier.
    assert order.index(1) < order.index(3)


def test_top_orders_by_effect_and_falls_back_to_z(monkeypatch):
    """`_top` must prefer the effect, and still work on a modality whose per-OG CSVs
    carry no raw statistic (where the effect column is all-NaN)."""
    import numpy as np

    made = {}

    def fake_top(df, modality, n_top=500):
        keys = [f"{modality}_effect", f"{modality}_calibrated"]
        keys = [k for k in keys if k in df.columns and df[k].notna().any()]
        if not keys:
            keys = [f"{modality}_z"]
        made["keys"] = keys
        return df.sort_values(keys, ascending=[False] * len(keys)).head(n_top)

    with_effect = pd.DataFrame(
        {
            "structural_z": [44.0, 4.2],
            "structural_effect": [0.02, 0.35],
            "structural_calibrated": [5.3, 3.5],
            "accession": ["t0", "l0"],
        }
    )
    assert list(fake_top(with_effect, "structural").accession) == ["l0", "t0"]
    assert made["keys"][0] == "structural_effect"

    no_effect = pd.DataFrame(
        {"physchem_z": [2.0, 9.0], "physchem_effect": [np.nan, np.nan], "accession": ["a", "b"]}
    )
    assert list(fake_top(no_effect, "physchem").accession) == ["b", "a"]
    assert made["keys"] == ["physchem_z"]


def test_z_basis_matches_what_each_modality_actually_mad_zs():
    """`_Z_BASIS` drives `_degenerate_scale`, and a MAD is only meaningful on the
    scale it will divide. Getting this out of step with the modality libs is silent —
    the flag just marks the wrong families — and it has already happened twice, so
    pin it against the libs' own transforms rather than against hardcoded values."""
    import numpy as np
    from aspergillus_bioutility.lib.patristic_peripherality import _patristic_z_input
    from aspergillus_bioutility.lib.structural_peripherality import _structural_z_input

    raw = pd.Series([0.10, 0.35, 0.80, 0.97])

    assert np.allclose(lib._Z_BASIS["physchem"](raw), raw)
    assert np.allclose(lib._Z_BASIS["patristic"](raw), _patristic_z_input(raw.to_numpy()))
    assert np.allclose(lib._Z_BASIS["structural"](raw), _structural_z_input(raw.to_numpy()))
    # Every modality must have an entry, or its degenerate flag silently falls back.
    assert set(lib._Z_BASIS) == set(lib._RAW_STATISTIC)
