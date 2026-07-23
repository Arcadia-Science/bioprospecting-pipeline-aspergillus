"""Tests for the outlier-scope MCP server helpers.

Runs in the server's own env (fastmcp + boto3); no moto needed — S3 is faked by
monkeypatching ``boto3.client``. Focus: the structure-confidence artifact path
(``_domain_pdb_uri`` must match the pipeline's ``paths.domain_pdb`` layout) and
the pLDDT summarisation in ``_fetch_structure_confidence``.

    conda run -n outlier-scope python -m pytest mcp/test_server.py -q
"""

from __future__ import annotations
import io
import os
import sys

import boto3
import pytest

sys.path.insert(0, os.path.dirname(__file__))
import server  # noqa: E402  (path-injected: the MCP module under test)


# --------------------------------------------------------------------------- #
# The sliced-PDB S3 URI must match the pipeline writer (paths.domain_pdb):
#   s3://<bucket>/aspergillus_bioutility_pipeline/<run_id>/domain_splitting/
#       domain_pdbs/<og>_<accession>_<label>.pdb
# If this drifts, _fetch_structure_confidence silently returns None forever.
# --------------------------------------------------------------------------- #
def test_domain_pdb_uri_matches_pipeline_layout(monkeypatch):
    monkeypatch.delenv("OUTLIER_DOMAIN_PDB_URI_TEMPLATE", raising=False)
    uri = server._domain_pdb_uri("OG0001778", "A0A1L9RJ34", "domain2", "2026_07_run1")
    assert uri == (
        "s3://alphafold-v6-aspergillus-structures/"
        "aspergillus_bioutility_pipeline/2026_07_run1/"
        "domain_splitting/domain_pdbs/OG0001778_A0A1L9RJ34_domain2.pdb"
    )


def test_domain_pdb_uri_honours_override(monkeypatch):
    monkeypatch.setenv(
        "OUTLIER_DOMAIN_PDB_URI_TEMPLATE", "s3://b/{run_id}/{og}/{accession}/{label}.pdb"
    )
    assert (
        server._domain_pdb_uri("OG1", "ACC1", "domain3_copy1", "R")
        == "s3://b/R/OG1/ACC1/domain3_copy1.pdb"
    )


# --------------------------------------------------------------------------- #
# _fetch_structure_confidence: parse CA pLDDT (B-factor) + coverage.
# --------------------------------------------------------------------------- #
def _atom(serial: int, resnum: int, plddt: float, atom: str = "CA") -> str:
    # Fixed-width PDB ATOM record so column slices land: name[12:16],
    # resSeq[22:26], tempFactor(pLDDT)[60:66].
    return (
        f"ATOM  {serial:>5} {atom:<4} MET A{resnum:>4}    "
        f"{0.0:8.3f}{0.0:8.3f}{0.0:8.3f}{1.0:6.2f}{plddt:6.2f}           C"
    )


def _fake_boto3_client(body: bytes | None):
    """Return a stand-in boto3 client. body=None -> get_object raises (missing key)."""

    class _Client:
        def get_object(self, Bucket, Key):  # noqa: N803 (boto3 kwarg names)
            if body is None:
                raise RuntimeError("NoSuchKey")
            return {"Body": io.BytesIO(body)}

    return lambda service: _Client()


@pytest.fixture
def _run_loaded(monkeypatch):
    """Pretend a run with a run_id is loaded (what _load_data would return)."""
    monkeypatch.setattr(server, "_load_data", lambda: {"metadata": {"run_id": "testrun"}})


def test_fetch_parses_plddt_and_coverage(monkeypatch, _run_loaded):
    # Residues 1,2,3,5 (gap at 4) -> span 5, modeled 4, coverage 0.8.
    pdb = "\n".join(
        [
            _atom(1, 1, 90.0),
            _atom(2, 2, 80.0),
            _atom(3, 3, 70.0),
            _atom(4, 5, 60.0),
            # a non-CA atom + a HETATM must be ignored:
            _atom(5, 1, 10.0, atom="CB"),
        ]
    ).encode()
    monkeypatch.setattr(boto3, "client", _fake_boto3_client(pdb))
    out = server._fetch_structure_confidence("ACC1", "OG1", "domain2")
    assert out is not None
    assert out["mean_plddt"] == 75.0
    assert out["min_plddt"] == 60.0
    assert out["n_residues_modeled"] == 4  # CB ignored
    assert out["coverage"] == 0.8  # 4 modeled / span 5
    assert out["source"] == "domain_sliced_pdb"


def test_fetch_none_without_run_id(monkeypatch):
    monkeypatch.setattr(server, "_load_data", lambda: {"metadata": {}})
    # boto3 must never be reached; make it explode if it is.
    monkeypatch.setattr(boto3, "client", _fake_boto3_client(b"should-not-read"))
    assert server._fetch_structure_confidence("ACC1", "OG1", "domain2") is None


def test_fetch_none_on_missing_object(monkeypatch, _run_loaded):
    monkeypatch.setattr(boto3, "client", _fake_boto3_client(None))  # get_object raises
    assert server._fetch_structure_confidence("ACC1", "OG1", "domain2") is None


def test_fetch_none_on_pdb_without_ca(monkeypatch, _run_loaded):
    pdb = "\n".join([_atom(1, 1, 90.0, atom="CB"), "REMARK nothing here"]).encode()
    monkeypatch.setattr(boto3, "client", _fake_boto3_client(pdb))
    assert server._fetch_structure_confidence("ACC1", "OG1", "domain2") is None


# --------------------------------------------------------------------------- #
# analyze_domain_divergence is now a PURE READER of the precomputed divergent
# CSV: grantham/driver come from the persisted columns, and a missing or stale
# table is a hard stop (no on-the-fly recompute).
# --------------------------------------------------------------------------- #
_DIV_ROW = {
    "orthogroup": "OG1",
    "domain": "domain2",
    "accession": "ACC1",
    "threshold": "0.9",
    "alignment_col": "5",
    "kind": "substitution",
    "consensus_aa": "D",
    "target_aa": "K",
    "conservation": "1.0",
    "occupancy": "1.0",
    "grantham": "96.1",
    "driver_divergence": "75.0",
    "domain_local_residue": "5",
    "chain_residue": "42",
    "coordinate_basis": "offset_validated",
}


@pytest.fixture
def _triage_loaded(monkeypatch):
    row = {
        "accession": "ACC1",
        "og": "OG1",
        "domain": "domain2",
        "domain_start": 38,
        "domain_end": 80,
    }
    monkeypatch.setattr(
        server, "_load_data", lambda: {"triage": [row], "metadata": {"run_id": "testrun"}}
    )


def test_domain_divergence_reads_grantham_from_csv(monkeypatch, _triage_loaded):
    def fake_read(uri):
        if "divergent" in uri:
            return [dict(_DIV_ROW)]
        if "conservation" in uri:
            return [{"n_seqs": "4"}]
        return None

    monkeypatch.setattr(server, "_read_csv_rows", fake_read)
    res = server.analyze_domain_divergence("ACC1", "OG1", "domain2")
    assert res["source"] == "precomputed_domain_scoping"
    assert res["n_divergent_conserved"] == 1
    pos = res["positions"][0]
    assert (pos["consensus_aa"], pos["target_aa"]) == ("D", "K")
    assert pos["grantham"] == 96.1 and pos["driver_divergence"] == 75.0


def test_domain_divergence_missing_csv_hard_stops(monkeypatch, _triage_loaded):
    monkeypatch.setattr(server, "_read_csv_rows", lambda uri: None)
    with pytest.raises(FileNotFoundError):
        server.analyze_domain_divergence("ACC1", "OG1", "domain2")


def test_domain_divergence_stale_csv_hard_stops(monkeypatch, _triage_loaded):
    stale = {k: v for k, v in _DIV_ROW.items() if k not in ("grantham", "driver_divergence")}
    monkeypatch.setattr(
        server, "_read_csv_rows", lambda uri: [stale] if "divergent" in uri else None
    )
    with pytest.raises(ValueError):
        server.analyze_domain_divergence("ACC1", "OG1", "domain2")
