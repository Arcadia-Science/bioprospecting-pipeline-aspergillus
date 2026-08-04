"""Tests for the outlier-scope MCP server helpers.

Runs in the server's own env (fastmcp + boto3); no moto needed — S3 is faked by
monkeypatching ``boto3.client``. Focus: the structure-confidence artifact path
(``_domain_pdb_uri`` must match the pipeline's ``paths.domain_pdb`` layout) and
the pLDDT summarisation in ``_fetch_structure_confidence``.

    conda run -n outlier-scope python -m pytest mcp/test_server.py -q
"""

from __future__ import annotations
import io
import json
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


# --------------------------------------------------------------------------- #
# Run targeting (OUTLIER_RUN_ID + S3 Tier-1 fetch).
#
# The pipeline runs on AWS Batch and writes only to S3, so the local data/figures
# tree is often a DIFFERENT (older) run than the one being asked about. Naming the
# run must win over whatever happens to be on disk — silently answering from the
# wrong run is the failure these tests exist to prevent.
# --------------------------------------------------------------------------- #
_CSV_HEADER = (
    "og,domain,accession,species,protein_domain_signature,physchem_outlier,"
    "patristic_outlier,structural_outlier\n"
)
_CSV_ROW = "OG0001778,domain1,ACC1,A. niger,---,False,False,False\n"


@pytest.fixture(autouse=True)
def _isolate_env(monkeypatch, tmp_path):
    """Every load-path test starts from a clean env + private cache dir."""
    for var in (
        "OUTLIER_RUN_ID",
        "OUTLIER_CSV_PATH",
        "OUTLIER_JSON_PATH",
        "OUTLIER_HTML_PATH",
        "OUTLIER_LITERATURE_PATH",
    ):
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setenv("OUTLIER_CACHE_DIR", str(tmp_path / "cache"))
    server._FILE_CACHE.clear()
    server._LATEST_RUN.clear()
    yield
    server._FILE_CACHE.clear()
    server._LATEST_RUN.clear()


def _write_local_run(tmp_path, run_id: str | None) -> str:
    """A local outlier_summary.csv (+ sidecar when run_id is given)."""
    d = tmp_path / "figures"
    d.mkdir(parents=True, exist_ok=True)
    csv = d / "outlier_summary.csv"
    csv.write_text(_CSV_HEADER + _CSV_ROW)
    if run_id is not None:
        (d / "outlier_summary.meta.json").write_text(json.dumps({"run_id": run_id}))
    return str(csv)


def _s3_key_for(run_id: str, key: str) -> str:
    """The bucket-relative key `_fetch_tier1_for_run` will ask for."""
    return f"{server.layout.PREFIX_TEMPLATE.format(run_id=run_id)}/{key}"


def _fake_downloader(objects: dict[str, bytes]):
    """boto3 stand-in whose download_file serves `objects` keyed by S3 key."""

    class _Client:
        def download_file(self, Bucket, Key, Filename):  # noqa: N803
            if Key not in objects:
                raise RuntimeError(f"NoSuchKey: {Key}")
            with open(Filename, "wb") as fh:
                fh.write(objects[Key])

    return lambda service: _Client()


def test_requested_run_id_treats_blank_as_unset(monkeypatch):
    assert server._requested_run_id() is None
    monkeypatch.setenv("OUTLIER_RUN_ID", "   ")
    assert server._requested_run_id() is None
    monkeypatch.setenv("OUTLIER_RUN_ID", " 2026_08_trial40 ")
    assert server._requested_run_id() == "2026_08_trial40"


def test_local_source_used_when_its_sidecar_matches_the_request(monkeypatch, tmp_path):
    csv = _write_local_run(tmp_path, "2026_08_trial40")
    monkeypatch.setenv("OUTLIER_CSV_PATH", csv)
    monkeypatch.setenv("OUTLIER_RUN_ID", "2026_08_trial40")
    # No S3 client available: proves the local file was used, not a download.
    monkeypatch.setattr(boto3, "client", _fake_downloader({}))
    assert server._load_data()["metadata"]["run_id"] == "2026_08_trial40"


def test_local_source_for_a_different_run_is_not_served(monkeypatch, tmp_path):
    """The regression that matters: July's table on disk, August's run requested."""
    csv = _write_local_run(tmp_path, "2026_07_cleanroom")
    monkeypatch.setenv("OUTLIER_CSV_PATH", csv)
    monkeypatch.setenv("OUTLIER_RUN_ID", "2026_08_trial40")
    key = _s3_key_for("2026_08_trial40", server.layout.outlier_summary_key())
    body = (_CSV_HEADER + _CSV_ROW).encode()
    monkeypatch.setattr(boto3, "client", _fake_downloader({key: body}))
    data = server._load_data()
    assert data["metadata"]["run_id"] == "2026_08_trial40"  # NOT cleanroom


def test_missing_sidecar_on_s3_is_synthesized_from_the_request(monkeypatch, tmp_path):
    """trial40's exact situation: the pipeline mirrors the CSV but not the sidecar.
    Without synthesis the table loads with no run_id and Tier-2 hard-stops."""
    monkeypatch.setenv("OUTLIER_HTML_PATH", str(tmp_path / "nope" / "index.html"))
    monkeypatch.setenv("OUTLIER_RUN_ID", "2026_08_trial40")
    key = _s3_key_for("2026_08_trial40", server.layout.outlier_summary_key())
    body = (_CSV_HEADER + _CSV_ROW).encode()
    monkeypatch.setattr(boto3, "client", _fake_downloader({key: body}))
    assert server._load_data()["metadata"]["run_id"] == "2026_08_trial40"
    # ... and that run_id is what Tier-2 URIs are built from
    assert "2026_08_trial40" in server._domain_pdb_uri(
        "OG1", "ACC1", "domain1", server._current_run_id()
    )


def test_fetch_falls_back_to_the_gallery_html(monkeypatch, tmp_path):
    """Older runs mirrored index.html but not the CSV; the gallery carries the
    same data (and its own run_id) in an embedded JSON blob."""
    monkeypatch.setenv("OUTLIER_HTML_PATH", str(tmp_path / "nope" / "index.html"))
    monkeypatch.setenv("OUTLIER_RUN_ID", "2026_08_trial40")
    blob = json.dumps({"metadata": {"run_id": "2026_08_trial40"}, "triage": []})
    html = f'<script id="gallery-data" type="application/json">{blob}</script>'.encode()
    key = _s3_key_for("2026_08_trial40", server.layout.figure_gallery_key())
    monkeypatch.setattr(boto3, "client", _fake_downloader({key: html}))
    assert server._load_data()["metadata"]["run_id"] == "2026_08_trial40"


def test_unfetchable_run_raises_an_actionable_error(monkeypatch, tmp_path):
    monkeypatch.setenv("OUTLIER_HTML_PATH", str(tmp_path / "nope" / "index.html"))
    monkeypatch.setenv("OUTLIER_RUN_ID", "2026_08_nonexistent")
    monkeypatch.setattr(boto3, "client", _fake_downloader({}))  # nothing on S3
    with pytest.raises(FileNotFoundError, match="2026_08_nonexistent"):
        server._load_data()


def test_no_run_id_discovers_the_newest_run_on_s3(monkeypatch, tmp_path):
    """With no OUTLIER_RUN_ID the server asks S3 which run is newest. It must NOT
    fall back to an unproven local tree: `data/` holds whatever run last executed
    on this machine, a different OG set with a different FDR."""
    _write_local_run(tmp_path, None)  # a local table with no sidecar == unknown run
    monkeypatch.setenv("OUTLIER_HTML_PATH", str(tmp_path / "figures" / "index.html"))
    monkeypatch.setattr(server, "_discover_latest_run_id", lambda: "2026_08_trial40")
    key = _s3_key_for("2026_08_trial40", server.layout.outlier_summary_key())
    body = (_CSV_HEADER + _CSV_ROW).encode()
    monkeypatch.setattr(boto3, "client", _fake_downloader({key: body}))
    assert server._load_data()["metadata"]["run_id"] == "2026_08_trial40"


def test_explicit_csv_override_loses_to_an_explicitly_named_run(monkeypatch, tmp_path):
    csv = _write_local_run(tmp_path, "2026_07_cleanroom")
    monkeypatch.setenv("OUTLIER_CSV_PATH", csv)
    monkeypatch.setenv("OUTLIER_RUN_ID", "2026_08_trial40")
    key = _s3_key_for("2026_08_trial40", server.layout.outlier_summary_key())
    body = (_CSV_HEADER + _CSV_ROW).encode()
    monkeypatch.setattr(boto3, "client", _fake_downloader({key: body}))
    assert server._load_data()["metadata"]["run_id"] == "2026_08_trial40"


def test_explicit_csv_override_is_honoured_when_no_run_is_named(monkeypatch, tmp_path):
    csv = _write_local_run(tmp_path, "2026_07_cleanroom")
    monkeypatch.setenv("OUTLIER_CSV_PATH", csv)
    monkeypatch.setattr(
        server, "_discover_latest_run_id", lambda: pytest.fail("should not need S3")
    )
    assert server._load_data()["metadata"]["run_id"] == "2026_07_cleanroom"


def test_discovery_picks_the_most_recently_published_run(monkeypatch):
    """Newest by the LastModified of each run's Tier-1 object — run_ids are not
    lexically ordered (2026_08_trial40 vs 2026_08_e5920fa)."""
    import datetime as dt

    server._LATEST_RUN.clear()
    runs = {"2026_08_e5920fa": dt.datetime(2026, 8, 1), "2026_08_trial40": dt.datetime(2026, 8, 2)}

    class _Client:
        def get_paginator(self, _op):
            class _P:
                def paginate(self, **kw):
                    return [{"CommonPrefixes": [{"Prefix": f"{kw['Prefix']}{r}/"} for r in runs]}]

            return _P()

        def head_object(self, Bucket, Key):  # noqa: N803
            for r, when in runs.items():
                if f"/{r}/" in f"/{Key}":
                    return {"LastModified": when}
            raise RuntimeError("NoSuchKey")

    monkeypatch.setattr(boto3, "client", lambda service: _Client())
    assert server._discover_latest_run_id() == "2026_08_trial40"
