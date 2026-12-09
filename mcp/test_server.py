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
import re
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
    run = server.RunContext.from_value("2026_07_run1")
    uri = server._domain_pdb_uri("OG0001778", "A0A1L9RJ34", "domain2", run)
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
        server._domain_pdb_uri("OG1", "ACC1", "domain3_copy1", server.RunContext.from_value("R"))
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
    import datetime as dt
    import hashlib

    from botocore.exceptions import ClientError

    class _Client:
        def head_object(self, **kwargs):
            if body is None:
                raise ClientError({"Error": {"Code": "NoSuchKey"}}, "HeadObject")
            return {
                "ETag": hashlib.sha256(body).hexdigest(),
                "ContentLength": len(body),
                "LastModified": dt.datetime(2026, 1, 1),
            }

        def get_object(self, **kwargs):
            return {**self.head_object(), "Body": io.BytesIO(body)}

    return lambda service: _Client()


@pytest.fixture
def _run_loaded(monkeypatch):
    """Pretend a run with a run_id is loaded."""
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
        if uri.endswith(".meta.csv"):
            return [{"conservation_min": 0.7}]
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
_CUSTOM_ROOT = "s3://research-team/project/runs/runA"


@pytest.fixture(autouse=True)
def _isolate_env(monkeypatch, tmp_path):
    """Every load-path test starts from a clean env + private cache dir."""
    for var in (
        "OUTLIER_RUN_ID",
        "OUTLIER_CSV_PATH",
        "OUTLIER_JSON_PATH",
        "OUTLIER_HTML_PATH",
        "OUTLIER_LITERATURE_PATH",
        "OUTLIER_ORTHOGROUPS_URI",
    ):
        monkeypatch.delenv(var, raising=False)
    monkeypatch.setenv("OUTLIER_CACHE_DIR", str(tmp_path / "cache"))
    server._FILE_CACHE.clear()
    server._LATEST_RUN.clear()
    server._TIER1.clear()
    yield
    server._FILE_CACHE.clear()
    server._LATEST_RUN.clear()
    server._TIER1.clear()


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


def _fake_downloader(objects, requests=None):
    """Revision-aware S3 stand-in; supports in-place source changes."""

    def body_for(Bucket, Key):  # noqa: N803
        identity = (Bucket, Key)
        if requests is not None:
            requests.append(identity)
        return objects.get(identity, objects.get(Key))

    class _Client:
        def head_object(self, **kwargs):
            return _fake_boto3_client(body_for(kwargs["Bucket"], kwargs["Key"]))("s3").head_object(
                **kwargs
            )

        def get_object(self, **kwargs):
            return _fake_boto3_client(body_for(kwargs["Bucket"], kwargs["Key"]))("s3").get_object(
                **kwargs
            )

    return lambda service: _Client()


def test_requested_run_accepts_full_prefix_and_treats_blank_as_unset(monkeypatch):
    assert server._requested_run() is None
    monkeypatch.setenv("OUTLIER_RUN_ID", "   ")
    assert server._requested_run() is None
    monkeypatch.setenv("OUTLIER_RUN_ID", " 2026_08_trial40 ")
    assert server._requested_run().run_root == server.layout.run_root("2026_08_trial40")
    monkeypatch.setenv("OUTLIER_RUN_ID", f" {_CUSTOM_ROOT}/ ")
    assert server._requested_run().run_root == _CUSTOM_ROOT


def test_reload_revalidates_session_snapshot(monkeypatch):
    monkeypatch.setenv("OUTLIER_RUN_ID", "testrun")
    key = _s3_key_for("testrun", server.layout.outlier_summary_key())
    objects = {key: (_CSV_HEADER + _CSV_ROW).encode()}
    monkeypatch.setattr(boto3, "client", _fake_downloader(objects))
    assert len(server._load_data()["triage"]) == 1
    objects[key] = _CSV_HEADER.encode()
    assert len(server._load_data()["triage"]) == 1  # pinned within the session
    assert server.reload(refetch=True)["n_domains"] == 0
    assert len(server._load_data()["triage"]) == 0
    del objects[key]
    with pytest.raises(FileNotFoundError):
        server.reload()


@pytest.mark.parametrize("root", ["runA", _CUSTOM_ROOT])
def test_tier1_access_denied_never_falls_back(monkeypatch, root):
    from botocore.exceptions import ClientError

    def denied(uri):
        raise ClientError({"Error": {"Code": "AccessDenied"}}, "HeadObject")

    monkeypatch.setattr(server, "_artifact_path", denied)
    with pytest.raises(ClientError, match="AccessDenied"):
        server._fetch_tier1_for_run(server.RunContext.from_value(root))


def test_tier1_rejects_mismatched_remote_sidecar(monkeypatch):
    objects = {
        _s3_key_for("runA", server.layout.outlier_summary_key()): (_CSV_HEADER + _CSV_ROW).encode(),
        _s3_key_for("runA", server.layout.outlier_summary_meta_key()): b'{"run_id":"runB"}',
    }
    monkeypatch.setattr(boto3, "client", _fake_downloader(objects))
    with pytest.raises(ValueError, match="sidecar run differs"):
        server._fetch_tier1_for_run(server.RunContext.from_value("runA"))


def test_custom_run_summary_and_detail_share_the_full_run_root(monkeypatch):
    from asp_core.context import resolve_run

    og, domain, accession = "OG0001778", "domain1_copy2", "ACC1"
    div = f"domain_scoping/{og}_{domain}_divergent.csv"
    struct = f"domain_scoping/{og}_{domain}_struct_divergent.csv"
    cons = f"domain_scoping/{og}_{domain}_conservation.csv"
    details = {
        "figures/outlier_summary.csv": (_CSV_HEADER + _CSV_ROW.replace("domain1", domain)).encode(),
        f"domain_splitting/domain_pdbs/{og}_{accession}_{domain}.pdb": _atom(1, 1, 91).encode(),
        div: b"accession,conservation,alignment_col,grantham\nACC1,0.95,7,21\n",
        div + ".meta.csv": b"conservation_min\n0.7\n",
        cons: b"n_seqs\n5\n",
        struct: b"accession,target_deviation,alignment_col\nACC1,3.4,7\n",
        struct + ".meta.csv": b"min_deviation\n2.0\n",
    }
    other_root = server.layout.run_root("runA")
    custom_bucket, custom_prefix = _CUSTOM_ROOT.removeprefix("s3://").split("/", 1)
    objects = {(custom_bucket, f"{custom_prefix}/{key}"): value for key, value in details.items()}
    objects[(server.layout.DEFAULT_BUCKET, _s3_key_for("runA", "figures/outlier_summary.csv"))] = (
        _CSV_HEADER.encode()
    )
    reads = []
    monkeypatch.setattr(boto3, "client", _fake_downloader(objects, reads))
    monkeypatch.setenv("OUTLIER_RUN_ID", "runA")
    assert server.get_outlier_summary()["n_domains"] == 0
    reads.clear()

    monkeypatch.setenv("OUTLIER_RUN_ID", _CUSTOM_ROOT)
    result = server.get_outlier_summary()
    assert result["n_domains"] == 1
    assert resolve_run(recorded=result["run_context"]).run_root == _CUSTOM_ROOT
    assert (
        server.get_domain_detail(accession, og, domain)["structure_confidence"]["mean_plddt"] == 91
    )
    divergence = server.analyze_domain_divergence(accession, og, domain)
    assert divergence["n_sequences"] == 5
    assert divergence["positions"][0]["alignment_col"] == 7
    structural = server.analyze_structural_divergence(accession, og, domain)
    assert structural["positions"][0]["target_deviation"] == 3.4
    assert {bucket for bucket, _ in reads} == {custom_bucket}
    assert set(server._TIER1) == {_CUSTOM_ROOT, other_root}

    objects[(custom_bucket, f"{custom_prefix}/figures/outlier_summary.csv")] = _CSV_HEADER.encode()
    refreshed = server.reload()
    assert refreshed["run_context"]["run_root"] == _CUSTOM_ROOT
    assert refreshed["n_domains"] == 0


@pytest.mark.parametrize("fmt", ["csv", "json", "html"])
@pytest.mark.parametrize("root", [None, server.layout.run_root("runA"), _CUSTOM_ROOT])
def test_custom_run_only_reuses_matching_local_metadata(monkeypatch, tmp_path, fmt, root):
    metadata = {"run_id": "runA", **({"run_root": root} if root else {})}
    path = tmp_path / f"local.{fmt}"
    if fmt == "csv":
        path.write_text(_CSV_HEADER + _CSV_ROW)
        if root != _CUSTOM_ROOT:
            metadata["csv_sha256"] = "0" * 64
        path.with_suffix(".meta.json").write_text(json.dumps(metadata))
    else:
        row = {"og": "OG0001778", "domain": "domain1", "accession": "ACC1"}
        json_text = json.dumps({"metadata": metadata, "triage": [row]})
        body = f'<script id="gallery-data">{json_text}</script>' if fmt == "html" else json_text
        path.write_text(body)
    monkeypatch.setenv(f"OUTLIER_{fmt.upper()}_PATH", str(path))
    monkeypatch.setenv("OUTLIER_RUN_ID", _CUSTOM_ROOT)
    remote = (
        {}
        if root == _CUSTOM_ROOT
        else {
            ("research-team", "project/runs/runA/figures/outlier_summary.csv"): _CSV_HEADER.encode()
        }
    )
    monkeypatch.setattr(boto3, "client", _fake_downloader(remote))
    assert server.get_outlier_summary()["n_domains"] == int(root == _CUSTOM_ROOT)


def test_sidecar_update_invalidates_cached_local_summary(monkeypatch, tmp_path):
    path = tmp_path / "figures" / "outlier_summary.csv"
    _write_local_run(tmp_path, "runA")
    sidecar = path.with_suffix(".meta.json")
    sidecar.write_text(json.dumps({"run_id": "runA", "run_root": _CUSTOM_ROOT}))
    monkeypatch.setenv("OUTLIER_CSV_PATH", str(path))
    monkeypatch.setenv("OUTLIER_RUN_ID", _CUSTOM_ROOT)
    monkeypatch.setattr(boto3, "client", _fake_downloader({}))
    assert server.get_outlier_summary()["n_domains"] == 1
    sidecar.write_text(json.dumps({"run_id": "runA", "run_root": server.layout.run_root("runA")}))
    with pytest.raises(FileNotFoundError, match=_CUSTOM_ROOT):
        server.get_outlier_summary()


@pytest.mark.parametrize("source", ["csv", "html"])
def test_remote_source_declaring_another_bucket_is_rejected(monkeypatch, source):
    prefix = "project/runs/runA/figures"
    metadata = {"run_id": "runA", "run_root": server.layout.run_root("runA")}
    if source == "csv":
        objects = {
            ("research-team", f"{prefix}/outlier_summary.csv"): _CSV_HEADER.encode(),
            ("research-team", f"{prefix}/outlier_summary.meta.json"): json.dumps(metadata).encode(),
        }
    else:
        json_text = json.dumps({"metadata": metadata, "triage": []})
        gallery = f'<script id="gallery-data">{json_text}</script>'.encode()
        objects = {("research-team", f"{prefix}/index.html"): gallery}
    monkeypatch.setenv("OUTLIER_RUN_ID", _CUSTOM_ROOT)
    monkeypatch.setattr(boto3, "client", _fake_downloader(objects))
    with pytest.raises(ValueError, match="differs from the requested run"):
        server.get_outlier_summary()


def test_custom_run_anchors_an_old_remote_gallery_to_its_source(monkeypatch):
    json_text = json.dumps({"metadata": {"run_id": "runA"}, "triage": []})
    gallery = f'<script id="gallery-data">{json_text}</script>'.encode()
    objects = {("research-team", "project/runs/runA/figures/index.html"): gallery}
    monkeypatch.setenv("OUTLIER_RUN_ID", _CUSTOM_ROOT)
    monkeypatch.setattr(boto3, "client", _fake_downloader(objects))
    assert server.get_outlier_summary()["run_context"]["run_root"] == _CUSTOM_ROOT


def test_matching_remote_root_with_wrong_summary_checksum_is_rejected(monkeypatch):
    from hashlib import sha256

    root = ("research-team", "project/runs/runA/figures/")
    metadata = {"run_id": "runA", "run_root": _CUSTOM_ROOT, "csv_sha256": "0" * 64}
    objects = {
        (root[0], root[1] + "outlier_summary.csv"): _CSV_HEADER.encode(),
        (root[0], root[1] + "outlier_summary.meta.json"): json.dumps(metadata).encode(),
    }
    monkeypatch.setenv("OUTLIER_RUN_ID", _CUSTOM_ROOT)
    monkeypatch.setattr(boto3, "client", _fake_downloader(objects))
    with pytest.raises(ValueError, match="checksum differs"):
        server.get_outlier_summary()
    assert _CUSTOM_ROOT not in server._TIER1
    metadata["csv_sha256"] = sha256(_CSV_HEADER.encode()).hexdigest()
    objects[(root[0], root[1] + "outlier_summary.meta.json")] = json.dumps(metadata).encode()
    assert server.get_outlier_summary()["n_domains"] == 0


def test_custom_root_with_trailing_subfolder_uses_metadata_run_id(monkeypatch):
    root = _CUSTOM_ROOT + "/analysis"
    metadata = {"run_id": "runA", "run_root": root}
    prefix = "project/runs/runA/analysis/figures"
    objects = {
        ("research-team", f"{prefix}/outlier_summary.csv"): (_CSV_HEADER + _CSV_ROW).encode(),
        ("research-team", f"{prefix}/outlier_summary.meta.json"): json.dumps(metadata).encode(),
    }
    monkeypatch.setenv("OUTLIER_RUN_ID", root)
    monkeypatch.setattr(boto3, "client", _fake_downloader(objects))
    summary = server.get_outlier_summary()
    assert summary["n_domains"] == 1
    assert summary["run_context"]["run_root"] == root
    assert summary["run_context"]["run_id"] == "runA"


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
        "OG1", "ACC1", "domain1", server._requested_run()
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
    server._TIER1.clear()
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


# --------------------------------------------------------------------------- #
# Stage 1 — build_literature_packet.
#
# Deterministic assembly, no judgement. The packet is what stages 2 and 3 are
# defined against (matched fields name ITS fields, verdicts name ITS claims) and
# it is the cache key, so its hash must be stable across calls yet sensitive to a
# genuinely different finding.
# --------------------------------------------------------------------------- #
_PACKET_ROW = {
    "og": "OG1",
    "domain": "domain2",
    "accession": "ACC1",
    "organism": "Aspergillus taichungensis",
    "protein_name": "Glycogen synthase kinase-3",
    "gene": "",
    "domain_start": 27,
    "domain_end": 115,
    "physchem_z": 13.05,
    "patristic_z": 0.33,
    "structural_z": 0.19,
    "is_physchem_outlier": True,
    "is_patristic_outlier": False,
    "is_structural_outlier": False,
    "phys_drivers": {"molar_ext_coeff_reduced": -4.9, "gravy_kyte_doolittle": 1.37},
    "phys_drivers_attr_share": {"molar_ext_coeff_reduced": 0.41, "gravy_kyte_doolittle": 0.18},
    "protein_domain_signature": "domain1:o--|domain2:-o-",
}
_DIV_ROWS = [
    {  # the same position recurs at two thresholds; the packet must dedupe it
        "accession": "ACC1",
        "threshold": t,
        "alignment_col": "109",
        "kind": "substitution",
        "consensus_aa": "Y",
        "target_aa": "F",
        "chain_residue": "113",
        "grantham": "21.6",
    }
    for t in ("0.9", "0.7")
] + [
    {
        "accession": "OTHER",
        "threshold": "0.9",
        "alignment_col": "12",
        "kind": "substitution",
        "consensus_aa": "A",
        "target_aa": "D",
        "chain_residue": "15",
        "grantham": "126",
    }
]


@pytest.fixture
def _packet_env(monkeypatch):
    sibling = dict(_PACKET_ROW, accession="ACC2", organism="Aspergillus wentii", physchem_z=13.59)
    monkeypatch.setattr(
        server,
        "_load_data",
        lambda: {"triage": [_PACKET_ROW, sibling], "metadata": {"run_id": "testrun"}},
    )
    monkeypatch.setattr(server, "_read_csv_rows", lambda uri: _DIV_ROWS)
    # No network in tests: UniProt identity is stubbed, and its absence must not
    # break the packet (these proteomes are largely unreviewed).
    monkeypatch.setattr(
        server,
        "_uniprot_family_codes",
        lambda acc: {
            "protein_name": "Glycogen synthase kinase-3",
            "codes": ["IPR050591", "PF00069"],
            "genes": [],
            "known_function": None,
        },
    )


def test_packet_assembles_every_axis_the_grader_needs(_packet_env):
    p = server.build_literature_packet("OG1", "domain2", "ACC1")
    assert p["taxon"] == {
        "organism": "Aspergillus taichungensis",
        "genus": "Aspergillus",
        "species": "Aspergillus taichungensis",
    }
    assert "IPR050591" in p["family"]["codes"]
    assert p["region"]["start"] == 27 and p["region"]["end"] == 115
    assert p["finding"]["signature"] == "physchem_only"
    # drivers map to coarse classes a paper would actually use as words
    assert set(p["finding"]["property_classes"]) == {"aromatic content", "hydrophobicity"}


def test_packet_dedupes_residues_and_keeps_only_the_focal_member(_packet_env):
    p = server.build_literature_packet("OG1", "domain2", "ACC1")
    assert [r["label"] for r in p["residues"]] == ["Y113F"]  # not twice, and not A15D
    assert p["residues"][0]["grantham"] == 21.6
    assert p["residues"][0]["conservative"] is True


def test_packet_reports_recurrence_across_species(_packet_env):
    p = server.build_literature_packet("OG1", "domain2", "ACC1")
    assert p["recurrence"]["n_members"] == 2
    assert p["recurrence"]["n_species"] == 2
    assert p["recurrence"]["members"][0]["accession"] == "ACC2"  # ranked by z


def test_packet_surfaces_missing_function_rather_than_hiding_it(_packet_env):
    """An unreviewed family with no FUNCTION comment is a fact a brief needs."""
    assert (
        server.build_literature_packet("OG1", "domain2", "ACC1")["family"]["known_function"] is None
    )


def test_queries_derive_from_the_packet_and_are_tagged(_packet_env):
    qs = server.build_literature_packet("OG1", "domain2", "ACC1")["suggested_queries"]
    targets = {q["targets"] for q in qs}
    assert {"family", "family+genus", "family+species", "residue"} <= targets
    assert any("Y113F" in q["query"] for q in qs)
    assert len({q["query"].lower() for q in qs}) == len(qs)  # deduped


def test_packet_hash_is_stable_but_finding_sensitive(_packet_env, monkeypatch):
    a = server.build_literature_packet("OG1", "domain2", "ACC1")["packet_hash"]
    b = server.build_literature_packet("OG1", "domain2", "ACC1")["packet_hash"]
    assert a == b, "same finding must hash the same, or the cache never hits"

    # A pipeline re-run that only shifts z decimals must NOT invalidate curated
    # literature: the hash covers which drivers moved, not their magnitudes.
    jittered = dict(_PACKET_ROW, physchem_z=13.07)
    monkeypatch.setattr(
        server, "_load_data", lambda: {"triage": [jittered], "metadata": {"run_id": "other_run"}}
    )
    assert server.build_literature_packet("OG1", "domain2", "ACC1")["packet_hash"] == a

    # A genuinely different residue set MUST invalidate it.
    monkeypatch.setattr(server, "_read_csv_rows", lambda uri: [])
    assert server.build_literature_packet("OG1", "domain2", "ACC1")["packet_hash"] != a


def test_packet_errors_clearly_when_the_candidate_is_not_in_the_run(_packet_env):
    out = server.build_literature_packet("OG1", "domain2", "NOPE")
    assert "error" in out and "not in the loaded run" in out["error"]


# --------------------------------------------------------------------------- #
# Stage 2/3 — grade_paper + the normalized v2 sidecar.
# --------------------------------------------------------------------------- #
_ABSTRACT = (
    "IA disease is mainly due to Aspergillus fumigatus. The role of glycogen synthase "
    "kinase-3 homologue, GskA, in A. fumigatus infection is established (see e.g. Smith "
    "et al. 2010). Docking studies located the binding site. Three inhibitors worked."
)


def test_sentence_split_survives_abbreviated_binomials():
    """The snippets ARE the audit trail, so a split after 'A.' would truncate the
    evidence for a grade mid-clause."""
    sents = server._sentences(_ABSTRACT)
    assert any("A. fumigatus infection is established" in s for s in sents)
    assert any("e.g. Smith et al. 2010" in s for s in sents)
    assert len(sents) == 4


def test_grade_paper_proposes_mechanical_matches_with_snippets(_packet_env):
    h = server.build_literature_packet("OG1", "domain2", "ACC1")["packet_hash"]
    r = server.grade_paper(h, _ABSTRACT, "OG1", "domain2", "ACC1")
    assert set(r["proposed"]) == {"family", "genus"}  # species is taichungensis, not fumigatus
    assert "glycogen synthase" in r["snippets"]["family"].lower()
    assert r["provisional_grade"] == 3
    # judgement is never proposed mechanically
    assert r["judgement_needed"] == ["region", "property_class"]
    assert not r["residue_hits"]
    assert "numbering may differ" in r["residue_note"].lower()


@pytest.mark.parametrize(
    "notation",
    [
        "the Y113F mutant",
        "Y113 is conserved",
        "Tyr113 forms",
        "Tyr-113 contacts",
        "tyrosine 113 was",
    ],
)
def test_grade_paper_matches_the_notations_papers_actually_use(_packet_env, notation):
    h = server.build_literature_packet("OG1", "domain2", "ACC1")["packet_hash"]
    r = server.grade_paper(h, f"In the kinase, {notation} something.", "OG1", "domain2", "ACC1")
    assert "residue" in r["proposed"]
    assert r["provisional_grade"] == 5


def test_grade_paper_refuses_a_stale_packet_hash(_packet_env):
    r = server.grade_paper("deadbeefdeadbeef", _ABSTRACT, "OG1", "domain2", "ACC1")
    assert "error" in r and "packet_hash mismatch" in r["error"]


@pytest.fixture
def _sidecar(tmp_path, monkeypatch):
    path = tmp_path / "literature.json"
    monkeypatch.setenv("OUTLIER_LITERATURE_PATH", str(path))
    monkeypatch.setattr(server, "_current_run_id", lambda: "testrun")
    server._FILE_CACHE.clear()
    return path


_PAPER = {
    "cite": "Sebastián-Pérez V, et al. Eur J Med Chem. 2016;116:281-289.",
    "doi": "10.1016/j.ejmech.2016.03.035",
    "pmid": "27131621",
}


def _assessment(**over):
    base = {
        "paper": "10.1016/j.ejmech.2016.03.035",
        "packet_hash": "hash_a",
        "og": "OG1",
        "accession": "ACC1",
        "matched_on": ["family", "genus", "region"],
        "specificity": 4,
        "evidence": "Docking studies located the binding site.",
        "evidence_source": "abstract",
        "concordance": "SUPPORTS",
        "claim_scope": "finding",
        "claim_assessed": "GskA is a viable antifungal target",
    }
    base.update(over)
    return base


def test_save_then_get_round_trips_with_the_paper_joined_in(_sidecar):
    out = server.save_literature([_PAPER], [_assessment()])
    assert out["saved_papers"] == 1 and out["saved_assessments"] == 1
    got = server.get_literature(og="OG1", packet_hash="hash_a")
    assert got["n"] == 1
    ref = got["references"][0]
    assert ref["cite"].startswith("Sebastián-Pérez")  # joined from the papers table
    assert ref["specificity"] == 4 and ref["concordance"] == "SUPPORTS"
    assert ref["stale"] is False


def test_one_paper_two_findings_stores_the_citation_once(_sidecar):
    server.save_literature(
        [_PAPER],
        [
            _assessment(),
            _assessment(
                packet_hash="hash_b",
                accession="ACC2",
                matched_on=["family", "genus"],
                specificity=3,
                evidence="",
            ),
        ],
    )
    lib = json.loads(_sidecar.read_text())
    assert len(lib["papers"]) == 1, "the citation must not be duplicated per finding"
    assert len(lib["assessments"]) == 2
    assert {a["specificity"] for a in lib["assessments"]} == {3, 4}


def test_assessment_against_another_version_of_the_finding_is_flagged_stale(_sidecar):
    server.save_literature([_PAPER], [_assessment(packet_hash="old_hash")])
    got = server.get_literature(og="OG1", packet_hash="hash_a")
    assert got["references"][0]["stale"] is True
    assert got["n_stale"] == 1
    # ... and a stale verdict must not prop up the novelty statement
    assert "no retrieved paper is specific enough" in got["novelty"].lower()


def test_invalid_batch_is_rejected_whole_with_reasons(_sidecar):
    out = server.save_literature([_PAPER], [_assessment(specificity=5)])  # hand-tuned grade
    assert out["saved"] == 0
    assert any("grades are derived" in p for p in out["problems"])
    assert not _sidecar.exists(), "a rejected batch must not half-write the library"


def test_assessment_referencing_an_unknown_paper_is_rejected(_sidecar):
    out = server.save_literature([], [_assessment(paper="10.9999/nope")])
    assert out["saved"] == 0
    assert any("unknown paper" in p for p in out["problems"])


def test_replace_packet_drops_only_that_findings_assessments(_sidecar):
    other = {"cite": "Wiese J, et al. Mar Drugs. 2016.", "doi": "10.3390/md14110200"}
    server.save_literature(
        [_PAPER, other],
        [
            _assessment(),
            _assessment(
                paper="10.3390/md14110200",
                packet_hash="hash_b",
                matched_on=["family", "genus"],
                specificity=3,
                evidence="",
            ),
        ],
    )
    server.save_literature(
        [_PAPER], [_assessment(evidence="re-read the docking section")], replace_packet="hash_a"
    )
    lib = json.loads(_sidecar.read_text())
    assert len(lib["assessments"]) == 2  # hash_a replaced, hash_b untouched
    a = next(x for x in lib["assessments"] if x["packet_hash"] == "hash_a")
    assert a["evidence"] == "re-read the docking section"


def test_record_search_makes_a_negative_result_auditable(_sidecar):
    server.record_search("hash_a", "pubmed", "GSK-3 AND Aspergillus AND Y113F", 0, 0)
    got = server.get_literature(packet_hash="hash_a")
    assert got["searched"] and got["searched"][0]["query"].endswith("Y113F")
    assert got["searched"][0]["date"]  # stamped server-side, not by the caller
    assert "pubmed" in got["novelty"]


def test_v1_sidecar_is_refused_rather_than_silently_ignored(_sidecar):
    _sidecar.write_text(json.dumps([{"stance": "SUPPORTED", "cite": "Old et al.", "og": "OG1"}]))
    server._FILE_CACHE.clear()
    got = server.get_literature(og="OG1")
    assert got["n"] == 0 and "legacy v1 entries" in got["note"]
    out = server.save_literature([_PAPER], [_assessment()])
    assert out["saved"] == 0 and "v1" in out["error"]


def test_corrupt_sidecar_is_never_overwritten(_sidecar):
    _sidecar.write_text("{not json")
    server._FILE_CACHE.clear()
    out = server.save_literature([_PAPER], [_assessment()])
    assert out["saved"] == 0 and "refusing to overwrite" in out["error"]
    assert _sidecar.read_text() == "{not json"


# --------------------------------------------------------------------------- #
# Family matching in prose. Found by running the pass COLD on a Pus1 candidate:
# every paper graded 1 because the matcher looked for the rigid full name
# "tRNA pseudouridine synthase 1" while the literature writes
# "tRNA:pseudouridine synthase" and "yeast pseudouridine synthase 1".
# --------------------------------------------------------------------------- #
def _fam(name, codes=(), gene=None):
    return {"protein_name": name, "codes": list(codes), "gene": gene}


@pytest.mark.parametrize(
    "text",
    [
        "the yeast gene PUS1 codes for a tRNA:pseudouridine synthase",  # punctuation
        "yeast pseudouridine synthase 1 catalyzes formation",  # different qualifier
        "Pus10 is a pseudouridine synthase found in archaea",  # generic family mention
        "tRNA pseudouridine synthase 1 was purified",  # the literal name
    ],
)
def test_family_matches_how_papers_actually_write_the_name(text):
    pats = server._family_patterns(_fam("tRNA pseudouridine synthase 1"))
    assert any(re.search(p, text, re.I) for p in pats), text


def test_generic_class_phrases_are_never_emitted():
    """ "synthase 1" would match ATP synthase; "kinase 3" most of signalling."""
    for name in ("tRNA pseudouridine synthase 1", "Glycogen synthase kinase-3"):
        pats = server._family_patterns(_fam(name))
        for junk in ("ATP synthase 1 is a rotary motor", "cyclin-dependent kinase 3 binds"):
            assert not any(re.search(p, junk, re.I) for p in pats), (name, junk)


def test_a_name_with_no_family_identity_yields_no_patterns():
    """ "Protein kinase domain-containing protein" identifies nothing. Better to
    match on no fields than to match on 'kinase'."""
    assert server._family_patterns(_fam("Protein kinase domain-containing protein")) == []


def test_codes_and_gene_still_participate():
    pats = server._family_patterns(_fam("Whatever protein", codes=["IPR006145"], gene="pus1"))
    assert any(re.search(p, "annotated as IPR006145 in InterPro") for p in pats)
    assert any(re.search(p, "the pus1 deletion strain", re.I) for p in pats)


# --------------------------------------------------------------------------- #
# Residue query ranking. Found cold: a Pus1 candidate whose top driver was
# cys_fraction generated queries for the first four rows in table order and never
# for C481A/C483A -- Grantham 195, cysteine, and the very thing the driver reports.
# --------------------------------------------------------------------------- #
def _res(label, cons, num, tgt, grantham):
    return {
        "label": label,
        "consensus_aa": cons,
        "target_aa": tgt,
        "chain_residue": num,
        "alignment_col": num,
        "grantham": grantham,
        "conservative": grantham < 60,
    }


def test_residues_are_ranked_by_the_driver_that_moved_then_severity():
    packet = {
        "finding": {"property_classes": ["disulfides", "charge"]},
        "residues": [
            _res("M474L", "M", 474, "L", 14.3),  # hydrophobicity: no driver match
            _res("A385Q", "A", 385, "Q", 90.8),  # hydrophobicity: no match, but severe
            _res("C481A", "C", 481, "A", 195.0),  # disulfides: matches a driver
            _res("D409S", "D", 409, "S", 65.5),  # charge: matches a driver
            _res("C483A", "C", 483, "A", 195.0),  # disulfides: matches
        ],
    }
    ranked = [r["label"] for r in server._rank_residues(packet)]
    assert ranked[:3] == ["C481A", "C483A", "D409S"], ranked
    assert ranked[-1] == "M474L", "least severe non-driver residue must sink"


def test_ranking_falls_back_to_severity_when_no_driver_matches():
    packet = {
        "finding": {"property_classes": ["flexibility"]},
        "residues": [_res("I446L", "I", 446, "L", 4.9), _res("A385Q", "A", 385, "Q", 90.8)],
    }
    assert [r["label"] for r in server._rank_residues(packet)] == ["A385Q", "I446L"]


# --------------------------------------------------------------------------- #
# Gene symbols and the sibling-name fallback.
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("text", ["the GSK-3 inhibitor", "GSK3 activity", "gsk3 deletion strain"])
def test_gene_like_tokens_match_the_way_papers_punctuate_them(text):
    """`gsk3` is 4 chars so it fails a length test, yet it is how the literature
    refers to this protein -- and it is written GSK-3, GSK3 and gsk3."""
    pats = server._family_patterns(_fam("Protein kinase gsk3"))
    assert any(re.search(p, text, re.I) for p in pats), text


def test_sibling_name_is_borrowed_when_the_focal_annotation_is_generic():
    """The family is shared by construction, so a sibling's real name is a
    legitimate search term -- provided the packet says where it came from."""
    rows = (
        [{"og": "OG1", "protein_name": "Protein kinase domain-containing protein"}] * 26
        + [{"og": "OG1", "protein_name": "Regulator of ime2"}] * 14  # real but obscure synonym
        + [{"og": "OG1", "protein_name": "Glycogen synthase kinase"}] * 4
        + [{"og": "OG1", "protein_name": "Glycogen synthase kinase-3"}] * 6
        + [{"og": "OG1", "protein_name": "Putative glycogen synthase kinase"}] * 8
        + [{"og": "OG1", "protein_name": "Contig An15c0020, genomic contig (EC 2.7.1.-)"}] * 2
    )
    name, source = server._best_family_name("Protein kinase domain-containing protein", rows, "OG1")
    # Not the modal usable name (Regulator of ime2, 14) but the canonical form of the
    # best-backed cluster: the glycogen-synthase-kinase variants total 18.
    assert name == "Glycogen synthase kinase"
    assert "sibling annotation" in source and "counting name variants" in source


def test_annotation_junk_never_wins_the_fallback():
    """`Contig …` and `DNA, SC111` produce patterns but have no cluster partners,
    so cluster scoring suppresses them without a hand-maintained blocklist."""
    rows = (
        [{"og": "OG1", "protein_name": "Contig An15c0020, genomic contig (EC 2.7.1.-)"}] * 3
        + [{"og": "OG1", "protein_name": "DNA, SC111"}] * 3
        + [{"og": "OG1", "protein_name": "Glycogen synthase kinase"}] * 2
        + [{"og": "OG1", "protein_name": "Glycogen synthase kinase-3"}] * 2
    )
    name, _ = server._best_family_name("Kinase-like domain-containing protein", rows, "OG1")
    assert name == "Glycogen synthase kinase"


def test_a_good_focal_name_is_never_overridden():
    rows = [{"og": "OG1", "protein_name": "Glycogen synthase kinase"}] * 50
    name, source = server._best_family_name("tRNA pseudouridine synthase 1", rows, "OG1")
    assert name == "tRNA pseudouridine synthase 1" and source == "focal accession"


def test_fallback_reports_honestly_when_nothing_is_searchable():
    rows = [{"og": "OG1", "protein_name": "Kinase-like domain-containing protein"}] * 9
    name, source = server._best_family_name("Protein kinase domain-containing protein", rows, "OG1")
    assert name == "Protein kinase domain-containing protein"
    assert "no searchable name" in source


def test_residue_classes_use_the_shared_vocabulary():
    """The residue->class map and asp-core's driver->class partition must speak one
    vocabulary: `_rank_residues` intersects them, so a typo on either side would
    silently stop a driver from ever promoting its own residues."""
    from asp_core.features import PROPERTY_CLASSES

    used = {c for classes in server._AA_CLASSES.values() for c in classes}
    unknown = used - set(PROPERTY_CLASSES)
    assert not unknown, f"residue classes absent from asp_core.features: {sorted(unknown)}"


def test_stability_has_no_residue_proxy_and_that_is_deliberate():
    """No single residue is 'stability', so a stability-led finding must still rank
    (on severity) rather than silently returning nothing."""
    from asp_core.features import PROPERTY_CLASSES

    assert "stability" in PROPERTY_CLASSES
    used = {c for classes in server._AA_CLASSES.values() for c in classes}
    assert "stability" not in used
    packet = {
        "finding": {"property_classes": ["stability"]},
        "residues": [_res("I446L", "I", 446, "L", 4.9), _res("C481A", "C", 481, "A", 195.0)],
    }
    assert [r["label"] for r in server._rank_residues(packet)] == ["C481A", "I446L"]


def test_mixed_case_doi_is_accepted(_sidecar):
    """DOIs are case-insensitive by spec. Rejecting a batch because the assessment
    spelled its own paper's DOI in a different case is a confusing false negative."""
    paper = {"cite": "Juvvadi PR, et al. AAC. 2015.", "doi": "10.1128/aac.00263-15"}
    a = _assessment(paper="10.1128/AAC.00263-15")  # upper-case reference
    out = server.save_literature([paper], [a])
    assert out.get("saved_assessments") == 1, out
    got = server.get_literature(og="OG1", packet_hash="hash_a")
    assert got["references"][0]["cite"].startswith("Juvvadi")  # joined despite the case


def test_doi_url_prefix_is_stripped_on_both_sides(_sidecar):
    paper = {"cite": "X et al.", "doi": "https://doi.org/10.1/ABC"}
    out = server.save_literature([paper], [_assessment(paper="10.1/abc")])
    assert out.get("saved_assessments") == 1, out


def test_copy_sources_survive_csv_and_detail_without_shared_span(tmp_path, monkeypatch):
    import csv

    row = {
        "og": "OG1",
        "domain": "domain1",
        "accession": "ACC1",
        "physchem_source_domain": "domain1_copy2",
        "physchem_rescaled_source_domain": "domain1_copy2",
        "physchem_source_protein_id": "ACC1|domain1_copy2|101-150",
        "physchem_rescaled_source_protein_id": "ACC1|domain1_copy2|101-150",
        "physchem_domain_start": "101",
        "physchem_domain_end": "150",
        "structural_source_domain": "domain1_copy1",
        "structural_rescaled_source_domain": "domain1_copy2",
        "structural_domain_start": "10",
        "structural_domain_end": "59",
        "aromaticity_z": "4.5",
    }
    path = tmp_path / "outlier_summary.csv"
    with path.open("w") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(row))
        writer.writeheader()
        writer.writerow(row)
    data = server._load_from_csv(str(path))
    monkeypatch.setattr(server, "_load_data", lambda: data)
    requested = []
    monkeypatch.setattr(server, "_fetch_structure_confidence", lambda *args: requested.append(args))
    detail = server.get_domain_detail("ACC1", "OG1", "domain1")
    assert detail["domain_span"] == {"start": None, "end": None}
    assert detail["physchem_source_protein_id"] == row["physchem_source_protein_id"]
    assert (
        detail["physchem_rescaled_source_protein_id"] == row["physchem_rescaled_source_protein_id"]
    )
    assert detail["physchem_domain_start"] == 101
    assert detail["structural_domain_end"] == 59
    assert detail["structural_source_domain"] == "domain1_copy1"
    assert detail["structural_rescaled_source_domain"] == "domain1_copy2"
    assert detail["patristic_source_domain"] is None
    assert detail["phys_drivers"]["aromaticity"]["z"] == 4.5
    assert requested == [("ACC1", "OG1", "domain1_copy1")]
    compact = server._compact(data["triage"][0])
    assert compact["domain_start"] is None
    assert compact["physchem_source_domain"] == "domain1_copy2"


@pytest.mark.parametrize("kind", ["HTML", "JSON"])
@pytest.mark.parametrize("embedded", ["OLD", None, "NEW"])
def test_explicit_run_checks_all_local_formats(monkeypatch, tmp_path, kind, embedded):
    data = {"metadata": {"run_id": embedded}, "triage": []}
    path = tmp_path / ("index.html" if kind == "HTML" else "data.json")
    body = json.dumps(data)
    path.write_text(f'<script id="gallery-data">{body}</script>' if kind == "HTML" else body)
    monkeypatch.setenv("OUTLIER_RUN_ID", "NEW")
    monkeypatch.setenv(f"OUTLIER_{kind}_PATH", str(path))
    monkeypatch.setattr(server, "_fetch_tier1_for_run", lambda run: None)
    if embedded == "NEW":
        assert server._load_data()["metadata"]["run_id"] == "NEW"
    else:
        with pytest.raises(FileNotFoundError):
            server._load_data()


@pytest.mark.parametrize("missing", [None, float("nan"), float("inf")])
def test_novelty_requires_scored_comparisons(monkeypatch, missing):
    row = dict(_PACKET_ROW, structural_z=missing, n_mod=1, n_mod_fdr=1)
    monkeypatch.setattr(server, "_load_data", lambda: {"triage": [row]})
    assert server.list_functional_novelty_candidates()["total_matched"] == 0
    assert "Incomplete" in server._interpretation(row)
    row["structural_z"] = 0.1
    assert server.list_functional_novelty_candidates()["total_matched"] == 1
    assert "does not establish conservation" in server._interpretation(row)


@pytest.mark.parametrize(
    "kind,field,floor,requested",
    [
        ("divergent", "conservation_min", 0.7, 0.6),
        ("struct_divergent", "min_deviation", 2.0, 1.0),
    ],
)
def test_empty_scoping_tables_enforce_generation_bounds(
    monkeypatch, _triage_loaded, kind, field, floor, requested
):
    metadata = [{field: floor}]
    monkeypatch.setattr(
        server, "_read_csv_rows", lambda uri: metadata if uri.endswith(".meta.csv") else []
    )

    def query(value):
        if kind == "divergent":
            return server._fetch_precomputed_divergence("OG1", "domain2", "ACC1", value)
        return server._fetch_precomputed_struct_divergence("OG1", "domain2", "ACC1", value, 60)

    with pytest.raises(ValueError, match="precomputed floor"):
        query(requested)
    assert query(floor)["positions"] == []
    metadata.clear()
    with pytest.raises(ValueError, match="generation bounds"):
        query(floor)


def test_packet_hash_tracks_direction_and_signature(_packet_env):
    import copy

    packet = server.build_literature_packet("OG1", "domain2", "ACC1")
    original = server._packet_hash(packet)
    reverse = copy.deepcopy(packet)
    reverse["finding"]["drivers"][0]["direction"] = "higher"
    assert server._packet_hash(reverse) != original
    changed = copy.deepcopy(packet)
    changed["finding"]["signature"] = "all_three"
    assert server._packet_hash(changed) != original
    packet["finding"]["drivers"][0]["z"] -= 0.001
    assert server._packet_hash(packet) == original


@pytest.mark.parametrize("kind", ["json", "csv", "html"])
def test_legacy_probability_fields_do_not_drive_loaded_queries(tmp_path, monkeypatch, kind):
    import csv

    from asp_core.selection import is_probability_field

    row = dict(
        _PACKET_ROW,
        physchem_q=1.0,
        is_physchem_outlier_fdr=False,
        structural_q=0.0,
        is_structural_outlier_fdr=True,
        n_mod=3,
        n_mod_fdr=3,
        signature="all_three",
    )
    source = tmp_path / f"legacy.{kind}"
    if kind == "csv":
        with source.open("w") as f:
            writer = csv.DictWriter(f, fieldnames=list(row))
            writer.writeheader()
            writer.writerow(row)
        loader = server._load_from_csv
    else:
        payload = json.dumps({"triage": [row]})
        source.write_text(
            payload
            if kind == "json"
            else f'<script id="gallery-data" type="application/json">{payload}</script>'
        )
        loader = server._read_json if kind == "json" else server._read_html
    data = server._load_cached(str(source), loader)
    loaded = data["triage"][0]
    assert loaded["signature"] == "physchem_only"
    assert loaded["n_mod"] == 1
    assert not any(is_probability_field(k) for k in loaded)
    monkeypatch.setattr(server, "_load_data", lambda: data)
    assert server.query_outlier_domains(signature="physchem_only")["total_matched"] == 1
    assert server.get_outlier_summary()["signature_counts"] == {"physchem_only": 1}


def test_rescaled_query_and_detail_use_selected_scores_and_copy(monkeypatch):
    row = dict(
        _PACKET_ROW,
        score_basis="z_rescaled",
        sort_by="z_rescaled",
        structural_z_rescaled=5,
        is_structural_outlier_rescaled=True,
        structural_source_domain="domain2_copy1",
        structural_rescaled_source_domain="domain2_copy2",
    )
    monkeypatch.setattr(server, "_load_data", lambda: {"triage": [row]})
    monkeypatch.setattr(server, "_fetch_structure_confidence", lambda acc, og, domain: domain)
    assert server.query_outlier_domains(min_max_z=6)["total_matched"] == 0
    compact = server.query_outlier_domains(signature="structural_only")["domains"][0]
    assert compact["n_mod"] == 1
    detail = server.get_domain_detail(row["accession"])
    assert detail["axes"]["structural"]["z"] == 5
    assert detail["axes"]["physchem"]["z"] is None
    assert detail["structure_confidence"] == "domain2_copy2"
    assert "Incomplete" in detail["interpretation"]


def test_scoping_preserves_copy_and_rejects_ambiguous_custom_template(monkeypatch):
    monkeypatch.delenv("OUTLIER_DOMAIN_SCOPING_URI_TEMPLATE", raising=False)
    run = server.RunContext.from_value(_CUSTOM_ROOT)
    uri = server._domain_scoping_uri("divergent", "OG1", "domain1_copy2", run)
    assert uri.startswith(_CUSTOM_ROOT + "/")
    assert uri.endswith("domain_scoping/OG1_domain1_copy2_divergent.csv")
    monkeypatch.setenv("OUTLIER_DOMAIN_SCOPING_URI_TEMPLATE", "s3://b/{og}_domain{n}_{kind}.csv")
    with pytest.raises(ValueError, match="must use"):
        server._domain_scoping_uri("divergent", "OG1", "domain1_copy2", run)
    monkeypatch.setenv("OUTLIER_DOMAIN_SCOPING_URI_TEMPLATE", "s3://b/{og}_{label}_{kind}.csv")
    assert server._domain_scoping_uri("divergent", "OG1", "domain1_copy2", run) == (
        "s3://b/OG1_domain1_copy2_divergent.csv"
    )


def test_summary_exposes_loaded_run_without_human_mapping(monkeypatch):
    monkeypatch.setattr(
        server, "_load_data", lambda: {"metadata": {"run_id": "full-cohort"}, "triage": []}
    )
    result = server.get_outlier_summary()
    assert result["run_context"]["run_id"] == "full-cohort"
    assert result["property_schema_version"] == 1
    assert result["n_with_human_ortholog_map"] == 0


def test_cohort_tools_do_not_load_current_run_or_contact_s3(monkeypatch, tmp_path):
    from pathlib import Path

    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[1] / "asp-core/tests"))
    from asp_core.cohort import create
    from test_cohort import dataset

    d = dataset("domain1_copy2", 3)
    ref = {
        **{k: d[k] for k in ("run", "og", "domain")},
        "protein_id": d["records"][0]["protein_id"],
    }
    path = tmp_path / "saved.json"
    path.write_text(json.dumps(create([d], [ref])))
    monkeypatch.setattr(server, "_load_data", lambda: pytest.fail("no triage run required"))
    monkeypatch.setattr(boto3, "client", lambda *a: pytest.fail("offline evidence"))
    assert server.get_validation_cohort(str(path))["n_selected"] == 1
    page = server.list_validation_members(str(path), d["run"], d["og"], d["domain"], limit=1)
    assert page["members"][0]["selected"]
    packet = server.get_validation_candidate(str(path), d["run"], d["og"], d["domain"], "P1")
    assert packet["domain_span"] == [3, 4]
    assert packet["provenance"]["fingerprint"] == "b" * 64


def test_orthogroups_cache_follows_source_uri(monkeypatch):
    objects = {"a/Orthogroups.txt": b"first", "b/Orthogroups.txt": b"second"}
    monkeypatch.setattr(boto3, "client", _fake_downloader(objects))
    from pathlib import Path

    monkeypatch.setenv("OUTLIER_ORTHOGROUPS_URI", "s3://bucket/a/Orthogroups.txt")
    run = server.RunContext.from_value(_CUSTOM_ROOT)
    assert Path(server._ensure_orthogroups_local(run)).read_text() == "first"
    monkeypatch.setenv("OUTLIER_ORTHOGROUPS_URI", "s3://bucket/b/Orthogroups.txt")
    assert Path(server._ensure_orthogroups_local(run)).read_text() == "second"


def test_custom_membership_lookup_requires_matching_noveltree_data(monkeypatch, tmp_path):
    data = {
        "metadata": {"run_id": "runA", "run_root": _CUSTOM_ROOT},
        "triage": [{"og": "OG0001778", "accession": "ACC1"}],
    }
    monkeypatch.setattr(server, "_load_data", lambda: data)
    monkeypatch.setattr(
        server,
        "_uniprot_search_accessions",
        lambda *args: ("test", {"SEED": {"accession": "SEED"}}),
    )
    monkeypatch.setattr(
        server, "_artifact_path", lambda uri: pytest.fail(f"unexpected read: {uri}")
    )
    missing = server.find_orthogroups_by_function("hydrolase")
    assert missing["orthogroups"] == []
    assert "OUTLIER_ORTHOGROUPS_URI" in missing["note"]

    path = tmp_path / "Orthogroups.txt"
    monkeypatch.setenv("OUTLIER_ORTHOGROUPS_URI", str(path))
    path.write_text("OG0001778: sp|SEED|one sp|ACC1|two\nOG0001779: sp|SEED|another\n")
    matched = server.find_orthogroups_by_function("hydrolase")["orthogroups"]
    assert [(row["og"], row["is_in_run"]) for row in matched] == [
        ("OG0001778", True),
        ("OG0001779", False),
    ]

    path.write_text("OG0001778: sp|SEED|one sp|DIFFERENT|two\n")
    with pytest.raises(ValueError, match="membership for OG0001778 disagrees"):
        server.find_orthogroups_by_function("hydrolase")


def test_implicit_cwd_summary_does_not_override_remote_run(monkeypatch, tmp_path):
    _write_local_run(tmp_path, "runA")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("OUTLIER_RUN_ID", "runA")
    key = _s3_key_for("runA", server.layout.outlier_summary_key())
    monkeypatch.setattr(boto3, "client", _fake_downloader({key: _CSV_HEADER.encode()}))
    assert server._load_data()["triage"] == []
