"""Acquisition completion must describe an unrestricted, finished proteome."""

import asyncio
from dataclasses import replace
from unittest.mock import AsyncMock

import boto3
import pandas as pd
import pytest
from aspergillus_bioutility.steps.acquire import acquire_structures as acq


@pytest.fixture
def cfg(tmp_path):
    return acq.AcquireConfig(
        s3_bucket="unused",
        structures_prefix="structures/",
        sequences_prefix="sequences/",
        present_genes_dir=tmp_path / "present",
        work_dir=tmp_path / "work",
        concurrency=1,
        overrides={},
        non_uniprot={},
    )


def _members(n):
    return pd.DataFrame(
        [
            {"accession": f"P{i}", "found": True, "size_bytes": 6000, "etag": f"rev{i}"}
            for i in range(n)
        ]
    )


def test_smoke_run_does_not_complete_or_replace_full_proteome(cfg, monkeypatch):
    download = AsyncMock(side_effect=[_members(5), _members(8)])
    sequences = AsyncMock(return_value=None)
    monkeypatch.setattr(acq, "download_proteome", download)
    monkeypatch.setattr(acq, "fetch_sequences_to_s3", sequences)
    monkeypatch.setattr(
        acq, "_s3_pdb_revisions", lambda *args: ({f"P{i}": f"rev{i}" for i in range(8)}, [])
    )

    asyncio.run(acq.process_proteome(cfg, "UP1", limit=5))
    assert not (cfg.present_genes_dir / "UP1_present_genes.txt").exists()
    assert not (cfg.present_genes_dir / "UP1_missing_genes.txt").exists()
    sequences.assert_not_awaited()

    full = asyncio.run(acq.process_proteome(cfg, "UP1"))
    assert not full["skipped"]
    assert full["present"] == 8
    assert [c.kwargs["limit"] for c in download.await_args_list] == [5, None]
    assert (cfg.present_genes_dir / "UP1_present_genes.txt").read_text().split() == [
        f"P{i}" for i in range(8)
    ]
    assert asyncio.run(acq.process_proteome(cfg, "UP1"))["skipped"]
    assert download.await_count == 2

    # Even a forced smoke run cannot replace an existing full inventory.
    download.side_effect = None
    download.return_value = _members(5)
    asyncio.run(acq.process_proteome(cfg, "UP1", limit=5, force=True))
    assert len((cfg.present_genes_dir / "UP1_present_genes.txt").read_text().split()) == 8
    assert sequences.await_count == 1


def test_sequence_upload_failure_leaves_proteome_retryable(cfg, monkeypatch):
    download = AsyncMock(return_value=_members(2))
    sequences = AsyncMock(side_effect=RuntimeError("S3 unavailable"))
    monkeypatch.setattr(acq, "download_proteome", download)
    monkeypatch.setattr(acq, "fetch_sequences_to_s3", sequences)
    with pytest.raises(RuntimeError, match="S3 unavailable"):
        asyncio.run(acq.process_proteome(cfg, "UP1"))
    assert not (cfg.present_genes_dir / "UP1_present_genes.txt").exists()
    assert not (cfg.present_genes_dir / "UP1_missing_genes.txt").exists()

    sequences.side_effect = None
    sequences.return_value = None
    assert not asyncio.run(acq.process_proteome(cfg, "UP1"))["skipped"]
    assert download.await_count == 2


@pytest.mark.parametrize(
    "error", ["timeout_after_retries", "http_503", "S3 upload failed", "invalid_pdb: empty"]
)
def test_transfer_errors_remain_retryable(cfg, monkeypatch, error):
    failed = pd.DataFrame([{"accession": "P1", "found": False, "size_bytes": 0, "error": error}])
    download = AsyncMock(side_effect=[failed, _members(1)])
    monkeypatch.setattr(acq, "download_proteome", download)
    monkeypatch.setattr(acq, "fetch_sequences_to_s3", AsyncMock(return_value=None))
    with pytest.raises(RuntimeError, match="unresolved structure transfers"):
        asyncio.run(acq.process_proteome(cfg, "UP1"))
    assert not (cfg.present_genes_dir / "UP1_missing_genes.txt").exists()
    assert error in (cfg.present_genes_dir / "UP1_download_log.csv").read_text()
    assert not asyncio.run(acq.process_proteome(cfg, "UP1"))["skipped"]
    assert download.await_count == 2


def test_confirmed_absence_can_complete(cfg, monkeypatch):
    absent = pd.DataFrame(
        [{"accession": "P1", "found": False, "size_bytes": 0, "error": "not_in_afdb", "etag": None}]
    )
    monkeypatch.setattr(acq, "download_proteome", AsyncMock(return_value=absent))
    monkeypatch.setattr(acq, "fetch_sequences_to_s3", AsyncMock(return_value=None))
    assert asyncio.run(acq.process_proteome(cfg, "UP1"))["missing"] == 1
    assert (cfg.present_genes_dir / "UP1_missing_genes.txt").read_text().strip() == "P1"


def test_sequence_timeout_preserves_cache_and_retries(cfg, monkeypatch):
    from unittest.mock import Mock

    import httpx

    class Client:
        async def __aenter__(self):
            return self

        async def __aexit__(self, *args):
            return False

        get = AsyncMock(
            side_effect=[
                httpx.Response(
                    200,
                    text=">sp|P1|one\nAAAA\n",
                    request=httpx.Request("GET", "https://example.test"),
                ),
                httpx.TimeoutException("timeout"),
                httpx.Response(
                    200,
                    text=">sp|P2|two\nCCCC\n",
                    request=httpx.Request("GET", "https://example.test"),
                ),
            ]
        )

    client = Client()
    monkeypatch.setattr(acq.httpx, "AsyncClient", lambda **k: client)

    async def once(fn):
        return await fn()

    monkeypatch.setattr(acq, "with_retries", once)
    s3 = Mock()
    monkeypatch.setattr(acq.boto3, "client", lambda *a: s3)
    with pytest.raises(RuntimeError, match="unresolved sequence transfers"):
        asyncio.run(acq.fetch_sequences_to_s3(cfg, "UP1", ["P1", "P2"]))
    s3.upload_file.assert_not_called()
    path = asyncio.run(acq.fetch_sequences_to_s3(cfg, "UP1", ["P1", "P2"]))
    assert path.read_text().count(">") == 2
    assert client.get.await_count == 3
    s3.upload_file.assert_called_once()


def test_failed_forced_refresh_invalidates_old_completion(cfg, monkeypatch):
    cfg.present_genes_dir.mkdir(parents=True)
    for name in ("present", "missing"):
        (cfg.present_genes_dir / f"UP1_{name}_genes.txt").write_text("P1\n")
    monkeypatch.setattr(acq, "download_proteome", AsyncMock(side_effect=RuntimeError("failed")))
    with pytest.raises(RuntimeError, match="failed"):
        asyncio.run(acq.process_proteome(cfg, "UP1", force=True))
    assert not (cfg.present_genes_dir / "UP1_present_genes.txt").exists()
    assert not (cfg.present_genes_dir / "UP1_missing_genes.txt").exists()


@pytest.mark.parametrize(
    "destination", [{"s3_bucket": "new-bucket"}, {"structures_prefix": "new/"}]
)
def test_acquisition_state_does_not_follow_destination_changes(cfg, monkeypatch, destination):
    other = replace(cfg, **destination)
    checkpoint = acq._checkpoint_path(cfg, "UP1")
    checkpoint.parent.mkdir(parents=True)
    checkpoint.write_text("P0\n")
    assert acq._load_checkpoint(cfg, "UP1") == {"P0": ""}
    assert acq._load_checkpoint(other, "UP1") == {}

    download = AsyncMock(return_value=_members(1))
    monkeypatch.setattr(acq, "download_proteome", download)
    monkeypatch.setattr(acq, "fetch_sequences_to_s3", AsyncMock(return_value=None))
    monkeypatch.setattr(acq, "_s3_pdb_revisions", lambda *args: ({"P0": "rev0"}, []))
    asyncio.run(acq.process_proteome(cfg, "UP1"))
    assert asyncio.run(acq.process_proteome(cfg, "UP1"))["skipped"]
    assert not asyncio.run(acq.process_proteome(other, "UP1"))["skipped"]
    assert asyncio.run(acq.process_proteome(other, "UP1"))["skipped"]
    assert download.await_count == 2


def test_inventory_requires_provenance_and_matching_lists(cfg):
    present, missing, _ = acq._inventory_paths(cfg, "UP1")
    cfg.present_genes_dir.mkdir()
    present.write_text("P0\n")
    missing.write_text("")
    assert acq._completed_inventory(cfg, "UP1") is None
    acq._write_inventory(cfg, "UP1", ["P0"], [], pdb_etags={"P0": "rev0"})
    assert acq._completed_inventory(cfg, "UP1", verify_objects=False) == (1, 0)
    missing.write_text("P1\n")
    assert acq._completed_inventory(cfg, "UP1") is None


def test_completed_inventory_is_refreshed_when_the_proteome_table_changes(cfg, monkeypatch):
    cfg.proteome_tables_dir.mkdir(parents=True)
    table = cfg.proteome_tables_dir / "UP1.tsv"
    table.write_text("Entry\nP0\n")
    acq._write_inventory(cfg, "UP1", ["P0"], [], pdb_etags={"P0": "rev0"})
    monkeypatch.setattr(acq, "_s3_pdb_revisions", lambda *args: ({"P0": "rev0", "P1": "rev1"}, []))
    assert asyncio.run(acq.process_proteome(cfg, "UP1"))["skipped"]

    table.write_text("Entry\nP0\nP1\n")
    download = AsyncMock(return_value=_members(2))
    monkeypatch.setattr(acq, "download_proteome", download)
    monkeypatch.setattr(acq, "fetch_sequences_to_s3", AsyncMock(return_value=None))
    result = asyncio.run(acq.process_proteome(cfg, "UP1"))
    assert not result["skipped"]
    assert result["present"] == 2
    download.assert_awaited_once_with(cfg, "UP1", limit=None)
    assert asyncio.run(acq.process_proteome(cfg, "UP1"))["skipped"]


def test_legacy_inventory_adopted_only_after_matching_current_s3_destination(cfg, monkeypatch):
    present, missing, _ = acq._inventory_paths(cfg, "UP1")
    cfg.present_genes_dir.mkdir()
    present.write_text("P0\n")
    missing.write_text("P1\n")
    cfg.proteome_tables_dir.mkdir(parents=True)
    (cfg.proteome_tables_dir / "UP1.tsv").write_text("Entry\nP0\nP1\n")
    monkeypatch.setattr(acq.boto3, "client", lambda _: object())
    monkeypatch.setattr(
        acq,
        "_s3_pdb_revisions",
        lambda _, config, up_id: ({"P0": "rev0"} if config.s3_bucket == cfg.s3_bucket else {}, []),
    )
    monkeypatch.setattr(acq, "_s3_fasta", lambda *args: b">sp|P1|one\nAAAA\n")
    assert acq._adopt_legacy_inventory(replace(cfg, s3_bucket="other"), "UP1") is None
    assert acq._adopt_legacy_inventory(cfg, "UP1") == (1, 1)
    assert acq._completed_inventory(cfg, "UP1") == (1, 1)


@pytest.mark.parametrize("changed_object", ["deleted", "replaced"])
def test_repair_reuses_only_current_pdb_revisions(cfg, moto_endpoint, monkeypatch, changed_object):
    cfg = replace(cfg, s3_bucket="synthetic-acquisition")
    s3 = boto3.client("s3")
    s3.create_bucket(Bucket=cfg.s3_bucket)
    cfg.proteome_tables_dir.mkdir(parents=True)
    (cfg.proteome_tables_dir / "UP1.tsv").write_text("Entry\nP1\nP2\n")
    pdb1, pdb2 = ("structures/UP1/P1.pdb", "structures/UP1/P2.pdb")
    revisions = {
        acc: s3.put_object(Bucket=cfg.s3_bucket, Key=key, Body=b"original")["ETag"]
        for acc, key in zip(("P1", "P2"), (pdb1, pdb2), strict=True)
    }
    acq._write_inventory(cfg, "UP1", ["P1", "P2"], [], pdb_etags=revisions)
    with acq.AppendOnlyCheckpoint(acq._checkpoint_path(cfg, "UP1")) as checkpoint:
        for acc, etag in revisions.items():
            checkpoint.add(acc, etag)
    assert asyncio.run(acq.process_proteome(cfg, "UP1"))["skipped"]
    if changed_object == "deleted":
        s3.delete_object(Bucket=cfg.s3_bucket, Key=pdb2)
    else:
        s3.put_object(Bucket=cfg.s3_bucket, Key=pdb2, Body=b"replacement")
    s3.put_object(Bucket=cfg.s3_bucket, Key="structures/UP1/nested/P2.pdb", Body=b"original")

    async def upload(client, acc, sem, s3_client, bucket, prefix, loop, checkpoint):
        assert acc == "P2"
        etag = s3_client.put_object(Bucket=bucket, Key=f"{prefix}{acc}.pdb", Body=b"repaired")[
            "ETag"
        ]
        checkpoint.add(acc, etag)
        return {"accession": acc, "found": True, "size_bytes": 8, "etag": etag, "error": None}

    monkeypatch.setattr(acq, "fetch_and_upload_one", upload)
    assert not asyncio.run(acq.process_proteome(cfg, "UP1"))["skipped"]
    assert s3.get_object(Bucket=cfg.s3_bucket, Key=pdb2)["Body"].read() == b"repaired"
    assert asyncio.run(acq.process_proteome(cfg, "UP1"))["skipped"]


def test_inventory_detects_replaced_sequence_file(cfg, moto_endpoint):
    from hashlib import sha256

    cfg = replace(cfg, s3_bucket="synthetic-acquisition")
    s3 = boto3.client("s3")
    s3.create_bucket(Bucket=cfg.s3_bucket)
    fasta = b">sp|P1|one\nACD\n"
    key = "sequences/UP1.fasta"
    s3.put_object(Bucket=cfg.s3_bucket, Key=key, Body=fasta)
    acq._write_inventory(
        cfg, "UP1", [], ["P1"], pdb_etags={}, fasta_sha256=sha256(fasta).hexdigest()
    )
    assert acq._completed_inventory(cfg, "UP1") == (0, 1)
    s3.put_object(Bucket=cfg.s3_bucket, Key=key, Body=b">sp|P1|one\nCCC\n")
    assert acq._completed_inventory(cfg, "UP1") is None


def test_sequence_checkpoints_are_scoped_to_destination_and_missing_members(cfg):
    path = acq._sequence_checkpoint_path(cfg, "UP1", ["P2", "P1"])
    assert path == acq._sequence_checkpoint_path(cfg, "UP1", ["P1", "P2"])
    assert path != acq._sequence_checkpoint_path(cfg, "UP1", ["P1"])
    assert path != acq._sequence_checkpoint_path(
        replace(cfg, s3_bucket="other"), "UP1", ["P1", "P2"]
    )
