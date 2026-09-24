"""Acquisition completion must describe an unrestricted, finished proteome."""

import asyncio
from unittest.mock import AsyncMock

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
        [{"accession": f"P{i}", "found": True, "size_bytes": 6000} for i in range(n)]
    )


def test_smoke_run_does_not_complete_or_replace_full_proteome(cfg, monkeypatch):
    download = AsyncMock(side_effect=[_members(5), _members(8)])
    sequences = AsyncMock(return_value=None)
    monkeypatch.setattr(acq, "download_proteome", download)
    monkeypatch.setattr(acq, "fetch_sequences_to_s3", sequences)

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
