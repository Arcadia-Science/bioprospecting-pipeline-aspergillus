"""Artifact reads pin revisions, distinguish absence, and never reuse partial data."""

from __future__ import annotations
import hashlib
import io
from datetime import datetime

import pytest
from asp_core.artifacts import ArtifactStore, fetch


class Missing(Exception):
    response = {"Error": {"Code": "NoSuchKey"}}


class Client:
    def __init__(self):
        self.body = b"first revision"
        self.version = None
        self.requests = []
        self.failure = None
        self.truncate = False

    def head_object(self, **kwargs):
        if self.failure:
            raise self.failure
        if self.body is None:
            raise Missing()
        return dict(
            ETag=hashlib.sha256(self.body).hexdigest(),
            VersionId=self.version,
            ContentLength=len(self.body),
            LastModified=datetime(2026, 1, 1),
        )

    def get_object(self, **kwargs):
        self.requests.append(kwargs)
        response = self.head_object()
        assert kwargs.get("VersionId") == self.version
        if self.version is None:
            assert kwargs["IfMatch"] == response["ETag"]
        return {**response, "Body": io.BytesIO(self.body[:-1] if self.truncate else self.body)}


def test_reuse_checks_bytes_and_remote_revision(tmp_path):
    client = Client()
    store = ArtifactStore(client, tmp_path)
    first, record = store.get("s3://bucket/run/protein.pdb")
    assert first.read_bytes() == client.body
    assert store.get("s3://bucket/run/protein.pdb") == (first, record)
    assert len(client.requests) == 1
    client.body = b"new revision"
    second, _ = store.get("s3://bucket/run/protein.pdb")
    assert second != first and second.read_bytes() == client.body
    assert len(client.requests) == 2
    first.write_bytes(b"corrupted")
    client.body = b"first revision"
    with pytest.raises(ValueError, match="checksum"):
        store.get("s3://bucket/run/protein.pdb")


def test_same_basename_in_other_run_or_bucket_is_separate(tmp_path):
    client = Client()
    store = ArtifactStore(client, tmp_path)
    paths = {
        store.get(uri)[0] for uri in ["s3://a/run1/p.pdb", "s3://a/run2/p.pdb", "s3://b/run1/p.pdb"]
    }
    assert len(paths) == len(client.requests) == 3


def test_missing_and_permission_errors_do_not_serve_stale_cache(tmp_path):
    client = Client()
    store = ArtifactStore(client, tmp_path)
    store.get("s3://b/p")
    client.body = None
    assert store.get("s3://b/p", optional=True) is None
    with pytest.raises(FileNotFoundError):
        store.get("s3://b/p")
    client.failure = PermissionError("Access denied")
    with pytest.raises(PermissionError):
        store.get("s3://b/p", optional=True)


def test_interrupted_download_retries_without_reusing_partial_file(tmp_path):
    client = Client()
    client.truncate = True
    store = ArtifactStore(client, tmp_path)
    with pytest.raises(ValueError, match="Truncated"):
        store.get("s3://b/model.pdb")
    assert not [p for p in tmp_path.rglob("*") if p.is_file()]
    client.truncate = False
    path, _ = store.get("s3://b/model.pdb")
    assert path.read_bytes() == client.body
    assert len(client.requests) == 2


def test_version_and_replay_checksum_are_enforced(tmp_path):
    client = Client()
    client.version = "version1"
    path, record = ArtifactStore(client, tmp_path / "cache").get("s3://b/p")
    restored = tmp_path / "restored"
    fetch(client, "s3://b/p", restored, expected=record)
    assert restored.read_bytes() == path.read_bytes()
    assert client.requests[-1]["VersionId"] == "version1"
    assert "IfMatch" not in client.requests[-1]
    with pytest.raises(ValueError, match="differs"):
        fetch(client, "s3://b/p", restored, expected={**record, "sha256": "bad"})
    assert restored.read_bytes() == path.read_bytes()  # failed replacement preserves prior file


def test_inventory_index_is_once_per_session_and_can_be_refreshed(tmp_path):
    class ListedClient:
        def __init__(self):
            self.calls = 0

        def get_paginator(self, operation):
            return self

        def paginate(self, **kwargs):
            self.calls += 1
            return [
                {
                    "Contents": [
                        {"Key": key}
                        for key in ["models/a/P1.pdb", "models/b/P1.pdb", "models/P2.pdb"]
                    ]
                }
            ]

    client = ListedClient()
    store = ArtifactStore(client, tmp_path)
    for _ in range(3):
        assert store.files_by_stem("s3://b/models", ".pdb")["P1"] == ("a/P1.pdb", "b/P1.pdb")
    assert client.calls == 1
    store.clear_inventory()
    store.files_by_stem("s3://b/models", ".pdb")
    assert client.calls == 2
