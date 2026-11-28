"""Frozen object inventories must replay exact bytes without re-listing S3."""

from __future__ import annotations
from unittest.mock import Mock

import pytest
from asp_core.artifacts import sha256

from pub.src import coverage_sources as source
from pub.src.sources import cache_path, write_json


@pytest.fixture
def snapshot(tmp_path, monkeypatch):
    root = tmp_path
    write_json(
        root / "config/coverage.json",
        {"schema_version": 1, "kinds": {"gate": ["gate", "_gate.json"]}},
    )
    input_file = root / "members"
    input_file.write_text("OG0000001\n")
    record = {"sha256": sha256(input_file), "bytes": input_file.stat().st_size}
    path = cache_path(root, record)
    path.parent.mkdir(parents=True)
    path.write_bytes(input_file.read_bytes())
    write_json(root / "manifests/sources.json", {"sources": {"submitted": record}})
    write_json(root / "manifests/noveltree_sources.json", {})
    monkeypatch.setattr(
        source, "validate_lock", lambda root: ({"bioprospecting_root": "s3://test/run"}, {})
    )
    client = Mock()
    client.get_paginator.return_value.paginate.return_value = [
        {
            "Contents": [
                {"Key": "run/gate/OG0000001_gate.json", "ETag": '"a"'},
                {"Key": "run/gate/irrelevant.txt", "ETag": '"b"'},
            ]
        }
    ]
    calls = []

    def fetch(client, uri, dest, expected=None, *, metadata=None):
        calls.append((uri, expected, metadata))
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(b"{}")
        return {"uri": uri, "etag": '"a"', "version_id": "v1", "bytes": 2, "sha256": sha256(dest)}

    monkeypatch.setattr(source, "fetch", fetch)
    lock = source.fetch_coverage(root, client, workers=1)
    return root, lock, calls


def test_inventory_pin_offline_replay_and_corruption(snapshot):
    root, lock, calls = snapshot
    assert lock["object_count"] == 1
    assert calls[0][2] == {"ETag": '"a"'}
    client = Mock()
    assert source.fetch_coverage(root, client) == lock
    assert client.mock_calls == []
    _, paths = source.offline_coverage(root)
    path = paths["gate"]["OG0000001"]
    path.unlink()
    source.fetch_coverage(root, client)
    assert calls[-1][1]["version_id"] == "v1"
    path.write_text("bad")
    with pytest.raises(ValueError, match="checksum mismatch"):
        source.offline_coverage(root)


def test_config_and_inventory_mutation_rejected(snapshot):
    root, _, _ = snapshot
    config = root / "config/coverage.json"
    original = config.read_text()
    config.write_text(original + "\n")
    with pytest.raises(ValueError, match="snapshot differs"):
        source.read_lock(root)
    config.write_text(original)
    index = root / "manifests/coverage_objects.jsonl.gz"
    index.write_bytes(index.read_bytes() + b"mutation")
    with pytest.raises(ValueError, match="inventory checksum"):
        source.read_lock(root)
