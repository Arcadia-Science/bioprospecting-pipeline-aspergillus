"""Freeze and replay outlier inputs without refreshing remote inventories."""

from __future__ import annotations
from unittest.mock import Mock

import pytest
from asp_core.artifacts import sha256

from pub.src import outlier_sources as source
from pub.src.sources import write_json


def test_frozen_outlier_inventory_replay_and_tampering(tmp_path, monkeypatch):
    root = tmp_path
    write_json(
        root / "config/outliers.json",
        {
            "schema_version": 1,
            "aggregate": {"cross": "triage/cross_modality.csv"},
            "driver_prefix": "domain_properties",
            "driver_pattern": r"(OG[0-9]{7})_(domain[0-9]+)_outliers.tsv",
        },
    )
    for name in ("sources", "coverage_sources"):
        write_json(root / "manifests" / f"{name}.json", {})
    monkeypatch.setattr(
        source, "validate_lock", lambda root: ({"bioprospecting_root": "s3://test/run"}, {})
    )
    client = Mock()
    client.head_object.return_value = {"ETag": '"a"'}
    client.get_paginator.return_value.paginate.return_value = [
        {
            "Contents": [
                {"Key": "run/domain_properties/OG0000001_domain1_outliers.tsv", "ETag": '"a"'},
                {"Key": "run/domain_properties/OG0000001_domain1_properties.tsv", "ETag": '"b"'},
            ]
        }
    ]
    calls = []

    def fetch(client, uri, dest, expected=None, *, metadata=None):
        calls.append((uri, expected, metadata))
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_text(uri)
        return {
            "uri": uri,
            "etag": '"a"',
            "version_id": "v1",
            "bytes": dest.stat().st_size,
            "sha256": sha256(dest),
        }

    monkeypatch.setattr(source, "fetch", fetch)
    lock = source.fetch_outliers(root, client, workers=1)
    assert lock["object_count"] == 2
    assert all(c[2] == {"ETag": '"a"'} for c in calls)
    client.reset_mock()
    assert source.fetch_outliers(root, client) == lock
    assert client.mock_calls == []
    _, paths = source.offline_outliers(root)
    paths["cross"].unlink()
    source.fetch_outliers(root, client)
    assert calls[-1][1]["version_id"] == "v1"
    paths["cross"].write_text("changed")
    with pytest.raises(ValueError, match="checksum mismatch"):
        source.offline_outliers(root)
    config = root / "config/outliers.json"
    config.write_text(config.read_text() + "\n")
    with pytest.raises(ValueError, match="snapshot differs"):
        source.read_lock(root)
