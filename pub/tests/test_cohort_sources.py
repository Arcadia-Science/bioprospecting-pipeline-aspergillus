"""Exact-copy snapshots pin conditional downloads and reject changed input bytes."""

import json
from unittest.mock import Mock

import pytest
from asp_core.artifacts import sha256

from pub.src import cohort_sources as source
from pub.src.sources import cache_path, write_json


@pytest.fixture
def snapshot(tmp_path, monkeypatch):
    root = tmp_path
    for name in ("config/cohort.json", "manifests/sources.json", "manifests/coverage_sources.json"):
        write_json(root / name, {})
    monkeypatch.setattr(
        source, "validate_lock", lambda root: ({"bioprospecting_root": "s3://test/run"}, {})
    )
    client = Mock()
    client.get_paginator.return_value.paginate.side_effect = [
        [
            {
                "Contents": [
                    {
                        "Key": "run/domain_properties/OG0000001_domain1_copy2_properties.tsv",
                        "ETag": '"a"',
                        "Size": 2,
                    }
                ]
            }
        ],
        [{"Contents": []}],
    ]
    calls = []

    def fetch(client, uri, dest, expected=None, *, metadata=None):
        calls.append((expected, metadata))
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(b"{}")
        return dict(uri=uri, etag='"a"', version_id="v1", bytes=2, sha256=sha256(dest))

    monkeypatch.setattr(source, "fetch", fetch)
    lock = source.fetch_cohort(root, client, workers=1)
    return root, lock, calls


def test_replay_copy_identity_and_integrity(snapshot):
    root, lock, calls = snapshot
    assert lock["object_count"] == 1
    assert calls == [(None, {"ETag": '"a"'})]
    _, records = source.read_lock(root)
    assert records[0]["domain"] == "domain1_copy2"
    client = Mock()
    assert source.fetch_cohort(root, client) == lock
    assert not client.mock_calls
    path = cache_path(root, records[0])
    path.unlink()
    source.fetch_cohort(root, client)
    assert calls[-1][0]["version_id"] == "v1"
    path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="checksum mismatch"):
        source.fetch_cohort(root, client)


def test_mutations_and_resume(snapshot):
    root, _, _ = snapshot
    lock_path = root / "manifests/cohort_sources.json"
    lock_path.unlink()
    client = Mock()
    source.fetch_cohort(root, client)
    assert not client.mock_calls  # Frozen listing and complete markers are reused.
    config = root / "config/cohort.json"
    config.write_text("changed")
    with pytest.raises(ValueError, match="snapshot differs"):
        source.read_lock(root)
    lock_path.unlink()
    with pytest.raises(ValueError, match="different inputs"):
        source.fetch_cohort(root, client)


def test_bad_identity_and_empty_inventory(snapshot):
    root, _, _ = snapshot
    _, records = source.read_lock(root)
    with pytest.raises(ValueError, match="Duplicate"):
        source.check_inventory(root, records * 2)
    bad = {**records[0], "domain": "domain1"}
    with pytest.raises(ValueError, match="outside configured run"):
        source.check_inventory(root, [bad])
    lock = root / "manifests/cohort_sources.json"
    info = json.loads(lock.read_text())
    info["object_count"] += 1
    write_json(lock, info)
    with pytest.raises(ValueError, match="totals differ"):
        source.read_lock(root)
