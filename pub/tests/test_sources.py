from __future__ import annotations
import json
from unittest.mock import Mock

import pytest
from asp_core.artifacts import sha256

from pub.src.sources import (
    cache_path,
    fetch_noveltree,
    fetch_sources,
    offline_inputs,
    offline_noveltree,
    source_uris,
    species_tree_evidence,
    write_json,
)


@pytest.fixture
def locked(tmp_path):
    config = {
        "noveltree_root": "s3://nt/run",
        "bioprospecting_root": "s3://bp/run",
        "summary_tables": {},
    }
    write_json(tmp_path / "config/run.json", config)
    data = tmp_path / "bytes"
    data.write_bytes(b"test")
    records = {
        name: {"uri": uri, "bytes": 4, "sha256": sha256(data), "etag": '"etag"', "version_id": "v1"}
        for name, uri in source_uris(config).items()
    }
    lock = {
        "schema_version": 1,
        "config_sha256": sha256(tmp_path / "config/run.json"),
        "sources": records,
        "summary_inventory": [],
    }
    write_json(tmp_path / "manifests/sources.json", lock)
    path = cache_path(tmp_path, next(iter(records.values())))
    path.parent.mkdir(parents=True)
    path.write_bytes(b"test")
    return tmp_path, path, lock


def test_locked_fetch_and_offline_build_do_not_need_remote_when_cached(locked):
    root, _, expected = locked
    client = Mock()
    assert fetch_sources(root, client) == expected
    assert offline_inputs(root)[1] == expected
    assert client.mock_calls == []


def test_corrupt_cached_input_is_rejected(locked):
    root, path, _ = locked
    path.write_bytes(b"oops")
    with pytest.raises(ValueError, match="checksum mismatch"):
        offline_inputs(root)


def test_changed_configuration_cannot_silently_reuse_lock(locked):
    root, _, _ = locked
    p = root / "config/run.json"
    config = json.loads(p.read_text())
    config["noveltree_root"] = "s3://nt/other"
    write_json(p, config)
    with pytest.raises(ValueError, match="Configuration differs"):
        fetch_sources(root, Mock())


def test_missing_cache_replays_expected_revision(locked, monkeypatch):
    root, path, _ = locked
    path.unlink()
    calls = []

    def fake_fetch(client, uri, dest, expected):
        calls.append(expected)
        dest.write_bytes(b"test")

    monkeypatch.setattr("pub.src.sources.fetch", fake_fetch)
    fetch_sources(root, Mock())
    assert len(calls) == 1  # identical content can serve multiple locked sources
    assert calls[0]["version_id"] == "v1"
    assert calls[0]["sha256"] == sha256(path)


def test_cache_path_rejects_path_traversal(tmp_path):
    with pytest.raises(ValueError, match="Invalid SHA256"):
        cache_path(tmp_path, {"sha256": "../escape"})


def test_noveltree_fetch_replays_pinned_species_tree_evidence(locked, monkeypatch):
    root, _, base = locked
    write_json(root / "config/noveltree.json", {"schema_version": 1, "sources": {}})
    fetch_noveltree(root, Mock())
    uri = "s3://nt/run/quartet-support.newick"
    write_json(
        root / "config/species_tree_evidence.json",
        {"schema_version": 1, "sources": {"quartet_support": uri}},
    )
    record = {**next(iter(base["sources"].values())), "uri": uri}
    store = Mock()
    store.get.return_value = (root / "bytes", record)
    monkeypatch.setattr("pub.src.sources.ArtifactStore", lambda *args: store)
    client = Mock()
    fetch_noveltree(root, client)
    store.get.assert_called_once_with(uri)
    _, paths = species_tree_evidence(root)
    paths["quartet_support"].unlink()

    replay = Mock(side_effect=lambda client, uri, dest, expected: dest.write_bytes(b"test"))
    monkeypatch.setattr("pub.src.sources.fetch", replay)
    fetch_noveltree(root, client)

    replay.assert_called_once_with(client, uri, paths["quartet_support"], expected=record)
    store.get.assert_called_once_with(uri)
    assert species_tree_evidence(root)[1] == paths


@pytest.mark.parametrize("key", ["species_trees/tree.newick", "s3://nt/workdir/task/tree.newick"])
def test_noveltree_snapshot_reuses_base_and_pins_additions(locked, monkeypatch, key):
    root, _, base = locked
    write_json(
        root / "config/noveltree.json",
        {
            "schema_version": 1,
            "sources": {"tree": key},
        },
    )
    record = {
        **next(iter(base["sources"].values())),
        "uri": key if key.startswith("s3://") else "s3://nt/run/" + key,
    }
    store = Mock()
    store.get.return_value = (root / "bytes", record)
    monkeypatch.setattr("pub.src.sources.ArtifactStore", lambda *a: store)
    snapshot = fetch_noveltree(root, Mock())
    assert snapshot["sources"] == {"tree": record}
    assert json.loads((root / "manifests/sources.json").read_text()) == base
    assert store.get.call_count == 1
    store.get.assert_called_once_with(record["uri"])
    client = Mock()
    assert fetch_noveltree(root, client) == snapshot
    assert offline_noveltree(root)[1] == snapshot
    assert client.mock_calls == []
    assert store.get.call_count == 1
    write_json(root / "manifests/sources.json", {**base, "changed": True})
    with pytest.raises(ValueError, match="source lock differs"):
        offline_noveltree(root)
    write_json(root / "manifests/sources.json", base)
    config_path = root / "config/noveltree.json"
    config = json.loads(config_path.read_text())
    config["sources"]["tree"] = "different/tree.newick"
    write_json(config_path, config)
    with pytest.raises(ValueError, match="source lock differs"):
        fetch_noveltree(root, Mock())
