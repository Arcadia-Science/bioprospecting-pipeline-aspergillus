"""Freeze remote identities once; subsequent fetches replay the recorded revisions."""

from __future__ import annotations
import json
import shutil
from datetime import UTC, datetime
from pathlib import Path

from asp_core.artifacts import ArtifactStore, fetch, sha256
from asp_core.layout import join, summary_key


def write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")


def source_uris(config: dict) -> dict[str, str]:
    nt, bp = config["noveltree_root"], config["bioprospecting_root"]
    sources = {
        "families": join(nt, "orthofinder/mcl/all_ogs_counts.csv"),
        "gene_core": join(nt, "orthofinder/mcl/genetree_core_ogs_counts.csv"),
        "species_core": join(nt, "orthofinder/mcl/spptree_core_ogs_counts.csv"),
        "samples": join(nt, "pipeline_info/complete_samplesheet.valid.csv"),
        "domains": join(bp, summary_key("domain_index.csv")),
    }
    for name, file in {
        "submitted": "ogs.txt",
        "excluded": "excluded_ogs.tsv",
        "run_manifest": "manifest.json",
        "run_validation": "validation.json",
        "supervisor": "supervisor-status.json",
        "exit_code": "exit-code.txt",
        "pipeline_config": "pipeline.yaml",
        "pipeline_commit": "git-commit.txt",
    }.items():
        sources[name] = join(bp, "provenance/" + file)
    for name, file in config["summary_tables"].items():
        if name in sources:
            raise ValueError(f"Duplicate source name: {name}")
        sources[name] = join(bp, summary_key(file))
    return sources


def cache_path(root: Path, record: dict) -> Path:
    # Content addressed: no remote path is trusted as a local filename.
    digest = record["sha256"]
    if len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
        raise ValueError("Invalid SHA256 in source lock")
    return root / "cache" / "inputs" / digest


def validate_lock(root: Path) -> tuple[dict, dict]:
    config_path = root / "config/run.json"
    config = json.loads(config_path.read_text())
    lock = json.loads((root / "manifests/sources.json").read_text())
    if lock["schema_version"] != 1 or lock["config_sha256"] != sha256(config_path):
        raise ValueError("Configuration differs from the source lock; create a new reviewed lock")
    if {name: r["uri"] for name, r in lock["sources"].items()} != source_uris(config):
        raise ValueError("Source lock does not match the configured inputs")
    return config, lock


def fetch_sources(root: Path, client) -> dict:
    """Initial online snapshot or exact locked replay; never silently refresh."""
    config_path = root / "config/run.json"
    lock_path = root / "manifests/sources.json"
    if lock_path.exists():
        _, lock = validate_lock(root)
        for record in lock["sources"].values():
            dest = cache_path(root, record)
            if dest.exists():
                verify(dest, record)
            else:
                fetch(client, record["uri"], dest, expected=record)
        return lock
    config = json.loads(config_path.read_text())
    store = ArtifactStore(client, root / "cache/artifacts")
    sources = {}
    for name, uri in source_uris(config).items():
        print(f"Fetching {name}", flush=True)
        path, record = store.get(uri)
        dest = cache_path(root, record)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, dest)
        sources[name] = record
    listing = store.inventory(join(config["bioprospecting_root"], "summaries"))
    lock = {
        "schema_version": 1,
        "captured_utc": datetime.now(UTC).isoformat(),
        "config_sha256": sha256(config_path),
        "sources": sources,
        "summary_inventory": listing,
    }
    if any(name.endswith(".incomplete") for name in listing):
        raise ValueError("Run has incomplete summary sentinels")
    write_json(lock_path, lock)
    return lock


def verify(path: Path, record: dict) -> None:
    if not path.is_file():
        raise FileNotFoundError(f"Missing pinned input: {path}; run fetch first")
    if path.stat().st_size != record["bytes"] or sha256(path) != record["sha256"]:
        raise ValueError(f"Pinned input checksum mismatch: {record['uri']}")


def offline_inputs(root: Path) -> tuple[dict, dict, dict[str, Path]]:
    config, lock = validate_lock(root)
    paths = {}
    for name, record in lock["sources"].items():
        path = cache_path(root, record)
        verify(path, record)
        paths[name] = path
    return config, lock, paths


def supplement_spec(root: Path) -> tuple[dict, dict[str, str]]:
    """Additional NovelTree inputs retain a separate lock linked to the original audit."""
    base, _ = validate_lock(root)
    config = json.loads((root / "config/noveltree.json").read_text())
    if config["schema_version"] != 1:
        raise ValueError("Unsupported NovelTree configuration version")
    uris = {
        name: key if key.startswith("s3://") else join(base["noveltree_root"], key)
        for name, key in config["sources"].items()
    }
    return config, uris


def supplement_lock(root: Path) -> dict:
    _, uris = supplement_spec(root)
    lock = json.loads((root / "manifests/noveltree_sources.json").read_text())
    if (
        lock["schema_version"] != 1
        or lock["config_sha256"] != sha256(root / "config/noveltree.json")
        or lock["base_source_lock_sha256"] != sha256(root / "manifests/sources.json")
        or {name: r["uri"] for name, r in lock["sources"].items()} != uris
    ):
        raise ValueError("NovelTree source lock differs from its configuration or base audit")
    return lock


def fetch_noveltree(root: Path, client) -> dict:
    """Pin only new inputs; existing base and supplementary revisions never refresh."""
    _, uris = supplement_spec(root)
    lock_path = root / "manifests/noveltree_sources.json"
    if lock_path.exists():
        lock = supplement_lock(root)
        for record in lock["sources"].values():
            path = cache_path(root, record)
            if path.exists():
                verify(path, record)
            else:
                fetch(client, record["uri"], path, expected=record)
        if (root / "config/species_tree_evidence.json").exists():
            species_tree_evidence(root, client)
        return lock
    store = ArtifactStore(client, root / "cache/artifacts")
    records = {}
    for name, uri in uris.items():
        print(f"Fetching NovelTree {name}", flush=True)
        path, record = store.get(uri)
        dest = cache_path(root, record)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, dest)
        records[name] = record
    lock = {
        "schema_version": 1,
        "captured_utc": datetime.now(UTC).isoformat(),
        "config_sha256": sha256(root / "config/noveltree.json"),
        "base_source_lock_sha256": sha256(root / "manifests/sources.json"),
        "sources": records,
    }
    write_json(lock_path, lock)
    if (root / "config/species_tree_evidence.json").exists():
        species_tree_evidence(root, client)
    return lock


def offline_noveltree(root: Path) -> tuple[dict, dict, dict[str, Path]]:
    config, _ = supplement_spec(root)
    lock = supplement_lock(root)
    paths = {}
    for name, record in lock["sources"].items():
        paths[name] = cache_path(root, record)
        verify(paths[name], record)
    return config, lock, paths


def species_tree_evidence(root: Path, client=None) -> tuple[dict, dict[str, Path]]:
    """Species-tree evidence outside the NovelTree lock; pinned once, then verified offline."""
    config = json.loads((root / "config/species_tree_evidence.json").read_text())
    if config["schema_version"] != 1:
        raise ValueError("Unsupported species-tree evidence configuration version")
    lock_path = root / "manifests/species_tree_evidence_sources.json"
    if not lock_path.exists():
        if client is None:
            raise ValueError("Species-tree evidence is not pinned; run fetch-noveltree first")
        store = ArtifactStore(client, root / "cache/artifacts")
        records = {}
        for name, uri in config["sources"].items():
            path, record = store.get(uri)
            dest = cache_path(root, record)
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, dest)
            records[name] = record
        write_json(
            lock_path,
            {
                "schema_version": 1,
                "captured_utc": datetime.now(UTC).isoformat(),
                "config_sources": config["sources"],
                "sources": records,
            },
        )
    lock = json.loads(lock_path.read_text())
    if (
        lock["schema_version"] != 1
        or lock["config_sources"] != config["sources"]
        or {name: record["uri"] for name, record in lock["sources"].items()} != config["sources"]
    ):
        raise ValueError("Species-tree evidence lock differs from its configuration")
    paths = {}
    for name, record in lock["sources"].items():
        path = paths[name] = cache_path(root, record)
        if client is not None and not path.exists():
            fetch(client, record["uri"], path, expected=record)
        verify(path, record)
    return config, paths
