"""Frozen full-cohort triage and per-domain driver tables; raw data stay local."""

from __future__ import annotations
import gzip
import hashlib
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import UTC, datetime
from pathlib import Path

from asp_core.artifacts import fetch, s3_location, sha256
from asp_core.layout import join

from .sources import cache_path, validate_lock, verify, write_json


def identities(root: Path) -> dict:
    validate_lock(root)
    return {
        "config_sha256": sha256(root / "config/outliers.json"),
        "base_source_lock_sha256": sha256(root / "manifests/sources.json"),
        "coverage_source_lock_sha256": sha256(root / "manifests/coverage_sources.json"),
    }


def read_lock(root: Path) -> tuple[dict, list[dict]]:
    lock = json.loads((root / "manifests/outlier_sources.json").read_text())
    if lock["schema_version"] != 1 or any(lock[k] != v for k, v in identities(root).items()):
        raise ValueError("Outlier snapshot differs from configuration or source locks")
    index = root / "manifests/outlier_objects.jsonl.gz"
    if sha256(index) != lock["objects_sha256"]:
        raise ValueError("Outlier inventory checksum mismatch")
    with gzip.open(index, "rt") as stream:
        records = [json.loads(line) for line in stream]
    keys = [r["key"] for r in records]
    if len(keys) != len(set(keys)) or len(keys) != lock["object_count"]:
        raise ValueError("Duplicate or inconsistent outlier inventory")
    cfg, _ = validate_lock(root)
    spec = json.loads((root / "config/outliers.json").read_text())
    if spec["schema_version"] != 1:
        raise ValueError("Unsupported outlier configuration")
    aggregate = Counter()
    for row in records:
        if row["kind"] == "driver":
            name = row["key"] + "_outliers.tsv"
            if not re.fullmatch(spec["driver_pattern"], name):
                raise ValueError("Invalid domain driver key")
            relative = spec["driver_prefix"] + "/" + name
        elif row["kind"] == "aggregate":
            relative = spec["aggregate"][row["key"]]
            aggregate[row["key"]] += 1
        else:
            raise ValueError("Unknown outlier source kind")
        if row["uri"] != join(cfg["bioprospecting_root"], relative):
            raise ValueError("Outlier source is outside configured run")
    if aggregate != Counter({k: 1 for k in spec["aggregate"]}):
        raise ValueError("Incomplete aggregate inventory")
    return lock, records


def fetch_outliers(root: Path, client, workers: int = 24) -> dict:
    lock_path = root / "manifests/outlier_sources.json"
    if lock_path.exists():
        lock, records = read_lock(root)

        def replay(record):
            path = cache_path(root, record)
            if path.exists():
                verify(path, record)
            else:
                fetch(client, record["uri"], path, expected=record)

        with ThreadPoolExecutor(max_workers=workers) as pool:
            list(pool.map(replay, records))
        return lock
    ids = identities(root)
    cfg, _ = validate_lock(root)
    spec = json.loads((root / "config/outliers.json").read_text())
    if spec["schema_version"] != 1:
        raise ValueError("Unsupported outlier configuration")
    progress = root / "cache/outlier-fetch"
    inventory_path = progress / "inventory.json"
    if inventory_path.exists():
        inventory = json.loads(inventory_path.read_text())
        if inventory["identities"] != ids:
            raise ValueError("Partial outlier fetch belongs to different inputs")
    else:
        inventory = {
            "identities": ids,
            "captured_utc": datetime.now(UTC).isoformat(),
            "objects": [],
        }
        for key, relative in spec["aggregate"].items():
            uri = join(cfg["bioprospecting_root"], relative)
            bucket, obj = s3_location(uri)
            meta = client.head_object(Bucket=bucket, Key=obj)
            inventory["objects"].append(
                {"kind": "aggregate", "key": key, "uri": uri, "etag": meta["ETag"]}
            )
        uri = join(cfg["bioprospecting_root"], spec["driver_prefix"]) + "/"
        bucket, prefix = s3_location(uri)
        for page in client.get_paginator("list_objects_v2").paginate(
            Bucket=bucket, Prefix=prefix, Delimiter="/"
        ):
            for obj in page.get("Contents", []):
                name = obj["Key"][len(prefix) :]
                match = re.fullmatch(spec["driver_pattern"], name)
                if match:
                    inventory["objects"].append(
                        {
                            "kind": "driver",
                            "key": f"{match[1]}_{match[2]}",
                            "uri": uri + name,
                            "etag": obj["ETag"],
                        }
                    )
        write_json(inventory_path, inventory)
    print(f"Frozen outlier inventory: {len(inventory['objects']):,} objects", flush=True)

    def acquire(item):
        key = hashlib.sha256(item["uri"].encode()).hexdigest()
        marker = progress / f"{key}.json"
        if marker.exists():
            record = json.loads(marker.read_text())
            if any(record[k] != item[k] for k in ("etag", "uri", "key", "kind")):
                raise ValueError("Partial fetch differs from frozen inventory")
            verify(cache_path(root, record), record)
            return record
        dest = progress / f"{key}.download"
        record = {
            **fetch(client, item["uri"], dest, metadata={"ETag": item["etag"]}),
            "kind": item["kind"],
            "key": item["key"],
        }
        target = cache_path(root, record)
        target.parent.mkdir(parents=True, exist_ok=True)
        dest.replace(target)
        write_json(marker, record)
        return record

    records = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(acquire, item) for item in inventory["objects"]]
        for future in as_completed(futures):
            records.append(future.result())
            if len(records) % 2000 == 0:
                print(f"Fetched {len(records):,}/{len(futures):,} outlier files", flush=True)
    records.sort(key=lambda r: r["key"])
    index = root / "manifests/outlier_objects.jsonl.gz"
    index.write_bytes(
        gzip.compress(
            "".join(json.dumps(r, sort_keys=True) + "\n" for r in records).encode(), mtime=0
        )
    )
    lock = {
        "schema_version": 1,
        **ids,
        "captured_utc": inventory["captured_utc"],
        "object_count": len(records),
        "objects_sha256": sha256(index),
        "counts_by_kind": dict(sorted(Counter(r["kind"] for r in records).items())),
        "total_source_bytes": sum(r["bytes"] for r in records),
    }
    write_json(lock_path, lock)
    return lock


def offline_outliers(root: Path) -> tuple[dict, dict[str, Path]]:
    lock, records = read_lock(root)
    paths = {}
    for row in records:
        path = cache_path(root, row)
        verify(path, row)
        paths[row["key"]] = path
    return lock, paths
