"""One frozen inventory for many small coverage tables; offline replay never lists S3."""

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
    if json.loads((root / "config/coverage.json").read_text())["schema_version"] != 1:
        raise ValueError("Unsupported coverage configuration")
    return {
        "config_sha256": sha256(root / "config/coverage.json"),
        "base_source_lock_sha256": sha256(root / "manifests/sources.json"),
        "noveltree_source_lock_sha256": sha256(root / "manifests/noveltree_sources.json"),
    }


def read_lock(root: Path) -> tuple[dict, list[dict]]:
    lock = json.loads((root / "manifests/coverage_sources.json").read_text())
    if lock["schema_version"] != 1 or any(lock[k] != v for k, v in identities(root).items()):
        raise ValueError("Coverage snapshot differs from configuration or source locks")
    index = root / "manifests/coverage_objects.jsonl.gz"
    if sha256(index) != lock["objects_sha256"]:
        raise ValueError("Coverage object inventory checksum mismatch")
    with gzip.open(index, "rt") as stream:
        records = [json.loads(line) for line in stream]
    keys = [(r["kind"], r["og"]) for r in records]
    if len(keys) != len(set(keys)) or len(keys) != lock["object_count"]:
        raise ValueError("Duplicate or inconsistent coverage object inventory")
    cfg, _ = validate_lock(root)
    kinds = json.loads((root / "config/coverage.json").read_text())["kinds"]
    for row in records:
        prefix, suffix = kinds[row["kind"]]
        if not re.fullmatch(r"OG\d{7}", row["og"]) or row["uri"] != join(
            cfg["bioprospecting_root"], f'{prefix}/{row["og"]}{suffix}'
        ):
            raise ValueError("Coverage object does not match configured run and kind")
    return lock, records


def fetch_coverage(root: Path, client, workers: int = 24) -> dict:
    """Resume a frozen first inventory or replay an existing committed snapshot."""
    lock_path = root / "manifests/coverage_sources.json"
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
    config = json.loads((root / "config/coverage.json").read_text())
    if config["schema_version"] != 1:
        raise ValueError("Unsupported coverage configuration")
    progress = root / "cache/coverage-fetch"
    inventory_path = progress / "inventory.json"
    if inventory_path.exists():
        inventory = json.loads(inventory_path.read_text())
        if inventory["identities"] != ids:
            raise ValueError("Partial coverage fetch belongs to different inputs")
    else:
        inventory = {
            "identities": ids,
            "captured_utc": datetime.now(UTC).isoformat(),
            "objects": [],
        }
        submitted = set(
            (
                root
                / "cache/inputs"
                / json.loads((root / "manifests/sources.json").read_text())["sources"]["submitted"][
                    "sha256"
                ]
            )
            .read_text()
            .splitlines()
        )
        for kind, (prefix, suffix) in config["kinds"].items():
            uri = join(cfg["bioprospecting_root"], prefix) + "/"
            bucket, key = s3_location(uri)
            count = 0
            for page in client.get_paginator("list_objects_v2").paginate(
                Bucket=bucket, Prefix=key, Delimiter="/"
            ):
                for obj in page.get("Contents", []):
                    name = obj["Key"][len(key) :]
                    match = re.fullmatch(r"(OG\d{7})" + re.escape(suffix), name)
                    if not match:
                        continue
                    og = match[1]
                    if og not in submitted:
                        raise ValueError(f"Unexpected non-submitted OG in {kind}: {og}")
                    inventory["objects"].append(
                        {"kind": kind, "og": og, "uri": uri + name, "etag": obj["ETag"]}
                    )
                    count += 1
            print(f"Inventory {kind}: {count:,} files", flush=True)
        write_json(inventory_path, inventory)

    def acquire(item):
        key = hashlib.sha256(item["uri"].encode()).hexdigest()
        marker = progress / f"{key}.json"
        if marker.exists():
            record = json.loads(marker.read_text())
            if any(record[k] != item[k] for k in ("etag", "uri", "og", "kind")):
                raise ValueError("Partial fetch no longer matches frozen inventory")
            verify(cache_path(root, record), record)
            return record
        dest = progress / f"{key}.download"
        record = {
            **fetch(client, item["uri"], dest, metadata={"ETag": item["etag"]}),
            "kind": item["kind"],
            "og": item["og"],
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
                print(f"Fetched {len(records):,}/{len(futures):,} coverage files", flush=True)
    records.sort(key=lambda r: (r["kind"], r["og"]))
    index = root / "manifests/coverage_objects.jsonl.gz"
    data = "".join(json.dumps(r, sort_keys=True) + "\n" for r in records).encode()
    index.write_bytes(gzip.compress(data, mtime=0))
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


def offline_coverage(root: Path) -> tuple[dict, dict[str, dict[str, Path]]]:
    lock, records = read_lock(root)
    kinds = json.loads((root / "config/coverage.json").read_text())["kinds"]
    paths = {kind: {} for kind in kinds}
    for row in records:
        path = cache_path(root, row)
        verify(path, row)
        paths[row["kind"]][row["og"]] = path
    return lock, paths
