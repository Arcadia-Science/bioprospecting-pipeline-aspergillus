"""Freeze raw domain-property and structural-pair tables for the full saved run."""

from __future__ import annotations
import gzip
import hashlib
import json
import re
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import UTC, datetime

from asp_core.artifacts import fetch, s3_location, sha256
from asp_core.layout import domain_property_table_key, domain_tm_pairs_key, join

from .sources import cache_path, validate_lock, verify, write_json

KINDS = {
    "properties": ("domain_properties/", r"(OG\d{7})_(domain\d+(?:_copy\d+)?)_properties.tsv"),
    "pairs": ("structural_peripherality/pairs/", r"(OG\d{7})_(domain\d+(?:_copy\d+)?)_pairs.csv"),
}


def identities(root):
    validate_lock(root)
    return {
        "config_sha256": sha256(root / "config/cohort.json"),
        "source_locks": {
            n: sha256(root / "manifests" / n) for n in ("sources.json", "coverage_sources.json")
        },
    }


def check_inventory(root, records):
    config, _ = validate_lock(root)
    if not records:
        raise ValueError("Empty cohort source inventory")
    keys = set()
    for r in records:
        key = r["kind"], r["og"], r["domain"]
        if key in keys:
            raise ValueError("Duplicate cohort source")
        keys.add(key)
        if r["kind"] not in KINDS or not re.fullmatch(r"OG\d{7}", r["og"]):
            raise ValueError("Invalid cohort source identity")
        if not re.fullmatch(r"domain\d+(?:_copy\d+)?", r["domain"]):
            raise ValueError("Invalid exact domain label")
        relative = (
            domain_property_table_key if r["kind"] == "properties" else domain_tm_pairs_key
        )(r["og"], r["domain"])
        if r["uri"] != join(config["bioprospecting_root"], relative):
            raise ValueError("Cohort source outside configured run")


def read_lock(root):
    lock = json.loads((root / "manifests/cohort_sources.json").read_text())
    if lock["schema_version"] != 1 or any(lock[k] != v for k, v in identities(root).items()):
        raise ValueError("Cohort snapshot differs from configuration or prior locks")
    index = root / "manifests/cohort_objects.jsonl.gz"
    if sha256(index) != lock["objects_sha256"]:
        raise ValueError("Cohort inventory checksum mismatch")
    with gzip.open(index, "rt") as stream:
        records = [json.loads(line) for line in stream]
    check_inventory(root, records)
    if (
        len(records) != lock["object_count"]
        or sum(r["bytes"] for r in records) != lock["total_source_bytes"]
        or dict(Counter(r["kind"] for r in records)) != lock["counts_by_kind"]
    ):
        raise ValueError("Cohort source totals differ from inventory")
    return lock, records


def fetch_cohort(root, client, workers=24):
    lock_path = root / "manifests/cohort_sources.json"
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
    progress = root / "cache/cohort-fetch"
    inventory_path = progress / "inventory.json"
    if inventory_path.exists():
        inventory = json.loads(inventory_path.read_text())
        if inventory["identities"] != ids:
            raise ValueError("Partial cohort fetch belongs to different inputs")
    else:
        inventory = dict(identities=ids, captured_utc=datetime.now(UTC).isoformat(), objects=[])
        for kind, (relative, pattern) in KINDS.items():
            uri = join(cfg["bioprospecting_root"], relative)
            bucket, prefix = s3_location(uri)
            for page in client.get_paginator("list_objects_v2").paginate(
                Bucket=bucket, Prefix=prefix, Delimiter="/"
            ):
                for obj in page.get("Contents", []):
                    match = re.fullmatch(pattern, obj["Key"][len(prefix) :])
                    if match:
                        inventory["objects"].append(
                            dict(
                                kind=kind,
                                og=match[1],
                                domain=match[2],
                                uri=uri + obj["Key"][len(prefix) :],
                                etag=obj["ETag"],
                                listed_bytes=obj["Size"],
                            )
                        )
        write_json(inventory_path, inventory)
    check_inventory(root, inventory["objects"])
    print(f"Frozen cohort inventory: {len(inventory['objects']):,} objects", flush=True)

    def acquire(item):
        key = hashlib.sha256(item["uri"].encode()).hexdigest()
        marker = progress / (key + ".json")
        if marker.exists():
            record = json.loads(marker.read_text())
            if any(record[k] != item[k] for k in ("kind", "og", "domain", "uri", "etag")):
                raise ValueError("Partial fetch differs from frozen cohort inventory")
            if record["bytes"] != item["listed_bytes"]:
                raise ValueError("Partial fetch differs from listed size")
            verify(cache_path(root, record), record)
            return record
        dest = progress / (key + ".download")
        record = {
            **fetch(client, item["uri"], dest, metadata={"ETag": item["etag"]}),
            **{k: item[k] for k in ("kind", "og", "domain")},
        }
        if record["bytes"] != item["listed_bytes"]:
            raise ValueError("Cohort download differs from listed size")
        target = cache_path(root, record)
        target.parent.mkdir(parents=True, exist_ok=True)
        dest.replace(target)
        write_json(marker, record)
        return record

    records = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(acquire, r) for r in inventory["objects"]]
        for future in as_completed(futures):
            records.append(future.result())
            if len(records) % 2000 == 0:
                print(f"Fetched {len(records):,}/{len(futures):,} cohort files", flush=True)
    records.sort(key=lambda r: (r["og"], r["domain"], r["kind"]))
    index = root / "manifests/cohort_objects.jsonl.gz"
    index.write_bytes(
        gzip.compress(
            "".join(json.dumps(r, sort_keys=True) + "\n" for r in records).encode(), mtime=0
        )
    )
    lock = dict(
        schema_version=1,
        **ids,
        captured_utc=inventory["captured_utc"],
        object_count=len(records),
        objects_sha256=sha256(index),
        counts_by_kind=dict(Counter(r["kind"] for r in records)),
        total_source_bytes=sum(r["bytes"] for r in records),
    )
    write_json(lock_path, lock)
    return lock
