"""Freeze the original NovelTree full-sequence FASTA for every run-wide cohort OG."""

from __future__ import annotations
import gzip
import hashlib
import json
import re
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import UTC, datetime

import yaml
from asp_core.artifacts import fetch, s3_location, sha256

from . import cohort_sources
from .sources import cache_path, offline_inputs, verify, write_json

LOCK = "manifests/fullcontext_sources.json"
INDEX = "manifests/fullcontext_objects.jsonl.gz"


def fasta_prefixes(root):
    """The prefixes the executed pipeline itself recorded, never a hand-entered path."""
    _, _, paths = offline_inputs(root)
    saved = yaml.safe_load(paths["pipeline_config"].read_text())
    prefixes = saved["noveltree"]["og_fasta_prefixes"]
    if len(prefixes) != 2 or len(set(prefixes)) != 2:
        raise ValueError("Expected species-tree and gene-tree OG FASTA prefixes")
    return [p.rstrip("/") + "/" for p in prefixes]


def identities(root):
    return {
        "config_sha256": sha256(root / "config/fullcontext.json"),
        "source_locks": {
            n: sha256(root / "manifests" / n) for n in ("sources.json", "cohort_sources.json")
        },
        "fasta_prefixes": fasta_prefixes(root),
    }


def required_ogs(root):
    _, records = cohort_sources.read_lock(root)
    return sorted({r["og"] for r in records if r["kind"] == "properties"})


def check_inventory(root, records):
    prefixes = fasta_prefixes(root)
    ogs = [r["og"] for r in records]
    if len(set(ogs)) != len(ogs):
        raise ValueError("Duplicate full-sequence FASTA")
    if set(ogs) != set(required_ogs(root)):
        raise ValueError("FASTA inventory differs from the cohort OGs")
    for r in records:
        if not re.fullmatch(r"OG\d{7}", r["og"]) or r["uri"] not in {
            p + r["og"] + ".fa" for p in prefixes
        }:
            raise ValueError("FASTA outside the recorded NovelTree prefixes")


def read_lock(root):
    lock = json.loads((root / LOCK).read_text())
    if lock["schema_version"] != 1 or any(lock[k] != v for k, v in identities(root).items()):
        raise ValueError("Full-sequence snapshot differs from configuration or prior locks")
    index = root / INDEX
    if sha256(index) != lock["objects_sha256"]:
        raise ValueError("Full-sequence inventory checksum mismatch")
    with gzip.open(index, "rt") as stream:
        records = [json.loads(line) for line in stream]
    check_inventory(root, records)
    if (
        len(records) != lock["object_count"]
        or sum(r["bytes"] for r in records) != lock["total_source_bytes"]
    ):
        raise ValueError("Full-sequence totals differ from inventory")
    return lock, records


def fetch_fullcontext(root, client, workers=24):
    if (root / LOCK).exists():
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
    progress = root / "cache/fullcontext-fetch"
    inventory_path = progress / "inventory.json"
    if inventory_path.exists():
        inventory = json.loads(inventory_path.read_text())
        if inventory["identities"] != ids:
            raise ValueError("Partial full-sequence fetch belongs to different inputs")
    else:
        needed = set(required_ogs(root))
        found = {}
        for uri in ids["fasta_prefixes"]:
            bucket, prefix = s3_location(uri)
            for page in client.get_paginator("list_objects_v2").paginate(
                Bucket=bucket, Prefix=prefix, Delimiter="/"
            ):
                for obj in page.get("Contents", []):
                    match = re.fullmatch(r"(OG\d{7})\.fa", obj["Key"][len(prefix) :])
                    if match and match[1] in needed:
                        if match[1] in found:
                            raise ValueError("OG FASTA present under both prefixes")
                        found[match[1]] = dict(
                            og=match[1],
                            uri=uri + obj["Key"][len(prefix) :],
                            etag=obj["ETag"],
                            listed_bytes=obj["Size"],
                        )
        if set(found) != needed:
            raise ValueError(f"Missing full-sequence FASTA for {len(needed - set(found))} OGs")
        inventory = dict(
            identities=ids,
            captured_utc=datetime.now(UTC).isoformat(),
            objects=[found[og] for og in sorted(found)],
        )
        write_json(inventory_path, inventory)
    check_inventory(root, inventory["objects"])
    print(f"Frozen full-sequence inventory: {len(inventory['objects']):,} FASTAs", flush=True)

    def acquire(item):
        key = hashlib.sha256(item["uri"].encode()).hexdigest()
        marker = progress / (key + ".json")
        if marker.exists():
            record = json.loads(marker.read_text())
            if any(record[k] != item[k] for k in ("og", "uri", "etag")):
                raise ValueError("Partial fetch differs from frozen inventory")
            verify(cache_path(root, record), record)
            return record
        dest = progress / (key + ".download")
        record = {
            **fetch(client, item["uri"], dest, metadata={"ETag": item["etag"]}),
            "og": item["og"],
        }
        if record["bytes"] != item["listed_bytes"]:
            raise ValueError("FASTA download differs from listed size")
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
            if len(records) % 1000 == 0:
                print(f"Fetched {len(records):,}/{len(futures):,} FASTAs", flush=True)
    records.sort(key=lambda r: r["og"])
    index = root / INDEX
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
        total_source_bytes=sum(r["bytes"] for r in records),
    )
    write_json(root / LOCK, lock)
    return lock
