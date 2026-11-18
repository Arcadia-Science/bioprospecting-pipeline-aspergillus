"""Verified S3 artifact access with an injected client; standard library only.

HEAD on each read checks remote identity. Listings are session-scoped; restart or
clear inventory to discover added names. Missing objects never use stale bytes.
"""

from __future__ import annotations
import hashlib
import json
import os
import shutil
import uuid
from pathlib import Path, PurePosixPath
from urllib.parse import urlsplit


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def default_cache():
    return Path(os.environ.get("ASP_ARTIFACT_CACHE", ".cache/post-run-artifacts")).expanduser()


def s3_location(uri: str) -> tuple[str, str]:
    parsed = urlsplit(uri)
    if parsed.scheme != "s3" or not parsed.netloc or parsed.query or parsed.fragment:
        raise ValueError(f"Expected an S3 URI, got {uri!r}")
    return parsed.netloc, parsed.path.lstrip("/")


def inventory(client, uri: str) -> list[str]:
    bucket, prefix = s3_location(uri.rstrip("/") + "/")
    return sorted(
        obj["Key"][len(prefix) :]
        for page in client.get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=prefix)
        for obj in page.get("Contents", [])
        if not obj["Key"].endswith("/")
    )


def head(client, uri: str) -> dict | None:
    bucket, key = s3_location(uri)
    try:
        return client.head_object(Bucket=bucket, Key=key)
    except Exception as exc:
        if str(getattr(exc, "response", {}).get("Error", {}).get("Code")) in {
            "404",
            "NoSuchKey",
            "NotFound",
        }:
            return None
        raise  # Access denied, throttling and transport errors are not missing data.


def fetch(client, uri: str, dest: Path, expected: dict | None = None, *, metadata=None) -> dict:
    """Stream an object atomically, pinning a version or an ETag precondition."""
    bucket, key = s3_location(uri)
    meta = (
        expected
        if expected is not None
        else (metadata if metadata is not None else head(client, uri))
    )
    if meta is None:
        raise FileNotFoundError(uri)
    request = {"Bucket": bucket, "Key": key}
    version = meta.get("version_id", meta.get("VersionId"))
    etag = meta.get("etag", meta.get("ETag"))
    if version and version != "null":
        request["VersionId"] = version
    elif etag:
        request["IfMatch"] = etag
    else:
        raise ValueError(f"No version or ETag recorded for {uri}")
    response = client.get_object(**request)
    dest.parent.mkdir(parents=True, exist_ok=True)
    partial = dest.with_name(dest.name + f".{uuid.uuid4().hex}.part")
    try:
        digest = hashlib.sha256()
        size = 0
        with response["Body"] as stream, partial.open("xb") as out:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
                size += len(chunk)
                out.write(chunk)
        if size != response["ContentLength"]:
            raise ValueError(f"Truncated download: {uri}")
        checksum = digest.hexdigest()
        if expected and (checksum != expected["sha256"] or size != expected["bytes"]):
            raise ValueError(f"Source differs from recorded content: {uri}")
        partial.replace(dest)
    finally:
        partial.unlink(missing_ok=True)
    return {
        "uri": uri,
        "version_id": response.get("VersionId"),
        "etag": response["ETag"],
        "last_modified": response["LastModified"].isoformat(),
        "bytes": size,
        "sha256": checksum,
    }


class ArtifactStore:
    """Cache immutable object revisions; keep current-object lookup explicit."""

    def __init__(self, client, cache):
        self.client, self.cache = client, Path(cache)
        self._inventories = {}
        self._indexes = {}

    def inventory(self, uri):
        uri = uri.rstrip("/")
        if uri not in self._inventories:
            self._inventories[uri] = inventory(self.client, uri)
        return list(self._inventories[uri])

    def matching(self, prefix_uri):
        """Full URIs under an exact key prefix (e.g. domain_properties/OG0000001_)."""
        key = ("prefix", prefix_uri)
        if key not in self._inventories:
            bucket, prefix = s3_location(prefix_uri)
            self._inventories[key] = sorted(
                f"s3://{bucket}/{obj['Key']}"
                for page in self.client.get_paginator("list_objects_v2").paginate(
                    Bucket=bucket, Prefix=prefix
                )
                for obj in page.get("Contents", [])
                if not obj["Key"].endswith("/")
            )
        return list(self._inventories[key])

    def files_by_stem(self, uri, suffix):
        """Index an inventory once per session; values are relative-path tuples."""
        key = (uri.rstrip("/"), suffix)
        if key not in self._indexes:
            groups = {}
            for relative in self.inventory(uri):
                path = PurePosixPath(relative)
                if path.suffix == suffix:
                    groups.setdefault(path.stem, []).append(relative)
            self._indexes[key] = {stem: tuple(paths) for stem, paths in groups.items()}
        return self._indexes[key]

    def clear_inventory(self):
        self._inventories.clear()
        self._indexes.clear()

    def get(self, uri, *, optional=False):
        meta = head(self.client, uri)
        if meta is None:
            if optional:
                return None
            raise FileNotFoundError(uri)
        identity = [
            uri,
            meta.get("VersionId"),
            meta.get("ETag"),
            meta.get("ContentLength"),
            str(meta.get("LastModified")),
        ]
        key = hashlib.sha256(json.dumps(identity).encode()).hexdigest()
        # Retain the extension for parsers, but never let source names create directories.
        suffix = Path(s3_location(uri)[1]).suffix
        path = self.cache / key[:2] / (key + suffix)
        record_path = path.with_name(path.name + ".json")
        if path.is_file() and record_path.is_file():
            record = json.loads(record_path.read_text())
            if path.stat().st_size == record["bytes"] and sha256(path) == record["sha256"]:
                return path, record
            raise ValueError(f"Cached artifact checksum mismatch: {uri}")
        record = fetch(self.client, uri, path, metadata=meta)
        temp = record_path.with_name(record_path.name + f".{uuid.uuid4().hex}.part")
        try:
            temp.write_text(json.dumps(record, sort_keys=True))
            temp.replace(record_path)
        finally:
            temp.unlink(missing_ok=True)
        return path, record

    def copy(self, uri, dest):
        path, record = self.get(uri)
        dest = Path(dest)
        dest.parent.mkdir(parents=True, exist_ok=True)
        temp = dest.with_name(dest.name + f".{uuid.uuid4().hex}.part")
        try:
            shutil.copyfile(path, temp)
            temp.replace(dest)
        finally:
            temp.unlink(missing_ok=True)
        return record
