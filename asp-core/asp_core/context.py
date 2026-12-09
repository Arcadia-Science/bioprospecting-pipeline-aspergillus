"""Shared run/domain identities. Standard library only; callers own I/O clients."""

from __future__ import annotations
import hashlib
import re
from dataclasses import asdict, dataclass
from pathlib import Path
from urllib.parse import urlsplit

from . import layout


@dataclass(frozen=True)
class DomainId:
    number: int
    copy: int | None = None

    def __post_init__(self):
        if self.number < 1 or (self.copy is not None and self.copy < 1):
            raise ValueError("Domain and copy numbers must be positive")

    @classmethod
    def parse(cls, value: int | str) -> DomainId:
        match = re.fullmatch(r"(?:domain)?([1-9]\d*)(?:_copy([1-9]\d*))?", str(value))
        if not match:
            raise ValueError(f"Invalid domain identifier: {value!r}")
        return cls(int(match[1]), int(match[2]) if match[2] else None)

    @property
    def label(self) -> str:
        return f"domain{self.number}" + (f"_copy{self.copy}" if self.copy is not None else "")


@dataclass(frozen=True)
class RunContext:
    run_id: str
    run_root: str
    resolved_from: str = "explicit"
    schema_version: int = 1

    @classmethod
    def from_value(cls, value: str, *, resolved_from="explicit", run_id=None) -> RunContext:
        """Resolve a run name or URI. Provenance can supply the ID for a full URI."""
        value = value.strip().rstrip("/")
        if value.startswith("s3://"):
            uri = urlsplit(value)
            parts = uri.path.lstrip("/").split("/")
            if (
                not uri.netloc
                or uri.query
                or uri.fragment
                or any(p in {"", ".", ".."} for p in parts)
            ):
                raise ValueError("Specify a complete S3 run prefix")
            if run_id is None:
                return cls(parts[-1], value, resolved_from)
            root = value
        else:
            if run_id is not None and run_id != value:
                raise ValueError("Run ID and name disagree")
            root, run_id = layout.run_root(value), value
        if (
            not isinstance(run_id, str)
            or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", run_id)
            or run_id in {"auto", "latest"}
        ):
            raise ValueError("Choose an explicit run ID or S3 run prefix")
        return cls(run_id, root, resolved_from)

    def to_dict(self) -> dict:
        return asdict(self)

    def cache_directory(self, base: Path | str) -> Path:
        # Root rather than run basename: two buckets may use the same run ID.
        digest = hashlib.sha256(self.run_root.encode()).hexdigest()
        return Path(base) / "runs" / digest


def explicit_run_id(value: str | None) -> str | None:
    """Validate consumers that currently accept conventional run IDs only."""
    if value is None or not value.strip():
        return None
    context = RunContext.from_value(value)
    if context.run_root != layout.run_root(context.run_id):
        raise ValueError("This entry point requires a run ID under the configured default root")
    return context.run_id


def resolve_run(*, explicit=None, environment=None, recorded=None, discover=None) -> RunContext:
    """Resolve once; recorded context pins a saved workflow across later sessions."""
    context = None
    for value, source in ((explicit, "explicit"), (environment, "environment")):
        if value and value.strip():
            context = RunContext.from_value(value, resolved_from=source)
            break
    if recorded:
        if recorded.get("schema_version") != 1:
            raise ValueError("Unsupported run context schema")
        if not recorded.get("run_id"):
            raise ValueError("Saved run context is missing its run ID")
        saved = RunContext.from_value(
            recorded["run_root"], resolved_from="recorded", run_id=recorded["run_id"]
        )
        if context and context.run_root != saved.run_root:
            raise ValueError("Requested run differs from the saved report context")
        if context and not value.strip().startswith("s3://"):
            if context.run_id != saved.run_id:
                raise ValueError("Recorded run ID and requested name disagree")
        context = (
            RunContext(saved.run_id, saved.run_root, context.resolved_from) if context else saved
        )
    if context is None and discover:
        value = discover()
        if value:
            context = RunContext.from_value(value, resolved_from="discovered")
    if context is None:
        raise ValueError("Could not resolve run; pass --run-id or set OUTLIER_RUN_ID")
    return context


def latest_published_run(client) -> str | None:
    """Newest Tier-1 object, matching MCP discovery; client is injected, not imported."""
    uri = urlsplit(layout.run_root(""))
    root = uri.path.lstrip("/").rstrip("/") + "/"
    pages = client.get_paginator("list_objects_v2").paginate(
        Bucket=uri.netloc, Prefix=root, Delimiter="/"
    )
    candidates = [
        cp["Prefix"].rstrip("/").rsplit("/", 1)[-1]
        for page in pages
        for cp in page.get("CommonPrefixes", [])
    ]
    newest = None
    for run in sorted(candidates):
        explicit_run_id(run)
        try:
            head = client.head_object(
                Bucket=uri.netloc, Key=f"{root}{run}/{layout.outlier_summary_key()}"
            )
        except Exception as exc:
            # Only missing unpublished summaries may be ignored. Permission and
            # transport failures must not select an arbitrary incomplete subset.
            response = getattr(exc, "response", {})
            if str(response.get("Error", {}).get("Code")) in {"404", "NoSuchKey", "NotFound"}:
                continue
            raise
        candidate = (head["LastModified"], run)
        if newest is None or candidate > newest:
            newest = candidate
    return newest[1] if newest else None
