"""Filesystem-agnostic I/O helpers.

Every read/write inside the pipeline goes through one of these so callers
don't care whether a URI points at S3 or the local filesystem. S3 writes
copy a uniquely named staged object into place after a successful close.
"""

from __future__ import annotations
import functools
import os
import shutil
import tempfile
import uuid
from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
from pathlib import Path
from typing import IO

import fsspec
from asp_core.artifacts import sha256

from aspergillus_bioutility.paths import is_s3


@dataclass
class _TaskWrites:
    run_root: str
    staging_root: str
    published: set[str]


_s3_outputs: ContextVar[_TaskWrites | None] = ContextVar("_s3_outputs", default=None)


@contextmanager
def collect_s3_outputs(run_root: str, staging_root: str) -> Iterator[set[str]]:
    """Record each task write in S3 staging before copying it to its canonical key."""
    task = _TaskWrites(run_root, staging_root, set())
    token = _s3_outputs.set(task)
    try:
        yield task.published
    finally:
        _s3_outputs.reset(token)


def _atomic_partial(path: Path) -> Path:
    """Return the tmp-file Path that pairs with `path` for atomic writes.

    Includes the writer's PID and a uuid so concurrent step executions never
    collide on the same partial file (matches the pipeline's pipeline.lock
    convention). The caller is expected to `os.replace(tmp, path)` after a
    successful write.
    """
    return path.with_suffix(f"{path.suffix}.{os.getpid()}.{uuid.uuid4().hex[:8]}.partial")


def atomic_write_text(path: Path, content: str, *, encoding: str = "utf-8") -> None:
    """Write `content` to `path` atomically: tmp + os.replace."""
    atomic_write_bytes(path, content.encode(encoding))


def atomic_write_bytes(path: Path, content: bytes) -> None:
    """Publish complete bytes at a local path."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = _atomic_partial(path)
    try:
        tmp.write_bytes(content)
        os.replace(tmp, path)
    except Exception:
        # If anything fails, leave nothing behind so the next run can retry cleanly.
        tmp.unlink(missing_ok=True)
        raise


def atomic_write_dataframe(
    df, path: Path, *, checksum: bool = False, **to_csv_kwargs
) -> str | None:
    """Write a CSV atomically and optionally return the checksum of the published bytes."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = _atomic_partial(path)
    try:
        df.to_csv(tmp, **to_csv_kwargs)
        digest = sha256(tmp) if checksum else None
        os.replace(tmp, path)
    except Exception:
        tmp.unlink(missing_ok=True)
        raise
    return digest


def mirror_file(local_path: Path, uri: str) -> None:
    """Copy an already-written local file to `uri` (S3 or local), byte-for-byte.

    The local file stays put — this mirrors, it does not move. The finishing
    steps use it to publish a durable copy of each result (summaries, triage,
    gallery) under the run's S3 prefix; the local tree they write to is otherwise
    the only copy, and it lives on an ephemeral head node under AWS Batch. Atomic
    on S3 via `open_for_write`.
    """
    local_path = Path(local_path)
    with open(local_path, "rb") as src, open_for_write(uri, mode="wb") as dst:
        dst.write(src.read())


def _fs(uri: str | Path):
    """Return the fsspec filesystem object that handles this URI."""
    protocol = "s3" if is_s3(uri) else "file"
    return fsspec.filesystem(protocol)


def exists(uri: str | Path) -> bool:
    """True if the object/file exists. Handles s3:// and local paths."""
    return _fs(uri).exists(str(uri))


@contextmanager
def open_for_read(uri: str | Path, mode: str = "r") -> Iterator[IO]:
    """Open a URI for reading. Caller is responsible for the resulting file-like."""
    with fsspec.open(str(uri), mode=mode) as f:
        yield f


@contextmanager
def open_for_write(uri: str | Path, mode: str = "w") -> Iterator[IO]:
    """Open a URI for writing with atomic-rename semantics on S3.

    On S3, copy a uniquely named staged object to the canonical key after a
    clean close. Nextflow retains the staged object until task finalization.
    For local paths, ensure the parent directory exists and open normally.
    """
    uri = str(uri)
    if is_s3(uri):
        fs = _fs(uri)
        task = _s3_outputs.get()
        if task is not None and not uri.startswith(task.run_root):
            task = None
        if task is None:
            partial = f"{uri}.{os.getpid()}.{uuid.uuid4().hex[:8]}.partial"
        else:
            relative = uri.removeprefix(task.run_root)
            partial = f"{task.staging_root}{uuid.uuid4().hex}/{relative}"
        try:
            with fsspec.open(partial, mode=mode) as f:
                yield f
        except Exception:
            # The copy never began. Discard any staged bytes if possible.
            try:
                fs.rm(partial)
            except Exception:
                pass
            raise
        if task is not None:
            # Keep the staged write until the task completes. This identifies
            # every key an interrupted attempt might have copied to S3.
            fs.copy(partial, uri)
            task.published.add(uri)
        else:
            try:
                fs.mv(partial, uri)
            except Exception:
                try:
                    fs.rm(partial)
                except Exception:
                    pass
                raise
    else:
        local_path = Path(uri)
        local_path.parent.mkdir(parents=True, exist_ok=True)
        with open(local_path, mode) as f:
            yield f


@contextmanager
def localised(uri: str | Path, *, write: bool = False) -> Iterator[Path]:
    """Yield a local Path that mirrors the contents at ``uri``.

    For local URIs, yields the original path directly (zero copy).
    For S3 URIs, downloads into a tempdir on entry, yields a local Path.
    If ``write=True`` and the block exits cleanly, uploads the (possibly
    modified) file back to ``uri`` with atomic-rename semantics.
    """
    uri = str(uri)
    if not is_s3(uri):
        local_path = Path(uri)
        if write:
            local_path.parent.mkdir(parents=True, exist_ok=True)
        yield local_path
        return

    fs = _fs(uri)
    tmpdir = Path(tempfile.mkdtemp(prefix="aspergillus_bioutility_"))
    local_path = tmpdir / Path(uri.split("/")[-1]).name
    try:
        if fs.exists(uri):
            fs.get(uri, str(local_path))
        yield local_path
        if write and local_path.exists():
            with open_for_write(uri, mode="wb") as out:
                with open(local_path, "rb") as src:
                    shutil.copyfileobj(src, out)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def listdir(uri_or_prefix: str | Path) -> list[str]:
    """Return basenames (not full URIs) of the immediate children of a directory or S3 prefix."""
    uri = str(uri_or_prefix)
    fs = _fs(uri)
    try:
        entries = fs.ls(uri, detail=False)
    except FileNotFoundError:
        return []
    return [e.rstrip("/").split("/")[-1] for e in entries]


@functools.lru_cache(maxsize=64)
def listdir_cached(uri_or_prefix: str) -> tuple[str, ...]:
    """Cached `listdir` — ONLY for prefixes that are read-only for the duration
    of a pipeline run.

    ⚠️  This `lru_cache` is process-global: it persists for the lifetime of the
    process and is shared by every caller within that process. (An earlier
    orchestrator executed steps in shared worker threads of one main process,
    so a single cache spanned every worker.) If you point
    this at a prefix that any step is *writing* to (e.g.
    the pipeline's own output prefix), concurrent readers will see a stale
    listing and miss artifacts written after the first call. That bit us once
    already (the audit pass introduced it on `paths.domain_fasta_dir`, which is
    `domain_splitting`'s output — see the `bio_io.listdir` callers in
    `domain_properties.find_domain_fastas` / `domain_rf.find_domain_fastas`
    that explicitly opt OUT).

    Safe use cases:
      * NovelTree-upstream MSA prefix (read-only for us)
      * NovelTree-upstream tree prefix
      * Any prefix you know won't gain new files during the run

    UNSAFE: any prefix the pipeline itself writes to.

    Returns a tuple so the cache stays hashable. Call
    `listdir_cached.cache_clear()` from tests that mutate the prefix.
    """
    return tuple(listdir(uri_or_prefix))
