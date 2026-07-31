"""Resolve orthogroups for a pipeline run.

A single canonical entry point for "which OGs are we processing?". Used by
notebooks, scripts, and the orchestrator. Two input forms:

  * ``"all"`` — list NovelTree's `alignments/original/` prefix and return
    every OG ID parsed from the filenames.
  * path to a text file — one OG per line; ``#`` comments and blank lines
    skipped; warned-but-kept if any ID isn't in the canonical listing.

Listing the S3 prefix is cached at ``cfg.local_cache_dir / og_index.json``
with a 24-hour TTL so we don't repeatedly hammer S3.
"""

from __future__ import annotations
import argparse
import csv
import json
import logging
import os
import re
import sys
import uuid
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime
from pathlib import Path

import fsspec

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib import domain_common

logger = logging.getLogger(__name__)

OG_RE = re.compile(r"^OG\d{7}$")

#: Hard per-OG member ceiling. Above this the all-vs-all TM-align (O(N^2)) is
#: intractable on a single spot task (the largest OG, ~1969 members, is ~16 h
#: at 4 vCPU and would be spot-reclaimed mid-run). The orchestrator asserts this
#: BEFORE any per-OG task runs, so an accidental full-corpus / mis-specified list
#: fails fast instead of after hours. Hardcoded for now — joins the config sweep.
MAX_OG_MEMBERS = 700
# NovelTree filenames look like `OG#######.fa` or `OG#######_<tool>.fa`
# (e.g. OG0002186_famsa.fa). Capture the OG identifier itself.
_OG_FILENAME_RE = re.compile(r"^(OG\d{7})(?:_[A-Za-z0-9]+)?\.fa$")

CACHE_FILENAME = "og_index.json"
DEFAULT_TTL_SECONDS = 24 * 60 * 60  # 24 hours


def _cache_path(cfg: Config) -> Path:
    return cfg.local_cache_dir / CACHE_FILENAME


def _load_cached(cfg: Config, *, ttl: int) -> list[str] | None:
    p = _cache_path(cfg)
    if not p.exists():
        return None
    try:
        raw = json.loads(p.read_text())
        refreshed_at = datetime.fromisoformat(raw["refreshed_at"])
    except (json.JSONDecodeError, KeyError, ValueError):
        return None
    age = (datetime.now(UTC) - refreshed_at).total_seconds()
    if age > ttl:
        return None
    return list(raw["ogs"])


def _write_cache(cfg: Config, ogs: list[str]) -> None:
    """Write the OG index cache atomically (tmp + rename).

    Concurrent invocations on a cluster (e.g. multiple pipeline workers
    each calling `resolve_orthogroups` on cache-miss) would otherwise race
    on `write_text` and leave a half-written JSON. Atomic rename means the
    cache is either valid-prior or valid-new — never corrupt mid-write.
    The tmp file uses a PID suffix so two workers writing simultaneously
    don't trample each other's tempfile either.
    """
    p = _cache_path(cfg)
    p.parent.mkdir(parents=True, exist_ok=True)
    # PID + uuid suffix → unique even across threads within one process
    tmp = p.with_name(f"{p.name}.{os.getpid()}.{uuid.uuid4().hex[:8]}.partial")
    tmp.write_text(
        json.dumps(
            {
                "refreshed_at": datetime.now(UTC).isoformat(),
                "ttl_seconds": DEFAULT_TTL_SECONDS,
                "ogs": ogs,
            }
        )
    )
    os.replace(tmp, p)  # atomic on POSIX (same dir, same filesystem)


def _list_s3_ogs(prefix: str) -> list[str]:
    """List the S3 prefix and parse the OG ID from each filename."""
    fs = fsspec.filesystem("s3")
    entries = fs.ls(prefix, detail=False)
    ogs: set[str] = set()
    for entry in entries:
        name = entry.rstrip("/").split("/")[-1]
        m = _OG_FILENAME_RE.match(name)
        if m:
            ogs.add(m.group(1))
    return sorted(ogs)


def list_all_orthogroups(
    cfg: Config | None = None,
    *,
    refresh: bool = False,
    ttl: int = DEFAULT_TTL_SECONDS,
) -> list[str]:
    """Return every orthogroup present in the canonical NovelTree listing.

    Hits the local cache if it's fresh; lists S3 and refreshes the cache
    otherwise. Pass ``refresh=True`` to bypass the cache entirely.
    """
    cfg = cfg if cfg is not None else load_config()
    if not refresh:
        cached = _load_cached(cfg, ttl=ttl)
        if cached is not None:
            return cached
    ogs = _list_s3_ogs(cfg.noveltree_msa_prefix)
    _write_cache(cfg, ogs)
    return ogs


def resolve_orthogroups(
    spec: str | Path,
    *,
    cfg: Config | None = None,
    refresh: bool = False,
) -> list[str]:
    """Resolve a ``spec`` to a concrete list of OG IDs.

    * ``"all"`` -> :func:`list_all_orthogroups`
    * any other str / Path -> read the file, one OG per line; skip blanks
      and ``#`` comments; preserve order while de-duplicating; warn for IDs
      not in the canonical listing; raise ``ValueError`` if the result is
      empty.
    """
    cfg = cfg if cfg is not None else load_config()
    if isinstance(spec, str) and spec == "all":
        return list_all_orthogroups(cfg, refresh=refresh)

    path = Path(spec)
    if not path.exists():
        raise FileNotFoundError(f"orthogroup list {path!r} not found")

    seen: set[str] = set()
    ordered: list[str] = []
    for raw_line in path.read_text().splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        if not OG_RE.match(line):
            raise ValueError(f"{path}: invalid OG identifier {line!r}")
        if line in seen:
            continue
        seen.add(line)
        ordered.append(line)

    if not ordered:
        raise ValueError(f"{path}: no orthogroups found")

    canonical = set(list_all_orthogroups(cfg, refresh=refresh))
    missing = [og for og in ordered if og not in canonical]
    if missing:
        logger.warning(
            "%d orthogroup(s) in %s not found in canonical listing: %s",
            len(missing),
            path,
            ", ".join(missing[:10]) + (" ..." if len(missing) > 10 else ""),
        )
    return ordered


def _count_members(og: str, cfg: Config, *, ceiling: int) -> int:
    """Count sequences in an OG's NovelTree MSA, stopping once the count exceeds
    `ceiling`. The early exit bounds the read on giant alignments (we only need
    to know it's over the limit, not the exact size)."""
    uri = domain_common.msa_uri_for_orthogroup(og, cfg=cfg)
    n = 0
    with bio_io.open_for_read(uri, mode="r") as fh:
        for line in fh:
            if line.startswith(">"):
                n += 1
                if n > ceiling:
                    break
    return n


def assert_og_sizes_within_limit(
    ogs: list[str], cfg: Config, *, max_members: int = MAX_OG_MEMBERS
) -> None:
    """Pre-flight guard: raise ``ValueError`` if ANY OG exceeds `max_members`.

    Called by the orchestrator's RESOLVE_OGS (the root task) before the per-OG
    DAG, so an oversized OG — whose O(N^2) all-vs-all TM-align is intractable on
    a single spot task — aborts the whole run up front rather than after hours of
    partial work. Member counts are read in parallel with an early exit at the
    ceiling, so the check is cheap even on the full corpus."""
    over: dict[str, int] = {}
    with ThreadPoolExecutor(max_workers=16) as ex:
        futures = {ex.submit(_count_members, og, cfg, ceiling=max_members): og for og in ogs}
        for fut, og in ((f, futures[f]) for f in futures):
            if fut.result() > max_members:
                over[og] = 1
    if over:
        listed = ", ".join(sorted(over))
        raise ValueError(
            f"{len(over)} orthogroup(s) exceed the {max_members}-member ceiling and "
            f"cannot be run (all-vs-all TM-align is O(N^2) and intractable for them on "
            f"a single task): {listed}. Remove them from the OG list, or raise "
            f"MAX_OG_MEMBERS deliberately if you have a plan for the O(N^2) cost."
        )


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.orthogroups",
        description="Resolve a list of orthogroups and write them to a CSV.",
    )
    p.add_argument(
        "--orthogroups",
        default="all",
        help='Either "all" (default) or a path to a file with one OG per line.',
    )
    p.add_argument(
        "--config",
        type=Path,
        default=None,
        help="Path to pipeline.yaml (default: package-shipped pipeline.yaml).",
    )
    p.add_argument(
        "--refresh",
        action="store_true",
        help="Bypass the local cache and re-list S3.",
    )
    p.add_argument(
        "--out",
        type=Path,
        default=Path("og_list.csv"),
        help="Output CSV path (default: og_list.csv in cwd).",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = resolve_orthogroups(args.orthogroups, cfg=cfg, refresh=args.refresh)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(["orthogroup"])
        writer.writerows([og] for og in ogs)
    logger.info("Wrote %d orthogroup(s) to %s", len(ogs), args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
