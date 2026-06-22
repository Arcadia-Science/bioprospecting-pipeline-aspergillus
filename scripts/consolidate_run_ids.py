"""Consolidate scattered pipeline outputs into one canonical run_id prefix.

Each commit changes the auto-generated `run_id` (it's `YYYY_MM_<git_short_sha>`),
which means an analysis run that spans multiple commits ends up sprinkling its
S3 outputs across multiple prefixes. The figures notebook + triage step both
read via `paths.*` resolvers tied to the *current* `run_id`, so anything that
landed under an older prefix becomes invisible.

This script does a server-side copy of every object under each source prefix
into one target prefix, idempotently (skips destinations that already exist).
After running, edit `pipeline.yaml` to pin `run_id` to the consolidated value
so future invocations stay there.

Usage::

    python scripts/consolidate_run_ids.py \\
        --target 2026_06_consolidated \\
        --source 2026_06_4151106 2026_06_a431e39 2026_06_c10de39 2026_06_3fd6fd8 \\
        --dry-run

Then run for real (drop `--dry-run`).
"""

from __future__ import annotations
import argparse
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import boto3
import yaml
from botocore.config import Config as BotoConfig


def _load_bucket_and_prefix() -> tuple[str, str]:
    """Read bucket + pipeline prefix from `pipeline_refactor/pipeline.yaml`.

    The YAML's `s3.prefix` carries the `{run_id}` placeholder; strip everything
    from `/{run_id}` onwards to recover the literal pipeline prefix (e.g.
    `aspergillus_bioutility_pipeline`). Reading the raw YAML — rather than
    going through `load_config()` — sidesteps the auto-resolution of `run_id`,
    which would require an env+lock file this script doesn't care about.
    """
    yaml_path = Path(__file__).resolve().parent.parent / "pipeline_refactor" / "pipeline.yaml"
    raw = yaml.safe_load(yaml_path.read_text())
    bucket = raw["s3"]["bucket"]
    prefix_template: str = raw["s3"]["prefix"]
    base = prefix_template.split("/{run_id}", 1)[0]
    if base == prefix_template:
        raise ValueError(
            f"pipeline.yaml s3.prefix={prefix_template!r} doesn't contain "
            "'/{run_id}' — can't derive the consolidation base prefix."
        )
    return bucket, base


BUCKET, PIPELINE_PREFIX = _load_bucket_and_prefix()


def _s3_client():
    # Generous connection pool — copy_object is fast and we want lots of
    # parallel calls in flight.
    return boto3.client("s3", config=BotoConfig(max_pool_connections=64))


def list_all_keys(s3, source_prefix: str) -> list[str]:
    """List every key under `aspergillus_bioutility_pipeline/<source_prefix>/`."""
    full = f"{PIPELINE_PREFIX}/{source_prefix}/"
    keys: list[str] = []
    paginator = s3.get_paginator("list_objects_v2")
    for page in paginator.paginate(Bucket=BUCKET, Prefix=full):
        for obj in page.get("Contents", []):
            keys.append(obj["Key"])
    return keys


def head_exists(s3, key: str) -> bool:
    """True if the object exists at `key`. False on 404."""
    try:
        s3.head_object(Bucket=BUCKET, Key=key)
        return True
    except s3.exceptions.ClientError as exc:
        if exc.response.get("Error", {}).get("Code") in ("404", "NoSuchKey", "NotFound"):
            return False
        raise


def copy_one(s3, src_key: str, dst_key: str, *, overwrite: bool) -> tuple[str, str]:
    """Server-side copy. Returns (status, key)."""
    if not overwrite and head_exists(s3, dst_key):
        return ("skip-exists", dst_key)
    s3.copy_object(
        Bucket=BUCKET,
        Key=dst_key,
        CopySource={"Bucket": BUCKET, "Key": src_key},
    )
    return ("copied", dst_key)


def consolidate(
    *,
    target: str,
    sources: list[str],
    workers: int = 32,
    overwrite: bool = False,
    dry_run: bool = False,
) -> None:
    s3 = _s3_client()
    target_prefix = f"{PIPELINE_PREFIX}/{target}/"
    print(f"Target: s3://{BUCKET}/{target_prefix}")
    print(f"Sources: {sources}")
    print()

    grand_total = 0
    grand_copied = 0
    grand_skipped = 0
    grand_errors = 0

    for source in sources:
        if source == target:
            print(f"[{source}] skipping (== target)")
            continue
        src_prefix = f"{PIPELINE_PREFIX}/{source}/"
        print(f"[{source}] listing s3://{BUCKET}/{src_prefix} ...")
        t0 = time.time()
        src_keys = list_all_keys(s3, source)
        print(f"[{source}] {len(src_keys)} objects in {time.time() - t0:.1f}s")

        if dry_run:
            sample = src_keys[:5]
            print(f"[{source}] DRY-RUN — would copy {len(src_keys)} objects. First few:")
            for k in sample:
                print(f"  s3://{BUCKET}/{k}  ->  {k.replace(src_prefix, target_prefix, 1)}")
            grand_total += len(src_keys)
            continue

        copied = skipped = errors = 0
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futures = {}
            for src_key in src_keys:
                # Replace the source run_id segment with the target.
                # src_key:  aspergillus_bioutility_pipeline/<source>/<rest>
                # dst_key:  aspergillus_bioutility_pipeline/<target>/<rest>
                dst_key = src_key.replace(src_prefix, target_prefix, 1)
                if dst_key == src_key:
                    # No-op (shouldn't happen if source != target)
                    continue
                futures[pool.submit(copy_one, s3, src_key, dst_key, overwrite=overwrite)] = (
                    src_key,
                    dst_key,
                )
            done = 0
            for fut in as_completed(futures):
                done += 1
                try:
                    status, _ = fut.result()
                except Exception as exc:  # noqa: BLE001
                    errors += 1
                    src_key, _ = futures[fut]
                    print(f"  ERROR copying {src_key}: {type(exc).__name__}: {exc}")
                    continue
                if status == "copied":
                    copied += 1
                else:
                    skipped += 1
                if done % 500 == 0:
                    print(
                        f"  progress: {done}/{len(futures)} "
                        f"(copied={copied}, skipped={skipped}, errors={errors})"
                    )

        print(
            f"[{source}] done: copied={copied}, skipped-already-present={skipped}, "
            f"errors={errors}  ({time.time() - t0:.1f}s total)"
        )
        grand_total += len(src_keys)
        grand_copied += copied
        grand_skipped += skipped
        grand_errors += errors

    print()
    print("=" * 60)
    if dry_run:
        print(f"DRY-RUN summary: would copy up to {grand_total} objects.")
    else:
        print(
            f"FINISHED: scanned {grand_total} objects, "
            f"copied {grand_copied}, skipped (already present) {grand_skipped}, "
            f"errors {grand_errors}"
        )


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument(
        "--target", required=True,
        help="Target run_id (the consolidated prefix). e.g. 2026_06_consolidated",
    )
    p.add_argument(
        "--source", nargs="+", required=True,
        help="Source run_ids to copy from (space-separated).",
    )
    p.add_argument(
        "--workers", type=int, default=32,
        help="Parallel copy_object workers (default 32).",
    )
    p.add_argument(
        "--overwrite", action="store_true",
        help="Overwrite destinations that already exist (default: skip).",
    )
    p.add_argument(
        "--dry-run", action="store_true",
        help="List what would be copied without actually copying.",
    )
    args = p.parse_args(argv)

    consolidate(
        target=args.target,
        sources=args.source,
        workers=args.workers,
        overwrite=args.overwrite,
        dry_run=args.dry_run,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
