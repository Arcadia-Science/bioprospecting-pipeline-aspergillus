"""Record Nextflow task outputs on S3 and validate them before cache reuse."""

from __future__ import annotations
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from importlib import import_module
from pathlib import Path

import boto3
from botocore.config import Config as S3Config

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config


def _receipt_prefix(run_prefix: str, session_id: str) -> str:
    return f"{run_prefix.rstrip('/')}/_nextflow_outputs/{session_id}/"


def _record_outputs(s3, cfg: Config, session_id: str, task: str, uris: set[str]) -> None:
    root = paths.run_root(cfg) + "/"
    keys = sorted(
        uri.removeprefix(f"s3://{cfg.s3_bucket}/") for uri in uris if uri.startswith(root)
    )
    if not keys:
        return

    def revision(key: str) -> str:
        return s3.head_object(Bucket=cfg.s3_bucket, Key=key)["ETag"]

    with ThreadPoolExecutor(max_workers=8) as pool:
        outputs = dict(zip(keys, pool.map(revision, keys), strict=True))
    s3.put_object(
        Bucket=cfg.s3_bucket,
        Key=f"{_receipt_prefix(cfg.s3_prefix, session_id)}{task}.json",
        Body=json.dumps(outputs).encode(),
        ContentType="application/json",
    )


def validate_outputs(s3, cfg: Config, session_id: str) -> None:
    """Compare receipt ETags to the current run's objects via paginated listings."""
    bucket = cfg.s3_bucket
    run_prefix = cfg.s3_prefix.rstrip("/") + "/"
    receipt_prefix = _receipt_prefix(run_prefix, session_id)
    paginator = s3.get_paginator("list_objects_v2")

    def read_receipt(key: str) -> dict[str, str]:
        with s3.get_object(Bucket=bucket, Key=key)["Body"] as body:
            return json.load(body)

    expected: dict[str, str] = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        for page in paginator.paginate(Bucket=bucket, Prefix=receipt_prefix):
            keys = (obj["Key"] for obj in page.get("Contents", []))
            for receipt in pool.map(read_receipt, keys):
                for key, etag in receipt.items():
                    if expected.setdefault(key, etag) != etag:
                        raise ValueError(
                            f"Conflicting Nextflow output receipts for s3://{bucket}/{key}"
                        )
    if not expected:
        return  # Older sessions and runs that have yet to publish work.

    def refuse(key: str, problem: str) -> None:
        raise ValueError(
            f"Recorded Nextflow output {problem}: s3://{bucket}/{key}. "
            "Restore the original object or start a fresh run with a new --run_id."
        )

    for page in paginator.paginate(Bucket=bucket, Prefix=run_prefix):
        for obj in page.get("Contents", []):
            key = obj["Key"]
            etag = expected.pop(key, None)
            if etag is not None and etag != obj["ETag"]:
                refuse(key, "changed")
    if expected:
        refuse(min(expected), "is missing")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--session-id", required=True)
    parser.add_argument("--task", required=True)
    parser.add_argument(
        "module",
        choices=("run_step", "aggregate_step", "triage_outliers", "figure_og", "figures_aggregate"),
    )
    parser.add_argument("args", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    task = import_module(f"aspergillus_bioutility.steps.{args.module}")
    cfg = load_config(args.config, run_id_override=args.run_id)
    with bio_io.collect_s3_outputs() as outputs:
        status = task.main(["--config", str(args.config), "--run-id", args.run_id, *args.args])
    if status == 0 and outputs:
        s3 = boto3.client("s3", config=S3Config(max_pool_connections=8))
        _record_outputs(s3, cfg, args.session_id, args.task, outputs)
    return status


if __name__ == "__main__":
    raise SystemExit(main())
