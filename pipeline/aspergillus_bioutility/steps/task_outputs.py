"""Record Nextflow task outputs on S3 and validate them before cache reuse."""

from __future__ import annotations
import argparse
import json
from concurrent.futures import ThreadPoolExecutor
from importlib import import_module
from pathlib import Path

import boto3
from botocore.config import Config as S3Config
from botocore.exceptions import ClientError

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config


def _receipt_prefix(run_prefix: str, session_id: str) -> str:
    return f"{run_prefix.rstrip('/')}/_nextflow_outputs/{session_id}/"


def _staging_prefix(cfg: Config, session_id: str, task: str) -> str:
    return f"{cfg.s3_prefix.rstrip('/')}/_nextflow_staging/{session_id}/{task}/"


def _remove_objects(s3, bucket: str, keys: set[str]) -> None:
    ordered = sorted(keys)
    for offset in range(0, len(ordered), 1000):
        response = s3.delete_objects(
            Bucket=bucket,
            Delete={
                "Objects": [{"Key": key} for key in ordered[offset : offset + 1000]],
                "Quiet": True,
            },
        )
        if errors := response.get("Errors"):
            key, code = errors[0]["Key"], errors[0]["Code"]
            raise OSError(f"Could not remove replaced task output s3://{bucket}/{key}: {code}")


def _write_receipt(s3, bucket: str, key: str, record: dict) -> None:
    s3.put_object(
        Bucket=bucket, Key=key, Body=json.dumps(record).encode(), ContentType="application/json"
    )


def _pending_cleanup(record: dict, run_prefix: str, staging_prefix: str) -> dict | None:
    pending = record.get("pending_cleanup")
    if not isinstance(pending, dict):
        return None
    if (
        any(not key.startswith(run_prefix) for key in (*pending["obsolete"], *pending["outputs"]))
        or any(not key.startswith(staging_prefix) for key in pending["staged"])
        or set(pending["obsolete"]).intersection(pending["outputs"])
    ):
        raise ValueError(f"Invalid Nextflow cleanup receipt for {staging_prefix}")
    return pending


def _complete_cleanup(s3, bucket: str, receipt_key: str, pending: dict) -> None:
    _remove_objects(s3, bucket, set(pending["obsolete"]) | set(pending["staged"]))
    _write_receipt(s3, bucket, receipt_key, pending["outputs"])


def _finish_outputs(s3, cfg: Config, session_id: str, task: str, uris: set[str]) -> None:
    """Keep only this attempt's outputs before Nextflow releases its dependent tasks."""
    bucket = cfg.s3_bucket
    run_prefix = cfg.s3_prefix.rstrip("/") + "/"
    receipt_key = f"{_receipt_prefix(run_prefix, session_id)}{task}.json"
    staging_prefix = _staging_prefix(cfg, session_id, task)
    keys = {uri.removeprefix(f"s3://{bucket}/") for uri in uris}
    staged = {
        obj["Key"]
        for page in s3.get_paginator("list_objects_v2").paginate(
            Bucket=bucket, Prefix=staging_prefix
        )
        for obj in page.get("Contents", [])
    }
    attempted = {run_prefix + key.removeprefix(staging_prefix).split("/", 1)[1] for key in staged}
    try:
        with s3.get_object(Bucket=bucket, Key=receipt_key)["Body"] as body:
            record = json.load(body)
    except ClientError as exc:
        if exc.response["Error"]["Code"] != "NoSuchKey":
            raise
        record = {}
    pending = _pending_cleanup(record, run_prefix, staging_prefix)
    previous = (
        set(record) if pending is None else set(pending["outputs"]) | set(pending["obsolete"])
    )
    if any(not key.startswith(run_prefix) for key in previous):
        raise ValueError(f"Nextflow output receipt contains an object outside {run_prefix}")
    if not (keys or staged or record):
        return

    def revision(key: str) -> str:
        return s3.head_object(Bucket=bucket, Key=key)["ETag"]

    ordered = sorted(keys)
    with ThreadPoolExecutor(max_workers=8) as pool:
        outputs = dict(zip(ordered, pool.map(revision, ordered), strict=True))
    # The gene-name cache accumulates successful lookups across triage attempts.
    cache_key = paths.uniprot_cache_s3(cfg=cfg).removeprefix(f"s3://{bucket}/")
    obsolete = (attempted | previous) - keys - {cache_key}
    if obsolete:
        pending = {"outputs": outputs, "obsolete": sorted(obsolete), "staged": sorted(staged)}
        _write_receipt(s3, bucket, receipt_key, {"pending_cleanup": pending})
        _complete_cleanup(s3, bucket, receipt_key, pending)
    else:
        _write_receipt(s3, bucket, receipt_key, outputs)
        _remove_objects(s3, bucket, staged)


def validate_outputs(s3, cfg: Config, session_id: str) -> None:
    """Validate retained S3 outputs and complete any interrupted cleanup."""
    bucket = cfg.s3_bucket
    run_prefix = cfg.s3_prefix.rstrip("/") + "/"
    receipt_prefix = _receipt_prefix(run_prefix, session_id)
    paginator = s3.get_paginator("list_objects_v2")

    def read_receipt(key: str) -> tuple[str, dict, dict | None]:
        with s3.get_object(Bucket=bucket, Key=key)["Body"] as body:
            record = json.load(body)
        task = key.removeprefix(receipt_prefix).removesuffix(".json")
        pending = _pending_cleanup(record, run_prefix, _staging_prefix(cfg, session_id, task))
        return key, record if pending is None else pending["outputs"], pending

    expected: dict[str, str] = {}
    pending_receipts = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        for page in paginator.paginate(Bucket=bucket, Prefix=receipt_prefix):
            keys = (obj["Key"] for obj in page.get("Contents", []))
            for receipt_key, receipt, pending in pool.map(read_receipt, keys):
                for key, etag in receipt.items():
                    if expected.setdefault(key, etag) != etag:
                        raise ValueError(
                            f"Conflicting Nextflow output receipts for s3://{bucket}/{key}"
                        )
                if pending is not None:
                    pending_receipts[receipt_key] = pending
    if not expected and not pending_receipts:
        return  # Older sessions and runs that have yet to publish work.
    for pending in pending_receipts.values():
        if conflicts := expected.keys() & pending["obsolete"]:
            raise ValueError(f"Conflicting Nextflow cleanup for s3://{bucket}/{min(conflicts)}")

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
    for receipt_key, pending in pending_receipts.items():
        _complete_cleanup(s3, bucket, receipt_key, pending)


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
    staging_prefix = _staging_prefix(cfg, args.session_id, args.task)
    with bio_io.collect_s3_outputs(
        paths.run_root(cfg) + "/", f"s3://{cfg.s3_bucket}/{staging_prefix}"
    ) as outputs:
        status = task.main(["--config", str(args.config), "--run-id", args.run_id, *args.args])
    if status == 0:
        s3 = boto3.client("s3", config=S3Config(max_pool_connections=8))
        _finish_outputs(s3, cfg, args.session_id, args.task, outputs)
    return status


if __name__ == "__main__":
    raise SystemExit(main())
