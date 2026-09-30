"""Reserve a Nextflow run's S3 prefix; require -resume for an existing run."""

from __future__ import annotations
import argparse
import json
from datetime import UTC, datetime

import boto3
from botocore.exceptions import ClientError

from aspergillus_bioutility.config import Config, load_config

MARKER = "_nextflow_run.json"


def check_run_id(cfg: Config, *, session_id: str, resume: bool) -> None:
    # Nextflow supplies its actual resume state, not a user-defined --resume param.
    if resume:
        return

    s3 = boto3.client("s3")
    prefix = cfg.s3_prefix.rstrip("/") + "/"
    key = prefix + MARKER
    uri = f"s3://{cfg.s3_bucket}/{prefix}"

    def read_marker():
        try:
            obj = s3.get_object(Bucket=cfg.s3_bucket, Key=key)
        except ClientError as exc:
            if exc.response["Error"]["Code"] == "NoSuchKey":
                return None
            raise
        return json.loads(obj["Body"].read())

    def refuse(marker=None):
        prior_session = (marker or {}).get("session_id", "<SESSION_UUID>")
        raise ValueError(
            f"Run ID '{cfg.run_id}' already exists at {uri}. "
            "Refusing to reuse results without Nextflow's -resume flag. "
            "To continue it, rerun from its original launch directory "
            f"with -resume {prior_session} "
            "and the same inputs, image, and configuration; preserve its .nextflow cache. "
            "For a fresh analysis, choose a new --run_id."
        )

    marker = read_marker()
    if marker is not None:
        # A Batch retry of this very preflight is not a new pipeline launch.
        if marker.get("session_id") == session_id:
            return
        refuse(marker)

    # Detect older runs without a marker too. An uploaded input/provenance bundle
    # does not mean analysis has started. Delimiter avoids listing every artifact.
    pages = s3.get_paginator("list_objects_v2").paginate(
        Bucket=cfg.s3_bucket, Prefix=prefix, Delimiter="/"
    )
    for page in pages:
        if any(obj["Key"] != prefix for obj in page.get("Contents", [])) or any(
            entry["Prefix"] != prefix + "provenance/" for entry in page.get("CommonPrefixes", [])
        ):
            refuse()

    marker = {
        "run_id": cfg.run_id,
        "session_id": session_id,
        "created_utc": datetime.now(UTC).isoformat(),
    }
    try:
        # Two simultaneous fresh launches must not both claim the same run ID.
        s3.put_object(
            Bucket=cfg.s3_bucket,
            Key=key,
            Body=json.dumps(marker).encode(),
            ContentType="application/json",
            IfNoneMatch="*",
        )
    except ClientError as exc:
        if exc.response["Error"]["Code"] != "PreconditionFailed":
            raise
        prior = read_marker()
        if prior is None or prior.get("session_id") != session_id:
            refuse(prior)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--session-id", required=True)
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)
    cfg = load_config(args.config, run_id_override=args.run_id)
    try:
        check_run_id(cfg, session_id=args.session_id, resume=args.resume)
    except ValueError as exc:
        parser.exit(1, f"ERROR: {exc}\n")


if __name__ == "__main__":
    main()
