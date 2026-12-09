"""Reserve a Nextflow run's S3 prefix; require -resume for an existing run."""

from __future__ import annotations
import argparse
import json
import logging
from datetime import UTC, datetime
from pathlib import Path

import boto3
from botocore.exceptions import ClientError

from aspergillus_bioutility.config import VALID_MODES, Config, load_config

MARKER = "_nextflow_run.json"
logger = logging.getLogger(__name__)


def check_run_id(cfg: Config, *, session_id: str, resume: bool, mode: str | None = None) -> None:
    mode = cfg.mode if mode is None else mode
    fingerprint = cfg.fingerprint()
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

    def validate(marker: dict) -> None:
        if marker.get("run_id", cfg.run_id) != cfg.run_id:
            raise ValueError(f"The run ID in the marker at {uri} differs from {cfg.run_id!r}.")
        if "config_hash" not in marker:
            logger.warning("Run at %s predates resume validation. Use its original settings.", uri)
            return
        if marker["config_hash"] != fingerprint or marker.get("mode") != mode:
            raise ValueError(
                f"Configuration or mode changed for the run at {uri}. "
                "Restore the original configuration and mode to resume, "
                "or choose a new --run_id."
            )

    marker = read_marker()
    if marker is not None:
        if marker.get("session_id") == session_id:
            # A Batch retry of this preflight uses the same Nextflow session.
            validate(marker)
            return
        if resume:
            raise ValueError(
                f"The run at {uri} belongs to another Nextflow session. "
                f"Resume its original session with -resume {marker.get('session_id')}."
            )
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
            if resume:
                logger.warning(
                    "Run at %s has legacy outputs without a run marker. Use its original settings.",
                    uri,
                )
                return
            refuse()

    if resume:
        raise ValueError(
            f"No existing run to resume at {uri}. Restore the original destination and "
            "run ID, or start a fresh run without -resume."
        )

    marker = {
        "run_id": cfg.run_id,
        "session_id": session_id,
        "config_hash": fingerprint,
        "mode": mode,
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
        validate(prior)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", required=True)
    parser.add_argument("--run-id", required=True)
    parser.add_argument("--session-id", required=True)
    parser.add_argument("--mode", choices=sorted(VALID_MODES))
    parser.add_argument("--settings-out", type=Path)
    parser.add_argument("--settings-only", action="store_true", help="Resolve settings without S3.")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)
    cfg = load_config(args.config, run_id_override=args.run_id)
    mode = args.mode or cfg.mode
    try:
        if not args.settings_only:
            check_run_id(cfg, session_id=args.session_id, resume=args.resume, mode=mode)
    except ValueError as exc:
        parser.exit(1, f"ERROR: {exc}\n")
    if args.settings_out is not None:
        args.settings_out.write_text(
            json.dumps({"mode": mode, "max_per_og": cfg.analysis.presentation.max_per_og})
        )


if __name__ == "__main__":
    main()
