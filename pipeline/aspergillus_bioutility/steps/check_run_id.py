"""Reserve a Nextflow run's S3 prefix; require -resume for an existing run."""

from __future__ import annotations
import argparse
import json
import logging
from datetime import UTC, datetime
from hashlib import sha256
from pathlib import Path

import boto3
from asp_core.artifacts import sha256 as file_sha256
from botocore.exceptions import ClientError

from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import VALID_MODES, Config, load_config
from aspergillus_bioutility.steps.task_outputs import validate_outputs

MARKER = "_nextflow_run.json"
logger = logging.getLogger(__name__)


def _reference_inputs(cfg: Config) -> dict:
    """Describe the worker's actual local reference inputs."""
    db = cfg.cath_db_local
    db_files = sorted(
        p
        for p in db.parent.glob(f"{db.name}*")
        if p.is_file() and (p == db or p.name[len(db.name)] in "._")
    )
    catalog_files = sorted(cfg.afdb_present_genes_dir.glob("*_present_genes.txt"))
    fingerprints = {}
    for file in [*db_files, *catalog_files, cfg.cath_domain_list_local]:
        if file.is_file():
            resolved = file.resolve()
            if resolved not in fingerprints:
                fingerprints[resolved] = file_sha256(resolved)
    return {
        "cath_db": [str(db.resolve()), {p.name: fingerprints[p.resolve()] for p in db_files}],
        "cath_domains": [
            str(cfg.cath_domain_list_local.resolve()),
            fingerprints.get(cfg.cath_domain_list_local.resolve()),
        ],
        "afdb_catalog": [
            str(cfg.afdb_present_genes_dir.resolve()),
            {p.name: fingerprints[p.resolve()] for p in catalog_files if p.is_file()},
        ],
    }


def check_run_id(
    cfg: Config,
    *,
    session_id: str,
    resume: bool,
    mode: str | None = None,
    cohort_hash: str | None = None,
    cohort: list[str] | None = None,
    expected_root: str | None = None,
    allow_legacy_resume: bool = False,
    worker_image: str | None = None,
) -> None:
    mode = cfg.mode if mode is None else mode
    fingerprint = cfg.fingerprint()
    root = paths.run_root(cfg)
    if expected_root and root != expected_root:
        raise ValueError(f"This Nextflow session belongs to {expected_root}; requested {root}.")
    prefix = cfg.s3_prefix.rstrip("/") + "/"
    key = prefix + MARKER
    uri = root + "/"
    s3 = boto3.client("s3")

    def current_inputs():
        return {
            "orthogroups": cohort_hash,
            "references": _reference_inputs(cfg),
            "worker_image": worker_image,
        }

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
        if "inputs" not in marker:
            logger.warning("Run at %s has no recorded cohort or reference checksums.", uri)
        elif marker["inputs"] != current_inputs():
            raise ValueError(
                f"The orthogroup list, reference data, or worker image changed for {uri}. "
                "Restore the original inputs or choose a new --run_id."
            )

    marker = read_marker()
    if marker is not None:
        if marker.get("session_id") == session_id:
            # A Batch retry of this preflight uses the same Nextflow session.
            validate(marker)
            if cohort is not None and not marker.get("cohort_size_validated"):
                orthogroups.assert_og_sizes_within_limit(cohort, cfg)
            if resume:
                validate_outputs(s3, cfg, session_id)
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
                if not allow_legacy_resume:
                    raise ValueError(
                        f"Run at {uri} has outputs but no Nextflow run marker. For an older "
                        "session with no recorded destination, use --allow_legacy_resume true "
                        "after checking the original run ID and settings."
                    )
                logger.warning(
                    "Run at %s has legacy outputs without a run marker. Use its original settings.",
                    uri,
                )
                if cohort is not None:
                    orthogroups.assert_og_sizes_within_limit(cohort, cfg)
                validate_outputs(s3, cfg, session_id)
                return
            refuse()

    if resume:
        raise ValueError(
            f"No existing run to resume at {uri}. Restore the original destination and "
            "run ID, or start a fresh run without -resume."
        )

    if cohort is not None:
        orthogroups.assert_og_sizes_within_limit(cohort, cfg)
    marker = {
        "run_id": cfg.run_id,
        "session_id": session_id,
        "config_hash": fingerprint,
        "mode": mode,
        "inputs": current_inputs(),
        "cohort_size_validated": cohort is not None,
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
    parser.add_argument("--orthogroups")
    parser.add_argument("--ogs-out", type=Path)
    parser.add_argument("--base-dir", type=Path)
    parser.add_argument("--repo-root", type=Path)
    parser.add_argument("--expected-root")
    parser.add_argument("--worker-image")
    parser.add_argument("--allow-legacy-resume", action="store_true")
    parser.add_argument("--resume", action="store_true")
    args = parser.parse_args(argv)
    if (args.orthogroups is None) != (args.ogs_out is None):
        parser.error("--orthogroups and --ogs-out must be supplied together")
    cfg = load_config(args.config, run_id_override=args.run_id, base_dir=args.base_dir)
    mode = args.mode or cfg.mode
    cohort = None
    ogs = None
    try:
        if not args.settings_only:
            if args.orthogroups is not None:
                spec = args.orthogroups
                if spec != "all" and not spec.startswith("s3://") and args.repo_root:
                    spec = str(args.repo_root / spec)
                ogs = orthogroups.resolve_orthogroups(spec, cfg=cfg, refresh=spec == "all")
                cohort = "".join(f"{og}\n" for og in ogs)
            check_run_id(
                cfg,
                session_id=args.session_id,
                resume=args.resume,
                mode=mode,
                cohort_hash=sha256(cohort.encode()).hexdigest() if cohort is not None else None,
                cohort=ogs,
                expected_root=args.expected_root,
                allow_legacy_resume=args.allow_legacy_resume,
                worker_image=args.worker_image,
            )
    except ValueError as exc:
        parser.exit(1, f"ERROR: {exc}\n")
    if cohort is not None:
        args.ogs_out.write_text(cohort)
    if args.settings_out is not None:
        args.settings_out.write_text(
            json.dumps(
                {
                    "mode": mode,
                    "max_per_og": cfg.analysis.presentation.max_per_og,
                    "run_root": None if args.settings_only else paths.run_root(cfg),
                }
            )
        )


if __name__ == "__main__":
    main()
