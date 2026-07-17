"""Acquire the CATH50 foldseek reference DB + CATH domain list.

Two modes:
  * default  — pull the staged DB + domain list from S3 via the pipeline's own
               ``lib.cath_domain_splitting.ensure_cath_reference`` (no-op if the
               local copies already exist).
  * --rebuild — recreate from source with ``foldseek databases CATH50`` + a curl
               of ``cath-domain-list.txt`` (the manual steps in
               ``data/reference/README.md``), then upload the result to the run's
               S3 reference prefix so future pulls are served from S3.

Only needed by the ``domain_method=foldseek_cath`` path. Idempotent: skips when
the local files already exist unless ``--force``.

Usage::

    python -m aspergillus_bioutility.steps.acquire.acquire_cath --config <yaml>
    python -m aspergillus_bioutility.steps.acquire.acquire_cath --rebuild --upload
"""

from __future__ import annotations
import argparse
import logging
import shutil
import subprocess
import sys
from pathlib import Path

import boto3

from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib.cath_domain_splitting import ensure_cath_reference

logger = logging.getLogger(__name__)

CATH_DOMAIN_LIST_URL = (
    "http://download.cathdb.info/cath/releases/latest-release/"
    "cath-classification-data/cath-domain-list.txt"
)


def rebuild_cath(cfg, *, force: bool = False) -> None:
    """Recreate the CATH50 foldseek DB + domain list from source (foldseek + curl)."""
    db = Path(cfg.cath_db_local)
    dl = Path(cfg.cath_domain_list_local)
    db.parent.mkdir(parents=True, exist_ok=True)

    if force or not db.exists():
        if shutil.which("foldseek") is None:
            raise RuntimeError(
                "foldseek not on PATH — needed for --rebuild " "(provided by envs/dev.yml)."
            )
        tmp = db.parent / "tmp_foldseek_dl"
        logger.info("building CATH50 foldseek DB at %s (foldseek databases CATH50)", db)
        subprocess.run(["foldseek", "databases", "CATH50", str(db), str(tmp)], check=True)
        shutil.rmtree(tmp, ignore_errors=True)
    else:
        logger.info("CATH50 DB already present at %s — skipping (use --force)", db)

    if force or not dl.exists():
        logger.info("downloading CATH domain list -> %s", dl)
        subprocess.run(["curl", "-L", "-o", str(dl), CATH_DOMAIN_LIST_URL], check=True)
    else:
        logger.info("CATH domain list already present at %s — skipping", dl)


def upload_cath(cfg) -> None:
    """Upload the local CATH50 DB (cath50*) + domain list to the S3 reference prefix."""
    db = Path(cfg.cath_db_local)
    base = db.name  # "cath50"
    s3 = boto3.client("s3")
    prefix_dir = cfg.cath_db_prefix.rsplit("/", 1)[0]  # ".../reference/cath50" -> ".../reference"
    n = 0
    for f in sorted(db.parent.glob(f"{base}*")):
        if not f.is_file():
            continue
        key = f"{prefix_dir}/{f.name}"
        logger.info("uploading %s -> s3://%s/%s", f, cfg.cath_bucket, key)
        s3.upload_file(str(f), cfg.cath_bucket, key)
        n += 1
    dl = Path(cfg.cath_domain_list_local)
    if dl.exists():
        logger.info("uploading %s -> s3://%s/%s", dl, cfg.cath_bucket, cfg.cath_domain_list_key)
        s3.upload_file(str(dl), cfg.cath_bucket, cfg.cath_domain_list_key)
    logger.info("uploaded %d CATH50 DB file(s) + domain list", n)


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.acquire.acquire_cath",
        description="Acquire the CATH50 foldseek DB + domain list (S3 pull or foldseek rebuild).",
    )
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument(
        "--rebuild",
        action="store_true",
        help="Rebuild from source (foldseek databases CATH50 + curl) "
        "instead of pulling from S3.",
    )
    p.add_argument(
        "--upload",
        action="store_true",
        help="After --rebuild, upload the DB + domain list to the S3 reference prefix.",
    )
    p.add_argument("--force", action="store_true", help="Rebuild/re-pull even if files exist.")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)

    if args.rebuild:
        rebuild_cath(cfg, force=args.force)
        if args.upload:
            upload_cath(cfg)
    else:
        if args.force:
            # Force a fresh S3 pull by removing local copies first.
            Path(cfg.cath_db_local).unlink(missing_ok=True)
            Path(cfg.cath_domain_list_local).unlink(missing_ok=True)
        ensure_cath_reference(cfg)
        logger.info(
            "CATH50 reference ready (db=%s, domain_list=%s)",
            cfg.cath_db_local,
            cfg.cath_domain_list_local,
        )
        if args.upload:
            logger.warning("--upload is only meaningful with --rebuild; ignoring.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
