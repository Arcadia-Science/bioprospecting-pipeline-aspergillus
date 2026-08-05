"""Acquire the CATH50 foldseek reference DB + CATH domain list.

Rebuilds from source: ``foldseek databases CATH50`` + a curl of the
``cath-domain-list`` for the *same CATH release as the DB* (read back from the
DB's ``<db>.version`` file, e.g. ``v4.3.0``) into ``data/reference/``. Pinning
the list to the DB release keeps them from drifting: the two are versioned
independently upstream, and a newer ``latest-release`` list can drop classic
domain ids that the older DB still references, silently stranding the hits
``resolve_cath`` needs (it raises on any classic target it cannot map).
Required by the CATH domain-splitting method.
Idempotent: skips when the local files already exist unless ``--force``.

Usage::

    python -m aspergillus_bioutility.steps.acquire.acquire_cath --config <yaml>
    python -m aspergillus_bioutility.steps.acquire.acquire_cath --force
"""

from __future__ import annotations
import argparse
import logging
import shutil
import subprocess
import sys
from pathlib import Path

from aspergillus_bioutility.config import load_config

logger = logging.getLogger(__name__)

CATH_DOMAIN_LIST_URL_TEMPLATE = (
    "https://download.cathdb.info/cath/releases/all-releases/{release}/"
    "cath-classification-data/cath-domain-list-{release}.txt"
)


def rebuild_cath(cfg, *, force: bool = False) -> None:
    """Recreate the CATH50 foldseek DB + domain list from source (foldseek + curl)."""
    db = Path(cfg.cath_db_local)
    dl = Path(cfg.cath_domain_list_local)
    db.parent.mkdir(parents=True, exist_ok=True)

    if force or not db.exists():
        if shutil.which("foldseek") is None:
            raise RuntimeError(
                "foldseek not on PATH — needed to build the CATH50 DB (provided by envs/dev.yml)."
            )
        tmp = db.parent / "tmp_foldseek_dl"
        logger.info("building CATH50 foldseek DB at %s (foldseek databases CATH50)", db)
        subprocess.run(["foldseek", "databases", "CATH50", str(db), str(tmp)], check=True)
        shutil.rmtree(tmp, ignore_errors=True)
    else:
        logger.info("CATH50 DB already present at %s — skipping (use --force)", db)

    if force or not dl.exists():
        release = (db.parent / f"{db.name}.version").read_text().strip().replace(".", "_")
        url = CATH_DOMAIN_LIST_URL_TEMPLATE.format(release=release)
        logger.info("downloading CATH domain list (%s) -> %s", release, dl)
        subprocess.run(["curl", "-fL", "-o", str(dl), url], check=True)
    else:
        logger.info("CATH domain list already present at %s — skipping", dl)


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.acquire.acquire_cath",
        description="Build the CATH50 foldseek DB + domain list locally.",
    )
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument("--force", action="store_true", help="Rebuild even if files exist.")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    rebuild_cath(cfg, force=args.force)
    logger.info(
        "CATH50 reference ready (db=%s, domain_list=%s)",
        cfg.cath_db_local,
        cfg.cath_domain_list_local,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
