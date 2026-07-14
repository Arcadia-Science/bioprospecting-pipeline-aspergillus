"""Acquire + prepare the Pfam-A HMM database.

Ported from ``ensure_pfam()`` in ``notebooks/domain/domain_splitting.ipynb``
(cell 21). Downloads ``Pfam-A.hmm.gz`` from the fixed EBI FTP URL, gunzips it,
then delegates the ``hmmpress`` step to the pipeline's own
``lib.domain_splitting.ensure_pfam_hmm`` (which presses if the ``.h3i`` index is
missing and returns the prepared path). Optionally uploads the pressed DB set
to S3.

The pipeline's ``ensure_pfam_hmm`` deliberately refuses to download (raises if
the ``.hmm`` is missing); this CLI supplies exactly the download half it omits,
so the two stay complementary.

Idempotent: skips the download if the ``.hmm`` exists and skips the press if the
``.h3i`` index exists (unless ``--force``).

Usage::

    python -m aspergillus_bioutility.steps.acquire.acquire_pfam \\
        --config pipeline_refactor/pipeline.yaml
"""

from __future__ import annotations
import argparse
import logging
import subprocess
import sys
from pathlib import Path

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib.domain_splitting import ensure_pfam_hmm

logger = logging.getLogger(__name__)

PFAM_URL = "https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz"

#: hmmpress index suffixes uploaded alongside the .hmm when --upload is set.
_PRESS_SUFFIXES = (".h3f", ".h3i", ".h3m", ".h3p")


def download_pfam(url: str, hmm_path: Path, *, force: bool = False) -> None:
    """Download Pfam-A.hmm.gz and gunzip to hmm_path (idempotent)."""
    if not force and hmm_path.exists():
        logger.info("Pfam-A.hmm already present at %s — skipping download", hmm_path)
        return
    hmm_path.parent.mkdir(parents=True, exist_ok=True)
    gz = hmm_path.with_suffix(".hmm.gz")
    if force or not gz.exists():
        logger.info("downloading %s -> %s", url, gz)
        subprocess.run(["curl", "-L", "-o", str(gz), url], check=True)
    logger.info("decompressing %s", gz)
    subprocess.run(["gunzip", "-k", "-f", str(gz)], check=True)


def _upload_pressed(hmm_path: Path, cfg) -> None:
    """Upload the .hmm + hmmpress indices to S3 under the run's reference prefix."""
    base = f"s3://{cfg.s3_bucket}/aspergillus_bioutility_pipeline/reference/pfam_db"
    for suffix in ("", *_PRESS_SUFFIXES):
        local = hmm_path if suffix == "" else hmm_path.with_suffix(f".hmm{suffix}")
        if not local.exists():
            logger.warning("expected %s for upload but it is missing", local)
            continue
        uri = f"{base}/{local.name}"
        logger.info("uploading %s -> %s", local, uri)
        with open(local, "rb") as src, bio_io.open_for_write(uri, mode="wb") as dst:
            dst.write(src.read())


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.acquire.acquire_pfam",
        description="Download Pfam-A.hmm + hmmpress it (via ensure_pfam_hmm).",
    )
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument("--pfam-url", default=PFAM_URL, help="Pfam-A.hmm.gz URL.")
    p.add_argument("--upload", action="store_true",
                   help="Upload the pressed DB set to S3 after preparing it.")
    p.add_argument("--force", action="store_true", help="Re-download + re-press.")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    hmm_path = Path(cfg.afdb_pfam_hmm)

    if args.force:
        # Drop the press index so ensure_pfam_hmm re-presses after a fresh download.
        hmm_path.with_suffix(".hmm.h3i").unlink(missing_ok=True)

    download_pfam(args.pfam_url, hmm_path, force=args.force)
    prepared = ensure_pfam_hmm(cfg)  # presses if needed; returns the .hmm path
    logger.info("Pfam-A ready at %s", prepared)

    if args.upload:
        _upload_pressed(hmm_path, cfg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
