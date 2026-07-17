#!/usr/bin/env python3
"""Recover one orthogroup's MSA + member PDBs from S3 for manual inspection.

Operator/debug utility (NOT a pipeline stage). Given an OG id, downloads:
  * the OG's MSA file(s) from the NovelTree `msa_prefix`, and
  * each member's AlphaFold PDB from the structures bucket,
into ``<out>/<OG>/{msa,pdbs}/``, plus a ``<OG>_manifest.csv``.

Reuses the pipeline package (``config`` / ``io`` / ``lib.domain_splitting``) instead of
re-implementing S3 access. Replaces the legacy ``notebooks/prep/recover_msa_and_pdbs.ipynb``.

Usage::

    python scripts/recover_og.py OG0002186
    python scripts/recover_og.py OG0002186 --out /tmp/recovery --workers 8 --overwrite
"""

from __future__ import annotations
import argparse
import csv
import logging
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "pipeline"))

from aspergillus_bioutility import io as bio_io  # noqa: E402
from aspergillus_bioutility.config import load_config  # noqa: E402
from aspergillus_bioutility.lib import domain_splitting as ds  # noqa: E402

logger = logging.getLogger(__name__)

_MSA_SUFFIXES = (".fa", ".fasta", ".aln")


def _download_msa(og: str, cfg, dest_dir: Path, overwrite: bool) -> list[Path]:
    """Download every MSA file whose name starts with the OG id."""
    prefix = cfg.noveltree_msa_prefix
    names = [n for n in bio_io.listdir(prefix) if n.startswith(og) and n.endswith(_MSA_SUFFIXES)]
    if not names:
        logger.warning("no MSA file matching %s under %s", og, prefix)
        return []
    out: list[Path] = []
    for name in names:
        uri = prefix.rstrip("/") + "/" + name
        dest = dest_dir / name
        if dest.exists() and not overwrite:
            logger.info("[msa] cached %s", dest)
        else:
            with bio_io.open_for_read(uri, "rb") as fh:
                dest.write_bytes(fh.read())
            logger.info("[msa] %s -> %s", uri, dest)
        out.append(dest)
    return out


def _download_pdbs(
    accs: list[str],
    cfg,
    dest_dir: Path,
    acc_to_upid: dict[str, str],
    workers: int,
    overwrite: bool,
) -> list[dict]:
    def one(acc: str) -> dict:
        upid = acc_to_upid.get(acc)
        dest = dest_dir / f"{acc}.pdb"
        if dest.exists() and not overwrite:
            return {"accession": acc, "upid": upid, "status": "cached", "path": str(dest)}
        p = ds.download_pdb(acc, dest, cfg=cfg)
        if p is None:
            status = "no_structure" if upid is None else "missing"
            return {"accession": acc, "upid": upid, "status": status, "path": ""}
        return {"accession": acc, "upid": upid, "status": "downloaded", "path": str(p)}

    results: list[dict] = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed({ex.submit(one, a) for a in accs}):
            results.append(fut.result())
    return results


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    p = argparse.ArgumentParser(
        prog="python scripts/recover_og.py",
        description="Download one OG's MSA + member PDBs from S3 for manual inspection.",
    )
    p.add_argument("og", help="Orthogroup id, e.g. OG0002186.")
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument(
        "--out",
        type=Path,
        default=Path("data/orthogroup_recovery"),
        help="Output base dir (files land under <out>/<OG>/).",
    )
    p.add_argument("--workers", type=int, default=8, help="Parallel PDB downloads.")
    p.add_argument("--overwrite", action="store_true", help="Re-download files already present.")
    args = p.parse_args(argv)

    cfg = load_config(args.config)
    out_dir = args.out / args.og
    msa_dir, pdb_dir = out_dir / "msa", out_dir / "pdbs"
    msa_dir.mkdir(parents=True, exist_ok=True)
    pdb_dir.mkdir(parents=True, exist_ok=True)

    _download_msa(args.og, cfg, msa_dir, args.overwrite)

    seqs = ds.load_og_full_sequences(args.og, cfg=cfg)
    accs = sorted(seqs)
    logger.info("%s: %d members", args.og, len(accs))
    acc_to_upid = ds.build_accession_to_upid(cfg.afdb_present_genes_dir)
    results = _download_pdbs(accs, cfg, pdb_dir, acc_to_upid, args.workers, args.overwrite)

    manifest = out_dir / f"{args.og}_manifest.csv"
    with manifest.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["accession", "upid", "status", "path"])
        w.writeheader()
        for r in sorted(results, key=lambda r: r["accession"]):
            w.writerow(r)

    n_ok = sum(1 for r in results if r["status"] in ("downloaded", "cached"))
    logger.info(
        "done: %d/%d PDBs present -> %s ; manifest -> %s", n_ok, len(accs), pdb_dir, manifest
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
