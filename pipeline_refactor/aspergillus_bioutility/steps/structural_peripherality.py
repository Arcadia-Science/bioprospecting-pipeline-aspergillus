"""CLI driver for the per-(OG, domain, member) structural peripherality step.

Runs **full all-vs-all** TM-align within each (OG, domain) over the sliced
PDBs, then computes a robust MAD-z of each member's mean TM-score to the
rest of the domain family. Low mean TM = structurally divergent = peripheral.

Usage::

    python -m aspergillus_bioutility.steps.structural_peripherality \\
        --orthogroups og_list.txt --parallel 2 --threads 4
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

import pandas as pd
from joblib import Parallel, delayed

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import structural_peripherality as lib

logger = logging.getLogger(__name__)

#: Sliced domain PDBs come from `domain_splitting`, which runs in both modes.
MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.structural_peripherality",
        description=(
            "Per-(OG, domain, member) structural peripherality (MAD-z of "
            "mean TM-score against K sampled representatives)."
        ),
    )
    p.add_argument("--orthogroups", default="all")
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--parallel", type=int, default=1,
                   help="Number of OGs to process in parallel.")
    p.add_argument("--threads", type=int, default=lib.DEFAULT_THREADS,
                   help="TM-align workers PER (OG, domain) for the all-vs-all "
                        "pair loop. Linear speedup until the per-process "
                        "spawn overhead dominates (~8).")
    p.add_argument("--force", action="store_true",
                   help="Re-compute even when the per-OG CSV already exists on S3.")
    return p


def _process_one(og: str, *, cfg, force: bool, threads: int) -> dict:
    try:
        return lib.process_orthogroup(og, cfg=cfg, force=force, threads=threads)
    except Exception as exc:
        logger.exception("%s: failed", og)
        return {"orthogroup": og, "error": repr(exc), "skipped": False, "paths_written": []}


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); parallel=%d, threads=%d",
                len(ogs), args.parallel, args.threads)

    fn_args = dict(cfg=cfg, force=args.force, threads=args.threads)
    if args.parallel > 1:
        results = Parallel(n_jobs=args.parallel, backend="loky")(
            delayed(_process_one)(og, **fn_args) for og in ogs
        )
    else:
        results = [_process_one(og, **fn_args) for og in ogs]

    summary = pd.DataFrame(results)
    summary_path = paths.structural_peripherality_index_local(cfg=cfg)
    bio_io.atomic_write_dataframe(summary, summary_path, index=False)
    n_fail = sum(1 for r in results if r.get("error"))
    logger.info("Done. ok=%d failed=%d  summary -> %s",
                len(results) - n_fail, n_fail, summary_path)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
