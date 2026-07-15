"""CLI driver for the per-OG domain-RF (tree analysis) step.

Usage::

    python -m aspergillus_bioutility.steps.domain_rf \\
        --orthogroups og_list.txt \\
        --config pipeline_refactor/pipeline.yaml \\
        --parallel 4 --threads 4

For each OG, calls :func:`aspergillus_bioutility.lib.domain_rf.process_orthogroup`,
which aligns + builds a tree + computes RF vs the parent OG tree for every domain.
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
from aspergillus_bioutility.lib import domain_rf as lib

logger = logging.getLogger(__name__)

#: Modes this step participates in.
MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.domain_rf",
        description="Per-domain MAFFT + IQ-TREE + RF vs the parent OG tree.",
    )
    p.add_argument(
        "--orthogroups", default="all", help='Either "all" (default) or path to a file of OG IDs.'
    )
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument("--parallel", type=int, default=1, help="Number of parallel OGs.")
    p.add_argument(
        "--threads", type=int, default=4, help="Threads per OG passed to MAFFT and IQ-TREE."
    )
    p.add_argument("--force", action="store_true", help="Re-run even if outputs exist.")
    p.add_argument(
        "--fasta-dir",
        type=Path,
        default=None,
        help="Override the FASTA input directory (development / legacy data).",
    )
    return p


def _process_one(og: str, *, cfg, fasta_dir, force: bool, threads: int) -> dict:
    try:
        return lib.process_orthogroup(
            og,
            cfg=cfg,
            fasta_dir=fasta_dir,
            force=force,
            threads=threads,
        )
    except Exception as exc:
        logger.exception("%s: failed", og)
        return {"orthogroup": og, "error": repr(exc), "skipped": False, "paths_written": []}


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info(
        "Resolved %d orthogroup(s); mode=%s parallel=%d threads=%d",
        len(ogs),
        cfg.mode,
        args.parallel,
        args.threads,
    )

    fn_args = dict(cfg=cfg, fasta_dir=args.fasta_dir, force=args.force, threads=args.threads)
    if args.parallel > 1:
        results = Parallel(n_jobs=args.parallel, backend="loky")(
            delayed(_process_one)(og, **fn_args) for og in ogs
        )
    else:
        results = [_process_one(og, **fn_args) for og in ogs]

    summary = pd.DataFrame(results)
    summary_path = paths.domain_rf_combined_local(cfg=cfg)
    bio_io.atomic_write_dataframe(summary, summary_path, index=False)
    n_fail = sum(1 for r in results if r.get("error"))
    logger.info("Done. ok=%d failed=%d  summary -> %s", len(results) - n_fail, n_fail, summary_path)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
