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

from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import structural_peripherality as lib
from aspergillus_bioutility.steps._runner import run_per_og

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
    p.add_argument("--parallel", type=int, default=1, help="Number of OGs to process in parallel.")
    p.add_argument(
        "--threads",
        type=int,
        default=lib.DEFAULT_THREADS,
        help="TM-align workers PER (OG, domain) for the all-vs-all "
        "pair loop. Linear speedup until the per-process "
        "spawn overhead dominates (~8).",
    )
    p.add_argument(
        "--force",
        action="store_true",
        help="Re-compute even when the per-OG CSV already exists on S3.",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info(
        "Resolved %d orthogroup(s); parallel=%d, threads=%d", len(ogs), args.parallel, args.threads
    )

    return run_per_og(
        lib.process_orthogroup,
        ogs,
        paths.structural_peripherality_index_local(cfg=cfg),
        parallel=args.parallel,
        cfg=cfg,
        force=args.force,
        threads=args.threads,
    )


if __name__ == "__main__":
    sys.exit(main())
