"""CLI driver for the per-OG domain-RF (tree analysis) step.

Usage::

    python -m aspergillus_bioutility.steps.domain_rf \\
        --orthogroups og_list.txt \\
        --config pipeline/pipeline.yaml \\
        --parallel 4 --threads 4

For each OG, calls :func:`aspergillus_bioutility.lib.domain_rf.process_orthogroup`,
which aligns + builds a tree + computes RF vs the parent OG tree for every domain.
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import domain_rf as lib
from aspergillus_bioutility.steps._runner import run_per_og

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

    return run_per_og(
        lib.process_orthogroup,
        ogs,
        paths.domain_rf_combined_local(cfg=cfg),
        parallel=args.parallel,
        cfg=cfg,
        fasta_dir=args.fasta_dir,
        force=args.force,
        threads=args.threads,
    )


if __name__ == "__main__":
    sys.exit(main())
