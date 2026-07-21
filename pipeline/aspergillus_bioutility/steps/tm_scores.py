"""CLI driver for the per-OG TM-align + sequence-similarity step.

Skipped when `--mode domain_only`. In `--mode full`, runs TM-align all-vs-all on
every OG's AlphaFold structures, joined with three sequence-similarity metrics
from the MSA columns.
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import tm_scores as lib
from aspergillus_bioutility.steps._runner import run_per_og

logger = logging.getLogger(__name__)

MODES: set[str] = {"full"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.tm_scores",
        description="Per-OG TM-align all-vs-all + sequence-similarity regression.",
    )
    p.add_argument("--orthogroups", default="all")
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--parallel", type=int, default=1, help="Number of OGs to process in parallel.")
    p.add_argument(
        "--threads",
        type=int,
        default=1,
        help="TM-align pairs to process in parallel within one OG. "
        "Set --threads > 1 when running few large OGs (the inner "
        "N²/2 loop dominates); leave at 1 when --parallel is high.",
    )
    p.add_argument("--force", action="store_true")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    if cfg.mode == "domain_only":
        logger.info("mode=domain_only; tm_scores is skipped.")
        return 0
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); parallel=%d", len(ogs), args.parallel)

    return run_per_og(
        lib.process_orthogroup,
        ogs,
        paths.tm_run_summary_local(cfg=cfg),
        parallel=args.parallel,
        cfg=cfg,
        force=args.force,
        threads=args.threads,
    )


if __name__ == "__main__":
    sys.exit(main())
