"""CLI driver for the per-OG patristic-distance + cross-tree-set discordance step.

Two sub-commands:

  per-og       Compute per-OG patristic distances for both NovelTree tree sets,
               writing one CSV per (OG, tree_set) to S3.
  aggregate    After the per-OG fan-out finishes, join the two tree-sets'
               per-OG CSVs and fit per-OG regressions to produce the
               discordance summary + per-pair z-scores.

Typical usage::

    # 1) Fan out per-OG distances (parallelisable, slow at corpus scale)
    python -m aspergillus_bioutility.steps.patristic_distances per-og \\
        --orthogroups og_list.txt --parallel 8

    # 2) Aggregate (single-process; reads every per-OG CSV)
    python -m aspergillus_bioutility.steps.patristic_distances aggregate \\
        --orthogroups og_list.txt
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

from joblib import Parallel, delayed

from aspergillus_bioutility import orthogroups
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import patristic_distances as lib

logger = logging.getLogger(__name__)

MODES: set[str] = {"full"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.patristic_distances",
        description="Per-OG patristic distances (both NovelTree tree sets) + discordance.",
    )
    sub = p.add_subparsers(dest="command", required=True)

    per_og = sub.add_parser("per-og", help="Fan out per-OG patristic-distance computation.")
    per_og.add_argument("--orthogroups", default="all")
    per_og.add_argument("--config", type=Path, default=None)
    per_og.add_argument("--parallel", type=int, default=1)
    per_og.add_argument("--force", action="store_true")

    agg = sub.add_parser("aggregate", help="Aggregate per-OG CSVs into the discordance summary.")
    agg.add_argument("--orthogroups", default="all")
    agg.add_argument("--config", type=Path, default=None)

    return p


def _process_one(og: str, *, cfg, force: bool) -> dict:
    try:
        return lib.process_orthogroup(og, cfg=cfg, force=force)
    except Exception as exc:
        logger.exception("%s: failed", og)
        return {"orthogroup": og, "error": repr(exc), "skipped": False, "paths_written": []}


def _run_per_og(args, cfg) -> int:
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); parallel=%d", len(ogs), args.parallel)
    fn_args = dict(cfg=cfg, force=args.force)
    if args.parallel > 1:
        results = Parallel(n_jobs=args.parallel, backend="loky")(
            delayed(_process_one)(og, **fn_args) for og in ogs
        )
    else:
        results = [_process_one(og, **fn_args) for og in ogs]
    n_fail = sum(1 for r in results if r.get("error"))
    logger.info("per-og done. ok=%d failed=%d", len(results) - n_fail, n_fail)
    return 0 if n_fail == 0 else 1


def _run_aggregate(args, cfg) -> int:
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    result = lib.aggregate_discordance(ogs, cfg=cfg)
    logger.info(
        "aggregate done. %d pairs, %d OGs scored", result["n_pairs"], result["n_ogs_scored"]
    )
    # Zero pairs is a legitimate outcome (e.g. running aggregate before per-og,
    # or all OGs in the spec had empty trees). Only return non-zero on an actual
    # exception, which would have raised before reaching this point.
    return 0


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    if cfg.mode == "domain_only":
        logger.info("mode=domain_only; patristic_distances is skipped.")
        return 0
    if args.command == "per-og":
        return _run_per_og(args, cfg)
    return _run_aggregate(args, cfg)


if __name__ == "__main__":
    sys.exit(main())
