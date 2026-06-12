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

import pandas as pd
from joblib import Parallel, delayed

from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import tm_scores as lib

logger = logging.getLogger(__name__)

MODES: set[str] = {"full"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.tm_scores",
        description="Per-OG TM-align all-vs-all + sequence-similarity regression.",
    )
    p.add_argument("--orthogroups", default="all")
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--parallel", type=int, default=1,
                   help="Number of OGs to process in parallel.")
    p.add_argument("--threads", type=int, default=1,
                   help="TM-align pairs to process in parallel within one OG. "
                        "Set --threads > 1 when running few large OGs (the inner "
                        "N²/2 loop dominates); leave at 1 when --parallel is high.")
    p.add_argument("--force", action="store_true")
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
    if cfg.mode == "domain_only":
        logger.info("mode=domain_only; tm_scores is skipped.")
        return 0
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); parallel=%d", len(ogs), args.parallel)

    fn_args = dict(cfg=cfg, force=args.force, threads=args.threads)
    if args.parallel > 1:
        results = Parallel(n_jobs=args.parallel, backend="loky")(
            delayed(_process_one)(og, **fn_args) for og in ogs
        )
    else:
        results = [_process_one(og, **fn_args) for og in ogs]

    summary = pd.DataFrame(results)
    summary_path = paths.tm_run_summary_local(cfg=cfg)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(summary_path, index=False)
    n_fail = int(summary.get("error", pd.Series([None] * len(summary))).notna().sum()) if "error" in summary else 0
    logger.info("Done. ok=%d failed=%d  summary -> %s", len(summary) - n_fail, n_fail, summary_path)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
