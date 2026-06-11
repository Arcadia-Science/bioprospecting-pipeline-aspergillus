"""CLI driver for the per-OG domain-splitting step.

Phase 2.3a — TED-only path. HMM projection, Pfam fallback, and fold-redundancy
detection land in later increments.

Usage::

    python -m aspergillus_bioutility.steps.domain_splitting \\
        --orthogroups og_list.txt \\
        --config pipeline_refactor/pipeline.yaml \\
        --parallel 4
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
from aspergillus_bioutility.lib import domain_splitting as lib

logger = logging.getLogger(__name__)

MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.domain_splitting",
        description="Per-OG TED domain splitting (Phase 2.3a — TED only).",
    )
    p.add_argument("--orthogroups", default="all")
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--parallel", type=int, default=1)
    p.add_argument("--force", action="store_true")
    return p


def _process_one(og: str, *, cfg, force: bool) -> dict:
    try:
        return lib.process_orthogroup(og, cfg=cfg, force=force)
    except Exception as exc:
        logger.exception("%s: failed", og)
        return {"orthogroup": og, "error": repr(exc), "skipped": False, "paths_written": []}


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); mode=%s parallel=%d",
                len(ogs), cfg.mode, args.parallel)

    if args.parallel > 1:
        results = Parallel(n_jobs=args.parallel, backend="loky")(
            delayed(_process_one)(og, cfg=cfg, force=args.force) for og in ogs
        )
    else:
        results = [_process_one(og, cfg=cfg, force=args.force) for og in ogs]

    summary = pd.DataFrame(results)
    summary_path = paths.domain_index_local(cfg=cfg)
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(summary_path, index=False)
    n_fail = int(summary.get("error", pd.Series([None] * len(summary))).notna().sum()) if "error" in summary else 0
    logger.info("Done. ok=%d failed=%d  summary -> %s", len(summary) - n_fail, n_fail, summary_path)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
