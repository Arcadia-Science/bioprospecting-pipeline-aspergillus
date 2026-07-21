"""CLI driver for the per-OG domain-splitting step (standalone joblib fan-out).

Defaults MATCH the orchestrator (run_step): CATH structural splitting with
`--supersplit` ON. Pass `--no-supersplit` to opt out.

Usage::

    python -m aspergillus_bioutility.steps.domain_splitting \\
        --orthogroups og_list.txt \\
        --config pipeline/pipeline.yaml \\
        --parallel 4
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import cath_domain_splitting as cath_lib
from aspergillus_bioutility.steps._runner import run_per_og

logger = logging.getLogger(__name__)

MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.domain_splitting",
        description="Per-OG domain splitting (CATH structural method).",
    )
    p.add_argument("--orthogroups", default="all")
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--parallel", type=int, default=1)
    p.add_argument("--force", action="store_true")
    p.add_argument(
        "--foldseek-threads",
        type=int,
        default=8,
        help=(
            "Thread budget for the per-OG foldseek searches. "
            "Under --parallel N the effective per-worker value is capped to "
            "max(1, foldseek_threads // N) so N concurrent workers don't collectively "
            "oversubscribe the machine (each worker otherwise spawns its own foldseek "
            "at this many threads)."
        ),
    )
    p.add_argument(
        "--supersplit",
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "Default ON (--no-supersplit to disable): split a struct_subtype "
            "that recurs within one protein into separate positional/structural slots (own domainN "
            "each, no _copy pooling) — e.g. a helicase's two RecA lobes become domain1/domain2. "
            "Segments spanning >1 slot are flagged ambiguous and excluded from outlier detection."
        ),
    )
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); mode=%s parallel=%d", len(ogs), cfg.mode, args.parallel)

    # Cap per-worker foldseek threads so N parallel workers don't collectively
    # oversubscribe (each worker spawns its own foldseek). The orchestrator path is
    # unaffected — it runs one OG per job at the default 8.
    foldseek_threads = max(1, args.foldseek_threads // max(1, args.parallel))
    if args.parallel > 1:
        logger.info(
            "domain_splitting: %d parallel worker(s) × %d foldseek thread(s) each",
            args.parallel,
            foldseek_threads,
        )

    return run_per_og(
        cath_lib.process_orthogroup_cath,
        ogs,
        paths.domain_index_local(cfg=cfg),
        parallel=args.parallel,
        cfg=cfg,
        force=args.force,
        supersplit=args.supersplit,
        threads=foldseek_threads,
    )


if __name__ == "__main__":
    sys.exit(main())
