"""CLI driver for the per-OG domain-scoping step (standalone joblib fan-out).

For each OG, calls :func:`aspergillus_bioutility.lib.domain_scoping.process_orthogroup`,
which precomputes per-(OG, domain) conservation + divergent-position tables (and their
structural equivalents) from the per-domain MSA. Runs in either mode.

This is the "run without an orchestrator" batch path; the Nextflow
`run_step` dispatch calls the same `lib.domain_scoping.process_orthogroup` directly.

Usage::

    python -m aspergillus_bioutility.steps.domain_scoping \\
        --orthogroups og_list.txt \\
        --config pipeline/pipeline.yaml \\
        --parallel 4 --threads 1
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import domain_scoping as lib
from aspergillus_bioutility.steps._runner import run_per_og

logger = logging.getLogger(__name__)

#: Modes this step participates in.
MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.domain_scoping",
        description="Per-(OG, domain) conservation + divergent-position precompute.",
    )
    p.add_argument(
        "--orthogroups", default="all", help='Either "all" (default) or path to a file of OG IDs.'
    )
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument("--parallel", type=int, default=1, help="Number of parallel OGs.")
    p.add_argument("--threads", type=int, default=1, help="Threads per OG.")
    p.add_argument("--force", action="store_true", help="Re-run even if outputs exist.")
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
        paths.domain_scoping_index_local(cfg=cfg),
        parallel=args.parallel,
        cfg=cfg,
        force=args.force,
        threads=args.threads,
    )


if __name__ == "__main__":
    sys.exit(main())
