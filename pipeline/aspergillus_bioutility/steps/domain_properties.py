"""CLI driver for the per-OG domain-properties step.

Usage::

    python -m aspergillus_bioutility.steps.domain_properties \\
        --orthogroups og_list.txt \\
        --config pipeline/pipeline.yaml \\
        --parallel 4

Loops over a resolved orthogroup list and calls
:func:`aspergillus_bioutility.lib.domain_properties.process_orthogroup` for each.
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import domain_properties as lib
from aspergillus_bioutility.steps._runner import run_per_og

logger = logging.getLogger(__name__)

#: Modes this step participates in. The orchestrator prunes by this set.
MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.domain_properties",
        description="Compute physicochemical properties + outliers per OG.",
    )
    p.add_argument(
        "--orthogroups", default="all", help='Either "all" (default) or path to a file of OG IDs.'
    )
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument("--parallel", type=int, default=1, help="Number of parallel OGs (joblib).")
    p.add_argument("--force", action="store_true", help="Re-run even if outputs exist.")
    p.add_argument(
        "--fasta-dir",
        type=Path,
        default=None,
        help="Override the FASTA input directory (development / legacy data).",
    )
    p.add_argument(
        "--include-extras",
        action="store_true",
        help="Also compute redundant physchem extras (AA composition, etc.).",
    )
    p.add_argument(
        "--no-structure",
        action="store_true",
        help="Skip structure-aware features (surface charge/hydropathy, salt "
        "bridges) that require fetching the sliced domain PDBs from S3.",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); mode=%s parallel=%d", len(ogs), cfg.mode, args.parallel)
    return run_per_og(
        lib.process_orthogroup,
        ogs,
        paths.domain_consensus_outliers_local(cfg=cfg),
        parallel=args.parallel,
        cfg=cfg,
        fasta_dir=args.fasta_dir,
        force=args.force,
        include_extras=args.include_extras,
        with_structure=not args.no_structure,
    )


if __name__ == "__main__":
    sys.exit(main())
