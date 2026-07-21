"""CLI driver for the per-OG whole-protein structural-alignment step.

Runs in **both** modes — it only needs AlphaFold structures (like
`structural_peripherality`), not the whole-protein tier. The reference medoid is
read from tm_scores' pairwise table when present (full mode); otherwise
`pick_reference` falls back to the median-length member. Superposes every
structured member's full chain onto the OG medoid and writes the transforms JSON
(incl. focal-domain-centred transforms) + the PyMOL superposed bundle. Mirrors the
orchestrator, where the step and its target already run in every mode.
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import og_structural_alignment as lib
from aspergillus_bioutility.steps._runner import run_per_og

logger = logging.getLogger(__name__)

MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.og_structural_alignment",
        description="Per-OG whole-protein structural superposition "
        "(transforms JSON + PyMOL bundle).",
    )
    p.add_argument("--orthogroups", default="all")
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--parallel", type=int, default=1, help="Number of OGs to process in parallel.")
    p.add_argument("--force", action="store_true")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); parallel=%d", len(ogs), args.parallel)

    return run_per_og(
        lib.process_orthogroup,
        ogs,
        paths.og_structural_alignment_index_local(cfg=cfg),
        parallel=args.parallel,
        cfg=cfg,
        force=args.force,
    )


if __name__ == "__main__":
    sys.exit(main())
