"""CLI driver for the per-OG domain-properties step.

Usage::

    python -m aspergillus_bioutility.steps.domain_properties \\
        --orthogroups og_list.txt \\
        --config pipeline_refactor/pipeline.yaml \\
        --parallel 4

Loops over a resolved orthogroup list and calls
:func:`aspergillus_bioutility.lib.domain_properties.process_orthogroup` for each.
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

import pandas as pd
from joblib import Parallel, delayed

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import domain_properties as lib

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


def _process_one(
    og: str, *, cfg, fasta_dir, force: bool, include_extras: bool, with_structure: bool
) -> dict:
    try:
        return lib.process_orthogroup(
            og,
            cfg=cfg,
            fasta_dir=fasta_dir,
            force=force,
            include_extras=include_extras,
            with_structure=with_structure,
        )
    except Exception as exc:
        logger.exception("%s: failed", og)
        return {"orthogroup": og, "error": repr(exc), "skipped": False, "paths_written": []}


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); mode=%s parallel=%d", len(ogs), cfg.mode, args.parallel)

    if args.parallel > 1:
        results = Parallel(n_jobs=args.parallel, backend="loky")(
            delayed(_process_one)(
                og,
                cfg=cfg,
                fasta_dir=args.fasta_dir,
                force=args.force,
                include_extras=args.include_extras,
                with_structure=not args.no_structure,
            )
            for og in ogs
        )
    else:
        results = [
            _process_one(
                og,
                cfg=cfg,
                fasta_dir=args.fasta_dir,
                force=args.force,
                include_extras=args.include_extras,
                with_structure=not args.no_structure,
            )
            for og in ogs
        ]

    summary = pd.DataFrame(results)
    summary_path = paths.domain_consensus_outliers_local(cfg=cfg)
    # Atomic — a SIGKILL or concurrent snakemake aggregator must not leave a
    # half-written canonical summary that downstream consumers treat as valid.
    bio_io.atomic_write_dataframe(summary, summary_path, index=False)
    n_fail = sum(1 for r in results if r.get("error"))
    logger.info("Done. ok=%d failed=%d  summary -> %s", len(results) - n_fail, n_fail, summary_path)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
