"""CLI driver for the per-OG whole-protein structural-alignment step.

Runs in **both** modes — it only needs AlphaFold structures (like
`structural_peripherality`), not the whole-protein tier. The reference medoid is
read from tm_scores' pairwise table when present (full mode); otherwise
`pick_reference` falls back to the median-length member. Superposes every
structured member's full chain onto the OG medoid and writes the transforms JSON
(incl. focal-domain-centred transforms) + the PyMOL superposed bundle. Mirrors the
Snakefile, where the rule and its target already run in every mode.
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
from aspergillus_bioutility.lib import og_structural_alignment as lib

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
    p.add_argument("--parallel", type=int, default=1,
                   help="Number of OGs to process in parallel.")
    p.add_argument("--force", action="store_true")
    return p


def _process_one(og: str, *, cfg, force: bool) -> dict:
    try:
        return lib.process_orthogroup(og, cfg=cfg, force=force)
    except Exception as exc:  # noqa: BLE001 — one OG's failure shouldn't sink the run
        logger.exception("%s: failed", og)
        return {"orthogroup": og, "error": repr(exc), "skipped": False, "paths_written": []}


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)
    ogs = orthogroups.resolve_orthogroups(args.orthogroups, cfg=cfg)
    logger.info("Resolved %d orthogroup(s); parallel=%d", len(ogs), args.parallel)

    fn_args = dict(cfg=cfg, force=args.force)
    if args.parallel > 1:
        results = Parallel(n_jobs=args.parallel, backend="loky")(
            delayed(_process_one)(og, **fn_args) for og in ogs
        )
    else:
        results = [_process_one(og, **fn_args) for og in ogs]

    summary = pd.DataFrame(results)
    summary_path = paths.og_structural_alignment_index_local(cfg=cfg)
    bio_io.atomic_write_dataframe(summary, summary_path, index=False)
    n_fail = sum(1 for r in results if r.get("error"))
    logger.info("Done. ok=%d failed=%d  summary -> %s", len(results) - n_fail, n_fail, summary_path)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
