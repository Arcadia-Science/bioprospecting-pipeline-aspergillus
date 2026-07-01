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

from aspergillus_bioutility import io as bio_io, orthogroups, paths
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
    p.add_argument(
        "--source",
        choices=["ted", "pfam"],
        default="ted",
        help="Primary annotation source. Default: ted (with Pfam fallback).",
    )
    p.add_argument(
        "--no-pfam-fallback",
        action="store_true",
        help="Disable Pfam-A fallback when TED finds no clusters.",
    )
    p.add_argument(
        "--no-projection",
        action="store_true",
        help="Disable HMM projection (faster, but recall drops).",
    )
    p.add_argument(
        "--no-structureless-projection",
        action="store_true",
        help="Restore the structure-only gate: do NOT project domains onto "
        "members lacking an AlphaFold model. Default is to include them so "
        "structureless taxa flow into the sequence modalities (physchem, "
        "patristic); structural is skipped for them regardless.",
    )
    p.add_argument(
        "--no-fold-grouping",
        action="store_true",
        help="Disable TM-align fold-redundancy detection.",
    )
    p.add_argument(
        "--enable-subclustering",
        action="store_true",
        help=(
            "Opt-in: split structurally heterogeneous clusters before "
            "fold-redundancy detection. Uses KDE + peak finding on each "
            "cluster's within-cluster TM-score distribution; bimodal "
            "clusters get hierarchically split. The standard "
            "fold-redundancy step then naturally merges any sub-cluster "
            "whose structure matches an existing cluster."
        ),
    )
    return p


def _process_one(
    og: str,
    *,
    cfg,
    force: bool,
    source: str,
    pfam_fallback: bool,
    enable_projection: bool,
    project_to_structureless: bool,
    enable_fold_grouping: bool,
    enable_subclustering: bool,
) -> dict:
    try:
        return lib.process_orthogroup(
            og,
            cfg=cfg,
            force=force,
            source=source,
            pfam_fallback=pfam_fallback,
            enable_projection=enable_projection,
            project_to_structureless=project_to_structureless,
            enable_fold_grouping=enable_fold_grouping,
            enable_subclustering=enable_subclustering,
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

    fn_args = dict(
        cfg=cfg,
        force=args.force,
        source=args.source,
        pfam_fallback=not args.no_pfam_fallback,
        enable_projection=not args.no_projection,
        project_to_structureless=not args.no_structureless_projection,
        enable_fold_grouping=not args.no_fold_grouping,
        enable_subclustering=args.enable_subclustering,
    )
    if args.parallel > 1:
        results = Parallel(n_jobs=args.parallel, backend="loky")(
            delayed(_process_one)(og, **fn_args) for og in ogs
        )
    else:
        results = [_process_one(og, **fn_args) for og in ogs]

    summary = pd.DataFrame(results)
    summary_path = paths.domain_index_local(cfg=cfg)
    bio_io.atomic_write_dataframe(summary, summary_path, index=False)
    n_fail = sum(1 for r in results if r.get("error"))
    logger.info("Done. ok=%d failed=%d  summary -> %s", len(results) - n_fail, n_fail, summary_path)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
