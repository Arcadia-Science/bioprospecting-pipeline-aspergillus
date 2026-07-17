"""CLI driver for the per-OG MSA-complexity / difficulty step.

Scores each orthogroup's whole-OG NovelTree MSA into a one-row summary of
column-entropy, gap, length-heterogeneity and pairwise-identity statistics, then
adds a corpus-relative `composite_difficulty` across the whole run. Writes the
aggregate to `paths.msa_complexity_index_local`; triage reads it as a covariate.

Usage::

    python -m aspergillus_bioutility.steps.msa_complexity \\
        --orthogroups og_list.txt --parallel 4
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
from aspergillus_bioutility.lib import msa_complexity as lib

logger = logging.getLogger(__name__)

#: Only needs the NovelTree MSA (an input), so it runs in both modes.
MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.msa_complexity",
        description=(
            "Per-OG MSA complexity/difficulty metrics (column entropy, gaps, "
            "length CV, pairwise identity) + a corpus-relative composite score."
        ),
    )
    p.add_argument("--orthogroups", default="all")
    p.add_argument("--config", type=Path, default=None)
    p.add_argument("--parallel", type=int, default=1, help="Number of OGs to process in parallel.")
    p.add_argument(
        "--force",
        action="store_true",
        help="Re-compute even when the per-OG CSV already exists on S3.",
    )
    return p


def _process_one(og: str, *, cfg, force: bool) -> dict:
    try:
        return lib.process_orthogroup(og, cfg=cfg, force=force)
    except Exception as exc:
        logger.exception("%s: failed", og)
        return {
            "orthogroup": og,
            "error": repr(exc),
            "skipped": False,
            "status": "error",
            "paths_written": [],
        }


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

    # Compute the corpus-relative composite across every scored OG (cell 16).
    # The composite (min-max length_cv + z-score) is relative to the OG SET it's
    # computed over, so a subset run yields a subset-relative composite. Warn so
    # nobody treats a partial run's index as corpus-wide (the Snakemake/Nextflow
    # aggregate path computes it over ALL fragments, which is the canonical one).
    if str(args.orthogroups) != "all":
        logger.warning(
            "--orthogroups=%s is not the full corpus: composite_difficulty / "
            "composite_zscore in %s will be relative to THIS %d-OG subset, not "
            "the whole run. Use the aggregate over all OGs for the canonical composite.",
            args.orthogroups,
            "msa_complexity_index.csv",
            len(ogs),
        )
    summary = lib.compute_composite(pd.DataFrame(results))
    summary_path = paths.msa_complexity_index_local(cfg=cfg)
    bio_io.atomic_write_dataframe(summary, summary_path, index=False)
    n_fail = sum(1 for r in results if r.get("error"))
    logger.info("Done. ok=%d failed=%d  summary -> %s", len(results) - n_fail, n_fail, summary_path)
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
