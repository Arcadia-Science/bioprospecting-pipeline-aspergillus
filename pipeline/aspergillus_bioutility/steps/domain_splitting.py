"""CLI driver for the per-OG domain-splitting step (standalone joblib fan-out).

Defaults MATCH the orchestrators (Snakefile / run_step / Makefile): `foldseek_cath`
with `--supersplit` and `--enable-subclustering` ON. Pass `--domain-method per_protein`
(and/or `--no-supersplit`) to opt out.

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

import pandas as pd
from joblib import Parallel, delayed

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import orthogroups, paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import cath_domain_splitting as cath_lib
from aspergillus_bioutility.lib import domain_splitting as lib

logger = logging.getLogger(__name__)

MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.domain_splitting",
        description="Per-OG domain splitting (default foldseek_cath; per_protein optional).",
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
        "--domain-method",
        choices=["per_protein", "foldseek_cath"],
        default="foldseek_cath",
        help=(
            "Domain-definition method (default 'foldseek_cath', matching the orchestrators): "
            "structural search vs CATH50 + greedy tiling + structural subtyping (structured "
            "members only). 'per_protein': TED parse + KDE cluster + HMM project + reconcile "
            "(covers structureless members). The TED-specific flags below are ignored under "
            "'foldseek_cath'."
        ),
    )
    p.add_argument(
        "--foldseek-threads",
        type=int,
        default=8,
        help=(
            "foldseek_cath only: thread budget for the per-OG foldseek searches. "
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
            "foldseek_cath only (default ON; --no-supersplit to disable): split a struct_subtype "
            "that recurs within one protein into separate positional/structural slots (own domainN "
            "each, no _copy pooling) — e.g. a helicase's two RecA lobes become domain1/domain2. "
            "Segments spanning >1 slot are flagged ambiguous and excluded from outlier detection."
        ),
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
        action=argparse.BooleanOptionalAction,
        default=True,
        help=(
            "per_protein only (default ON; --no-enable-subclustering to disable): split "
            "structurally heterogeneous clusters before fold-redundancy detection. Uses KDE "
            "+ peak finding on each cluster's within-cluster TM-score distribution; bimodal "
            "clusters get hierarchically split. The standard fold-redundancy step then "
            "naturally merges any sub-cluster whose structure matches an existing cluster."
        ),
    )
    return p


def _process_one(
    og: str,
    *,
    cfg,
    force: bool,
    domain_method: str,
    supersplit: bool,
    foldseek_threads: int,
    source: str,
    pfam_fallback: bool,
    enable_projection: bool,
    project_to_structureless: bool,
    enable_fold_grouping: bool,
    enable_subclustering: bool,
) -> dict:
    try:
        if domain_method == "foldseek_cath":
            return cath_lib.process_orthogroup_cath(
                og,
                cfg=cfg,
                force=force,
                supersplit=supersplit,
                threads=foldseek_threads,
            )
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

    # Cap per-worker foldseek threads so N parallel workers don't collectively
    # oversubscribe (each worker spawns its own foldseek). Snakemake path is
    # unaffected — it runs one OG per job at the default 8.
    foldseek_threads = max(1, args.foldseek_threads // max(1, args.parallel))
    if args.domain_method == "foldseek_cath" and args.parallel > 1:
        logger.info(
            "foldseek_cath: %d parallel worker(s) × %d foldseek thread(s) each",
            args.parallel,
            foldseek_threads,
        )

    fn_args = dict(
        cfg=cfg,
        force=args.force,
        domain_method=args.domain_method,
        supersplit=args.supersplit,
        foldseek_threads=foldseek_threads,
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
