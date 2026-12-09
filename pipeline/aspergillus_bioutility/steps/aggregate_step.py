"""Aggregate reduce CLI — concatenate per-OG fragments into a canonical summary.

The Nextflow ``AGGREGATE_<step>`` processes ``collect()`` every per-OG fragment
for a step and invoke this once::

    python -m aspergillus_bioutility.steps.aggregate_step \\
        --step domain_splitting --run-id 2026_07_abc1234 \\
        --og-list ogs.txt --out domain_index.csv \\
        OG0000001.csv OG0000002.csv ...

It calls ``lib.aggregate.concatenate_fragments`` (the shared aggregate helper),
so the canonical summary is byte-identical, including the ``.incomplete``
partial-run sentinel.

The cross-OG patristic discordance aggregate is special (it recomputes from the
per-OG S3 tables rather than concatenating fragments, and also writes an S3 pair
file); pass ``--discordance`` to run ``lib.patristic_distances.aggregate_discordance``
instead. See the ``aggregate_patristic_discordance`` step.
"""

from __future__ import annotations
import argparse
import logging
import os
import sys
from pathlib import Path

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import aggregate as agg_lib

logger = logging.getLogger(__name__)


def _read_og_list(path: Path) -> list[str]:
    return [line.strip() for line in path.read_text().splitlines() if line.strip()]


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.aggregate_step",
        description="Concatenate per-OG fragments into a canonical summary CSV.",
    )
    p.add_argument(
        "--step",
        default=None,
        help="Step name (used for the fragment concat + messages). "
        "Not needed with --discordance.",
    )
    p.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Summary CSV to write. With --discordance, defaults to the configured results dir.",
    )
    p.add_argument(
        "--og-list",
        type=Path,
        required=True,
        help="File of expected OG IDs (one per line) — drives the "
        "partial-run / .incomplete detection.",
    )
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument("--run-id", default=None, help="Explicit run_id override.")
    p.add_argument(
        "--project-root",
        type=Path,
        default=None,
        help="chdir here before running so repo-relative output paths "
        "resolve as under the orchestrator (Nextflow local profile).",
    )
    p.add_argument(
        "--discordance",
        action="store_true",
        help="Run the cross-OG patristic-discordance aggregate "
        "(lib.patristic_distances.aggregate_discordance) instead "
        "of a fragment concat.",
    )
    p.add_argument(
        "fragments",
        nargs="*",
        type=Path,
        help="The collected per-OG fragment CSVs (fragment-concat mode).",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)

    if args.project_root is not None:
        os.chdir(args.project_root)
        logger.info("aggregate: chdir -> %s", args.project_root)

    ogs = _read_og_list(args.og_list)
    cfg = load_config(args.config, run_id_override=args.run_id)

    if args.discordance:
        from aspergillus_bioutility.lib import patristic_distances as pd_lib

        logger.info("aggregate: discordance over %d OG(s)", len(ogs))
        pd_lib.aggregate_discordance(ogs, cfg=cfg, output_path=args.out)
        return 0

    if not args.step or args.out is None:
        raise SystemExit("--step and --out are required in fragment-concat mode.")
    logger.info(
        "aggregate: step=%s fragments=%d expected_ogs=%d -> %s",
        args.step,
        len(args.fragments),
        len(ogs),
        args.out,
    )
    if args.step == "msa_complexity":
        # Special: concat AND add the corpus-relative composite (min-max length_cv
        # + z-score across the whole run), which can't be computed per-OG.
        from aspergillus_bioutility.lib import msa_complexity as mc

        mc.aggregate_index(args.fragments, args.out, ogs)
    else:
        agg_lib.concatenate_fragments(args.step, args.fragments, args.out, ogs)

    # Publish a durable copy under the run's S3 prefix. The local publishDir
    # target lives only on the head node, which is ephemeral on AWS Batch — the
    # per-OG artifacts stream to S3, but the concatenated summary would not.
    summary_uri = paths.result_s3("summaries", args.out.name, cfg=cfg)
    bio_io.mirror_file(args.out, summary_uri)
    logger.info("aggregate: mirrored summary -> %s", summary_uri)
    # A partial run leaves a `.incomplete` sentinel next to the summary; mirror
    # it too so the S3 copy isn't silently mistaken for a complete run.
    sentinel = args.out.with_suffix(args.out.suffix + ".incomplete")
    if sentinel.exists():
        bio_io.mirror_file(sentinel, paths.result_s3("summaries", sentinel.name, cfg=cfg))
    return 0


if __name__ == "__main__":
    sys.exit(main())
