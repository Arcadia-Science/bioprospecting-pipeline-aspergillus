"""Fetch pinned inputs or rebuild the publication HTML entirely offline."""

from __future__ import annotations
import argparse
from pathlib import Path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "command",
        choices=[
            "fetch",
            "fetch-noveltree",
            "fetch-coverage",
            "fetch-outliers",
            "fetch-cases",
            "fetch-cohort",
            "fetch-pairs",
            "fetch-fullcontext",
            "build",
            "render",
            "repeated-taxa",
            "export-figures",
        ],
    )
    parser.add_argument(
        "--figures",
        nargs="+",
        default=(),
        metavar="STAGE",
        help="With render, redraw these figure stages from saved analysis (or use all).",
    )
    args = parser.parse_args()
    if args.figures and args.command != "render":
        parser.error("--figures is only supported with render")
    root = Path(__file__).resolve().parents[1]
    if args.command == "fetch-pairs":
        import boto3

        from .context import analyze_context
        from .pairs import analyze_pairs

        client = boto3.client("s3")
        stats, examples, _ = analyze_pairs(root, client)
        analyze_context(root, examples, client)
        print(f"Pinned {len(stats['examples'])} checked pairs and one context contrast")
    elif args.command == "fetch-cohort":
        import boto3
        from botocore.config import Config

        from .cohort_sources import fetch_cohort

        lock = fetch_cohort(root, boto3.client("s3", config=Config(max_pool_connections=32)))
        print(f"Pinned {lock['object_count']:,} cohort source files")
    elif args.command == "fetch-fullcontext":
        import boto3
        from botocore.config import Config

        from .fullcontext_sources import fetch_fullcontext

        lock = fetch_fullcontext(root, boto3.client("s3", config=Config(max_pool_connections=32)))
        print(f"Pinned {lock['object_count']:,} full-sequence FASTAs")
    elif args.command == "export-figures":
        from .figure_bundle import export_figures

        print(export_figures(root))
    elif args.command == "fetch-cases":
        import boto3

        from .cases import fetch_cases

        audit = fetch_cases(root, boto3.client("s3"))
        print(f"Pinned inputs for {len(audit['selected'])} worked examples")
    elif args.command in {"fetch-coverage", "fetch-outliers"}:
        import boto3
        from botocore.config import Config

        from .coverage_sources import fetch_coverage
        from .outlier_sources import fetch_outliers

        fetcher = fetch_coverage if args.command == "fetch-coverage" else fetch_outliers
        lock = fetcher(root, boto3.client("s3", config=Config(max_pool_connections=32)))
        print(f"Pinned {lock['object_count']:,} source files")
    elif args.command in {"fetch", "fetch-noveltree"}:
        import boto3

        from .sources import fetch_noveltree, fetch_sources

        fetcher = fetch_sources if args.command == "fetch" else fetch_noveltree
        lock = fetcher(root, boto3.client("s3"))
        print(f"Pinned {len(lock['sources'])} source files")
    elif args.command == "repeated-taxa":
        from .repeated_taxa_report import build_repeated_taxa
        from .report import write_lock

        with write_lock(root):
            results, _, _ = build_repeated_taxa(root)
        print(f"Audited {len(results['taxonomy']['repeated_taxa'])} repeated species offline")
    elif args.command == "render":
        from .report import write_lock
        from .saved_render import render

        try:
            with write_lock(root):
                render(root, args.figures)
        except (ValueError, FileNotFoundError) as error:
            parser.exit(1, f"Publication render failed: {error}\n")
        print(f"Rendered {root / 'private/index.html'} from saved analysis")
    else:
        from .report import build, write_lock

        with write_lock(root):
            stats = build(root)
        print(f"Built local report {root / 'private/index.html'}: {stats['counts']}")


if __name__ == "__main__":
    main()
