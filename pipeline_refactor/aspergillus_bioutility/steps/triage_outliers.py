"""CLI driver for the post-pipeline triage step.

Runs AFTER the per-modality pipeline finishes (typically AFTER `make figures`).
Reads only local summary CSVs + per-OG S3 artifacts; no bioinformatics tools
needed. Writes a small set of CSVs under `cfg.local_results_dir / "triage"`
that a human can open in Excel / pandas to pick candidate proteins.

Usage::

    python -m aspergillus_bioutility.steps.triage_outliers \\
        --config pipeline_refactor/pipeline.yaml \\
        --top-n 200 \\
        --physchem-z-threshold 2.0 \\
        --rf-threshold 0.5

The `cross_modality.csv` output is the shortlist — proteins flagged by ≥2
modalities. Gene names + species are joined in from UniProt's REST API
(cached locally so re-runs are free; pass `--skip-gene-lookup` to disable).
"""

from __future__ import annotations
import argparse
import logging
import sys
from pathlib import Path

from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import triage as lib

logger = logging.getLogger(__name__)

#: This step is independent of run mode — it just reads whatever summaries exist.
MODES: set[str] = {"full", "domain_only"}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.triage_outliers",
        description="Rank pipeline outliers and flag cross-modality candidates.",
    )
    p.add_argument(
        "--config",
        type=Path,
        default=None,
        help="Path to pipeline.yaml (default: package-shipped pipeline.yaml).",
    )
    p.add_argument(
        "--top-n",
        type=int,
        default=lib.DEFAULT_TOP_N,
        help="Per-modality top-N rows kept in the ranked tables.",
    )
    p.add_argument(
        "--physchem-z-threshold",
        type=float,
        default=lib.DEFAULT_PHYSCHEM_Z_THRESHOLD,
        help="|z| above which a protein is flagged as a physchem outlier.",
    )
    p.add_argument(
        "--rf-threshold",
        type=float,
        default=lib.DEFAULT_RF_THRESHOLD,
        help="norm_rf above which a (OG, domain) is flagged as topologically discordant.",
    )
    p.add_argument(
        "--skip-gene-lookup",
        action="store_true",
        help="Skip the UniProt REST gene-name annotation (offline runs).",
    )
    p.add_argument(
        "--refresh-genes",
        action="store_true",
        help="Bypass the local UniProt cache and re-fetch every accession.",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)

    out_paths = lib.triage(
        cfg,
        n_top=args.top_n,
        physchem_z_threshold=args.physchem_z_threshold,
        rf_threshold=args.rf_threshold,
        skip_gene_lookup=args.skip_gene_lookup,
        refresh_genes=args.refresh_genes,
    )

    print("\nTriage outputs:")
    for name, path in out_paths.items():
        print(f"  {name:<18} {path}")
    print("\n  open data/triage/cross_modality.csv for the shortlist.\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
