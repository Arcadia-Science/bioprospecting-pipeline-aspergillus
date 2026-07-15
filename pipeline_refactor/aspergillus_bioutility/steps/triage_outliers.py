"""CLI driver for the post-pipeline triage step.

Runs AFTER the per-modality pipeline finishes. The figures step consumes triage's
`cross_modality.csv` (for the FDR-flag overlays), so run triage BEFORE `make figures` —
the Nextflow port wires it that way (TRIAGE -> FIGURES); figures degrade gracefully if
triage output is absent. Reads only local summary CSVs + per-OG S3 artifacts; no bioinformatics tools
needed. Writes a small set of CSVs under `cfg.local_results_dir / "triage"`
that a human can open in Excel / pandas to pick candidate proteins.

Also emits `figures/outlier_summary.csv` (+ `.meta.json`) — the structured data
handoff the MCP server reads — via `lib.figures.export_outlier_summary`. Producing
it HERE (not only in the figures step) decouples the MCP's data from the optional,
expensive per-OG figure rendering: at scale you triage all OGs but plot only the
shortlist, and the MCP still sees every domain. The figures step re-emits the same
file (idempotent) so a standalone `make figures` stays self-sufficient.

Usage::

    python -m aspergillus_bioutility.steps.triage_outliers \\
        --config pipeline_refactor/pipeline.yaml \\
        --top-n 200 \\
        --rf-threshold 0.5

The per-modality z-thresholds default to the library defaults (3.5 — see
`lib/peripherality_common.DEFAULT_PERIPHERALITY_Z_THRESHOLD`). Pass
`--physchem-z-threshold`, `--patristic-z-threshold`, or `--structural-z-threshold`
to override. The triage step re-thresholds patristic + structural from raw z,
so changing the threshold here is enough to refresh the boolean flags without
re-running the per-modality steps.

`cross_modality.csv` is the outer join of all three modalities per
(OG, domain, accession). Filter on `n_modalities_flagging >= 2` for the
shortlist. Gene names from UniProt + species from MSA headers are joined
in automatically (pass `--skip-gene-lookup` to disable).
"""

from __future__ import annotations
import argparse
import logging
import os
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
        "--run-id",
        default=None,
        help="Explicit run_id override (REQUIRED on ephemeral/Batch tasks — the "
             "sticky pipeline.lock does not persist across containers).",
    )
    p.add_argument(
        "--project-root",
        type=Path,
        default=None,
        help="chdir here before running so repo-relative summary paths "
             "(data/summaries, data/triage) resolve as under Snakemake. Used by "
             "the Nextflow local profile.",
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
        help="z above which a protein is flagged as a physchem outlier (one-sided).",
    )
    p.add_argument(
        "--patristic-z-threshold",
        type=float,
        default=lib.DEFAULT_PATRISTIC_Z_THRESHOLD,
        help="z above which a leaf is flagged as a patristic-peripherality outlier (one-sided).",
    )
    p.add_argument(
        "--structural-z-threshold",
        type=float,
        default=lib.DEFAULT_STRUCTURAL_Z_THRESHOLD,
        help="z above which a member is flagged as a structural-peripherality outlier (one-sided).",
    )
    p.add_argument(
        "--rf-threshold",
        type=float,
        default=lib.DEFAULT_RF_THRESHOLD,
        help="norm_rf above which a (OG, domain) is flagged as topologically discordant.",
    )
    p.add_argument(
        "--fdr-alpha",
        type=float,
        default=lib.DEFAULT_FDR_ALPHA,
        help=(
            "Benjamini-Hochberg FDR target. Each modality's z-scores are "
            "converted to one-sided upper-tail p-values under the standard "
            "normal null and BH-adjusted across the modality; the resulting "
            "`is_*_outlier_fdr` flag (and `n_modalities_flagging_fdr` count) "
            "lives alongside the z-threshold flag. Default 0.05."
        ),
    )
    p.add_argument(
        "--skip-gene-lookup",
        action="store_true",
        help="Skip ALL annotation (no MSA species lookup, no UniProt). Offline runs.",
    )
    p.add_argument(
        "--skip-uniprot",
        action="store_true",
        help=(
            "Skip just the UniProt REST call (so gene_primary / protein_name "
            "are blank). Species (`organism`) is still populated from the "
            "NovelTree MSA headers. Use when UniProt is flaky."
        ),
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
    if args.project_root is not None:
        os.chdir(args.project_root)
        logger.info("triage: chdir -> %s", args.project_root)
    cfg = load_config(args.config, run_id_override=args.run_id)

    out_paths = lib.triage(
        cfg,
        n_top=args.top_n,
        physchem_z_threshold=args.physchem_z_threshold,
        patristic_z_threshold=args.patristic_z_threshold,
        structural_z_threshold=args.structural_z_threshold,
        rf_threshold=args.rf_threshold,
        fdr_alpha=args.fdr_alpha,
        skip_gene_lookup=args.skip_gene_lookup,
        skip_uniprot=args.skip_uniprot,
        refresh_genes=args.refresh_genes,
    )

    # Emit the structured `outlier_summary.csv` (+ `.meta.json`) the MCP server
    # reads. Produced HERE (not only in the figures step) so the MCP has every
    # domain's data even when per-OG figures are skipped — the scale case where
    # you triage all OGs but plot only the shortlist. Lazy import keeps the heavy
    # figures deps off the triage CLI's fast paths.
    from aspergillus_bioutility.lib import figures as fig

    summary_csv = fig.export_outlier_summary(cfg=cfg)
    if summary_csv is not None:
        out_paths["outlier_summary"] = summary_csv

    print("\nTriage outputs:")
    for name, path in out_paths.items():
        print(f"  {name:<18} {path}")
    print("\n  open data/triage/cross_modality.csv for the shortlist.\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
