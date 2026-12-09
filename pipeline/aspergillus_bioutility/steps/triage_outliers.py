"""CLI driver for the post-pipeline triage step.

Runs AFTER the per-modality pipeline finishes. The figures step consumes triage's
`cross_modality.csv` (for the selected-score overlays), so run triage BEFORE `make figures` —
the Nextflow port wires it that way (TRIAGE -> FIGURES); figures degrade gracefully if
triage output is absent. Reads only local summary CSVs + per-OG S3 artifacts;
no bioinformatics tools needed. Writes a small set of CSVs under `cfg.local_results_dir / "triage"`
that a human can open in Excel / pandas to pick candidate proteins.

Also emits `figures/outlier_summary.csv` (+ `.meta.json`) — the structured data
handoff the MCP server reads — via `lib.figures.export_outlier_summary`. Producing
it HERE (not only in the figures step) decouples the MCP's data from the optional,
expensive per-OG figure rendering: at scale you triage all OGs but plot only the
shortlist, and the MCP still sees every domain. The figures step re-emits the same
file (idempotent) so a standalone `make figures` stays self-sufficient.

Usage::

    python -m aspergillus_bioutility.steps.triage_outliers --config pipeline/pipeline.yaml

All thresholds (top-N, per-modality z, RF) come from the
`analysis.thresholds` block of `pipeline.yaml`; there are no threshold CLI flags.
The triage step re-thresholds all modalities on both score scales, so editing the
config is enough to refresh the boolean flags without re-running the per-modality
steps.

`cross_modality.csv` is the outer join of all three modalities per
(OG, domain, accession). `score_basis` identifies the selected flags; use
`n_modalities_flagging` or `n_modalities_flagging_rescaled` accordingly.
Gene names from UniProt + species from MSA headers are joined
in automatically (pass `--skip-gene-lookup` to disable).
"""

from __future__ import annotations
import argparse
import json
import logging
import os
import sys
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

from asp_core.artifacts import sha256

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import VALID_MODES, Config, load_config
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
        "(data/summaries, data/triage) resolve as under the orchestrator. Used by "
        "the Nextflow local profile.",
    )
    p.add_argument(
        "--base-dir",
        type=Path,
        default=None,
        help="Anchor for the config's relative local paths (Batch: /opt/asp). "
        "Sets local_results_dir / local_cache_dir without a chdir.",
    )
    p.add_argument(
        "--local-dir",
        type=Path,
        default=None,
        help="Override local_results_dir — a writable task dir on Batch (triage "
        "outputs are mirrored to S3 regardless).",
    )
    p.add_argument(
        "--driver-source",
        choices=("local", "s3"),
        default="local",
        help="Where to read the summary driver tables (domain_index, "
        "domain_consensus_outliers, msa_complexity_index): 's3' on Batch (no "
        "local data/ tree), 'local' on the head node.",
    )
    p.add_argument("--mode", choices=sorted(VALID_MODES), help="Effective mode from Nextflow.")
    p.add_argument(
        "--sort-by",
        choices=tuple(lib.SORT_KEYS),
        default=None,
        help="Ranking override (default: analysis.presentation.triage_sort_by from config).",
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


def _seed_uniprot_cache_from_s3(cfg) -> None:
    """Best-effort: download the run's S3 UniProt cache into the local cache path
    so the Batch triage task (cold local cache) reuses the head node's lookups.
    A missing S3 cache is fine — the lookup then fetches + mirrors it back."""
    local = paths.uniprot_cache_local(cfg=cfg)
    uri = paths.uniprot_cache_s3(cfg=cfg)
    if local.exists() or not bio_io.exists(uri):
        return
    local.parent.mkdir(parents=True, exist_ok=True)
    with bio_io.open_for_read(uri, mode="rb") as fh:
        local.write_bytes(fh.read())
    logger.info("triage: seeded UniProt cache from %s", uri)


def _run_triage(args: argparse.Namespace, cfg: Config, stage: Path) -> dict[str, Path]:
    work_cfg = replace(cfg, local_results_dir=stage)
    if args.driver_source == "local":
        (stage / "summaries").symlink_to(
            (cfg.local_results_dir / "summaries").resolve(), target_is_directory=True
        )
    # UniProt cache is shared via S3 (the local cache lives outside the results
    # tree, so Batch starts cold). Seed before the run; mirror back after — only
    # when a lookup will actually touch it.
    uses_uniprot = not args.skip_gene_lookup and not args.skip_uniprot
    if uses_uniprot:
        _seed_uniprot_cache_from_s3(cfg)

    out_paths = lib.triage(
        work_cfg,
        skip_gene_lookup=args.skip_gene_lookup,
        skip_uniprot=args.skip_uniprot,
        refresh_genes=args.refresh_genes,
        driver_source=args.driver_source,
        sort_by=args.sort_by,
    )

    if uses_uniprot:
        cache = paths.uniprot_cache_local(cfg=cfg)
        if cache.exists():
            bio_io.mirror_file(cache, paths.uniprot_cache_s3(cfg=cfg))

    # Emit the structured `outlier_summary.csv` (+ `.meta.json`) the MCP server
    # reads. Produced HERE (not only in the figures step) so the MCP has every
    # domain's data even when per-OG figures are skipped — the scale case where
    # you triage all OGs but plot only the shortlist. Lazy import keeps the heavy
    # figures deps off the triage CLI's fast paths. `effective_mode` is passed
    # explicitly (driver-source aware) since the default inference reads the local
    # summary tree, absent on Batch.
    from aspergillus_bioutility.lib import figures as fig

    summary_csv = fig.export_outlier_summary(
        cfg=work_cfg,
        effective_mode=args.mode or fig.infer_effective_mode(cfg, args.driver_source),
        triage_csv_path=out_paths["cross_modality"],
        require_triage=True,
    )
    if summary_csv is not None:
        out_paths["outlier_summary"] = summary_csv
        # The `.meta.json` sidecar is written beside the CSV rather than returned,
        # so it never reached the mirror loop below — leaving every S3-only run
        # without the one file that records its run_id. The MCP reads run_id from
        # that sidecar to resolve all its Tier-2 artifacts, so without it a fetched
        # table is unusable. Mirror it explicitly.
        meta_sidecar = summary_csv.with_suffix(".meta.json")
        if meta_sidecar.exists():
            out_paths["outlier_summary_meta"] = meta_sidecar

    # Mirror staged bytes before replacing the flat inspection copies. Concurrent
    # launches with different run roots can share a local results directory.
    summary = out_paths["summary"]
    summary.write_text(
        summary.read_text().replace(
            f"Outputs at {paths.triage_dir(cfg=work_cfg)}:",
            f"Outputs at {paths.triage_dir(cfg=cfg)}:",
        )
    )
    for path in out_paths.values():
        bio_io.mirror_file(path, paths.result_s3(path.parent.name, path.name, cfg=cfg))
    published = {}
    for name, path in out_paths.items():
        destination = cfg.local_results_dir / path.relative_to(stage)
        bio_io.atomic_write_bytes(destination, path.read_bytes())
        published[name] = destination
    triage_dir = paths.triage_dir(cfg=cfg)
    bio_io.atomic_write_text(triage_dir / ".run_id", cfg.run_id)
    manifest = {
        "run_root": paths.run_root(cfg),
        "sha256": {
            path.name: sha256(path) for path in out_paths.values() if path.parent.name == "triage"
        },
    }
    bio_io.atomic_write_text(triage_dir / ".provenance.json", json.dumps(manifest))
    return published


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    if args.project_root is not None:
        os.chdir(args.project_root)
        logger.info("triage: chdir -> %s", args.project_root)
    cfg = load_config(args.config, run_id_override=args.run_id, base_dir=args.base_dir)
    if args.local_dir is not None:
        cfg = replace(cfg, local_results_dir=args.local_dir)
    cfg.local_results_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".triage-", dir=cfg.local_results_dir) as temp:
        out_paths = _run_triage(args, cfg, Path(temp))

    print("\nTriage outputs:")
    for name, path in out_paths.items():
        print(f"  {name:<18} {path}")
    print("\n  open data/triage/cross_modality.csv for the shortlist.\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
