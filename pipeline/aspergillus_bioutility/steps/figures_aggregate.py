"""S3-native global figures reduce: the 6 corpus figures + the gallery.

The bookend to the per-OG figure fan-out (``figure_og``). Renders the aggregate
summary plots (``lib.figures.aggregate``) and assembles the browsable gallery
(``lib.figures.generate_gallery``) over the per-OG PNGs the fan-out produced.

``--driver-source s3`` (Batch) reads the summary tables from the run's S3 mirror
and downloads the per-OG PNGs from S3 into the local figures tree so the
gallery's relative ``<img>`` paths resolve; ``local`` (head-node) reads the
results tree directly. The 6 aggregate PNGs + the gallery ``index.html`` are
mirrored to the run's S3 figures prefix (no-op under ``ASP_NO_S3_MIRROR``).
"""

from __future__ import annotations
import argparse
import io
import logging
import sys
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")  # headless

import matplotlib.pyplot as plt
import pandas as pd

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import VALID_MODES, Config
from aspergillus_bioutility.lib import figures as fig_lib
from aspergillus_bioutility.lib.figures import aggregate as agg
from aspergillus_bioutility.lib.figures import style as fig_style

logger = logging.getLogger(__name__)


def _make_loader(cfg: Config, driver_source: str):
    """Return a `load(local_path) -> DataFrame | None` for the aggregate cells,
    which pass their `paths.*_local` Path. On `s3` the local summary path is
    remapped to its S3 mirror (`result_s3("summaries", <name>)`)."""

    def _load(path: Path) -> pd.DataFrame | None:
        uri = (
            paths.result_s3("summaries", Path(path).name, cfg=cfg)
            if driver_source == "s3"
            else str(path)
        )
        try:
            if not bio_io.exists(uri):
                return None
            with bio_io.open_for_read(uri, mode="rb") as fh:
                return pd.read_csv(io.BytesIO(fh.read()))
        except FileNotFoundError:
            return None

    return _load


def _make_saver(cfg: Config):
    """Return `(save(name), uris)` writing under `<results_dir>/figures/aggregate/`
    (+ S3 mirror). Plain `savefig` relying on the tight-bbox rcParam, matching the
    notebook's aggregate `_save`."""
    agg_dir = cfg.local_results_dir / "figures" / "aggregate"
    uris: list[str] = []

    def _save(name: str) -> None:
        agg_dir.mkdir(parents=True, exist_ok=True)
        out = agg_dir / name
        plt.savefig(out)
        uris.append(str(out))
        fig_lib.mirror_figure_to_s3(out, paths.figure_aggregate(name, cfg=cfg))

    return _save, uris


def _effective_mode(cfg: Config, driver_source: str) -> str:
    names = ["tm_run_summary.csv", "og_discordance_summary.csv", "properties_outlier_index.csv"]
    for name in names:
        if driver_source == "local":
            p = cfg.local_results_dir / "summaries" / name
            if p.exists() and p.stat().st_size > 0:
                return "full"
        elif bio_io.exists(paths.result_s3("summaries", name, cfg=cfg)):
            return "full"
    return "domain_only"


def _gather_per_og_uris(cfg: Config, driver_source: str) -> dict[str, list[str]]:
    """Collect per-OG PNG paths for the gallery. `local` reads the figures tree;
    `s3` downloads the fan-out's PNGs from S3 into the local tree so the gallery's
    relative <img> paths resolve."""
    per_og_dir = cfg.local_results_dir / "figures" / "per_og"
    out: dict[str, list[str]] = {}
    if driver_source == "local":
        if per_og_dir.exists():
            for ogd in sorted(p for p in per_og_dir.iterdir() if p.is_dir()):
                pngs = sorted(str(p) for p in ogd.glob("*.png"))
                if pngs:
                    out[ogd.name] = pngs
        return out
    root = f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/figures/per_og/"
    try:
        og_dirs = bio_io.listdir(root)
    except FileNotFoundError:
        og_dirs = []
    for og in og_dirs:
        prefix = f"{root}{og}/"
        try:
            names = [n for n in bio_io.listdir(prefix) if n.endswith(".png")]
        except FileNotFoundError:
            continue
        imgs: list[str] = []
        for n in names:
            dst = per_og_dir / og / n
            dst.parent.mkdir(parents=True, exist_ok=True)
            with bio_io.open_for_read(prefix + n, mode="rb") as fh:
                dst.write_bytes(fh.read())
            imgs.append(str(dst))
        if imgs:
            out[og] = sorted(imgs)
    return out


def _triage_csv_local(cfg: Config, driver_source: str) -> Path | None:
    """The cross_modality table for the gallery's candidate table, or None if this
    run has none. `s3` (the default, and the only correct choice for a Batch run)
    resolves the run's own copy on S3, caching it under the local triage dir;
    `local` is an explicit opt-out that uses whatever is on disk in place."""
    if driver_source == "local":
        local = paths.triage_cross_modality_local(cfg=cfg)
        return local if local.exists() else None
    return paths.fetch_triage_table("cross_modality.csv", cfg=cfg, s3_only=True)


def render_aggregate_and_gallery(
    cfg: Config, *, style: str = "default", driver_source: str = "local", mode: str | None = None
) -> Path:
    """Render the 6 aggregate figures and the gallery; return the local gallery
    path. Aggregate PNGs + index.html are mirrored to S3."""
    if driver_source == "local":
        return _render(cfg, style=style, driver_source=driver_source, mode=mode)
    # S3 runs build and publish from their own files before replacing the
    # flat working copies, which may be shared with another run.
    cfg.local_results_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".figures-", dir=cfg.local_results_dir) as temp:
        stage = Path(temp)
        gallery = _render(
            replace(cfg, local_results_dir=stage),
            style=style,
            driver_source=driver_source,
            mode=mode,
        )
        for path in (stage / "figures").rglob("*"):
            if path.is_file() and path != gallery:
                destination = cfg.local_results_dir / path.relative_to(stage)
                destination.parent.mkdir(parents=True, exist_ok=True)
                path.replace(destination)
        destination = paths.figure_gallery_local(cfg=cfg)
        destination.parent.mkdir(parents=True, exist_ok=True)
        gallery.replace(destination)
    return paths.figure_gallery_local(cfg=cfg)


def _render(cfg: Config, *, style: str, driver_source: str, mode: str | None) -> Path:
    plt.rcParams.update({"figure.dpi": 110, "savefig.bbox": "tight"})
    sty, _ = fig_style.build_style(style)
    mode = mode or _effective_mode(cfg, driver_source)
    load = _make_loader(cfg, driver_source)
    save, agg_uris = _make_saver(cfg)

    agg.pipeline_status(cfg, sty, mode, load, save)
    agg.domains_per_og(cfg, sty, load, save)
    agg.outlier_rate_per_og(cfg, sty, load, save)
    agg.patristic_r2(cfg, sty, mode, load, save)
    agg.properties_outliers(cfg, sty, mode, load, save)
    agg.tm_success_rate(cfg, sty, mode, load, save)

    per_og_uris = _gather_per_og_uris(cfg, driver_source)
    gallery = paths.figure_gallery_local(cfg=cfg)
    triage_csv = _triage_csv_local(cfg, driver_source)
    fig_lib.generate_gallery(
        cfg=cfg,
        aggregate_uris=agg_uris,
        per_og_uris=per_og_uris,
        output_path=gallery,
        effective_mode=mode,
        triage_csv_path=triage_csv,
        disable_triage_table=driver_source == "s3" and triage_csv is None,
    )
    fig_lib.mirror_figure_to_s3(gallery, paths.result_s3("figures", "index.html", cfg=cfg))
    logger.info(
        "figures_aggregate: %d aggregate + %d per-OG OG(s); gallery -> %s",
        len(agg_uris),
        len(per_og_uris),
        gallery,
    )
    return gallery


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.figures_aggregate",
        description="Render the corpus aggregate figures + the browsable gallery.",
    )
    p.add_argument("--run-id", default=None, help="Explicit run_id (REQUIRED on Batch).")
    p.add_argument("--mode", choices=sorted(VALID_MODES), help="Effective mode from Nextflow.")
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument("--base-dir", type=Path, default=None, help="Reference-path anchor (/opt/asp).")
    p.add_argument("--local-dir", type=Path, default=None, help="Override local_results_dir.")
    p.add_argument("--driver-source", choices=("local", "s3"), default="local")
    p.add_argument(
        "--style",
        default=None,
        help="Figure style override: default | arcadia. When omitted, uses "
        "analysis.presentation.figure_style from --config.",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    from aspergillus_bioutility.config import load_config

    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config, run_id_override=args.run_id, base_dir=args.base_dir)
    if args.local_dir is not None:
        cfg = replace(cfg, local_results_dir=args.local_dir)
    style = args.style if args.style is not None else cfg.analysis.presentation.figure_style
    render_aggregate_and_gallery(cfg, style=style, driver_source=args.driver_source, mode=args.mode)
    return 0


if __name__ == "__main__":
    sys.exit(main())
