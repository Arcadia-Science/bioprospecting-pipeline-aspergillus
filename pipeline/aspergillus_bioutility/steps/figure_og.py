"""S3-native per-orthogroup figure step.

Renders every per-OG figure for ONE orthogroup by calling
``lib.figures.plots.render_og`` with S3-native ``read_csv``/``save`` callbacks —
the per-OG unit the Batch fan-out runs one OG per task. Per-OG artifacts stream
from S3; the driver tables (domain_index, cross_modality) are read either from
the local results tree (head-node ``make figures``) or from the run's S3 mirror
(``--driver-source s3`` on Batch, which has no local ``data/`` tree). PNGs are
written under ``<results_dir>/figures/per_og/<og>/`` and mirrored to the run's
S3 figures prefix (mirror is a no-op under ``ASP_NO_S3_MIRROR``).

This is the headless, notebook-free equivalent of the figures notebook's per-OG
cells: same styling (``dpi=110`` + ``build_style``), same read/save semantics,
so its PNGs are pixel-identical.
"""

from __future__ import annotations
import argparse
import io
import logging
import sys
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib
from asp_core.selection import score_suffix, selected_flag, selected_score

matplotlib.use("Agg")  # headless

import matplotlib.pyplot as plt
import pandas as pd

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import VALID_MODES, Config
from aspergillus_bioutility.lib import figures as fig_lib
from aspergillus_bioutility.lib.figures import plots
from aspergillus_bioutility.lib.figures import style as fig_style

logger = logging.getLogger(__name__)


def _read_csv_uri(uri: str, **kwargs) -> pd.DataFrame | None:
    """Read a CSV from a local or S3 URI; return None if missing/unreadable
    (matches the figures notebook's `_read_csv_uri` — the plot functions test
    for `None`)."""
    try:
        if not bio_io.exists(uri):
            return None
        with bio_io.open_for_read(uri, mode="rb") as fh:
            body = fh.read()
        return pd.read_csv(io.BytesIO(body), **kwargs)
    except Exception as exc:  # noqa: BLE001 — best-effort per artifact
        logger.info("[skip] couldn't read %s: %s", uri, type(exc).__name__)
        return None


def _make_saver(cfg: Config) -> tuple[Callable[[str, str], None], list[str]]:
    """Build the per-OG `save(og, name)` callback + the list it appends written
    paths to. Writes under `<results_dir>/figures/per_og/<og>/<og>_<name>` with
    `bbox_inches="tight"` and mirrors to S3 (no-op under ASP_NO_S3_MIRROR)."""
    per_og_dir = cfg.local_results_dir / "figures" / "per_og"
    written: list[str] = []

    def _save(og: str, name: str) -> None:
        fname = f"{og}_{name}"
        d = per_og_dir / og
        d.mkdir(parents=True, exist_ok=True)
        out = d / fname
        with TemporaryDirectory(prefix=".figure-", dir=d) as temp:
            staged = Path(temp) / fname
            plt.savefig(staged, bbox_inches="tight")
            fig_lib.mirror_figure_to_s3(staged, paths.figure_per_og(og, fname, cfg=cfg))
            staged.replace(out)
        written.append(str(out))

    return _save, written


def _effective_mode(cfg: Config, driver_source: str) -> str:
    """Infer the mode that actually ran from which full-only summary CSVs exist
    (same heuristic as the notebook), so full-only figures are gated correctly.
    Checks the local tree or the S3 mirror per ``driver_source``."""
    names = ["tm_run_summary.csv", "og_discordance_summary.csv", "properties_outlier_index.csv"]
    for name in names:
        if driver_source == "local":
            p = cfg.local_results_dir / "summaries" / name
            if p.exists() and p.stat().st_size > 0:
                return "full"
        elif bio_io.exists(_driver_uri(cfg, "summaries", name, driver_source)):
            return "full"
    return "domain_only"


def _driver_uri(cfg: Config, subdir: str, name: str, driver_source: str) -> str:
    """Locate a driver table (domain_index / cross_modality). ``local`` reads the
    head-node results tree; ``s3`` reads the run's mirrored copy — the Batch
    reduces have no local ``data/`` tree, so they read the S3 mirror written by
    aggregate_step / triage."""
    if driver_source == "s3":
        return paths.result_s3(subdir, name, cfg=cfg)
    if driver_source == "local":
        return str(cfg.local_results_dir / subdir / name)
    raise ValueError(f"driver_source must be 'local' or 's3', got {driver_source!r}")


def _read_driver_csv(uri: str) -> pd.DataFrame | None:
    """Read a required driver table (local or S3); None if absent."""
    try:
        if not bio_io.exists(uri):
            return None
        with bio_io.open_for_read(uri, mode="rb") as fh:
            return pd.read_csv(io.BytesIO(fh.read()))
    except FileNotFoundError:
        return None


def _load_selection(cfg: Config, driver_source: str) -> dict:
    """Selected scores and flags, including unflagged and unscored rows."""
    cm = _read_driver_csv(_driver_uri(cfg, "triage", "cross_modality.csv", driver_source))
    if cm is None:
        logger.info("cross_modality.csv missing (%s); using original-score figures", driver_source)
        return {}
    return {
        (str(r["orthogroup"]), str(r["domain"]), str(r["accession"]), mod): (
            selected_score(r, mod),
            selected_flag(r, mod),
            r.get(f"{mod}{score_suffix(r)}_source_domain", str(r["domain"])),
        )
        for _, r in cm.iterrows()
        for mod in ("patristic", "physchem", "structural")
    }


def render_og_figures(
    cfg: Config,
    og: str,
    *,
    style: str = "default",
    driver_source: str = "local",
    mode: str | None = None,
) -> list[str]:
    """Render all per-OG figures for one orthogroup; return the local PNG paths
    written. Styling matches the notebook (dpi=110 + build_style) for pixel
    parity. ``driver_source`` selects where the domain_index / cross_modality
    driver tables are read from (``local`` head node, ``s3`` mirror for Batch);
    the per-OG artifacts themselves always stream from S3."""
    plt.rcParams.update({"figure.dpi": 110, "savefig.bbox": "tight"})
    sty, _ = fig_style.build_style(style)
    ogs_df = _read_driver_csv(_driver_uri(cfg, "summaries", "domain_index.csv", driver_source))
    if ogs_df is None:
        raise FileNotFoundError(f"domain_index.csv not found via driver_source={driver_source!r}")
    selection = _load_selection(cfg, driver_source)
    saver, written = _make_saver(cfg)
    mode = mode or _effective_mode(cfg, driver_source)
    plots.render_og(og, cfg, sty, ogs_df, _read_csv_uri, saver, selection, mode)
    logger.info("figure_og %s: wrote %d PNG(s)", og, len(written))
    return written


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.figure_og",
        description="Render every per-OG figure for ONE orthogroup (S3-native).",
    )
    p.add_argument("--og", required=True, help="Orthogroup id, e.g. OG0001237.")
    p.add_argument("--run-id", default=None, help="Explicit run_id (REQUIRED on Batch).")
    p.add_argument("--mode", choices=sorted(VALID_MODES), help="Effective mode from Nextflow.")
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument(
        "--base-dir",
        type=Path,
        default=None,
        help="Anchor for the config's relative reference paths (Batch: /opt/asp).",
    )
    p.add_argument(
        "--local-dir",
        type=Path,
        default=None,
        help="Override local_results_dir — a writable task dir on Batch (figures "
        "are mirrored to S3 regardless).",
    )
    p.add_argument(
        "--driver-source",
        choices=("local", "s3"),
        default="local",
        help="Where to read the domain_index / cross_modality driver tables "
        "(Batch reduces use 's3'; the head-node `make figures` uses 'local').",
    )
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
    render_og_figures(cfg, args.og, style=style, driver_source=args.driver_source, mode=args.mode)
    return 0


if __name__ == "__main__":
    sys.exit(main())
