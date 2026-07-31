"""S3-native per-orthogroup figure step.

Renders every per-OG figure for ONE orthogroup by calling
``lib.figures.plots.render_og`` with S3-native ``read_csv``/``save`` callbacks —
the per-OG unit the Batch fan-out runs one OG per task. Per-OG artifacts stream
from S3; the driver tables (domain_index, cross_modality) are read from the
local results tree (the head-node summaries), matching the notebook. PNGs are
written under ``<results_dir>/figures/per_og/<og>/`` and mirrored to the run's
S3 figures prefix (mirror is a no-op under ``ASP_NO_S3_MIRROR``).

This is the headless, notebook-free equivalent of the figures notebook's per-OG
cells: same styling (``dpi=110`` + ``build_style``), same read/save semantics,
so its PNGs are pixel-identical.
"""

from __future__ import annotations
import io
import logging
from collections.abc import Callable

import matplotlib

matplotlib.use("Agg")  # headless

import matplotlib.pyplot as plt
import pandas as pd

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config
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
        plt.savefig(out, bbox_inches="tight")
        written.append(str(out))
        fig_lib.mirror_figure_to_s3(out, paths.figure_per_og(og, fname, cfg=cfg))

    return _save, written


def _effective_mode(cfg: Config) -> str:
    """Infer the mode that actually ran from which summary CSVs exist (same
    heuristic as the notebook), so full-only figures are gated correctly."""
    markers = [
        paths.tm_run_summary_local(cfg=cfg),
        paths.og_discordance_summary_local(cfg=cfg),
        paths.properties_outlier_index_local(cfg=cfg),
    ]
    return "full" if any(p.exists() and p.stat().st_size > 0 for p in markers) else "domain_only"


def _load_qflags(cfg: Config) -> dict:
    """Build the (og, domain, accession, modality) -> True FDR-flag lookup from
    triage's cross_modality table (empty when it's absent — figures degrade to
    the z-only encoding)."""
    qflags: dict = {}
    cm_path = paths.triage_cross_modality_local(cfg=cfg)
    if not cm_path.exists():
        logger.info("cross_modality.csv missing at %s; q-views degrade to z-only", cm_path)
        return qflags
    cm = pd.read_csv(cm_path)
    for _, r in cm.iterrows():
        og = str(r.get("orthogroup", ""))
        dom = str(r.get("domain", ""))
        acc = str(r.get("accession", ""))
        for mod in ("patristic", "physchem", "structural"):
            col = f"is_{mod}_outlier_fdr"
            if col in cm.columns and bool(r.get(col, False)):
                qflags[(og, dom, acc, mod)] = True
    return qflags


def render_og_figures(cfg: Config, og: str, *, style: str = "default") -> list[str]:
    """Render all per-OG figures for one orthogroup; return the local PNG paths
    written. Styling matches the notebook (dpi=110 + build_style) for pixel
    parity."""
    plt.rcParams.update({"figure.dpi": 110, "savefig.bbox": "tight"})
    sty, _ = fig_style.build_style(style)
    ogs_df = pd.read_csv(paths.domain_index_local(cfg=cfg))
    qflags = _load_qflags(cfg)
    saver, written = _make_saver(cfg)
    plots.render_og(og, cfg, sty, ogs_df, _read_csv_uri, saver, qflags, _effective_mode(cfg))
    logger.info("figure_og %s: wrote %d PNG(s)", og, len(written))
    return written
