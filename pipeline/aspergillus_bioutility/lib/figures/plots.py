"""Per-orthogroup figures — one function per plot family.

Extracted verbatim from the per-OG cells of ``notebooks/make_figures.ipynb``.
Each function renders ONE orthogroup's figure and returns ``True`` if it drew
(``False`` if it skipped for missing/empty data), so the caller can count how
many OGs were drawn. The notebook keeps the ``for og in PER_OG_LIST`` loop and
passes each OG in; the pipeline's per-OG figure step will call the same
functions one OG per Batch task.

Dependencies that carry notebook/​run state are injected as callbacks so the
plotting logic is shared verbatim with no duplication:

* ``read_csv(uri, **kwargs) -> DataFrame | None`` — read a local/S3 CSV.
* ``save(og, name) -> None`` — persist the current figure (savefig + S3 mirror
  + gallery-URI tracking); mirrors are no-ops under ``ASP_NO_S3_MIRROR``.
* ``qflags[(og, domain, accession, modality)] -> bool`` — FDR-flag lookup from
  triage's cross_modality table (empty dict degrades to z-only encoding).
"""

from __future__ import annotations
from collections.abc import Callable

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config

ReadCsv = Callable[..., "pd.DataFrame | None"]
SaveOG = Callable[[str, str], None]


def rf_per_domain(og: str, cfg: Config, sty: dict, read_csv: ReadCsv, save: SaveOG) -> bool:
    rf_df = read_csv(paths.domain_rf_summary(og, cfg=cfg))
    if rf_df is None or rf_df.empty or "norm_rf" not in rf_df.columns:
        return False

    # Sort by domain index (domain1, domain2, …) for stable order.
    if "domain" in rf_df.columns:
        rf_df = rf_df.copy()
        rf_df["_d"] = rf_df["domain"].astype(str).str.extract(r"(\d+)").astype(float)
        rf_df = rf_df.sort_values("_d").drop(columns="_d").reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(max(6, len(rf_df) * 1.6), 4.8))

    norm_rf = rf_df["norm_rf"].astype(float)
    n_shared = rf_df.get("n_shared", pd.Series([None] * len(rf_df)))
    status = rf_df.get("status", pd.Series([""] * len(rf_df)))

    # Bar colour: green for "ok"; grey for any skip/error
    bar_colors = [sty["status_ok"] if str(s) == "ok" else sty["status_skip2"] for s in status]
    bars = ax.bar(
        rf_df["domain"].astype(str),
        norm_rf.fillna(0),
        color=bar_colors,
        edgecolor="black",
        linewidth=0.6,
    )

    # On each bar: norm_rf to two decimals + n_shared for context
    for bar, nrf, ns, s in zip(bars, norm_rf, n_shared, status, strict=False):
        if pd.isna(nrf):
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                0.5,
                str(s) or "no data",
                ha="center",
                va="center",
                fontsize=9,
                color="gray",
                rotation=0,
            )
            continue
        ax.text(
            bar.get_x() + bar.get_width() / 2,
            nrf + 0.025,
            f"{nrf:.2f}",
            ha="center",
            fontsize=10,
            fontweight="bold",
        )
        if ns is not None and pd.notna(ns):
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                -0.05,
                f"n_shared={int(ns)}",
                ha="center",
                va="top",
                fontsize=8,
                color="0.4",
            )

    ax.set_ylim(-0.15, 1.1)
    ax.set_ylabel("Robinson-Foulds discordance (norm_rf)")
    ax.set_title(
        f"{og} — domain tree vs OG tree\n" f"0 = identical topology · 1 = every branch disagrees",
        fontsize=11,
    )

    for spine in ("top",):
        ax.spines[spine].set_visible(False)
    plt.tight_layout()
    save(og, "rf_per_domain.png")
    plt.close(fig)
    return True


def patristic_orig_vs_time(
    og: str, cfg: Config, sty: dict, read_csv: ReadCsv, save: SaveOG
) -> bool:
    orig = read_csv(paths.patristic_csv(og, "original", cfg=cfg), compression="gzip")
    timec = read_csv(paths.patristic_csv(og, "time_calibrated", cfg=cfg), compression="gzip")
    if orig is None or timec is None or orig.empty or timec.empty:
        return False
    merged = orig.rename(columns={"patristic_distance": "original_dist"}).merge(
        timec.rename(columns={"patristic_distance": "time_dist"}),
        on=["orthogroup", "gene_a", "gene_b"],
        how="inner",
    )
    if merged.empty:
        return False
    x = merged["time_dist"].to_numpy()
    y = merged["original_dist"].to_numpy()
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.scatter(x, y, s=14, alpha=0.5, edgecolor="none", color=sty["tm_kept"])
    # Forced-through-origin slope
    if (x**2).sum() > 0:
        slope = (x * y).sum() / (x**2).sum()
        xs = np.linspace(0, x.max(), 100)
        ax.plot(xs, slope * xs, color=sty["regression"], linewidth=1.5, label=f"β = {slope:.2g}")
        ax.legend(loc="best", fontsize=9)
    ax.set_xlabel("time-calibrated patristic distance (Myr)")
    ax.set_ylabel("original patristic distance (subs / site)")
    ax.set_title(f"{og} — original vs time-calibrated")
    plt.tight_layout()
    save(og, "patristic_orig_vs_time.png")
    plt.close(fig)
    return True
