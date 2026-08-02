"""Corpus-level (aggregate) figures — the 6 summary plots.

Extracted verbatim from ``notebooks/make_figures.ipynb`` (the "Pipeline summary
figures" section). Each function reads one summary table via the injected
``load`` callback, draws one matplotlib figure, and persists it via the injected
``save(name)`` callback — which owns ``savefig`` + the S3 mirror + URI tracking.

Injecting ``load``/``save`` keeps the plotting logic identical between the
interactive notebook (which passes its ``_load``/``_save``) and the pipeline's
figures step (which passes S3-native equivalents), with no duplicated plot code.
"""

from __future__ import annotations
from collections.abc import Callable
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config

Loader = Callable[[Path], "pd.DataFrame | None"]
Saver = Callable[[str], None]


def pipeline_status(cfg: Config, sty: dict, effective_mode: str, load: Loader, save: Saver) -> None:
    STEP_SUMMARIES = {
        "domain_splitting": paths.domain_index_local(cfg=cfg),
        "domain_properties": paths.domain_consensus_outliers_local(cfg=cfg),
        "domain_rf": paths.domain_rf_combined_local(cfg=cfg),
    }
    if effective_mode == "full":
        STEP_SUMMARIES.update(
            {
                "tm_scores": paths.tm_run_summary_local(cfg=cfg),
                "properties_outliers": paths.properties_outlier_index_local(cfg=cfg),
                "patristic": paths.og_discordance_summary_local(cfg=cfg),
            }
        )

    rows = []
    for step, p in STEP_SUMMARIES.items():
        df = load(p)
        if df is None:
            continue
        n_skipped = int(df.get("skipped", pd.Series(dtype=bool)).fillna(False).astype(bool).sum())
        n_error = int(df.get("error", pd.Series(dtype=object)).notna().sum())
        n_ok = len(df) - n_skipped - n_error
        rows.append({"step": step, "ok": n_ok, "skipped": n_skipped, "failed": n_error})

    if not rows:
        print("no summaries found — run the pipeline first")
        status_df = pd.DataFrame()
    else:
        status_df = pd.DataFrame(rows).set_index("step")
        print(status_df)

    if not status_df.empty:
        ax = status_df[["ok", "skipped", "failed"]].plot(
            kind="bar",
            stacked=True,
            color=[sty["status_ok"], sty["status_skip"], sty["status_bad"]],
            figsize=(7, 4),
        )
        ax.set_ylabel("orthogroups")
        ax.set_title("Pipeline status by step")
        # Outline the legend swatches so the "ok" green does not blend into the bars.
        _leg = ax.get_legend()
        if _leg is not None:
            for _patch in _leg.get_patches():
                _patch.set_edgecolor("black")
                _patch.set_linewidth(0.8)
        plt.xticks(rotation=20, ha="right")
        plt.tight_layout()
        save("01_pipeline_status.png")
        plt.show()


def domains_per_og(cfg: Config, sty: dict, load: Loader, save: Saver) -> None:
    df = load(paths.domain_index_local(cfg=cfg))
    if df is not None and "n_clusters" in df.columns:
        fig, ax = plt.subplots(figsize=(7, 4))
        df["n_clusters"].astype("Int64").value_counts().sort_index().plot(
            kind="bar",
            ax=ax,
            color=sty["qc_hist_a"],
            rot=0,
        )
        ax.set_xlabel("number of domains found")
        ax.set_ylabel("number of orthogroups")
        ax.set_title("Domains per orthogroup")
        plt.tight_layout()
        save("02_domains_per_og.png")
        plt.show()


def outlier_rate_per_og(cfg: Config, sty: dict, load: Loader, save: Saver) -> None:
    df = load(paths.domain_consensus_outliers_local(cfg=cfg))
    if df is not None and "n_parent_proteins_flagged" in df.columns:
        flagged = df["n_parent_proteins_flagged"].astype(float)
        n_total = df.get("n_parent_proteins", pd.Series(dtype=float)).astype(float)
        if (n_total > 0).any():
            rate = (flagged / n_total).dropna() * 100
            fig, ax = plt.subplots(figsize=(7, 4))
            ax.hist(rate, bins=30, color=sty["qc_hist_b"], edgecolor="white")
            ax.set_xlabel("% of parent proteins flagged in ≥ 1 domain")
            ax.set_ylabel("number of orthogroups")
            ax.set_title("Domain-level outlier rate by OG")
            plt.tight_layout()
            save("03_outlier_rate_per_og.png")
            plt.show()


def patristic_r2(cfg: Config, sty: dict, effective_mode: str, load: Loader, save: Saver) -> None:
    if effective_mode == "full":
        df = load(paths.og_discordance_summary_local(cfg=cfg))
        if df is not None and "r_squared" in df.columns:
            r2 = df["r_squared"].dropna()
            fig, ax = plt.subplots(figsize=(7, 4))
            ax.hist(r2, bins=40, color=sty["qc_hist_c"], edgecolor="white")
            ax.set_xlabel("per-OG r² (forced through origin)")
            ax.set_ylabel("number of orthogroups")
            ax.set_title("Patristic discordance r² (full-sequence trees)")
            plt.tight_layout()
            save("04_patristic_r2.png")
            plt.show()
    else:
        print(f"mode={effective_mode} — skipping (whole-protein step)")


def properties_outliers(
    cfg: Config, sty: dict, effective_mode: str, load: Loader, save: Saver
) -> None:
    if effective_mode == "full":
        df = load(paths.properties_outlier_index_local(cfg=cfg))
        if df is not None and {"n_outliers_iso_all", "n_outliers_consensus_all"} <= set(df.columns):
            fig, ax = plt.subplots(figsize=(7, 4))
            ax.hist(
                df["n_outliers_iso_all"].dropna(),
                bins=30,
                alpha=0.6,
                label="IsolationForest",
                color=sty["qc_hist_d"],
                edgecolor="white",
            )
            ax.hist(
                df["n_outliers_consensus_all"].dropna(),
                bins=30,
                alpha=0.6,
                label="consensus (both methods)",
                color=sty["qc_hist_e"],
                edgecolor="white",
            )
            ax.set_xlabel("outlier proteins per OG")
            ax.set_ylabel("number of orthogroups")
            ax.set_title("Whole-protein physchem outliers per OG")
            ax.legend()
            plt.tight_layout()
            save("05_properties_outliers.png")
            plt.show()
    else:
        print(f"mode={effective_mode} — skipping (whole-protein step)")


def tm_success_rate(cfg: Config, sty: dict, effective_mode: str, load: Loader, save: Saver) -> None:
    if effective_mode == "full":
        df = load(paths.tm_run_summary_local(cfg=cfg))
        if df is not None and {"n_pairs_attempted", "n_pairs_successful"} <= set(df.columns):
            attempted = df["n_pairs_attempted"].astype(float)
            ok = df["n_pairs_successful"].astype(float)
            success_rate = (ok / attempted).dropna() * 100
            fig, ax = plt.subplots(figsize=(7, 4))
            ax.hist(success_rate, bins=40, color=sty["qc_hist_f"], edgecolor="white")
            ax.set_xlabel("% of attempted pairs that yielded a TM-align result")
            ax.set_ylabel("number of orthogroups")
            ax.set_title("TM-score success rate per OG")
            plt.tight_layout()
            save("06_tm_success_rate.png")
            plt.show()
    else:
        print(f"mode={effective_mode} — skipping (whole-protein step)")
