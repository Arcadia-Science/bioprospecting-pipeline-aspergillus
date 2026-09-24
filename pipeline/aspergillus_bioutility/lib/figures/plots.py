"""Per-orthogroup figures — one function per plot family.

Extracted verbatim from the per-OG cells of ``notebooks/make_figures.ipynb``.
Each function renders ONE orthogroup's figure and returns ``True`` if it drew
(``False`` if it skipped for missing/empty data), so the caller can count how
many OGs were drawn. The notebook keeps the ``for og in PER_OG_LIST`` loop and
passes each OG in; the pipeline's per-OG figure step will call the same
functions one OG per Batch task.

Dependencies that carry notebook/run state are injected as callbacks so the
plotting logic is shared verbatim with no duplication:

* ``read_csv(uri, **kwargs) -> DataFrame | None`` — read a local/S3 CSV.
* ``save(og, name) -> None`` — persist the current figure (savefig + S3 mirror
  + gallery-URI tracking); mirrors are no-ops under ``ASP_NO_S3_MIRROR``.
* ``selection[(og, domain, accession, modality)] -> (score, flag, source_domain)`` from
  triage (empty dict uses original scores).
"""

from __future__ import annotations
import re
from collections.abc import Callable
from io import StringIO

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from ete3 import Tree
from matplotlib import cm
from matplotlib import colors as mcolors
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from mpl_toolkits.axes_grid1 import make_axes_locatable
from scipy import stats as scipy_stats

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config
from aspergillus_bioutility.lib import domain_common as _ds
from aspergillus_bioutility.lib.patristic_distances import _find_tree_uri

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


def _pca_domain_seq_lengths(og: str, d: int, cfg: Config) -> list[int]:
    """Domain-slice lengths for (og, domain d) from the per-domain combined FASTA —
    every member, including the ones the physchem length filter later drops. [] if
    the FASTA is missing/unreadable."""
    uri = paths.domain_fasta(og, d, cfg=cfg)
    try:
        if not bio_io.exists(uri):
            return []
        with bio_io.open_for_read(uri, mode="r") as fh:
            text = fh.read()
        if isinstance(text, bytes):
            text = text.decode("utf-8")
    except Exception as exc:
        print(f"[skip] length hist: couldn't read {uri}: {type(exc).__name__}")
        return []
    return [len(str(rec.seq)) for rec in SeqIO.parse(StringIO(text), "fasta")]


def _pca_draw_length_hist(
    ax_h, lengths: list[int], sty: dict, len_n_sd: float, len_pad: float, show_legend: bool = False
) -> None:
    """Draw the kept (black) / length-excluded (grey) domain-length histogram into the
    marginal strip `ax_h`, with dotted lines at the filter bounds. x-axis in residues,
    ticks/label on top so they sit away from the PCA panel below."""
    ax_h.set_yticks([])
    for s in ("top", "right", "left"):
        ax_h.spines[s].set_visible(False)
    if not lengths:
        ax_h.set_xticks([])
        return
    arr = np.asarray(lengths, dtype=float)
    mean = float(arr.mean())
    sd = float(arr.std(ddof=1)) if arr.size > 1 else 0.0
    half = len_n_sd * sd + len_pad
    lo, hi = mean - half, mean + half
    kept = arr[(arr >= lo) & (arr <= hi)]
    excl = arr[(arr < lo) | (arr > hi)]
    nbins = int(min(30, max(8, arr.size // 3)))
    bins = np.histogram_bin_edges(arr, bins=nbins)
    if excl.size:
        ax_h.hist(
            excl,
            bins=bins,
            color=sty["hist_excluded"],
            edgecolor="none",
            label=f"length-excluded (n={excl.size})",
        )
    ax_h.hist(
        kept, bins=bins, color=sty["hist_kept"], edgecolor="none", label=f"kept (n={kept.size})"
    )
    if excl.size:
        ax_h.axvline(lo, color=sty["bound_line"], lw=0.6, ls=":")
        ax_h.axvline(hi, color=sty["bound_line"], lw=0.6, ls=":")
    ax_h.xaxis.set_label_position("top")
    ax_h.xaxis.tick_top()
    ax_h.tick_params(axis="x", labelsize=6, pad=1, length=2)
    ax_h.tick_params(axis="y", left=False)
    ax_h.set_xlabel("domain length (aa)", fontsize=6, labelpad=1)
    if show_legend:
        ax_h.legend(
            loc="upper left", fontsize=5, frameon=False, handlelength=1.0, borderaxespad=0.2
        )


def domain_outlier_pca(
    og: str,
    cfg: Config,
    sty: dict,
    ogs_df: pd.DataFrame,
    read_csv: ReadCsv,
    save: SaveOG,
    selection: dict,
) -> bool:
    len_n_sd = cfg.analysis.filters.length_sd
    len_pad = cfg.analysis.filters.length_pad_aa
    n_dom = int(ogs_df.loc[ogs_df["orthogroup"] == og, "n_clusters"].iloc[0])
    if not (1 <= n_dom <= 12):
        return False
    panels = []
    for d in range(1, n_dom + 1):
        df = read_csv(paths.domain_outlier_table(og, d, cfg=cfg), sep="\t")
        if df is None or df.empty or "pc1" not in df.columns:
            continue
        panels.append((d, df))
    if not panels:
        return False
    cols = len(panels)
    # 2 rows per column: a short length-histogram strip on top, the PCA below.
    # constrained_layout handles the mixed GridSpec rows cleanly (tight_layout warns
    # and mis-sizes with the marginal strips).
    fig = plt.figure(figsize=(4.2 * cols, 4.4), constrained_layout=True)
    gs = GridSpec(2, cols, height_ratios=[1, 4.5], figure=fig)
    for j, (d, df) in enumerate(panels):
        ax_h = fig.add_subplot(gs[0, j])
        _pca_draw_length_hist(
            ax_h, _pca_domain_seq_lengths(og, d, cfg), sty, len_n_sd, len_pad, show_legend=(j == 0)
        )
        ax = fig.add_subplot(gs[1, j])
        # `flagged` in domain_properties; `iso_outlier` in properties_outliers.
        # `flagged` is algebraically equivalent to the triage's
        # `is_physchem_outlier` (z-threshold) — same protein set.
        flag_col = "flagged" if "flagged" in df.columns else "iso_outlier"
        z_mask = (
            df[flag_col].astype(bool)
            if flag_col in df.columns
            else pd.Series([False] * len(df), index=df.index)
        )
        id_col = (
            "protein_id" if "protein_id" in df.columns else ("id" if "id" in df.columns else None)
        )
        dom_label = f"domain{d}"

        def _accession_of(raw_id: str) -> str:
            """Bare UniProt accession from a pipe-delimited protein_id header."""
            s = str(raw_id)
            return s.split("|", 1)[0] if "|" in s else s

        if selection and id_col is not None:
            z_mask = df[id_col].apply(
                lambda raw, _og=og, _dl=dom_label: selection.get(
                    (_og, _dl, _accession_of(raw), "physchem"), (None, False)
                )[1]
            )
        kind = pd.Series("none", index=df.index)
        kind[z_mask] = "z"
        # Non-outliers: default blue cloud.
        none_idx = kind == "none"
        ax.scatter(
            df.loc[none_idx, "pc1"],
            df.loc[none_idx, "pc2"],
            s=22,
            color=sty["nonoutlier"],
            alpha=0.55,
            edgecolor="white",
            linewidth=0.4,
        )
        # Selected-score flags use the same red outline as tree rings.
        kind_colors = {"z": sty["outlier_z"]}
        for k, kcolor in kind_colors.items():
            idx = kind == k
            n_k = int(idx.sum())
            if n_k == 0:
                continue
            label = "above screening cutoff"
            ax.scatter(
                df.loc[idx, "pc1"],
                df.loc[idx, "pc2"],
                s=44,
                color=kcolor,
                alpha=0.9,
                edgecolor="black",
                linewidth=0.5,
                label=f"{label} (n={n_k})",
            )
        # Annotate every outlier (any category) with its accession, colored
        # to match its dot — so a quick scan tells you which test flagged it.
        outliers_any = kind != "none"
        if id_col is not None and int(outliers_any.sum()) > 0:
            xr = (df["pc1"].max() - df["pc1"].min()) * 0.03 or 0.03  # label offset from the dot
            for _, row in df.loc[outliers_any].iterrows():
                ax.annotate(
                    _accession_of(row[id_col]),
                    xy=(row["pc1"], row["pc2"]),
                    xytext=(row["pc1"] + xr, row["pc2"]),
                    fontsize=7,
                    color=kind_colors[kind.loc[row.name]],
                    ha="left",
                    va="center",
                    zorder=6,
                )
        mask = outliers_any  # back-compat: legend/title logic below still uses `mask`
        ax.axhline(0, color=sty["axis_zero"], linewidth=0.4, alpha=0.5)
        ax.axvline(0, color=sty["axis_zero"], linewidth=0.4, alpha=0.5)
        ax.set_xlabel("PC1")
        ax.set_ylabel("PC2")
        ax.set_title(f"domain{d}")
        if int(mask.sum()) > 0:
            ax.legend(loc="best", fontsize=8)
    fig.suptitle(
        f"{og} — per-domain physchem PCA  (top strip: domain-length distribution, "
        "black = kept / grey = length-excluded)",
        fontsize=10,
    )
    save(og, "domain_outlier_pca.png")
    plt.close(fig)
    return True


def _protein_lengths(og: str, cfg: Config) -> dict[str, int]:
    """Stream the OG's full-sequence FASTA (OrthoFinder per-OG output) from
    S3 and return {accession: full_chain_length}.

    This is the canonical full-protein length — same coordinate system as
    TED env_from / env_to and the same sequence the pipeline now uses for
    every per-domain slicing operation. Falls back to an empty dict on
    failure; the architecture loop then uses max(manifest.end) as a
    floor so the grey background bar still contains every domain segment.
    """
    try:
        return {acc: len(seq) for acc, seq in _ds.load_og_full_sequences(og, cfg=cfg).items()}
    except Exception as exc:
        print(
            f"  [warn] couldn't read OG FASTA for {og} ({type(exc).__name__}); "
            "falling back to max(end) for lengths"
        )
        return {}


def tm_vs_seqid(og: str, cfg: Config, sty: dict, read_csv: ReadCsv, save: SaveOG) -> bool:
    tm_df = read_csv(paths.tm_pairs(og, cfg=cfg))
    if tm_df is None or tm_df.empty or "tm_avg" not in tm_df.columns:
        return False

    # Same length-outlier convention as the per-(OG, domain) TM-vs-seq panel
    # (mean ± (2·SD + 5 aa)), but applied here to the OG's FULL-CHAIN lengths
    # (the whole-protein TM-align operates over the full chain, so chain-length
    # mismatch is what dominates the residual). Pairs where either member's
    # chain length sits outside that window are plotted as hollow grey circles
    # for context and EXCLUDED from the regression — their TM-score is driven
    # by chain-length disparity rather than by structural divergence.
    length_filter_n_sd = cfg.analysis.filters.length_sd
    length_filter_pad_aa = cfg.analysis.filters.length_pad_aa

    # Compute the per-OG full-chain length window once and flag pairs
    # where either member is a length outlier. Falls back to empty when the
    # OG FASTA is unreadable (no flags → regression sees every pair).
    lengths = _protein_lengths(og, cfg)
    length_pair = np.zeros(len(tm_df), dtype=bool)
    if lengths and {"acc_a", "acc_b"} <= set(tm_df.columns):
        len_vals = np.fromiter(lengths.values(), dtype=float)
        if len_vals.size >= 2:
            m = float(len_vals.mean())
            sd = float(len_vals.std(ddof=1))
            half = length_filter_n_sd * sd + length_filter_pad_aa
            lo, hi = m - half, m + half
            bad_accs = {acc for acc, L in lengths.items() if L < lo or L > hi}
            if bad_accs:
                acc_a = tm_df["acc_a"].astype(str).to_numpy()
                acc_b = tm_df["acc_b"].astype(str).to_numpy()
                length_pair = np.array(
                    [(a in bad_accs) or (b in bad_accs) for a, b in zip(acc_a, acc_b, strict=False)]
                )

    x = tm_df["column_identity"].to_numpy()
    y = tm_df["tm_avg"].to_numpy()
    keep = ~length_pair

    fig, ax = plt.subplots(figsize=(5, 4))
    ax.scatter(
        x[keep],
        y[keep],
        s=18,
        alpha=0.6,
        edgecolor="none",
        color=sty["qc_hist_f"],
        label=f"kept pair (n={int(keep.sum())})",
    )
    if length_pair.any():
        ax.scatter(
            x[length_pair],
            y[length_pair],
            s=20,
            facecolors="none",
            edgecolors=sty["tm_length"],
            linewidths=0.9,
            alpha=0.7,
            label=f"length outlier (n={int(length_pair.sum())})",
        )

    # Regression on the kept (non-length-outlier) subset only.
    if int(keep.sum()) >= 3 and np.std(x[keep]) > 0 and np.std(y[keep]) > 0:
        slope, icpt, r, _, _ = scipy_stats.linregress(x[keep], y[keep])
        xs = np.linspace(x[keep].min(), x[keep].max(), 100)
        ax.plot(xs, slope * xs + icpt, color=sty["regression"], linewidth=1.5)
        ax.text(
            0.04,
            0.96,
            f"Pearson r = {r:.3f}\nn = {int(keep.sum())} (excl. length outliers)",
            transform=ax.transAxes,
            va="top",
            ha="left",
            fontsize=9,
            bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.85, ec="#ccc"),
        )
    ax.set_xlabel("Sequence identity (column-wise)")
    ax.set_ylabel("TM-score (avg of both normalisations)")
    ax.set_ylim(0, 1.05)
    ax.set_title(f"{og} — TM-score vs sequence identity")
    if length_pair.any():
        ax.legend(loc="lower right", fontsize=8, frameon=False)
    plt.tight_layout()
    save(og, "tm_vs_seqid.png")
    plt.close(fig)
    return True


def _tmseq_regression_annot(ax, x, y, *, color, label=None) -> None:
    mask = np.isfinite(x) & np.isfinite(y)
    if int(mask.sum()) < 3 or np.std(x[mask]) == 0 or np.std(y[mask]) == 0:
        return
    xv, yv = x[mask], y[mask]
    slope, icpt, r, _, _ = scipy_stats.linregress(xv, yv)
    rho, _ = scipy_stats.spearmanr(xv, yv)
    xs = np.linspace(xv.min(), xv.max(), 50)
    ax.plot(xs, slope * xs + icpt, color=color, lw=1.4, ls="--", alpha=0.85)
    txt = f"r={r:.2f}  rho={rho:.2f}  n={int(mask.sum())}"
    if label:
        txt = f"{label}: {txt}"
    ax.text(
        0.04,
        0.96,
        txt,
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9,
        color=color,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.85, ec="#ccc"),
    )


def _tmseq_outlier_accessions(
    og: str, domain_label: str, cfg: Config, read_csv: ReadCsv, selection: dict | None = None
) -> tuple[set, set]:
    """Return (structural_outliers, patristic_outliers) accession sets for one
    (OG, domain), reading the per-OG peripherality CSVs. Missing modality or
    missing rows → empty set (no recolour applied)."""
    if selection:

        def hits(modality):
            return {
                acc
                for (row_og, _, acc, mod), (_, flag, source) in selection.items()
                if row_og == og and mod == modality and source == domain_label and flag
            }

        return hits("structural"), hits("patristic")
    struct_out: set[str] = set()
    patr_out: set[str] = set()

    s_df = read_csv(paths.structural_peripherality(og, cfg=cfg))
    if s_df is not None and not s_df.empty and "is_structural_outlier" in s_df.columns:
        sub = s_df[s_df.get("domain", "") == domain_label] if "domain" in s_df.columns else s_df
        struct_out = set(
            sub.loc[sub["is_structural_outlier"].astype(bool), "accession"]
            .dropna()
            .astype(str)
            .unique()
        )

    p_df = read_csv(paths.patristic_peripherality(og, cfg=cfg))
    if p_df is not None and not p_df.empty and "is_patristic_outlier" in p_df.columns:
        # patristic uses `leaf` as the id-column at source
        id_col = (
            "leaf"
            if "leaf" in p_df.columns
            else ("accession" if "accession" in p_df.columns else None)
        )
        if id_col is not None:
            sub = p_df[p_df.get("domain", "") == domain_label] if "domain" in p_df.columns else p_df
            patr_out = set(
                sub.loc[sub["is_patristic_outlier"].astype(bool), id_col]
                .dropna()
                .astype(str)
                .unique()
            )
    return struct_out, patr_out


def tm_vs_seq_divergence(
    og: str,
    cfg: Config,
    sty: dict,
    ogs_df: pd.DataFrame,
    read_csv: ReadCsv,
    save: SaveOG,
    selection: dict | None = None,
) -> int:
    """Per-(OG, domain) TM-score vs sequence-divergence scatter, coloured by
    structural / patristic outlier membership. Returns the number of (OG, domain)
    panels drawn."""
    color_kept = sty["tm_kept"]
    color_length = sty["tm_length"]
    color_struct = sty["outlier_z"]
    color_patr = sty["outlier_secondary"]
    color_both = sty["outlier_both"]

    n_dom = int(ogs_df.loc[ogs_df["orthogroup"] == og, "n_clusters"].iloc[0])
    if not (1 <= n_dom <= 12):
        return 0
    drawn = 0
    structural = read_csv(paths.structural_peripherality(og, cfg=cfg))
    labels = (
        sorted(structural["domain"].dropna().unique())
        if structural is not None and "domain" in structural.columns
        else [f"domain{d}" for d in range(1, n_dom + 1)]
    )
    has_copies = any("_copy" in label for label in labels)
    for domain_label in labels:
        pairs_df = read_csv(paths.domain_tm_pairs(og, domain_label, cfg=cfg))
        if pairs_df is None or pairs_df.empty or "tm_avg" not in pairs_df.columns:
            continue
        # Old base-only files may have been overwritten by another copy.
        if "domain" in pairs_df.columns:
            pairs_df = pairs_df[pairs_df["domain"] == domain_label]
        elif has_copies:
            continue
        if pairs_df.empty:
            continue
        if not ({"column_identity", "shorter_identity"} & set(pairs_df.columns)):
            # No sequence-identity columns -> no useful comparison plot.
            continue

        # Length-outlier mask (wins over modality colors)
        if "outlier_pair" in pairs_df.columns:
            length_pair = pairs_df["outlier_pair"].astype(bool).to_numpy()
        else:
            length_pair = np.zeros(len(pairs_df), dtype=bool)

        # Modality outlier sets for this (OG, domain)
        struct_out, patr_out = _tmseq_outlier_accessions(og, domain_label, cfg, read_csv, selection)

        # Per-pair: does either member sit in the structural/patristic outlier set?
        acc_a = pairs_df["acc_a"].astype(str).to_numpy()
        acc_b = pairs_df["acc_b"].astype(str).to_numpy()
        pair_has_struct = np.array(
            [(a in struct_out) or (b in struct_out) for a, b in zip(acc_a, acc_b, strict=False)]
        )
        pair_has_patr = np.array(
            [(a in patr_out) or (b in patr_out) for a, b in zip(acc_a, acc_b, strict=False)]
        )

        # Classify pair color. Length-outlier first (wins), then modality combos.
        n = len(pairs_df)
        category = np.full(n, "kept", dtype=object)
        category[pair_has_struct & ~pair_has_patr] = "struct"
        category[~pair_has_struct & pair_has_patr] = "patr"
        category[pair_has_struct & pair_has_patr] = "both"
        category[length_pair] = "length"  # overrides everything

        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
        for ax, xcol, panel_title in [
            (ax1, "column_identity", "column identity (MSA-aligned)"),
            (ax2, "shorter_identity", "identity / shorter sequence"),
        ]:
            if xcol not in pairs_df.columns:
                ax.set_visible(False)
                continue
            x_all = pairs_df[xcol].astype(float).to_numpy()
            y_all = pairs_df["tm_avg"].astype(float).to_numpy()

            # ax/x_all/y_all bound as defaults (loop vars) — drawn immediately,
            # so this is behaviour-identical and silences B023.
            def _draw(
                label_mask, *, color, marker_label, filled=True, ax=ax, x_all=x_all, y_all=y_all
            ):
                if not label_mask.any():
                    return
                if filled:
                    ax.scatter(
                        x_all[label_mask],
                        y_all[label_mask],
                        s=22,
                        color=color,
                        alpha=0.75,
                        edgecolor="white",
                        linewidth=0.3,
                        label=f"{marker_label} (n={int(label_mask.sum())})",
                        zorder=3,
                    )
                else:
                    ax.scatter(
                        x_all[label_mask],
                        y_all[label_mask],
                        s=22,
                        facecolors="none",
                        edgecolors=color,
                        linewidths=0.9,
                        alpha=0.7,
                        label=f"{marker_label} (n={int(label_mask.sum())})",
                        zorder=2,
                    )

            # Draw in z-order: kept first, then modality colors on top, then
            # length-outliers as hollow grey on top so they remain visible.
            _draw(category == "kept", color=color_kept, marker_label="kept pair")
            _draw(category == "struct", color=color_struct, marker_label="structural outlier")
            _draw(category == "patr", color=color_patr, marker_label="patristic outlier")
            _draw(category == "both", color=color_both, marker_label="both modalities")
            _draw(
                category == "length",
                color=color_length,
                marker_label="length outlier",
                filled=False,
            )

            # All non-length-outlier pairs feed the regression (kept + struct + patr + both).
            # Length-outlier pairs are excluded; their TM ↔ identity relationship is
            # dominated by chain-length mismatch.
            reg_mask = ~length_pair
            _tmseq_regression_annot(ax, x_all[reg_mask], y_all[reg_mask], color=color_kept)
            ax.set_xlabel(panel_title)
            ax.set_xlim(-0.02, 1.02)
            ax.set_ylim(-0.02, 1.05)
            ax.grid(alpha=0.25)
            ax.legend(loc="lower right", fontsize=7, frameon=False)
        ax1.set_ylabel("TM-score (avg of both normalisations)")
        fig.suptitle(f"{og} — {domain_label} · TM vs sequence divergence", fontsize=11)
        plt.tight_layout(rect=(0, 0, 1, 0.96))
        save(og, f"{domain_label}_tm_vs_seq.png")
        plt.close(fig)
        drawn += 1
    return drawn


# ---------------------------------------------------------------------------
# Architecture family (cells 25/27/29) — shared helpers. The three views
# (linear architecture, species-tree-aligned, gene-tree-aligned) share the
# domain-colour palette, per-protein row drawing, and outlier lookups.
# ---------------------------------------------------------------------------

_BASE_DOMAIN_RE = re.compile(r"^((?:put|fin)?dom(?:ain)?\d+)(?:_copy\d+)?$")


def _arch_color_for_labels(labels: list[str], sty: dict) -> dict[str, tuple]:
    """One base colour per base domain; copies get neighbouring shades."""
    if not labels:
        return {}
    by_base = {}
    for lab in labels:
        m = _BASE_DOMAIN_RE.match(str(lab))
        base = m.group(1) if m else str(lab)
        by_base.setdefault(base, []).append(lab)

    def _base_sort_key(b):
        m = re.search(r"(\d+)", b)
        return (0, int(m.group(1)), b) if m else (1, 0, b)

    bases = sorted(by_base, key=_base_sort_key)
    palette = sty["domain_palette"]  # style-driven domain palette
    base_colors = {b: palette[i % len(palette)] for i, b in enumerate(bases)}
    out = {}
    for base, copies in by_base.items():
        bc = np.array(base_colors[base])
        copies = sorted(copies)
        if len(copies) == 1:
            out[copies[0]] = tuple(bc)
        else:
            factors = np.linspace(0.75, 1.25, len(copies))
            for lab, f in zip(copies, factors, strict=False):
                out[lab] = tuple(np.clip(bc * f, 0, 1))
    return out


def _arch_outlier_proteins(
    og: str, cfg: Config, read_csv: ReadCsv, selection: dict | None = None
) -> set[str]:
    """Union of accessions whose z >= threshold in ANY domain, across ALL THREE
    modalities (physchem, patristic, structural)."""
    if selection:
        return {
            acc for (row_og, _, acc, _), (_, flag, _) in selection.items() if row_og == og and flag
        }
    flagged: set[str] = set()
    modalities = [
        (
            lambda og=og: paths.physchem_peripherality(og, by_domain=True, cfg=cfg),
            "parent_protein",
            "physchem_peripherality_z",
        ),
        (
            lambda og=og: paths.patristic_peripherality(og, cfg=cfg),
            "leaf",
            "patristic_peripherality_z",
        ),
        (
            lambda og=og: paths.structural_peripherality(og, cfg=cfg),
            "accession",
            "structural_peripherality_z",
        ),
    ]
    for uri_fn, acc_col, z_col in modalities:
        df = read_csv(uri_fn())
        if df is None or df.empty or acc_col not in df.columns or z_col not in df.columns:
            continue
        z = pd.to_numeric(df[z_col], errors="coerce")
        hits = df.loc[z >= cfg.analysis.thresholds.peripherality_z, acc_col].dropna().unique()
        flagged.update(map(str, hits))
    return flagged


def _arch_domain_outlier_flags(
    og: str, cfg: Config, read_csv: ReadCsv, selection: dict | None = None
) -> dict[tuple[str, str], tuple[bool, bool, bool]]:
    """For each (accession, domain_label), per-modality outlier flags in the
    SAME ORDER as the multi-modality tree (patristic, physchem, structural)."""
    threshold = cfg.analysis.thresholds.peripherality_z
    flags: dict[tuple[str, str], list[bool]] = {}

    if selection:
        for (row_og, _, acc, mod), (_, flag, source) in selection.items():
            if row_og == og and flag and isinstance(source, str):
                flags.setdefault((acc, source), [False, False, False])[
                    MODALITY_ORDER.index(mod)
                ] = True
        return {k: tuple(v) for k, v in flags.items()}

    def _mark(acc_col: str, z_col: str, uri: str, modality_idx: int):
        df = read_csv(uri)
        if df is None or df.empty:
            return
        if acc_col not in df.columns or z_col not in df.columns:
            return
        z = pd.to_numeric(df[z_col], errors="coerce")
        hits = df.loc[z >= threshold]
        for _, r in hits.iterrows():
            key = (str(r[acc_col]), str(r.get("domain", "")))
            flags.setdefault(key, [False, False, False])[modality_idx] = True

    _mark("leaf", "patristic_peripherality_z", paths.patristic_peripherality(og, cfg=cfg), 0)
    _mark(
        "parent_protein",
        "physchem_peripherality_z",
        paths.physchem_peripherality(og, by_domain=True, cfg=cfg),
        1,
    )
    _mark("accession", "structural_peripherality_z", paths.structural_peripherality(og, cfg=cfg), 2)
    return {k: tuple(v) for k, v in flags.items()}


def _arch_draw_protein_row(
    ax, row_df, y, bar_height, colors, prot_len, seen, *, accession=None, outlier_flags=None
):
    """Draw one protein's domain segments (grey bar already drawn by caller).

    `outlier_flags` is the per-(accession, domain_label) lookup; each domain
    label gets an `o`/`-` suffix (one char per modality, patristic / physchem /
    structural) so the reader sees which modalities flagged that domain."""
    min_text_width = prot_len * 0.05
    text_min_gap = max(1, prot_len * 0.04)
    placed = []
    for _, row in row_df.iterrows():
        s, e = int(row["start"]), int(row["end"])
        lab = str(row["domain_label"])
        col = colors.get(lab, "#888")
        ax.barh(
            y,
            e - s + 1,
            left=s,
            height=bar_height,
            color=col,
            edgecolor="white",
            lw=0.5,
            label=lab if lab not in seen else None,
        )
        seen.add(lab)

    def _suffix_for(domain_label: str) -> str:
        if outlier_flags is None or accession is None:
            return ""
        flags = outlier_flags.get((accession, domain_label), (False, False, False))
        return " " + "".join("o" if f else "-" for f in flags)

    for _, row in row_df.iterrows():
        s, e = int(row["start"]), int(row["end"])
        if (e - s) <= min_text_width:
            continue
        mid = (s + e) / 2
        if any(abs(mid - px) < text_min_gap for px in placed):
            continue
        lab = str(row["domain_label"])
        suffix = _suffix_for(lab)
        ax.text(
            mid,
            y,
            lab + suffix,
            ha="center",
            va="center",
            fontsize=6,
            color="black",
            family="monospace",
            weight="bold" if "o" in suffix else "normal",
            clip_on=True,
        )
        placed.append(mid)


def architecture(
    og: str, cfg: Config, sty: dict, read_csv: ReadCsv, save: SaveOG, selection: dict | None = None
) -> bool:
    manifest = read_csv(paths.domain_manifest(og, cfg=cfg), sep="\t", comment="#")
    if manifest is None or manifest.empty or "accession" not in manifest.columns:
        return False
    manifest = manifest[manifest["domain_label"].notna()].copy()
    if manifest.empty:
        return False
    manifest["start"] = pd.to_numeric(manifest["start"], errors="coerce").astype("Int64")
    manifest["end"] = pd.to_numeric(manifest["end"], errors="coerce").astype("Int64")

    full_lengths = _protein_lengths(og, cfg)
    max_end_per_acc = manifest.groupby("accession")["end"].max().astype(int).to_dict()
    accessions = sorted(manifest["accession"].unique())
    # Per-member AlphaFold availability (column written by write_domain_manifest).
    # Older manifests predate the column -> treat as "unknown" (True).
    if "has_structure" in manifest.columns:
        has_struct_by_acc = manifest.groupby("accession")["has_structure"].first().to_dict()
    else:
        has_struct_by_acc = {}

    def _has_structure(acc) -> bool:
        v = has_struct_by_acc.get(acc, True)
        if isinstance(v, str):
            return v.strip().lower() != "false"
        return bool(v) if v is not None else True

    # `full_lengths` from the OG FASTA; fall back to max(manifest.end) for
    # accessions missing from the FASTA (rare).
    for acc in accessions:
        full_lengths.setdefault(acc, max_end_per_acc.get(acc, 1))

    # Sort proteins by length (longest first) so truncations stand out.
    accessions.sort(key=lambda a: full_lengths.get(a, 0), reverse=True)
    n = len(accessions)
    if n == 0:
        return False

    all_labels = sorted(manifest["domain_label"].astype(str).unique())
    colors = _arch_color_for_labels(all_labels, sty)

    outlier_accs = _arch_outlier_proteins(og, cfg, read_csv, selection)
    outlier_flags = _arch_domain_outlier_flags(og, cfg, read_csv, selection)

    fig, ax = plt.subplots(figsize=(14, max(2.0, 0.30 * n)))
    bar_height = 0.7
    max_len = max(full_lengths.get(a, 1) for a in accessions)

    seen: set[str] = set()
    for i, acc in enumerate(accessions):
        y = -i
        prot_len = full_lengths.get(acc, 1)
        no_struct = not _has_structure(acc)
        ax.barh(
            y,
            prot_len,
            height=bar_height,
            color=sty["bar_bg"],
            edgecolor=sty["bar_edge_nostruct"] if no_struct else sty["bar_edge"],
            lw=0.3,
            hatch="////" if no_struct else None,
        )
        row_df = manifest[manifest["accession"] == acc].sort_values("start")
        _arch_draw_protein_row(
            ax,
            row_df,
            y,
            bar_height,
            colors,
            prot_len,
            seen,
            accession=acc,
            outlier_flags=outlier_flags,
        )

    ax.set_yticks(range(0, -n, -1))
    _ytick_text = [(f"{a} ○" if not _has_structure(a) else a) for a in accessions]
    ax.set_yticklabels(_ytick_text, fontsize=8, family="monospace")
    for tick_label, acc in zip(ax.get_yticklabels(), accessions, strict=False):
        if acc in outlier_accs:
            tick_label.set_color(sty["label_outlier"])
            tick_label.set_fontweight("bold")

    ax.set_xlim(0, max_len * 1.02)
    ax.set_xlabel("residue position")
    title_suffix = f"; {len(outlier_accs)} physchem outlier(s) in red" if outlier_accs else ""
    ax.set_title(
        f"{og} — domain architecture ({n} proteins, sorted by length{title_suffix})"
        "\nper-domain suffix 'o-o' (bold) = outlier in "
        "patristic/physchem/structural; '---' = not flagged"
        "\nhatched bar + ○ label = no AlphaFold structure (sequence-only member)",
        fontsize=10,
    )
    handles, labels = ax.get_legend_handles_labels()
    by_lab = dict(zip(labels, handles, strict=False))
    ax.legend(
        by_lab.values(),
        by_lab.keys(),
        bbox_to_anchor=(0.5, -0.05 - 0.04 * (n > 30)),
        loc="upper center",
        frameon=False,
        ncol=max(1, len(by_lab)),
        fontsize=8,
        title="domains",
    )
    plt.tight_layout()
    save(og, "architecture.png")
    plt.close(fig)
    return True


# ---------------------------------------------------------------------------
# Multi-modality annotated domain trees (cell 23). Also provides the tree
# helpers (_species_map_for_og, _read_newick, _midpoint_root) reused by the
# species-tree / gene-tree architecture views below.
# ---------------------------------------------------------------------------

# Per-tip dot spacing (in data x-coords as a fraction of xmax).
DOT_X_GAP_FRAC = 0.035
LABEL_X_PAD_FRAC = 0.025

# Patristic first (closest to the tree's own geometry), then physchem (sequence
# properties), then structural (3D shape) — left-to-right "inference distance".
MODALITY_ORDER = ["patristic", "physchem", "structural"]
MODALITY_LABELS = {
    "patristic": "patristic_peripherality_z",
    "physchem": "physchem_peripherality_z",
    "structural": "structural_peripherality_z",
}

# NovelTree MSA headers look like `Aspergillus-taichungensis_tr|A0A2J5HNS6|...`.
_SPECIES_SUFFIX_RE = re.compile(r"_[a-z]+$")


def _species_from_msa_header(header: str) -> str | None:
    parts = header.lstrip(">").split("|", 1)
    if not parts or not parts[0]:
        return None
    species = _SPECIES_SUFFIX_RE.sub("", parts[0]).replace("-", " ")
    return species or None


def _species_map_for_og(og: str, cfg: Config) -> dict[str, str]:
    try:
        msa_uri = _ds.msa_uri_for_orthogroup(og, cfg=cfg)
        with bio_io.open_for_read(msa_uri, mode="r") as fh:
            text = fh.read()
        if isinstance(text, bytes):
            text = text.decode("utf-8")
    except Exception as exc:
        print(f"  [warn] couldn't read MSA for {og} ({type(exc).__name__}); species omitted")
        return {}
    out: dict[str, str] = {}
    for line in text.splitlines():
        if not line.startswith(">"):
            continue
        parts = line.lstrip(">").split("|")
        if len(parts) < 2:
            continue
        acc = parts[1].strip()
        species = _species_from_msa_header(line)
        if acc and species:
            out[acc] = species
    return out


def _tip_label_map_from_species(accessions, species_map: dict[str, str]) -> dict[str, str]:
    out: dict[str, str] = {}
    for acc in accessions:
        sp = species_map.get(acc)
        out[acc] = f"{acc} - {sp}" if sp else acc
    return out


def _tree_layout(tree):
    t = tree.copy()
    t.ladderize()
    leaves = t.get_leaves()
    yof = {leaf: i for i, leaf in enumerate(leaves)}
    xof = {}
    for node in t.traverse("preorder"):
        xof[node] = 0.0 if node.is_root() else xof[node.up] + (node.dist or 0.0)
    for node in t.traverse("postorder"):
        if not node.is_leaf():
            ys = [yof[c] for c in node.children]
            yof[node] = sum(ys) / len(ys)
    return t, leaves, xof, yof


def _midpoint_root(tree):
    t = tree.copy()
    try:
        outgroup = t.get_midpoint_outgroup()
        if outgroup is not None:
            t.set_outgroup(outgroup)
    except Exception:
        pass
    return t


def _symmetric_norm(
    values,
    *,
    min_extent: float = 4.0,
    max_extent: float = 10.0,
    percentile: float = 99.0,
) -> tuple[float, float]:
    """Symmetric colour range around 0, robust to single extreme outliers.

    Uses the `percentile`-th percentile of |values| (default 99th) clamped to
    [`min_extent`, `max_extent`]: the floor keeps z≈3.5 visibly red even when
    most z is tiny; the ceiling keeps the scale interpretable when tails are huge.
    """
    arr = pd.to_numeric(pd.Series(values), errors="coerce").dropna()
    if arr.empty:
        return -1.0, 1.0
    p = float(np.nanpercentile(np.abs(arr), percentile))
    m = max(min_extent, min(p, max_extent))
    return -m, m


def _read_newick(uri: str) -> Tree | None:
    try:
        if not bio_io.exists(uri):
            return None
        with bio_io.open_for_read(uri, mode="r") as fh:
            nwk = fh.read()
        if isinstance(nwk, bytes):
            nwk = nwk.decode("utf-8")
        try:
            return Tree(nwk, format=1)
        except Exception:
            return Tree(nwk)
    except Exception as exc:
        print(f"[skip] couldn't parse tree at {uri}: {type(exc).__name__}")
        return None


def _load_modality_zmap(
    og: str, modality: str, cfg: Config, read_csv: ReadCsv
) -> tuple[pd.DataFrame | None, str, str]:
    """Return (frame, acc_col, z_col) for one modality, or (None, "", "") when
    the per-OG CSV is missing/empty/malformed."""
    if modality == "physchem":
        df = read_csv(paths.physchem_peripherality(og, by_domain=True, cfg=cfg))
        return (df, "parent_protein", "physchem_peripherality_z")
    if modality == "patristic":
        df = read_csv(paths.patristic_peripherality(og, cfg=cfg))
        return (df, "leaf", "patristic_peripherality_z")
    if modality == "structural":
        df = read_csv(paths.structural_peripherality(og, cfg=cfg))
        return (df, "accession", "structural_peripherality_z")
    raise ValueError(f"unknown modality {modality!r}")


def _draw_annotated_tree_multi(
    tree,
    *,
    sty: dict,
    modalities: list[dict],
    domain_counts: dict[str, int],
    tip_label_map: dict[str, str] | None = None,
    title: str,
    label_fontsize: int = 6,
    tip_marker_size: int = 30,
):
    """Render the domain tree with N (1-3) modality dots per tip, each coloured
    on its own diverging scale and ringed red when above the selected score cutoff
    when flagged. Modalities are drawn left-to-right in the order given."""
    t, leaves, xof, yof = _tree_layout(tree)
    n_leaves = len(leaves)
    n_mod = len(modalities)

    fig, ax = plt.subplots(figsize=(15.5, max(4.5, n_leaves * 0.18)))

    # --- branches ---
    for node in t.traverse():
        if not node.is_root():
            ax.plot(
                [xof[node.up], xof[node]],
                [yof[node], yof[node]],
                color="black",
                lw=1.1,
                zorder=1,
            )
    for node in t.traverse():
        if not node.is_leaf():
            ys = [yof[c] for c in node.children]
            ax.plot(
                [xof[node], xof[node]],
                [min(ys), max(ys)],
                color="black",
                lw=1.1,
                zorder=1,
            )

    xmax = max(xof.values()) or 1.0
    dot_dx = xmax * DOT_X_GAP_FRAC
    label_offset = xmax * LABEL_X_PAD_FRAC + max(0, n_mod) * dot_dx
    ring_cmap = sty["domain_count_cmap"]

    norms = [mcolors.Normalize(m["vmin"], m["vmax"]) for m in modalities]
    cmaps = [plt.get_cmap(m["cmap"]) for m in modalities]

    # --- tips: 1 dot per modality, label after the rightmost dot ---
    for leaf in leaves:
        x, y = xof[leaf], yof[leaf]
        for i, (m, norm, cmap) in enumerate(zip(modalities, norms, cmaps, strict=False)):
            xi = x + i * dot_dx
            v = m["tip_values"].get(leaf.name)
            if v is None or pd.isna(v):
                ax.plot(
                    xi,
                    y,
                    marker="o",
                    linestyle="none",
                    markerfacecolor="none",
                    markeredgecolor=sty["grid_muted"],
                    markeredgewidth=0.5,
                    markersize=6.18,
                    zorder=3,
                )
            else:
                ax.plot(
                    xi,
                    y,
                    marker="o",
                    linestyle="none",
                    markerfacecolor=cmap(norm(v)),
                    markeredgecolor="black",
                    markeredgewidth=0.25,
                    markersize=6.18,
                    zorder=3,
                )
            ring_kind = m.get("outlier_kind", {}).get(leaf.name)
            if ring_kind is None and leaf.name in m.get("outlier_tips", set()):
                ring_kind = "z"  # legacy fallback
            if ring_kind is not None:
                ring_colors = {
                    "z": sty["outlier_z"],
                }
                ax.plot(
                    xi,
                    y,
                    marker="o",
                    linestyle="none",
                    markerfacecolor="none",
                    markeredgecolor=ring_colors[ring_kind],
                    markeredgewidth=1.2,
                    markersize=9.58,
                    zorder=5,
                )

        rc = domain_counts.get(leaf.name)
        tcol = ring_cmap((int(rc) - 1) % 10) if rc is not None and pd.notna(rc) else "black"
        display = (tip_label_map or {}).get(leaf.name, leaf.name)
        ax.text(
            x + label_offset,
            y,
            display,
            va="center",
            ha="left",
            fontsize=label_fontsize,
            color=tcol,
            zorder=2,
        )

    ax.set_xlim(-xmax * 0.02, xmax * 2.5)
    ax.set_ylim(n_leaves, -1)
    ax.set_yticks([])
    ax.set_xlabel("branch length (subs/site)")
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    ax.set_title(title, fontsize=10)

    if domain_counts:
        present = sorted({int(v) for v in domain_counts.values() if v is not None and pd.notna(v)})
        if present:
            count_handles = [
                Line2D([0], [0], marker="none", linestyle="none", label=str(c)) for c in present
            ]
            count_leg = ax.legend(
                handles=count_handles,
                title="domains in protein",
                loc="lower right",
                fontsize=8,
                title_fontsize=8,
                frameon=False,
                handlelength=0,
                handletextpad=0,
            )
            for txt, c in zip(count_leg.get_texts(), present, strict=False):
                txt.set_color(ring_cmap((c - 1) % 10))
            ax.add_artist(count_leg)

    # --- colorbars: one per modality, vertically stacked on the right ---
    divider = make_axes_locatable(ax)
    for m, norm, cmap in zip(modalities, norms, cmaps, strict=False):
        cax = divider.append_axes("right", size="1.8%", pad=0.55)
        sm = cm.ScalarMappable(norm=norm, cmap=cmap)
        sm.set_array([])
        cbar = fig.colorbar(sm, cax=cax)
        cbar.ax.yaxis.set_label_position("right")
        cbar.ax.yaxis.set_ticks_position("left")
        cbar.set_label(m["cbar_label"], fontsize=8, labelpad=4)
        cbar.ax.tick_params(labelsize=7)
    return fig


def domain_trees(
    og: str,
    cfg: Config,
    sty: dict,
    ogs_df: pd.DataFrame,
    read_csv: ReadCsv,
    save: SaveOG,
    selection: dict,
) -> int:
    """Per-(OG, domain) multi-modality annotated trees. Returns the number of
    domain trees drawn for this OG."""
    n_dom = int(ogs_df.loc[ogs_df["orthogroup"] == og, "n_clusters"].iloc[0])
    if not (1 <= n_dom <= 12):
        return 0

    # Single diverging colormap shared across all three modalities (column
    # position + label disambiguates; different colormaps added noise).
    modality_cmaps = {
        "patristic": sty["perip_cmap"],
        "physchem": sty["perip_cmap"],
        "structural": sty["perip_cmap"],
    }

    # Load all three modality frames once per OG.
    modality_frames: dict[str, tuple[pd.DataFrame, str, str]] = {}
    for name in MODALITY_ORDER:
        if selection:
            records = [
                {"domain": dom, "accession": acc, "z": z}
                for (row_og, dom, acc, mod), (z, _, _) in selection.items()
                if row_og == og and mod == name
            ]
            df, acc_col, z_col = pd.DataFrame(records), "accession", "z"
        else:
            df, acc_col, z_col = _load_modality_zmap(og, name, cfg, read_csv)
        if df is None or df.empty or acc_col not in df.columns or z_col not in df.columns:
            continue
        modality_frames[name] = (df, acc_col, z_col)

    if not modality_frames:
        return 0

    # OG-wide symmetric colour scales per modality so domains share a legend.
    og_vrange: dict[str, tuple[float, float]] = {}
    for name, (df, _, z_col) in modality_frames.items():
        og_vrange[name] = _symmetric_norm(pd.to_numeric(df[z_col], errors="coerce"))

    presence = read_csv(paths.domain_presence(og, cfg=cfg))
    domain_counts = (
        dict(zip(presence["parent_protein"], presence["n_domains_present"], strict=False))
        if presence is not None and "n_domains_present" in presence.columns
        else {}
    )
    species_map = _species_map_for_og(og, cfg)

    n_trees = 0
    for d in range(1, n_dom + 1):
        tree_uri = paths.domain_tree(og, d, cfg=cfg)
        tree = _read_newick(tree_uri)
        if tree is None:
            continue
        tree = _midpoint_root(tree)
        leaf_names = [leaf.name for leaf in tree.get_leaves()]
        tip_label_map = _tip_label_map_from_species(leaf_names, species_map)
        dom_label = f"domain{d}"

        # Build one dict per modality in MODALITY_ORDER so the left→right column
        # convention is invariant even when a column has no data.
        modalities_for_domain: list[dict] = []
        any_data = False
        for name in MODALITY_ORDER:
            zmap: dict[str, float] = {}
            outlier_kind: dict[str, str] = {}
            has_data_here = False
            no_data_reason = ""
            if name not in modality_frames:
                no_data_reason = " (no data for this OG)"
            else:
                df, acc_col, z_col = modality_frames[name]
                # Filter by BASE domain so copy-suffixed labels (domain2_copy1)
                # still feed into the per-base tree.
                if "domain" in df.columns:
                    base_match = df["domain"].astype(str).map(_ds.base_domain) == dom_label
                    sub = df[base_match]
                else:
                    sub = df
                if sub.empty:
                    no_data_reason = " (no data for this domain)"
                else:
                    has_data_here = True
                    any_data = True
                    zmap = dict(
                        zip(
                            sub[acc_col],
                            pd.to_numeric(sub[z_col], errors="coerce"),
                            strict=False,
                        )
                    )
                    for acc, z in zmap.items():
                        if selection:
                            flag = selection.get((og, dom_label, str(acc), name), (None, False))[1]
                        else:
                            threshold = cfg.analysis.thresholds.peripherality_z
                            flag = pd.notna(z) and z >= threshold
                        if flag:
                            outlier_kind[acc] = "z"
            vmin, vmax = og_vrange.get(name, (-1.0, 1.0))
            modalities_for_domain.append(
                {
                    "name": name,
                    "tip_values": zmap,
                    "outlier_kind": outlier_kind,
                    "outlier_tips": set(outlier_kind.keys()),
                    "cmap": modality_cmaps[name],
                    "vmin": vmin,
                    "vmax": vmax,
                    "cbar_label": MODALITY_LABELS[name]
                    + (" (selected basis)" if selection else "")
                    + (no_data_reason if not has_data_here else ""),
                }
            )

        if not any_data:
            continue

        fig = _draw_annotated_tree_multi(
            tree,
            sty=sty,
            modalities=modalities_for_domain,
            domain_counts=domain_counts,
            tip_label_map=tip_label_map,
            title=(f"{og} — domain{d} · per-tip modality peripherality (outlier dots ringed red)"),
        )
        save(og, f"domain{d}_tree.png")
        plt.close(fig)
        n_trees += 1
    return n_trees


# ---------------------------------------------------------------------------
# Species-tree architecture (cell 27). Reuses the arch helpers + tree helpers.
# ---------------------------------------------------------------------------

_SPECIES_TREE_CACHE = None


def _load_species_tree(cfg: Config):
    """Lazy-load the time-calibrated species tree once per process. Per-OG
    pruning operates on a copy so the cached object isn't mutated."""
    global _SPECIES_TREE_CACHE
    if _SPECIES_TREE_CACHE is None:
        try:
            with bio_io.open_for_read(cfg.noveltree_species_tree_uri, mode="r") as fh:
                txt = fh.read()
            if isinstance(txt, bytes):
                txt = txt.decode("utf-8")
            _SPECIES_TREE_CACHE = Tree(txt, format=1)
        except Exception as exc:
            print(
                f"  [warn] couldn't load species tree from "
                f"{cfg.noveltree_species_tree_uri} ({type(exc).__name__}): {exc}"
            )
            _SPECIES_TREE_CACHE = False
    return _SPECIES_TREE_CACHE.copy() if _SPECIES_TREE_CACHE else None


def _layout_species_tree_with_rows(species_tree, accs_by_species):
    """Prune the species tree to OG-present taxa, allocate one render row per
    protein, and compute leaf / internal-node y-coords so multi-protein species
    span multiple rows with their leaf y centered on the rows.

    Returns (pruned_tree, x_of, y_of, protein_rows) — or (None, {}, {}, []) when
    no species overlap."""
    leaves_in_tree = {lf.name for lf in species_tree.get_leaves()}
    species_in_og = [s for s in accs_by_species if s in leaves_in_tree]
    if not species_in_og:
        return None, {}, {}, []
    t = species_tree.copy()
    t.prune(species_in_og)
    t.ladderize()
    leaves = t.get_leaves()

    protein_rows: list[tuple[str, str, float]] = []
    y_of: dict = {}
    y_cursor = 0.0
    for leaf in leaves:
        accs = sorted(accs_by_species.get(leaf.name, []))
        if not accs:
            y_of[leaf] = y_cursor
            y_cursor += 1
            continue
        start_y = y_cursor
        for acc in accs:
            protein_rows.append((acc, leaf.name, y_cursor))
            y_cursor += 1
        end_y = y_cursor - 1
        y_of[leaf] = 0.5 * (start_y + end_y)

    for node in t.traverse("postorder"):
        if not node.is_leaf():
            ys = [y_of[c] for c in node.children]
            y_of[node] = 0.5 * (min(ys) + max(ys))

    x_of: dict = {}
    for node in t.traverse("preorder"):
        x_of[node] = 0.0 if node.is_root() else x_of[node.up] + (node.dist or 0.0)

    return t, x_of, y_of, protein_rows


def species_architecture(
    og: str, cfg: Config, sty: dict, read_csv: ReadCsv, save: SaveOG, selection: dict | None = None
) -> bool:
    manifest = read_csv(paths.domain_manifest(og, cfg=cfg), sep="\t", comment="#")
    if manifest is None or manifest.empty or "accession" not in manifest.columns:
        return False
    manifest = manifest[manifest["domain_label"].notna()].copy()
    if manifest.empty:
        return False
    manifest["start"] = pd.to_numeric(manifest["start"], errors="coerce").astype("Int64")
    manifest["end"] = pd.to_numeric(manifest["end"], errors="coerce").astype("Int64")

    full_lengths = _protein_lengths(og, cfg)
    max_end_per_acc = manifest.groupby("accession")["end"].max().astype(int).to_dict()
    accessions = sorted(manifest["accession"].unique())
    for acc in accessions:
        full_lengths.setdefault(acc, max_end_per_acc.get(acc, 1))

    species_map = _species_map_for_og(og, cfg)
    # Species tree leaf names use hyphens; the map returns spaces.
    accs_by_species: dict[str, list[str]] = {}
    for acc in accessions:
        sp = species_map.get(acc)
        if sp is None:
            continue
        accs_by_species.setdefault(sp.replace(" ", "-"), []).append(acc)
    if not accs_by_species:
        return False

    species_tree = _load_species_tree(cfg)
    if species_tree is None:
        return False

    t, x_of, y_of, protein_rows = _layout_species_tree_with_rows(species_tree, accs_by_species)
    if t is None or not protein_rows:
        print(
            f"  [warn] {og}: no overlap with the species tree; skipping species-architecture plot"
        )
        return False

    n = len(protein_rows)
    fig, ax = plt.subplots(figsize=(18, max(3.0, 0.25 * n)))
    all_labels = sorted(manifest["domain_label"].astype(str).unique())
    colors = _arch_color_for_labels(all_labels, sty)
    outlier_accs = _arch_outlier_proteins(og, cfg, read_csv, selection)
    outlier_flags = _arch_domain_outlier_flags(og, cfg, read_csv, selection)

    arch_max_len = max(full_lengths.get(acc, 1) for acc, _, _ in protein_rows)
    raw_xmax_tree = max(x_of.values()) if x_of else 1.0
    # Rescale tree x-coords so the tree panel occupies a fixed fraction of the
    # architecture panel width (protein lengths dwarf branch lengths).
    TREE_PANEL_FRAC = 0.5
    target_tree_width = arch_max_len * TREE_PANEL_FRAC
    tree_scale = target_tree_width / raw_xmax_tree if raw_xmax_tree > 0 else 1.0
    x_of = {node: x * tree_scale for node, x in x_of.items()}
    xmax_tree = target_tree_width
    gap = 0.05 * (xmax_tree + arch_max_len)
    arch_x_offset = xmax_tree + gap

    # ---- tree branches ----
    for node in t.traverse():
        if not node.is_root():
            ax.plot(
                [x_of[node.up], x_of[node]],
                [y_of[node], y_of[node]],
                color="black",
                lw=1.0,
                zorder=1,
            )
    for node in t.traverse():
        if not node.is_leaf():
            ys = [y_of[c] for c in node.children]
            ax.plot(
                [x_of[node], x_of[node]],
                [min(ys), max(ys)],
                color="black",
                lw=1.0,
                zorder=1,
            )

    # ---- connectors: thin dotted from each leaf to its protein rows ----
    for leaf in t.get_leaves():
        leaf_x = x_of[leaf]
        for _acc, sp, y_row in protein_rows:
            if sp == leaf.name:
                ax.plot(
                    [leaf_x, arch_x_offset],
                    [y_of[leaf], y_row],
                    color=sty["grid_muted"],
                    lw=0.6,
                    linestyle=":",
                    zorder=1,
                )

    # ---- architecture rows (reuses _arch_draw_protein_row) ----
    bar_height = 0.7
    seen: set[str] = set()
    for acc, sp, y_row in protein_rows:
        prot_len = full_lengths.get(acc, 1)
        ax.barh(
            y_row,
            prot_len,
            left=arch_x_offset,
            height=bar_height,
            color=sty["bar_bg"],
            edgecolor=sty["bar_edge"],
            lw=0.3,
        )
        # Shift segment coords into the architecture panel; cast to int AFTER
        # summing the float offset (casting first truncates ~1 residue).
        row_df = manifest[manifest["accession"] == acc].sort_values("start").copy()
        row_df["start"] = (row_df["start"].astype(int) + arch_x_offset).astype(int)
        row_df["end"] = (row_df["end"].astype(int) + arch_x_offset).astype(int)
        _arch_draw_protein_row(
            ax,
            row_df,
            y_row,
            bar_height,
            colors,
            prot_len,
            seen,
            accession=acc,
            outlier_flags=outlier_flags,
        )
        text_x = arch_x_offset + prot_len + 0.01 * arch_max_len
        label_color = sty["label_outlier"] if acc in outlier_accs else "black"
        label_weight = "bold" if acc in outlier_accs else "normal"
        species_pretty = sp.replace("-", " ")
        ax.text(
            text_x,
            y_row,
            f"{acc} · {species_pretty}",
            va="center",
            ha="left",
            fontsize=7,
            family="monospace",
            color=label_color,
            weight=label_weight,
        )

    # ---- cosmetics ----
    ax.set_xlim(-0.02 * xmax_tree, arch_x_offset + arch_max_len * 1.7)
    ax.set_ylim(n + 0.5, -1.8)
    ax.set_yticks([])
    ax.set_xticks([])
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(False)
    ax.text(
        xmax_tree / 2,
        -1.4,
        "species tree (time-calibrated)",
        ha="center",
        va="bottom",
        fontsize=8,
        color="dimgray",
    )
    ax.text(
        arch_x_offset + arch_max_len / 2,
        -1.4,
        f"domain architecture (max {arch_max_len} aa)",
        ha="center",
        va="bottom",
        fontsize=8,
        color="dimgray",
    )

    n_species = len(t.get_leaves())
    suffix = f"; {len(outlier_accs)} outlier(s) in red" if outlier_accs else ""
    ax.set_title(
        f"{og} — domain architecture on the species tree "
        f"({n_species} species, {n} proteins{suffix})\n"
        "per-domain suffix 'o-o' (bold) = outlier in "
        "patristic/physchem/structural; '---' = not flagged",
        fontsize=10,
    )

    handles, labels = ax.get_legend_handles_labels()
    by_lab = dict(zip(labels, handles, strict=False))
    if by_lab:
        ax.legend(
            by_lab.values(),
            by_lab.keys(),
            bbox_to_anchor=(0.5, -0.02 - 0.04 * (n > 30)),
            loc="upper center",
            frameon=False,
            ncol=min(len(by_lab), 6),
            fontsize=8,
            title="domains",
        )
    plt.tight_layout()
    save(og, "species_architecture.png")
    plt.close(fig)
    return True


# ---------------------------------------------------------------------------
# Gene-tree architecture (cell 29). Driven by the OG's gene family tree.
# ---------------------------------------------------------------------------


def _accession_from_gene_tree_leaf(name: str) -> str:
    """Gene-tree leaves are typically `'Species-name|Accession|...'`. Fall back
    to the bare leaf name when there's no pipe."""
    if "|" in name:
        parts = name.split("|")
        if len(parts) >= 2 and parts[1]:
            return parts[1]
    return name


def _layout_gene_tree_with_rows(tree, accessions_in_og):
    """Prune the gene tree to leaves whose accession is in the OG manifest, then
    assign one render row per leaf. Returns (pruned_tree, x_of, y_of,
    protein_rows) — or (None, {}, {}, []) when no leaves survive."""
    leaf_to_acc = {
        leaf.name: _accession_from_gene_tree_leaf(leaf.name) for leaf in tree.get_leaves()
    }
    keep_leaf_names = [name for name, acc in leaf_to_acc.items() if acc in accessions_in_og]
    if not keep_leaf_names:
        return None, {}, {}, []
    t = tree.copy()
    t.prune(keep_leaf_names)
    t.ladderize()

    protein_rows: list[tuple[str, object, float]] = []
    y_of: dict = {}
    for i, leaf in enumerate(t.get_leaves()):
        acc = _accession_from_gene_tree_leaf(leaf.name)
        protein_rows.append((acc, leaf, float(i)))
        y_of[leaf] = float(i)

    for node in t.traverse("postorder"):
        if not node.is_leaf():
            ys = [y_of[c] for c in node.children]
            y_of[node] = 0.5 * (min(ys) + max(ys))

    x_of: dict = {}
    for node in t.traverse("preorder"):
        x_of[node] = 0.0 if node.is_root() else x_of[node.up] + (node.dist or 0.0)

    return t, x_of, y_of, protein_rows


def gene_tree_architecture(
    og: str, cfg: Config, sty: dict, read_csv: ReadCsv, save: SaveOG, selection: dict | None = None
) -> bool:
    manifest = read_csv(paths.domain_manifest(og, cfg=cfg), sep="\t", comment="#")
    if manifest is None or manifest.empty or "accession" not in manifest.columns:
        return False
    manifest = manifest[manifest["domain_label"].notna()].copy()
    if manifest.empty:
        return False
    manifest["start"] = pd.to_numeric(manifest["start"], errors="coerce").astype("Int64")
    manifest["end"] = pd.to_numeric(manifest["end"], errors="coerce").astype("Int64")

    full_lengths = _protein_lengths(og, cfg)
    max_end_per_acc = manifest.groupby("accession")["end"].max().astype(int).to_dict()
    accessions = sorted(manifest["accession"].unique())
    for acc in accessions:
        full_lengths.setdefault(acc, max_end_per_acc.get(acc, 1))
    accessions_set = set(accessions)

    try:
        gene_tree_uri = _find_tree_uri(og, "original", cfg=cfg)
    except Exception as exc:
        print(
            f"  [warn] {og}: couldn't locate gene tree ({type(exc).__name__}: {exc}); "
            "skipping gene-tree architecture"
        )
        return False
    if gene_tree_uri is None:
        print(f"  [warn] {og}: no 'original' gene tree found under noveltree_tree_prefix; skipping")
        return False

    tree = _read_newick(gene_tree_uri)
    if tree is None:
        return False
    tree = _midpoint_root(tree)

    t, x_of, y_of, protein_rows = _layout_gene_tree_with_rows(tree, accessions_set)
    if t is None or not protein_rows:
        print(f"  [warn] {og}: no manifest-accession overlap with the gene tree leaves; skipping")
        return False

    species_map = _species_map_for_og(og, cfg)

    n = len(protein_rows)
    fig, ax = plt.subplots(figsize=(18, max(3.0, 0.25 * n)))
    all_labels = sorted(manifest["domain_label"].astype(str).unique())
    colors = _arch_color_for_labels(all_labels, sty)
    outlier_accs = _arch_outlier_proteins(og, cfg, read_csv, selection)
    outlier_flags = _arch_domain_outlier_flags(og, cfg, read_csv, selection)

    arch_max_len = max(full_lengths.get(acc, 1) for acc, _, _ in protein_rows)
    raw_xmax_tree = max(x_of.values()) if x_of else 1.0
    TREE_PANEL_FRAC = 0.5
    target_tree_width = arch_max_len * TREE_PANEL_FRAC
    tree_scale = target_tree_width / raw_xmax_tree if raw_xmax_tree > 0 else 1.0
    x_of = {node: x * tree_scale for node, x in x_of.items()}
    xmax_tree = target_tree_width
    gap = 0.05 * (xmax_tree + arch_max_len)
    arch_x_offset = xmax_tree + gap

    # ---- tree branches ----
    for node in t.traverse():
        if not node.is_root():
            ax.plot(
                [x_of[node.up], x_of[node]],
                [y_of[node], y_of[node]],
                color="black",
                lw=1.0,
                zorder=1,
            )
    for node in t.traverse():
        if not node.is_leaf():
            ys = [y_of[c] for c in node.children]
            ax.plot(
                [x_of[node], x_of[node]],
                [min(ys), max(ys)],
                color="black",
                lw=1.0,
                zorder=1,
            )

    # ---- connectors: one-to-one (gene-tree leaves are proteins) ----
    for _acc, leaf, y_row in protein_rows:
        ax.plot(
            [x_of[leaf], arch_x_offset],
            [y_of[leaf], y_row],
            color=sty["grid_muted"],
            lw=0.6,
            linestyle=":",
            zorder=1,
        )

    # ---- architecture rows ----
    bar_height = 0.7
    seen: set[str] = set()
    for acc, _leaf, y_row in protein_rows:
        prot_len = full_lengths.get(acc, 1)
        ax.barh(
            y_row,
            prot_len,
            left=arch_x_offset,
            height=bar_height,
            color=sty["bar_bg"],
            edgecolor=sty["bar_edge"],
            lw=0.3,
        )
        row_df = manifest[manifest["accession"] == acc].sort_values("start").copy()
        row_df["start"] = (row_df["start"].astype(int) + arch_x_offset).astype(int)
        row_df["end"] = (row_df["end"].astype(int) + arch_x_offset).astype(int)
        _arch_draw_protein_row(
            ax,
            row_df,
            y_row,
            bar_height,
            colors,
            prot_len,
            seen,
            accession=acc,
            outlier_flags=outlier_flags,
        )
        text_x = arch_x_offset + prot_len + 0.01 * arch_max_len
        label_color = sty["label_outlier"] if acc in outlier_accs else "black"
        label_weight = "bold" if acc in outlier_accs else "normal"
        sp = species_map.get(acc, "")
        sp_pretty = (" · " + sp) if sp else ""
        ax.text(
            text_x,
            y_row,
            f"{acc}{sp_pretty}",
            va="center",
            ha="left",
            fontsize=7,
            family="monospace",
            color=label_color,
            weight=label_weight,
        )

    # ---- cosmetics ----
    ax.set_xlim(-0.02 * xmax_tree, arch_x_offset + arch_max_len * 1.7)
    ax.set_ylim(n + 0.5, -1.8)
    ax.set_yticks([])
    ax.set_xticks([])
    for side in ("top", "right", "left", "bottom"):
        ax.spines[side].set_visible(False)
    ax.text(
        xmax_tree / 2,
        -1.4,
        "gene family tree (NovelTree 'original' / IQ-Tree, midpoint-rooted)",
        ha="center",
        va="bottom",
        fontsize=8,
        color="dimgray",
    )
    ax.text(
        arch_x_offset + arch_max_len / 2,
        -1.4,
        f"domain architecture (max {arch_max_len} aa)",
        ha="center",
        va="bottom",
        fontsize=8,
        color="dimgray",
    )

    suffix = f"; {len(outlier_accs)} outlier(s) in red" if outlier_accs else ""
    ax.set_title(
        f"{og} — domain architecture on the gene family tree "
        f"({n} proteins{suffix})\n"
        "per-domain suffix 'o-o' (bold) = outlier in "
        "patristic/physchem/structural; '---' = not flagged",
        fontsize=10,
    )

    handles, labels = ax.get_legend_handles_labels()
    by_lab = dict(zip(labels, handles, strict=False))
    if by_lab:
        ax.legend(
            by_lab.values(),
            by_lab.keys(),
            bbox_to_anchor=(0.5, -0.02 - 0.04 * (n > 30)),
            loc="upper center",
            frameon=False,
            ncol=min(len(by_lab), 6),
            fontsize=8,
            title="domains",
        )
    plt.tight_layout()
    save(og, "gene_tree_architecture.png")
    plt.close(fig)
    return True


# ---------------------------------------------------------------------------
# Per-OG driver — renders every per-OG figure for one orthogroup.
# ---------------------------------------------------------------------------


def render_og(
    og: str,
    cfg: Config,
    sty: dict,
    ogs_df: pd.DataFrame,
    read_csv: ReadCsv,
    save: SaveOG,
    selection: dict,
    effective_mode: str,
) -> None:
    """Render every per-OG figure for one orthogroup, in the notebook's cell
    order (so gallery ordering is unchanged). The full-mode-only families
    (tm_vs_seqid, patristic_orig_vs_time, tm_vs_seq_divergence) are gated on
    ``effective_mode``. This is the unit the Batch per-OG figure step fans out —
    one call per task."""
    domain_outlier_pca(og, cfg, sty, ogs_df, read_csv, save, selection)
    rf_per_domain(og, cfg, sty, read_csv, save)
    domain_trees(og, cfg, sty, ogs_df, read_csv, save, selection)
    architecture(og, cfg, sty, read_csv, save, selection)
    species_architecture(og, cfg, sty, read_csv, save, selection)
    gene_tree_architecture(og, cfg, sty, read_csv, save, selection)
    if effective_mode == "full":
        tm_vs_seqid(og, cfg, sty, read_csv, save)
        patristic_orig_vs_time(og, cfg, sty, read_csv, save)
        tm_vs_seq_divergence(og, cfg, sty, ogs_df, read_csv, save, selection)
