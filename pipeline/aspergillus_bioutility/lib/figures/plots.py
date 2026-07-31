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
from io import StringIO

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import SeqIO
from matplotlib.gridspec import GridSpec
from scipy import stats as scipy_stats

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config
from aspergillus_bioutility.lib import domain_common as _ds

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
    qflags: dict,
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
        # FDR q-flag lookup from cross_modality.csv (passed in as `qflags`).
        # Falls back to all-False when cross_modality isn't available — PCA
        # degrades to the old z-only view.
        id_col = (
            "protein_id" if "protein_id" in df.columns else ("id" if "id" in df.columns else None)
        )
        dom_label = f"domain{d}"

        def _accession_of(raw_id: str) -> str:
            """Bare UniProt accession from a pipe-delimited protein_id header."""
            s = str(raw_id)
            return s.split("|", 1)[0] if "|" in s else s

        if id_col is not None:
            # Default-arg binding of the loop vars (og/dom_label) — the apply runs
            # immediately, so this is behaviour-identical and silences B023.
            q_mask = df[id_col].apply(
                lambda raw, _og=og, _dl=dom_label: qflags.get(
                    (_og, _dl, _accession_of(raw), "physchem"), False
                )
            )
        else:
            q_mask = pd.Series([False] * len(df), index=df.index)
        # Partition into the 4 categories (matches the tree-ring scheme).
        kind = pd.Series("none", index=df.index)
        kind[z_mask & ~q_mask] = "z"
        kind[~z_mask & q_mask] = "q"
        kind[z_mask & q_mask] = "both"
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
        # Outlier groups: red (z-only), tab:blue (q-only), purple (both).
        # Same convention as the multi-modality tree rings + sparkline outlines.
        kind_colors = {"z": sty["outlier_z"], "q": sty["outlier_q"], "both": sty["outlier_both"]}
        for k, kcolor in kind_colors.items():
            idx = kind == k
            n_k = int(idx.sum())
            if n_k == 0:
                continue
            label = {"z": "z-only", "q": "q-only", "both": "z+q"}[k]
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
                    [
                        (a in bad_accs) or (b in bad_accs)
                        for a, b in zip(acc_a, acc_b, strict=False)
                    ]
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
