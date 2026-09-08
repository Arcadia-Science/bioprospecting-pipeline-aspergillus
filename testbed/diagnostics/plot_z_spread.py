#!/usr/bin/env python3
"""Per-orthogroup z-score spread, one panel per modality. Nothing is pooled.

    conda run -n aspergillus-bioutility-env python testbed/diagnostics/plot_z_spread.py

Three figures, written to testbed/results/:

  1. z_spread_by_group.png   per (orthogroup, domain): a DENSITY column showing where that
                             group's members actually sit in z, peak-normalised per group, with
                             a neutral dot at its maximum; groups sorted by that maximum.
                             Answers "what is the spread within each orthogroup, where is the
                             mass, and how does that vary across orthogroups".
  2. z_spread_summary.png    distributions OF the per-group spreads — max z (top row) and
                             IQR (bottom row). Answers "are the groups like each other".
  4. z_exceedance_fraction.png  the quantified version of (3): what share of each group
                             z >= 3.5 actually selects. Dimensionless, so this is the ONE figure
                             whose panels share axes and are directly comparable.
  3. z_vs_quantile.png       z against within-group empirical quantile, one faint line per
                             group. This is the comparability test (A3): a tight bundle
                             means z = 3.5 is the same evidence everywhere; a fan means it
                             is not, and the corpus-wide threshold and the pooled BH-FDR
                             both inherit the problem.

Design notes, per the dataviz procedure:
  * Small multiples, one panel per modality — the modalities are never overlaid, because
    overlaying would imply a shared scale they do not have.
  * One series per panel, so no legend; the panel title names the modality. Colour carries
    modality identity across figures, assigned in fixed order and never cycled.
  * Palette #5088C5 / #C85152 / #54448C is from the Arcadia ramps and passes the
    categorical validator (lightness band, chroma floor, CVD separation, normal-vision
    floor, contrast) with no warnings.
  * y is symlog with a linear region below 10, because z spans roughly -3 to 49,092 and a
    pure log axis cannot show the negative values that matter for structural.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

DATA = Path(__file__).resolve().parents[1] / "data"
RESULTS = Path(__file__).resolve().parents[1] / "results"

MODALITIES = ("physchem", "patristic", "structural")
RAW_LABEL = {
    "physchem": "IsolationForest anomaly score",
    "patristic": "mean patristic distance",
    "structural": "mean off-diagonal TM (negated)",
}
#: Fixed order, never cycled. Validated as a categorical set against the light surface.
COLOR = {"physchem": "#5088C5", "patristic": "#C85152", "structural": "#54448C"}
#: Single-hue sequential ramps in each modality's hue, for the density panels. Drawn from
#: the same Arcadia shade ramps; each passes the validator's --ordinal checks (monotone
#: lightness, visible step gaps, light end clears the surface). Zero density is left as
#: surface rather than given a ramp step, so absence reads as nothing.
RAMP = {
    "physchem": ["#73B5E3", "#5088C5", "#2B66A2", "#094468"],
    "patristic": ["#F28360", "#C85152", "#9E3F41"],
    "structural": ["#7A77AB", "#54448C", "#341E60"],
}

CMAP = {
    m: LinearSegmentedColormap.from_list(f"asp_{m}", hexes)
    for m, hexes in RAMP.items()
}

Z_THRESHOLD = 3.5
INK = "#292825"
MUTED = "#8F8885"
GRID = "#DBD1C3"

#: Set by --structural-scale. "current" reads the pipeline's own z from data/; anything else
#: reads that scale's recomputed z out of results/structural_rescored.csv.gz and appends a
#: suffix to every output, so a re-plot sits BESIDE the baseline instead of overwriting it —
#: the two have to be compared side by side to settle B1.
STRUCTURAL_SCALE = "current"


def _out(stem: str, ext: str = "png") -> Path:
    suffix = "" if STRUCTURAL_SCALE == "current" else f"_struct-{STRUCTURAL_SCALE}"
    return RESULTS / f"{stem}{suffix}.{ext}"


def style() -> None:
    try:
        import arcadia_pycolor as apc

        apc.mpl.setup()
    except Exception:  # noqa: BLE001 — styling is optional, never fatal
        pass
    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "axes.edgecolor": MUTED,
            "axes.linewidth": 0.8,
            "axes.labelcolor": INK,
            "axes.titlesize": 11,
            "axes.labelsize": 9,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "legend.frameon": False,
            "savefig.dpi": 200,
            "savefig.bbox": "tight",
        }
    )


def load(m: str) -> pd.DataFrame:
    """The modality's per-member z. For structural under a non-`current` scale this reads the
    rescored table instead, so the figures test the transform rather than the shipped z.

    The rescored table only carries rows the pipeline actually scored, and `rescore` skips
    groups with fewer than 4 scored members, so a rescored column has strictly fewer non-null
    rows than the baseline. `main` reports the difference rather than letting the comparison
    quietly rest on different group sets.
    """
    if m == "structural" and STRUCTURAL_SCALE != "current":
        p = RESULTS / "structural_rescored.csv.gz"
        if not p.exists():
            raise SystemExit(
                f"missing {p} — run:\n"
                "  python testbed/remediation/structural_transform.py --emit-z"
            )
        df = pd.read_csv(p, low_memory=False)
        col = f"z_{STRUCTURAL_SCALE}"
        if col not in df.columns:
            raise SystemExit(f"{p} has no column {col!r} (has {sorted(df.columns)})")
        df = df.drop(columns=["z"]).rename(columns={col: "z"})
        return df[df.z.notna()]

    p = DATA / f"{m}.csv.gz"
    if not p.exists():
        raise SystemExit(f"missing {p} — run testbed/extract/fetch_modality_tables.py first")
    df = pd.read_csv(p, low_memory=False)
    return df[df.z.notna()]


def group_stats(df: pd.DataFrame) -> pd.DataFrame:
    g = df.groupby(["orthogroup", "domain"]).z
    out = pd.DataFrame(
        {
            "n": g.size(),
            "z_min": g.min(),
            "p05": g.quantile(0.05),
            "q25": g.quantile(0.25),
            "median": g.median(),
            "q75": g.quantile(0.75),
            "p95": g.quantile(0.95),
            "z_max": g.max(),
        }
    ).reset_index()
    out["iqr"] = out.q75 - out.q25
    return out


def _symlog(ax, lo: float, hi: float) -> None:
    ax.set_yscale("symlog", linthresh=10, linscale=0.9)
    ax.set_ylim(min(lo, -4), hi * 1.6)
    ax.axhline(Z_THRESHOLD, color=MUTED, lw=0.9, ls=(0, (4, 3)), zorder=1)
    ax.grid(axis="y", zorder=0)
    ax.set_axisbelow(True)


# --------------------------------------------------------------------------- #
def _ybins(lo: float, hi: float, n_lin: int = 46, n_log: int = 46) -> np.ndarray:
    """Bin edges that look evenly spaced under the symlog y axis: linear up to the
    linear/log crossover at 10, logarithmic above it."""
    lo = min(lo, -4.0)
    lin = np.linspace(lo, 10.0, n_lin)
    if hi <= 10:
        return lin
    log = np.logspace(np.log10(10.0), np.log10(hi * 1.05), n_log)[1:]
    return np.concatenate([lin, log])


def fig_spread_by_group(stats: dict[str, pd.DataFrame], frames: dict[str, pd.DataFrame]) -> Path:
    """Per-group z distribution as a density column, groups ranked by their own max z.

    Colour is now a SEQUENTIAL encoding (within-group member density), so each panel uses a
    single-hue light→dark ramp in its modality's hue, with a scale legend. Each column is
    normalised to its own peak, so the colour shows the SHAPE of that group's distribution
    rather than its size — otherwise big orthogroups would simply look denser than small
    ones and the plot would encode n, not spread. Empty cells are left as surface so
    "no members here" reads as nothing rather than as the palest ramp step.
    """
    fig, axes = plt.subplots(1, 3, figsize=(15.4, 4.7))
    fig.subplots_adjust(wspace=0.34)
    for ax, m in zip(axes, MODALITIES, strict=True):
        s = stats[m].sort_values("z_max").reset_index(drop=True)
        df = frames[m]
        order = {(r.orthogroup, r.domain): i for i, r in s.iterrows()}
        yedges = _ybins(s.z_min.min(), s.z_max.max())

        # one column per group: histogram of its z, peak-normalised
        H = np.zeros((len(yedges) - 1, len(s)))
        for (og, dom), g in df.groupby(["orthogroup", "domain"], sort=False):
            j = order.get((og, dom))
            if j is None:
                continue
            counts, _ = np.histogram(g.z.to_numpy(float), bins=yedges)
            peak = counts.max()
            if peak > 0:
                H[:, j] = counts / peak

        mesh = ax.pcolormesh(
            np.arange(len(s) + 1) - 0.5,
            yedges,
            np.ma.masked_where(H <= 0, H),
            cmap=CMAP[m],
            vmin=0,
            vmax=1,
            shading="flat",
            rasterized=True,
        )
        # the extreme itself, as a neutral mark: a different thing from a density value,
        # so it must not borrow the ramp's hue
        ax.scatter(np.arange(len(s)), s.z_max, s=2.0, color=INK, alpha=0.5,
                   zorder=3, linewidths=0)
        _symlog(ax, s.z_min.min(), s.z_max.max())
        ax.set_title(
            f"{m}\n{len(s):,} groups · max z {s.z_max.max():,.0f}", color=INK, loc="left"
        )
        ax.set_xlabel("orthogroup–domain group, ranked by its own max z")
        ax.set_xlim(-len(s) * 0.02, len(s) * 1.02)

        cb = fig.colorbar(mesh, ax=ax, pad=0.012, fraction=0.032)
        cb.set_label("within-group density", fontsize=7.5)
        cb.ax.tick_params(labelsize=7)
        cb.outline.set_visible(False)

        top = s.iloc[-1]
        ax.annotate(
            f"{top.orthogroup} {top.domain}\nz={top.z_max:,.0f}  n={int(top.n)}",
            xy=(len(s) - 1, top.z_max),
            xytext=(-8, -4),
            textcoords="offset points",
            ha="right",
            va="top",
            fontsize=7,
            color=INK,
        )
    axes[0].set_ylabel("z  (symlog; linear below 10)")
    fig.suptitle(
        "Per-orthogroup z distribution — colour is where that group's members actually sit; dot is its maximum",
        fontsize=11.5,
        color=INK,
        x=0.5,
        y=1.04,
    )
    fig.text(
        0.5,
        -0.06,
        f"Colour = share of that group's members in each z bin, EACH GROUP SCALED TO ITS OWN PEAK, so the colour shows "
        f"distribution shape rather than orthogroup size. Empty bins are left blank. Dashed line: the flag threshold "
        f"z = {Z_THRESHOLD}.\nNOTE: each panel is scaled to its own modality (maxima 32 / 49,092 / 1,807), so vertical "
        "position is NOT comparable between panels. For the cross-modality comparison see z_exceedance_fraction.png.",
        ha="center",
        fontsize=8,
        color=MUTED,
    )
    out = _out("z_spread_by_group")
    fig.savefig(out)
    plt.close(fig)
    return out


def fig_spread_summary(stats: dict[str, pd.DataFrame]) -> Path:
    fig, axes = plt.subplots(2, 3, figsize=(13.5, 6.8))
    fig.subplots_adjust(hspace=0.42)
    for j, m in enumerate(MODALITIES):
        s, c = stats[m], COLOR[m]
        for i, (col, label) in enumerate(
            [("z_max", "per-group max z"), ("iqr", "per-group IQR of z")]
        ):
            ax = axes[i, j]
            v = s[col].replace([np.inf, -np.inf], np.nan).dropna()
            # a log x axis cannot show <= 0; say so rather than dropping in silence.
            # The degenerate zero-IQR groups are precisely the ones of interest.
            n_drop = int((v <= 0).sum())
            v = v[v > 0]
            bins = np.logspace(np.log10(v.min()), np.log10(v.max()), 45)
            ax.hist(v, bins=bins, color=c, alpha=0.85, edgecolor="white", linewidth=0.4)
            ax.set_xscale("log")
            ax.grid(axis="y")
            ax.set_axisbelow(True)
            if col == "z_max":
                ax.axvline(Z_THRESHOLD, color=MUTED, lw=0.9, ls=(0, (4, 3)))
            ax.set_xlabel(label)
            if j == 0:
                ax.set_ylabel("groups")
            if i == 0:
                ax.set_title(m, color=INK, loc="left")
            drop_note = f"\n{n_drop} group(s) <= 0, not shown" if n_drop else ""
            ax.annotate(
                f"median {v.median():,.3g}\nspan {v.min():,.3g} – {v.max():,.3g}{drop_note}",
                xy=(0.97, 0.94),
                xycoords="axes fraction",
                ha="right",
                va="top",
                fontsize=7.5,
                color=INK,
            )
    fig.suptitle(
        "Distribution of the per-group spreads — are orthogroups like one another?",
        fontsize=11.5,
        color=INK,
        y=1.0,
    )
    out = _out("z_spread_summary")
    fig.savefig(out)
    plt.close(fig)
    return out


def fig_z_vs_quantile(frames: dict[str, pd.DataFrame]) -> Path:
    """A3 comparability. One line per group: z against its own empirical quantile."""
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.4))
    for ax, m in zip(axes, MODALITIES, strict=True):
        df, c = frames[m], COLOR[m]
        zmax = df.z.max()
        for _, g in df.groupby(["orthogroup", "domain"], sort=False):
            z = np.sort(g.z.to_numpy(float))
            if len(z) < 4:
                continue
            q = np.linspace(0, 1, len(z))
            ax.plot(q, z, color=c, lw=0.4, alpha=0.10, solid_capstyle="round")
        _symlog(ax, df.z.min(), zmax)
        ax.set_xlim(0, 1)
        ax.set_xlabel("within-group empirical quantile")
        ax.set_title(m, color=INK, loc="left")
    axes[0].set_ylabel("z  (symlog; linear below 10)")
    fig.suptitle(
        "Does z = 3.5 mean the same thing in every orthogroup?  One faint line per group",
        fontsize=11.5,
        color=INK,
        y=1.04,
    )
    fig.text(
        0.5,
        -0.06,
        "A tight bundle means the z→tail-probability mapping is group-invariant and a single "
        f"corpus-wide threshold (dashed, z = {Z_THRESHOLD}) is transferable. A fan means it is not. "
        "Panels are scaled per modality; read the WIDTH of each bundle, not its height.",
        ha="center",
        fontsize=8,
        color=MUTED,
    )
    out = _out("z_vs_quantile")
    fig.savefig(out)
    plt.close(fig)
    return out


def fig_exceedance(frames: dict[str, pd.DataFrame]) -> Path:
    """The quantified A3 answer, and the one figure where a SHARED axis is correct.

    Per group, the fraction of its members with z >= 3.5. That is dimensionless and means
    the same thing in every modality, so the three panels share an x axis and can be
    compared directly — unlike the raw-z figures, where they cannot.

    If the threshold were well calibrated this fraction would be small and similar
    everywhere. A wide spread means the threshold selects a wildly different share of each
    group, which is what breaks both the fixed cut-off and the pooled BH-FDR.
    """
    fracs = {}
    for m, df in frames.items():
        g = df.groupby(["orthogroup", "domain"]).z
        fracs[m] = (g.apply(lambda z: float((z >= Z_THRESHOLD).mean())) * 100).rename("pct")

    hi = max(f.max() for f in fracs.values())
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.2), sharex=True, sharey=True)
    bins = np.linspace(0, hi * 1.02, 46)
    for ax, m in zip(axes, MODALITIES, strict=True):
        v, c = fracs[m], COLOR[m]
        ax.hist(v, bins=bins, color=c, alpha=0.9, edgecolor="white", linewidth=0.4)
        ax.grid(axis="y")
        ax.set_axisbelow(True)
        ax.set_xlabel(f"% of a group's members with z ≥ {Z_THRESHOLD}")
        ax.set_title(m, color=INK, loc="left")
        ax.annotate(
            f"median {v.median():.1f}%\n90th pct {v.quantile(0.9):.1f}%\nmax {v.max():.1f}%\n"
            f"groups with 0 flagged: {int((v == 0).sum())}/{len(v)}",
            xy=(0.97, 0.94),
            xycoords="axes fraction",
            ha="right",
            va="top",
            fontsize=8,
            color=INK,
        )
    axes[0].set_ylabel("orthogroup–domain groups")
    fig.suptitle(
        f"What share of each group does z ≥ {Z_THRESHOLD} actually select?  "
        "Shared axes — these panels ARE directly comparable",
        fontsize=11.5,
        color=INK,
        y=1.02,
    )
    fig.text(
        0.5,
        -0.08,
        "A well-calibrated threshold would select a small, similar share of every group. "
        "The wider and further right a modality sits, the less its z means the same thing across orthogroups.",
        ha="center",
        fontsize=8,
        color=MUTED,
    )
    out = _out("z_exceedance_fraction")
    fig.savefig(out)
    plt.close(fig)
    for m in MODALITIES:
        v = fracs[m]
        print(
            f"  {m:11s} % members flagged per group: median {v.median():5.2f}  "
            f"90th {v.quantile(0.9):5.2f}  max {v.max():5.2f}  zero-flag groups {int((v==0).sum()):3d}/{len(v)}"
        )
    return out


def main() -> int:
    global STRUCTURAL_SCALE
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--structural-scale",
        default="current",
        choices=("current", "logit", "log1m"),
        help="which structural z to plot: the pipeline's own ('current', the default) or a "
        "rescored column from results/structural_rescored.csv.gz. Non-default scales suffix "
        "every output so the baseline figures are preserved for comparison.",
    )
    STRUCTURAL_SCALE = ap.parse_args().structural_scale

    style()
    RESULTS.mkdir(parents=True, exist_ok=True)
    frames = {m: load(m) for m in MODALITIES}
    stats = {m: group_stats(df) for m, df in frames.items()}

    if STRUCTURAL_SCALE != "current":
        # Guard the comparison: if the rescored structural covers a different set of groups
        # than the baseline, a narrower fan could be attrition rather than the transform.
        base = group_stats(pd.read_csv(DATA / "structural.csv.gz", low_memory=False).pipe(
            lambda d: d[d.z.notna()]
        ))
        new = stats["structural"]
        base_keys = set(map(tuple, base[["orthogroup", "domain"]].values))
        new_keys = set(map(tuple, new[["orthogroup", "domain"]].values))
        print(
            f"  [scale] structural = {STRUCTURAL_SCALE!r}\n"
            f"  [scale] groups: baseline {len(base_keys):,} -> rescored {len(new_keys):,} "
            f"(dropped {len(base_keys - new_keys):,}, gained {len(new_keys - base_keys):,})\n"
            f"  [scale] members: baseline {int(base.n.sum()):,} -> "
            f"rescored {int(new.n.sum()):,}"
        )

    for m in MODALITIES:
        s = stats[m]
        print(
            f"  {m:11s} groups={len(s):4,d}  median IQR={s.iqr.median():.3f}  "
            f"IQR span={s.iqr.min():.3g}–{s.iqr.max():.3g}  "
            f"max z span={s.z_max.min():.2f}–{s.z_max.max():,.0f}"
        )
        s.to_csv(_out(f"group_z_stats_{m}", "csv"), index=False)

    for f in (
        fig_spread_by_group(stats, frames),
        fig_spread_summary(stats),
        fig_z_vs_quantile(frames),
        fig_exceedance(frames),
    ):
        print(f"  -> {f.relative_to(Path(__file__).resolve().parents[2])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
