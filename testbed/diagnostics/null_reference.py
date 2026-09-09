#!/usr/bin/env python3
"""A visual control for the per-group z density figure: what it would look like if the
standardisation were sound.

    conda run -n aspergillus-bioutility-env python testbed/diagnostics/null_reference.py

Produces results/z_spread_null_vs_observed.png — three rows, same three modality columns,
identical code path, identical colour ramps, identical group sizes:

  row 1  OBSERVED           the real data
  row 2  PURE NULL          every member drawn from N(0,1); no real outliers exist
  row 3  NULL + SIGNAL      as row 2 but a small fraction of members are genuinely shifted,
                            which is the honest target — the ideal is not a sterile null,
                            it is mostly-null with a sprinkling of real signal

The simulation reuses the pipeline's OWN `_mad_z`, so any difference between rows is caused
by the input distribution and not by a reimplementation of the scoring.

Why this is the right control: the maximum of n standard normal draws grows only like
sqrt(2 ln n) — 2.72 at n=40, 2.96 at n=80, 3.2 at n=130 — so under a sound standardisation
the max-z curve must be almost flat. And at z = 3.5 the one-sided normal tail is 2.33e-4,
so a 70-member group has only a 1.6% chance of containing ANY flagged member. Rows 2 and 3
show what those two facts look like; row 1 shows what we actually have.

Note on reading: groups are sorted by their own max z, so a rising curve is automatic in
every row and carries no information. What is diagnostic is the VERTICAL RANGE the curve
spans and the thickness and symmetry of the density ribbon.
"""

from __future__ import annotations
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "pipeline"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from aspergillus_bioutility.lib.peripherality_common import _mad_z  # noqa: E402
from plot_z_spread import (  # noqa: E402
    CMAP,
    INK,
    MODALITIES,
    MUTED,
    RESULTS,
    Z_THRESHOLD,
    _symlog,
    _ybins,
    group_stats,
    load,
    style,
)

ROWS = ("observed", "pure null", "null + signal")


def simulate(sizes: list[int], *, contamination: float, shift: float, seed: int) -> pd.DataFrame:
    """One synthetic table with the same group sizes, scored by the pipeline's own _mad_z.

    `contamination` is the per-member probability of being a genuine outlier, shifted by
    `shift` standard deviations. contamination=0 gives the pure null.
    """
    rng = np.random.default_rng(seed)
    rows = []
    for i, n in enumerate(sizes):
        x = rng.standard_normal(n)
        if contamination > 0:
            k = rng.binomial(n, contamination)
            if k:
                x[rng.choice(n, size=k, replace=False)] += shift
        z = _mad_z(x)
        og = f"SIM{i:05d}"
        rows.extend({"orthogroup": og, "domain": "domain1", "z": float(v)} for v in z)
    return pd.DataFrame(rows)


def density(df: pd.DataFrame, s: pd.DataFrame, yedges: np.ndarray) -> np.ndarray:
    order = {(r.orthogroup, r.domain): i for i, r in s.iterrows()}
    H = np.zeros((len(yedges) - 1, len(s)))
    for (og, dom), g in df.groupby(["orthogroup", "domain"], sort=False):
        j = order.get((og, dom))
        if j is None:
            continue
        counts, _ = np.histogram(g.z.to_numpy(float), bins=yedges)
        if counts.max() > 0:
            H[:, j] = counts / counts.max()
    return H


def panel(ax, m: str, df: pd.DataFrame, yedges: np.ndarray, row: str) -> pd.DataFrame:
    s = group_stats(df).sort_values("z_max").reset_index(drop=True)
    H = density(df, s, yedges)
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
    ax.scatter(np.arange(len(s)), s.z_max, s=2.0, color=INK, alpha=0.5, zorder=3, linewidths=0)
    _symlog(ax, min(-4, s.z_min.min()), yedges[-1])
    ax.set_ylim(yedges[0], yedges[-1])
    ax.set_xlim(-len(s) * 0.02, len(s) * 1.02)
    pct = float((df.groupby(["orthogroup", "domain"]).z.max() >= Z_THRESHOLD).mean() * 100)
    ax.annotate(
        f"max z  {s.z_max.min():.2f} – {s.z_max.max():,.0f}\n"
        f"median max z  {s.z_max.median():.2f}\n"
        f"groups with a flagged member  {pct:.0f}%",
        xy=(0.03, 0.95),
        xycoords="axes fraction",
        va="top",
        fontsize=7.5,
        color=INK,
    )
    return s, mesh


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--contamination",
        type=float,
        default=0.02,
        help="per-member probability of being a genuine outlier in row 3",
    )
    ap.add_argument("--shift", type=float, default=4.0, help="how far those members are shifted")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    style()
    RESULTS.mkdir(parents=True, exist_ok=True)
    observed = {m: load(m) for m in MODALITIES}
    sizes = {m: observed[m].groupby(["orthogroup", "domain"]).size().tolist() for m in MODALITIES}

    fig, axes = plt.subplots(3, 3, figsize=(15.4, 11.2))
    fig.subplots_adjust(wspace=0.34, hspace=0.30, bottom=0.13)
    stats_out = []

    for j, m in enumerate(MODALITIES):
        frames = {
            "observed": observed[m],
            "pure null": simulate(sizes[m], contamination=0.0, shift=0.0, seed=args.seed),
            "null + signal": simulate(
                sizes[m], contamination=args.contamination, shift=args.shift, seed=args.seed + 1
            ),
        }
        # a shared y range per COLUMN, so the three rows of one modality are comparable
        hi = max(f.z.max() for f in frames.values())
        lo = min(f.z.min() for f in frames.values())
        yedges = _ybins(lo, hi)

        for i, row in enumerate(ROWS):
            ax = axes[i, j]
            s, mesh = panel(ax, m, frames[row], yedges, row)
            if i == 0:
                ax.set_title(m, color=INK, loc="left", fontsize=11)
            if j == 0:
                ax.set_ylabel(f"{row}\n\nz  (symlog)", fontsize=9)
            if i == 2:
                ax.set_xlabel("group, ranked by its own max z")
            cb = fig.colorbar(mesh, ax=ax, pad=0.012, fraction=0.032)
            cb.ax.tick_params(labelsize=6)
            cb.outline.set_visible(False)

            g = frames[row].groupby(["orthogroup", "domain"]).z
            stats_out.append(
                dict(
                    modality=m,
                    row=row,
                    groups=len(s),
                    max_z_min=s.z_max.min(),
                    max_z_max=s.z_max.max(),
                    median_max_z=s.z_max.median(),
                    pct_groups_flagged=float((g.max() >= Z_THRESHOLD).mean() * 100),
                    median_within_group_skew=float(g.skew().median()),
                )
            )

    fig.suptitle(
        "Is the standardisation sound?  Observed against a simulated control, same group "
        "sizes and the same _mad_z",
        fontsize=12.5,
        color=INK,
        y=0.985,
    )
    fig.text(
        0.5,
        0.035,
        f"Rows 2–3 are simulated: members drawn from N(0,1), row 3 with {args.contamination:.0%} of members "
        f"genuinely shifted by {args.shift}σ. Colour is within-group density, each group scaled to its own peak; "
        f"dot is the group max; dashed line is z = {Z_THRESHOLD}.\n"
        "Groups are sorted by their own max z in every row, so a rising curve is automatic — read the VERTICAL "
        "RANGE and the ribbon's thickness and symmetry, not the slope. Each column shares a y range across its "
        "three rows; columns do not share with each other.",
        ha="center",
        fontsize=8,
        color=MUTED,
    )
    out = RESULTS / "z_spread_null_vs_observed.png"
    fig.savefig(out, bbox_inches="tight")
    plt.close(fig)

    df = pd.DataFrame(stats_out)
    df.to_csv(RESULTS / "null_reference_stats.csv", index=False)
    pd.set_option("display.width", 200)
    print(
        df.to_string(
            index=False,
            float_format=lambda v: f"{v:,.2f}",
            columns=[
                "modality",
                "row",
                "groups",
                "max_z_min",
                "max_z_max",
                "median_max_z",
                "pct_groups_flagged",
                "median_within_group_skew",
            ],
        )
    )
    print(f"\n  -> {out.relative_to(REPO)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
