"""The calibrated peripherality score: z re-expressed on a simulated null.

**What problem this solves.** A z-score is a member's distance from its family median
divided by that family's own spread. That divisor varies enormously between families,
so z is not comparable across them — a z of 4 in a tightly conserved family and a z
of 4 in a sprawling one are not the same evidence. It also varies with family size,
because the MAD is estimated from the same handful of values it divides.

This module converts z into "how far into the range an ordinary family of THIS SIZE
produces", by lookup against a table simulated from the pipeline's own `_mad_z`. That
quantity is comparable across families and across sizes, which is what makes it usable
as a tie-break when ordering one shortlist drawn from ~600 different families.

**It is not a p-value, and must not be presented as one.** Mathematically it is a tail
fraction, but the project does not ask a significance question — it asks which proteins
are most atypical for their family, in order. `testbed/PLAN_EMPIRICAL_NULL.md` records
why the significance route was dropped: nothing downstream acts on a probability, and
the null the pipeline's p-values assume was measured as 3x too permissive at the
flagging threshold and 1,434x at z = 6.31. Reading this score as evidence-of-
significance would reintroduce exactly that overclaiming.

**Where the table comes from.** `testbed/diagnostics/n_dependence.py --emit-table`,
which draws synthetic families containing no member from a different process, scores
them with the production `_mad_z`, and records the resulting z at a ladder of tail
probabilities per family size. It ships inside this package rather than in
`data/reference/` because it is a *scoring input*: unlike the CATH reference data
(large, downloaded, machine-local, and deliberately excluded from `Config.fingerprint`)
this file changes output numbers, so it is version-controlled and pinned to the code
that reads it.

**Known limitation.** The simulation draws family members independently. Real members
are related by evolution, so a family of 75 carries fewer than 75 independent
observations and this reference is somewhat over-confident — worst for patristic, where
the tree *is* the measurement. That is `PLAN_EMPIRICAL_NULL.md` §4.24 (B4), out of
scope here; when it is addressed it changes the effective n, and only the table needs
regenerating.
"""

from __future__ import annotations
import functools
from pathlib import Path

import numpy as np
import pandas as pd

#: Shipped alongside this module. See the module docstring on why it lives in the
#: package rather than in `data/reference/`.
TABLE_PATH = Path(__file__).resolve().parent.parent / "reference" / "null_quantiles.csv"

#: The null shape the table was simulated under. `"normal"` draws members from
#: N(0, 1), which makes the table modality-independent — the shape being simulated
#: is the *estimator's* behaviour, not any modality's data. An empirical per-modality
#: shape was attempted and abandoned as circular (`PLAN_EMPIRICAL_NULL.md` §4.2).
DEFAULT_SHAPE = "normal"


@functools.lru_cache(maxsize=1)
def _table(path: str = "") -> pd.DataFrame:
    p = Path(path) if path else TABLE_PATH
    if not p.exists():
        raise FileNotFoundError(
            f"null reference table missing at {p}. Regenerate with:\n"
            "  python testbed/diagnostics/n_dependence.py "
            "--draws-per-size 5000000 --emit-table\n"
            "then copy results/null_quantiles.csv into "
            "pipeline/aspergillus_bioutility/reference/"
        )
    return pd.read_csv(p)


@functools.lru_cache(maxsize=8)
def _ceiling(shape: str = DEFAULT_SHAPE) -> float:
    """The saturation point, shared by every family size.

    Each size is simulated with the same number of member draws, but the resolvable
    tail still varies slightly between them. Letting each size saturate at its own
    limit would rank a maxed-out member of one family above a maxed-out member of
    another purely on how many draws happened to land there — a ranking artefact of
    exactly the kind this score exists to remove. So the coarsest resolution in the
    table governs all of them, and the extra resolution at other sizes is discarded.
    """
    t = _table()
    t = t[t["shape"] == shape]
    return float(-np.log10(t.groupby("n")["tail"].min().max()))


def calibrated_score(
    z: np.ndarray | pd.Series, n: int, *, shape: str = DEFAULT_SHAPE
) -> np.ndarray:
    """`z` -> `-log10(tail)` against the null for a family of `n` members.

    Higher means more unusual for a family of this size. Monotone in `z` at fixed
    `n`, so it never reorders members within a family — it only makes the numbers
    comparable BETWEEN families. NaN in, NaN out.

    Saturates at `_ceiling()`; a `z` beyond the finest simulated tail returns the
    ceiling rather than an extrapolation, so the score cannot assert precision the
    simulation does not have. Callers ranking rows should expect ties there and
    break them on the effect size, which does not saturate.
    """
    zv = np.asarray(pd.to_numeric(pd.Series(z), errors="coerce"), dtype=float)
    t = _table()
    t = t[t["shape"] == shape]
    if t.empty:
        raise ValueError(f"null table has no shape {shape!r}")

    ceiling = _ceiling(shape)
    sizes = np.sort(t["n"].unique())
    lo, hi = sizes[sizes <= n], sizes[sizes >= n]
    picks = [lo[-1] if len(lo) else sizes[0], hi[0] if len(hi) else sizes[-1]]

    curves = []
    for s in dict.fromkeys(picks):  # dedupe, preserve order
        g = t[t["n"] == s].sort_values("z")
        # np.interp wants increasing x; z rises as the tail shrinks. Clip to the
        # shared ceiling BEFORE blending, so a saturated member stays saturated at
        # every size instead of the blend reintroducing a size dependence.
        curves.append(
            np.minimum(np.interp(zv, g["z"].to_numpy(), -np.log10(g["tail"].to_numpy())), ceiling)
        )
    out = curves[0]
    if len(curves) > 1:
        n_lo, n_hi = picks[0], picks[1]
        w = 0.0 if n_hi == n_lo else (n - n_lo) / (n_hi - n_lo)
        out = curves[0] * (1 - w) + curves[1] * w
    # np.interp has no NaN propagation of its own — restore it explicitly.
    return np.where(np.isnan(zv), np.nan, out)
