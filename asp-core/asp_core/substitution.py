"""Physicochemical distance between two residues (a consensus→target swap).

Two complementary metrics, so a consumer can rank/colour a substitution by HOW
different the swap is, not just that it differs:

  * grantham          — Grantham (1974): side-chain composition, polarity,
                        volume. `grantham()` is the raw distance;
                        `grantham_scaled()` is the conventional 0..~215 scale.
                        Standard, but barely registers a change in formal charge.
  * driver_divergence — 0..100, Euclidean over standardized charge, hydropathy,
                        aromaticity, volume — charge-sensitive, aligned to the
                        physchem axis's own feature families.

Stdlib-only (only `statistics`), so the pipeline writer, the MCP, and the figure
renderer all share one definition. Reference tables sourced verbatim from the
original `mcp/server.py` implementation.
"""

from __future__ import annotations
import statistics

GRANTHAM_PROPS: dict[str, tuple[float, float, float]] = {
    "S": (1.42, 9.2, 32.0),
    "R": (0.65, 10.5, 124.0),
    "L": (0.0, 4.9, 111.0),
    "P": (0.39, 8.0, 32.5),
    "T": (0.71, 8.6, 61.0),
    "A": (0.0, 8.1, 31.0),
    "V": (0.0, 5.9, 84.0),
    "G": (0.74, 9.0, 3.0),
    "I": (0.0, 5.2, 111.0),
    "F": (0.0, 5.2, 132.0),
    "Y": (0.20, 6.2, 136.0),
    "C": (2.75, 5.5, 55.0),
    "H": (0.58, 10.4, 96.0),
    "Q": (0.89, 10.5, 85.0),
    "N": (1.33, 11.6, 56.0),
    "K": (0.33, 11.3, 119.0),
    "D": (1.38, 13.0, 54.0),
    "E": (0.92, 12.3, 83.0),
    "M": (0.0, 5.7, 105.0),
    "W": (0.13, 5.4, 170.0),
}

G_ALPHA, G_BETA, G_GAMMA, G_SCALE = 1.833, 0.1018, 0.000399, 50.723

KD_HYDRO: dict[str, float] = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "E": -3.5,
    "Q": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}

CHG: dict[str, float] = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}
AROM: set[str] = set("FWY")


def grantham(a: str | None, b: str | None) -> float | None:
    """Raw (unscaled) Grantham distance; None if either residue is non-standard."""
    pa, pb = GRANTHAM_PROPS.get(a or ""), GRANTHAM_PROPS.get(b or "")
    if pa is None or pb is None:
        return None
    dc, dp, dv = pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]
    return (G_ALPHA * dc * dc + G_BETA * dp * dp + G_GAMMA * dv * dv) ** 0.5


def grantham_scaled(a: str | None, b: str | None) -> float | None:
    """Grantham distance on the conventional 0..~215 scale (raw × G_SCALE)."""
    raw = grantham(a, b)
    return None if raw is None else raw * G_SCALE


def _driver_vectors() -> dict[str, list[float]]:
    aas = list(GRANTHAM_PROPS)
    cols = {
        "charge": [CHG.get(a, 0.0) for a in aas],
        "hydropathy": [KD_HYDRO[a] for a in aas],
        "aromaticity": [1.0 if a in AROM else 0.0 for a in aas],
        "volume": [GRANTHAM_PROPS[a][2] for a in aas],
    }
    z = {
        name: [(v - statistics.fmean(vals)) / (statistics.pstdev(vals) or 1.0) for v in vals]
        for name, vals in cols.items()
    }
    return {a: [z[name][i] for name in cols] for i, a in enumerate(aas)}


DRIVER_VECTORS: dict[str, list[float]] = _driver_vectors()


def driver_distance(a: str | None, b: str | None) -> float | None:
    """Raw Euclidean distance over the standardized (charge, hydropathy,
    aromaticity, volume) vectors; None if either residue is non-standard."""
    va, vb = DRIVER_VECTORS.get(a or ""), DRIVER_VECTORS.get(b or "")
    if va is None or vb is None:
        return None
    return sum((x - y) ** 2 for x, y in zip(va, vb, strict=False)) ** 0.5


G_MAX: float = max(grantham(a, b) for a in GRANTHAM_PROPS for b in GRANTHAM_PROPS)
DRIVER_MAX: float = max(driver_distance(a, b) for a in DRIVER_VECTORS for b in DRIVER_VECTORS)


def physchem_divergence(cons: str | None, tgt: str | None) -> dict[str, float | None]:
    """`grantham` (0..~215 scaled) and `driver_divergence` (0..100) for a
    consensus→target swap. Both None for a gap/indel or non-standard residue.

    This is the form persisted into the divergent CSV by the pipeline and read
    back by the MCP, so the two never recompute it differently.
    """
    g = grantham_scaled(cons, tgt)
    d = driver_distance(cons, tgt)
    return {
        "grantham": None if g is None else round(g, 1),
        "driver_divergence": None if d is None else round(d / DRIVER_MAX * 100, 1),
    }
