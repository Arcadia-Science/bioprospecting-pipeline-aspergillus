"""Shared helpers + constants for the three peripherality modalities
(physchem, patristic, structural).

Single source of truth for:
  * `_mad_z`                              — robust z-score (Iglewicz-Hoaglin)
  * `DEFAULT_PERIPHERALITY_Z_THRESHOLD`   — outlier cutoff |z| ≥ T (one-sided)

Each modality re-exports its own named threshold (e.g.
`DEFAULT_PATRISTIC_Z_THRESHOLD`) as an alias to the canonical value, so
callers can use modality-specific names without introducing drift.
"""

from __future__ import annotations

import numpy as np

#: Per-modality outlier threshold. One-sided: `z >= DEFAULT_PERIPHERALITY_Z_THRESHOLD`
#: flags a protein as peripheral. Used by patristic + structural per-OG flags,
#: by triage's `is_*_outlier` synthesis, AND by the figures notebook for
#: tip-ring / red-label highlighting — single value, no drift.
#:
#: A descriptive cutoff on estimated family MAD scores. Their finite-sample
#: tails are uncalibrated; this cutoff does not establish a false-positive rate.
DEFAULT_PERIPHERALITY_Z_THRESHOLD: float = 3.5


def _mad_z(values) -> np.ndarray:
    """Iglewicz-Hoaglin modified z: `0.6745 · (x − median(x)) / MAD(x)`.

    Returns a numpy array of z-scores on the same scale as a standard z under
    Gaussian assumptions.

    Fallback chain:
      * MAD > 0  → standard modified-z. Robust to outliers.
      * MAD = 0  (>50% of values tied at the median) → fall back to
        `(x − median) / SD`. Under Gaussian-ish data this matches the primary
        scale (ratio ≈ 1.0; the 0.6745/MAD and 1/SD conversions cancel).
        BUT in the degenerate MAD=0 case the data is by definition non-Gaussian,
        and SD is inflated by the outlier itself — so z geometrically caps at
        roughly √(N-1) (e.g. ~3.0 for N=10). With the 3.5 outlier threshold,
        a single extreme outlier in a tightly-tied bulk can be under-flagged
        in small samples. This is fundamental to the geometry, not fixable
        without changing the threshold framework.
      * SD = 0   (all values identical) → returns zeros. No outliers possible.
    """
    v = np.asarray(values, dtype=float)
    med = float(np.median(v))
    mad = float(np.median(np.abs(v - med)))
    if mad > 0:
        return 0.6745 * (v - med) / mad
    sd = float(v.std(ddof=0))
    if sd > 0:
        return (v - med) / sd
    return np.zeros_like(v)
