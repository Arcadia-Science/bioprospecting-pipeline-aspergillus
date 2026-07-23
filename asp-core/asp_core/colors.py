"""The driver-cell colour contract, shared by the gallery JS and the brief.

The z (marginal) triangle is tab10 red for higher-than-bulk, blue for lower,
with opacity ramping with |z|; the attribution triangle is a greyscale whose
darkness ramps with the feature's share. Both the embedded gallery JavaScript
(which receives these serialized) and the Python brief renderer derive from
these constants so a colour tweak lands in one place.
"""

from __future__ import annotations

from asp_core.thresholds import ATTR_SHARE_VMAX, Z_VMAX

Z_POS_RGB: tuple[int, int, int] = (214, 39, 40)
Z_NEG_RGB: tuple[int, int, int] = (31, 119, 180)
ATTR_GREY_RGB: tuple[int, int, int] = (70, 70, 70)

Z_POS_HEX = "#d62728"
Z_NEG_HEX = "#1f77b4"

Z_ALPHA_MIN, Z_ALPHA_SPAN = 0.15, 0.85
ATTR_ALPHA_MIN, ATTR_ALPHA_SPAN = 0.12, 0.88


def z_fill_rgba(z: float, vmax: float = Z_VMAX) -> str:
    """`rgba(...)` for the marginal-z triangle: red if z>=0 else blue, opacity
    ramping with |z| (saturating at `vmax`)."""
    r, g, b = Z_POS_RGB if z >= 0 else Z_NEG_RGB
    a = Z_ALPHA_MIN + Z_ALPHA_SPAN * min(1.0, abs(z) / vmax)
    return f"rgba({r},{g},{b},{a:.2f})"


def attr_fill_rgba(share: float, vmax: float = ATTR_SHARE_VMAX) -> str:
    """`rgba(...)` for the attribution triangle: greyscale darkening with the
    feature's share (saturating at `vmax`)."""
    r, g, b = ATTR_GREY_RGB
    a = ATTR_ALPHA_MIN + ATTR_ALPHA_SPAN * min(1.0, share / vmax)
    return f"rgba({r},{g},{b},{a:.2f})"
