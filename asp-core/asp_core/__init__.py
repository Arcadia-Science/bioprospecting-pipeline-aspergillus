"""asp-core: dependency-free shared vocabulary + data contract.

Imported by the pipeline package, the MCP server, and the brief/figure scripts
so the modality order, glyph codec, signature classes, feature registry, and
driver thresholds have a single definition instead of drifting copies.
"""

from __future__ import annotations

from asp_core.colors import (
    ATTR_GREY_RGB,
    Z_NEG_HEX,
    Z_NEG_RGB,
    Z_POS_HEX,
    Z_POS_RGB,
    attr_fill_rgba,
    z_fill_rgba,
)
from asp_core.features import (
    PHYS_DRIVER_FEATURES,
    PHYS_FEATURE_KEYS,
    PHYS_FEATURE_LABELS,
)
from asp_core.modality import (
    CLEAN_GLYPH,
    GLYPH_LEGEND,
    MODALITY_ORDER,
    MODALITY_WORDS,
    OUTLIER_GLYPH,
    SIGNATURE_NOTES,
    UNSCORED_GLYPH,
    build_sibling_context,
    classify_signature,
    domain_sort_key,
    encode_protein_signature,
    parse_protein_signature,
    signature_label,
)
from asp_core.substitution import (
    DRIVER_MAX,
    G_MAX,
    driver_distance,
    grantham,
    grantham_scaled,
    physchem_divergence,
)
from asp_core.thresholds import (
    ATTR_SHARE_VMAX,
    DRIVER_ATTR_SHARE_THRESHOLD,
    DRIVER_TOP_N,
    DRIVER_Z_THRESHOLD,
    Z_VMAX,
)

__all__ = [
    "ATTR_GREY_RGB",
    "ATTR_SHARE_VMAX",
    "CLEAN_GLYPH",
    "DRIVER_ATTR_SHARE_THRESHOLD",
    "DRIVER_MAX",
    "DRIVER_TOP_N",
    "DRIVER_Z_THRESHOLD",
    "G_MAX",
    "GLYPH_LEGEND",
    "MODALITY_ORDER",
    "MODALITY_WORDS",
    "OUTLIER_GLYPH",
    "PHYS_DRIVER_FEATURES",
    "PHYS_FEATURE_KEYS",
    "PHYS_FEATURE_LABELS",
    "SIGNATURE_NOTES",
    "UNSCORED_GLYPH",
    "Z_NEG_HEX",
    "Z_NEG_RGB",
    "Z_POS_HEX",
    "Z_POS_RGB",
    "Z_VMAX",
    "attr_fill_rgba",
    "build_sibling_context",
    "classify_signature",
    "domain_sort_key",
    "driver_distance",
    "encode_protein_signature",
    "grantham",
    "grantham_scaled",
    "parse_protein_signature",
    "physchem_divergence",
    "signature_label",
    "z_fill_rgba",
]
