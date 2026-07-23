"""asp-core: dependency-free shared vocabulary + data contract.

Imported by the pipeline package, the MCP server, and the brief/figure scripts
so the modality order, glyph codec, signature classes, feature registry, and
driver thresholds have a single definition instead of drifting copies.
"""

from __future__ import annotations

from asp_core.features import (
    PHYS_DRIVER_FEATURES,
    PHYS_FEATURE_KEYS,
    PHYS_FEATURE_LABELS,
)
from asp_core.modality import (
    CLEAN_GLYPH,
    GLYPH_LEGEND,
    MODALITY_ORDER,
    OUTLIER_GLYPH,
    SIGNATURE_NOTES,
    UNSCORED_GLYPH,
    build_sibling_context,
    classify_signature,
    domain_sort_key,
    encode_protein_signature,
    parse_protein_signature,
)
from asp_core.thresholds import (
    ATTR_SHARE_VMAX,
    DRIVER_ATTR_SHARE_THRESHOLD,
    DRIVER_TOP_N,
    DRIVER_Z_THRESHOLD,
    Z_VMAX,
)

__all__ = [
    "ATTR_SHARE_VMAX",
    "CLEAN_GLYPH",
    "DRIVER_ATTR_SHARE_THRESHOLD",
    "DRIVER_TOP_N",
    "DRIVER_Z_THRESHOLD",
    "GLYPH_LEGEND",
    "MODALITY_ORDER",
    "OUTLIER_GLYPH",
    "PHYS_DRIVER_FEATURES",
    "PHYS_FEATURE_KEYS",
    "PHYS_FEATURE_LABELS",
    "SIGNATURE_NOTES",
    "UNSCORED_GLYPH",
    "Z_VMAX",
    "build_sibling_context",
    "classify_signature",
    "domain_sort_key",
    "encode_protein_signature",
    "parse_protein_signature",
]
