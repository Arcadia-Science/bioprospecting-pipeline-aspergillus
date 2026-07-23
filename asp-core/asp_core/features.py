"""The physicochemical driver-feature registry, in canonical emission order.

One definition of the features surfaced as `{feature}_z` / `{feature}_attr` /
`{feature}_attr_share` columns and rendered in the gallery, MCP, and briefs.
Each entry is `(key, short_label, label)` — `short_label` is the compact
glyph/tooltip abbreviation, `label` the human-readable name. Order is fixed so
position-indexed consumers (the gallery's split-square panel) stay aligned.
"""

from __future__ import annotations

PHYS_DRIVER_FEATURES: tuple[tuple[str, str, str], ...] = (
    ("charge_at_pH_7", "chg", "charge at pH 7"),
    ("isoelectric_point", "pI", "isoelectric point"),
    ("gravy_kyte_doolittle", "GRAVY", "GRAVY hydropathy"),
    ("aromaticity", "aro", "aromaticity"),
    ("flexibility_mean", "flex", "flexibility (Vihinen)"),
    ("instability_index", "instab", "instability index"),
    ("molar_ext_coeff_reduced", "ε280", "extinction coefficient (reduced)"),
    ("acid_charge_shift", "acidΔ", "acid charge shift (charge pH3 − pH7)"),
    ("cys_fraction", "cys", "cysteine fraction (disulfide proxy)"),
    ("glyc_sequon_density", "glyc", "N-glycosylation sequon density"),
    ("surface_charge_at_pH7", "sChg", "surface charge at pH 7 (SASA-exposed)"),
    ("surface_gravy", "sGRV", "surface hydropathy (SASA-exposed)"),
    ("frac_charged_surface", "sChgF", "charged fraction of surface residues"),
    ("n_salt_bridges_per100", "salt", "salt bridges per 100 residues"),
)

PHYS_FEATURE_KEYS: tuple[str, ...] = tuple(k for k, _short, _label in PHYS_DRIVER_FEATURES)

PHYS_FEATURE_LABELS: tuple[tuple[str, str], ...] = tuple(
    (k, label) for k, _short, label in PHYS_DRIVER_FEATURES
)
