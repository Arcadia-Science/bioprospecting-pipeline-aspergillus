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


#: Each driver feature -> the coarse property class a paper would discuss it as.
#: A partition OF the registry above, so it lives beside it: the literature pass
#: turns a moved driver into a searchable term ("charge", "aromatic content"), and
#: the residue ranking asks which substitutions could explain that class. Keeping it
#: here means adding a feature above and forgetting its class is caught by
#: `test_property_class_covers_every_feature` rather than silently degrading a
#: search to "other".
PROPERTY_CLASS: dict[str, str] = {
    "charge_at_pH_7": "charge",
    "isoelectric_point": "charge",
    "surface_charge_at_pH7": "charge",
    "frac_charged_surface": "charge",
    "acid_charge_shift": "charge",
    "n_salt_bridges_per100": "charge",
    "gravy_kyte_doolittle": "hydrophobicity",
    "surface_gravy": "hydrophobicity",
    "aromaticity": "aromatic content",
    "molar_ext_coeff_reduced": "aromatic content",
    "flexibility_mean": "flexibility",
    "instability_index": "stability",
    "cys_fraction": "disulfides",
    "glyc_sequon_density": "glycosylation",
}

#: The class vocabulary itself, derived so it cannot drift from the mapping.
PROPERTY_CLASSES: tuple[str, ...] = tuple(sorted(set(PROPERTY_CLASS.values())))


def property_class(feature: str) -> str:
    """Coarse class for one driver feature; 'other' for anything unregistered."""
    return PROPERTY_CLASS.get(feature, "other")
