"""Canonical property definitions for validation and candidate reports. Stdlib only."""

PROPERTY_SCHEMA_VERSION = 1

FEATURE_SPECS = [
    (
        "gravy_kyte_doolittle",
        "Sequence hydrophobicity",
        "KD mean",
        "hydrophobicity",
        (
            "Residue-wise Kyte–Doolittle mean (GRAVY); higher is more hydrophobic. Not a direct "
            "solubility measurement."
        ),
    ),
    (
        "surface_gravy",
        "Surface hydrophobicity",
        "KD mean",
        "hydrophobicity",
        (
            "Mean over exposed residues in the intact monomer model; exposure uses relative "
            "SASA ≥0.25."
        ),
    ),
    (
        "confident_surface_gravy",
        "Surface hydrophobicity · confident",
        "KD mean",
        "hydrophobicity",
        (
            "Same exposed surface, restricted to residues with pLDDT ≥70. This changes the "
            "averaging set, not model geometry."
        ),
    ),
    (
        "isoelectric_point",
        "Isoelectric point (pI)",
        "pH",
        "charge",
        (
            "Predicted pH of zero net charge. Isoelectric focusing can test this prediction; "
            "domain values treat the domain as a free peptide."
        ),
    ),
    (
        "charge_at_pH_7",
        "Net charge at pH 7",
        "e",
        "charge",
        (
            "Sequence-based titration model including free termini. This is total charge, so "
            "length matters."
        ),
    ),
    (
        "acid_charge_shift",
        "Acid charge shift",
        "e",
        "charge",
        (
            "Predicted charge at pH 3 minus charge at pH 7. Not a prediction of acid stability "
            "or pH optimum."
        ),
    ),
    (
        "surface_charge_at_pH7",
        "Surface charge at pH 7",
        "e",
        "charge",
        (
            "Sum over exposed D/E (−1), K/R (+1), H (+0.1). Approximate side-chain charge; "
            "differs from the sequence titration model."
        ),
    ),
    (
        "frac_charged_surface",
        "Charged surface fraction",
        "fraction",
        "charge",
        (
            "Fraction of exposed residues that are D/E/K/R/H. Does not distinguish positive and "
            "negative charge."
        ),
    ),
    (
        "confident_surface_charge_at_pH7",
        "Surface charge · confident",
        "e",
        "charge",
        (
            "Surface side-chain charge sum restricted to exposed residues with pLDDT ≥70; "
            "residue count can change."
        ),
    ),
    (
        "confident_frac_charged_surface",
        "Charged surface fraction · confident",
        "fraction",
        "charge",
        "Charged fraction among exposed residues with pLDDT ≥70.",
    ),
    (
        "n_salt_bridges_per100",
        "Salt-bridge density",
        "pairs / 100 aa",
        "salt bridges",
        (
            "D/E–K/R/H residue pairs with eligible side-chain atoms within 4 Å. Domain counts "
            "include contacts with the rest of the protein. Geometry is model dependent."
        ),
    ),
    (
        "instability_index",
        "Instability index",
        "index",
        "stability",
        (
            "Sequence dipeptide heuristic. Not a melting-temperature prediction; thermal "
            "unfolding would test a related hypothesis, not this number directly."
        ),
    ),
    (
        "flexibility_mean",
        "Mean flexibility",
        "index",
        "flexibility",
        (
            "Mean Vihinen sequence score; a heuristic, not measured molecular motion. Small raw "
            "differences can have large z-scores."
        ),
    ),
    (
        "aromaticity",
        "Aromatic fraction",
        "fraction",
        "aromatics",
        (
            "Fraction F/W/Y. Composition does not directly measure fluorescence or hydrophobic "
            "surface exposure."
        ),
    ),
    (
        "molar_ext_coeff_reduced",
        "Extinction coefficient · reduced",
        "M⁻¹ cm⁻¹",
        "aromatics",
        (
            "Predicted ε280 with reduced cysteine. Experimental validation needs an independent "
            "concentration measurement to avoid circularity."
        ),
    ),
    (
        "cys_fraction",
        "Cysteine fraction",
        "fraction",
        "cysteine",
        (
            "Cysteine composition; not a disulfide count. Disulfide hypotheses depend on redox "
            "and expression context."
        ),
    ),
    (
        "glyc_sequon_density",
        "N-glycosylation motif density",
        "motifs / 100 aa",
        "glycosylation",
        (
            "N-X-S/T motifs, X ≠ P; overlapping matches allowed. Motifs are not evidence of "
            "glycosylation, which depends on expression and trafficking."
        ),
    ),
    (
        "helix_fraction",
        "Helix propensity fraction",
        "fraction",
        "secondary propensity",
        (
            "Biopython sequence composition propensity; not the helix fraction observed in the "
            "structure."
        ),
    ),
    (
        "sheet_fraction",
        "Sheet propensity fraction",
        "fraction",
        "secondary propensity",
        (
            "Biopython sequence composition propensity; not the sheet fraction observed in the "
            "structure."
        ),
    ),
    (
        "molecular_weight",
        "Molecular weight",
        "Da",
        "size",
        (
            "Unmodified sequence molecular weight. Actual construct, tags, processing and "
            "modifications may change it."
        ),
    ),
    (
        "length",
        "Length",
        "aa",
        "size",
        "Number of residues in the encoded full sequence or focal domain.",
    ),
]
FEATURES = [
    dict(zip(("key", "label", "unit", "group", "description"), x, strict=False))
    for x in FEATURE_SPECS
]
KEYS = [f["key"] for f in FEATURES]
HYDRO = KEYS[:3]


def feature_definitions(*, surface_rel_sasa=None, salt_bridge_cutoff=None) -> list[dict]:
    """Fresh display definitions using known run cutoffs, or explicitly unspecified ones."""
    surface = (
        f"relative SASA ≥{surface_rel_sasa}"
        if surface_rel_sasa is not None
        else "the run's configured relative SASA threshold"
    )
    contact = (
        f"within {salt_bridge_cutoff:g} Å"
        if salt_bridge_cutoff is not None
        else "within the run's configured contact cutoff"
    )
    return [
        {
            **feature,
            "description": feature["description"]
            .replace("relative SASA ≥0.25", surface)
            .replace("within 4 Å", contact),
        }
        for feature in FEATURES
    ]
