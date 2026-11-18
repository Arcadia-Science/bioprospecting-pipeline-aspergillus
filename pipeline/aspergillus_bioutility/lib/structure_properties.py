"""Structure-aware physicochemical features, computed in full-protein context.

The original physchem feature set (lib.domain_properties.compute_properties) is
computed from sequence alone via Biopython ProteinAnalysis — it averages over the
whole domain and is blind to WHERE residues sit. But the biology we keep chasing
(acidophile surface-charge adaptation, pH optima, electrostatic binding,
ion-pair thermostability) is a SURFACE / spatial property. We compute
surface-resolved and spatial features here with no new dependency
(Bio.PDB.SASA.ShrakeRupley ships with Biopython).

**Why full-protein context.** SASA is computed on the WHOLE-protein AlphaFold
model, then (for a per-domain call) restricted to the domain's residue range.
Running SASA on a domain sliced out in isolation would treat residues at the
inter-domain interface — buried in the intact protein — as solvent-exposed, which
would bias `surface_*` and miss cross-domain salt bridges. Passing the full model
+ `domain_range` fixes that at the source: a residue buried by neighbouring
domains correctly reads ~0 exposure. With `domain_range=None` the whole protein is
the unit (the `full`-mode whole-protein modality).

Features:
  surface_charge_at_pH7   net charge (Asp/Glu = -1, Lys/Arg = +1, His ~ +0.1 at
                          pH 7) over SURFACE residues of the unit — the Schwermann
                          acidostability axis the bulk average dilutes.
  surface_gravy           mean Kyte-Doolittle hydropathy over surface residues.
  frac_charged_surface    fraction of surface residues that are charged (D/E/K/R/H).
  n_salt_bridges_per100   D/E carboxylate <-> K/R/H side-chain N within
                          SALT_BRIDGE_CUTOFF Angstrom, per 100 unit residues, where
                          at least one partner is in the unit (so cross-domain
                          bridges are counted, not lost) — the ion-pair network
                          implicated in HAP thermostability.

A residue is "surface" when its relative SASA (residue SASA / max SASA for that
residue type, in full-protein context) exceeds SURFACE_REL_SASA. All functions are
pure and degrade gracefully: `compute_structure_properties` returns None if the PDB
is missing/unparseable or the requested range matches no residue, so the caller can
fill the columns with NaN.
"""

from __future__ import annotations
import logging
import warnings

logger = logging.getLogger(__name__)

# Kyte-Doolittle hydropathy.
_KD = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "Q": -3.5,
    "E": -3.5,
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

# Charge at pH 7 per residue type (His ~10% protonated at pH 7, pKa ~6).
_CHARGE_PH7 = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}
_CHARGED = frozenset("DEKRH")
_THREE_TO_ONE = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}

# Tien et al. 2013 theoretical maximum SASA (A^2) per residue, for relative SASA.
_MAX_SASA = {
    "A": 129.0,
    "R": 274.0,
    "N": 195.0,
    "D": 193.0,
    "C": 167.0,
    "E": 223.0,
    "Q": 225.0,
    "G": 104.0,
    "H": 224.0,
    "I": 197.0,
    "L": 201.0,
    "K": 236.0,
    "M": 224.0,
    "F": 240.0,
    "P": 159.0,
    "S": 155.0,
    "T": 172.0,
    "W": 285.0,
    "Y": 263.0,
    "V": 174.0,
}

_ACIDIC_ATOMS = {"OD1", "OD2", "OE1", "OE2"}  # Asp/Glu carboxylate oxygens
_BASIC_ATOMS = {"NZ", "NH1", "NH2", "NE", "ND1", "NE2"}  # Lys/Arg/His side-chain N


def _first_chain_residues(pdb_path: str):
    """Parse the PDB, run SASA, return (Bio.PDB structure, list of standard
    amino-acid residues from the first chain of the first model). Returns
    (None, []) on any parse failure."""
    try:
        from Bio.PDB import PDBParser
        from Bio.PDB.SASA import ShrakeRupley
    except ImportError:  # pragma: no cover - Biopython always present in env
        return None, []
    parser = PDBParser(QUIET=True)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            structure = parser.get_structure("dom", pdb_path)
    except Exception as exc:  # noqa: BLE001 - malformed/missing PDB
        logger.warning("structure_properties: could not parse %s: %s", pdb_path, exc)
        return None, []
    try:
        ShrakeRupley().compute(structure, level="R")
    except Exception as exc:  # noqa: BLE001
        logger.warning("structure_properties: SASA failed for %s: %s", pdb_path, exc)
        return None, []
    residues = []
    for model in structure:
        for chain in model:
            for res in chain:
                if res.resname in _THREE_TO_ONE:
                    residues.append(res)
            break  # first chain only — sliced domain is a single chain
        break
    return structure, residues


def compute_structure_properties(
    pdb_path: str,
    *,
    surface_rel_sasa: float,
    salt_bridge_cutoff: float,
    domain_range: tuple[int, int] | None = None,
) -> dict | None:
    """Surface-resolved + spatial features computed in full-protein context.

    `pdb_path` is the WHOLE-protein model. SASA is computed over the whole
    structure; the surface features are then restricted to the unit of interest:
    the residues with chain number in `domain_range` (inclusive) for a per-domain
    call, or all residues when `domain_range is None` (whole protein). A residue
    is "surface" when its relative SASA exceeds `surface_rel_sasa`; salt bridges
    are counted between atoms within `salt_bridge_cutoff` angstrom. Returns a
    dict with the STRUCTURE_PROPERTIES keys, or None if the structure can't be
    parsed, has no usable residues, or `domain_range` matches none (caller fills
    NaN)."""
    _structure, residues = _first_chain_residues(pdb_path)  # SASA over whole structure
    if not residues:
        return None

    if domain_range is None:
        unit = residues
    else:
        lo, hi = domain_range
        unit = [r for r in residues if lo <= r.id[1] <= hi]
        if not unit:
            return None  # numbering mismatch / model doesn't cover the domain

    surface_aa: list[str] = []
    for res in unit:
        aa = _THREE_TO_ONE[res.resname]
        sasa = getattr(res, "sasa", None)
        if sasa is None:
            continue
        rel = sasa / _MAX_SASA[aa]  # exposure in FULL-protein context
        if rel >= surface_rel_sasa:
            surface_aa.append(aa)

    if not surface_aa:
        # Fully buried unit (e.g. a domain packed entirely against others) —
        # report neutral values rather than None so the member still gets scored.
        surface_charge = 0.0
        surface_gravy = 0.0
        frac_charged = 0.0
    else:
        surface_charge = sum(_CHARGE_PH7.get(aa, 0.0) for aa in surface_aa)
        surface_gravy = sum(_KD[aa] for aa in surface_aa) / len(surface_aa)
        frac_charged = sum(aa in _CHARGED for aa in surface_aa) / len(surface_aa)

    n_salt = _count_salt_bridges(residues, unit, salt_bridge_cutoff)
    per100 = n_salt / len(unit) * 100.0

    return {
        "surface_charge_at_pH7": float(surface_charge),
        "surface_gravy": float(surface_gravy),
        "frac_charged_surface": float(frac_charged),
        "n_salt_bridges_per100": float(per100),
    }


def _count_salt_bridges(residues, unit, salt_bridge_cutoff: float) -> int:
    """Count acidic-carboxylate <-> basic-nitrogen pairs within
    `salt_bridge_cutoff` where **at least one partner is in `unit`** (so a domain's
    cross-domain ion pairs are counted, not lost when the rest of the protein is
    present). Candidate atoms are drawn from ALL `residues`; `unit` is the subset
    of interest (a domain, or the whole protein). One bridge per (acidic, basic)
    residue pair (counted once even if multiple atom pairs qualify)."""
    return len(_salt_bridge_pairs(residues, salt_bridge_cutoff, unit=unit))


def _salt_bridge_pairs(residues, salt_bridge_cutoff: float, *, unit=None):
    """Residue-index pairs; optional unit keeps the existing cross-boundary rule."""
    unit_ids = {id(r) for r in (residues if unit is None else unit)}
    acidic, basic = [], []
    for index, res in enumerate(residues):
        aa = _THREE_TO_ONE[res.resname]
        in_unit = id(res) in unit_ids
        if aa in ("D", "E"):
            atoms = [a for a in res if a.name in _ACIDIC_ATOMS]
            if atoms:
                acidic.append((index, atoms, in_unit))
        elif aa in ("K", "R", "H"):
            atoms = [a for a in res if a.name in _BASIC_ATOMS]
            if atoms:
                basic.append((index, atoms, in_unit))
    cutoff_sq = salt_bridge_cutoff**2
    pairs = []
    for ai, a_atoms, a_in in acidic:
        for bi, b_atoms, b_in in basic:
            if not (a_in or b_in):
                continue  # bridge entirely outside the unit — not attributed here
            if _any_pair_within(a_atoms, b_atoms, cutoff_sq):
                pairs.append((ai, bi))
    return pairs


def _any_pair_within(atoms_a, atoms_b, cutoff_sq: float) -> bool:
    for a in atoms_a:
        ax, ay, az = a.coord
        for b in atoms_b:
            bx, by, bz = b.coord
            d2 = (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2
            if d2 <= cutoff_sq:
                return True
    return False
