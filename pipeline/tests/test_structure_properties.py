"""Tests for lib.structure_properties (surface-resolved / spatial features).

Built on a tiny synthetic PDB rather than a real AlphaFold model so the test is
hermetic and fast. The synthetic structure has three charged residues, two of
which (Asp1 carboxylate, Lys2 amine) sit within the salt-bridge cutoff.
"""

from __future__ import annotations

import pytest
from aspergillus_bioutility.lib import structure_properties as sp

SURFACE_REL_SASA = 0.25
SALT_BRIDGE_CUTOFF = 4.0


def _atom(serial: int, name: str, resname: str, resseq: int, xyz, elem: str) -> str:
    x, y, z = xyz
    return (
        f"ATOM  {serial:>5} {name:<4} {resname:>3} A{resseq:>4}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00          {elem:>2}"
    )


def _synthetic_pdb() -> str:
    rows = [
        # Asp1 carboxylate (OD1/OD2) near Lys2 NZ → one salt bridge
        ("N", "ASP", 1, (0, 0, 0), "N"),
        ("CA", "ASP", 1, (1.5, 0, 0), "C"),
        ("CB", "ASP", 1, (2.5, 1, 0), "C"),
        ("CG", "ASP", 1, (3.5, 1.5, 0), "C"),
        ("OD1", "ASP", 1, (4.0, 2.0, 0), "O"),
        ("OD2", "ASP", 1, (4.2, 0.8, 0), "O"),
        ("N", "LYS", 2, (0, 5, 0), "N"),
        ("CA", "LYS", 2, (1.5, 5, 0), "C"),
        ("CB", "LYS", 2, (2.5, 4, 0), "C"),
        ("CG", "LYS", 2, (3.0, 3.5, 0), "C"),
        ("CD", "LYS", 2, (4.0, 3.0, 0), "C"),
        ("CE", "LYS", 2, (5.0, 2.8, 0), "C"),
        ("NZ", "LYS", 2, (5.0, 3.5, 1.5), "N"),
        # Glu3 far away (no bridge), still surface-exposed
        ("N", "GLU", 3, (20, 20, 20), "N"),
        ("CA", "GLU", 3, (21.5, 20, 20), "C"),
        ("CB", "GLU", 3, (22.5, 21, 20), "C"),
        ("CG", "GLU", 3, (23.5, 21.5, 20), "C"),
        ("CD", "GLU", 3, (24.5, 22, 20), "C"),
        ("OE1", "GLU", 3, (25, 22.5, 20), "O"),
        ("OE2", "GLU", 3, (25, 21.5, 20), "O"),
    ]
    lines = [_atom(i + 1, nm, rn, rs, xyz, el) for i, (nm, rn, rs, xyz, el) in enumerate(rows)]
    lines.append("END")
    return "\n".join(lines) + "\n"


@pytest.fixture
def synthetic_pdb(tmp_path):
    p = tmp_path / "synth.pdb"
    p.write_text(_synthetic_pdb())
    return str(p)


def test_compute_structure_properties_values(synthetic_pdb):
    props = sp.compute_structure_properties(
        synthetic_pdb,
        surface_rel_sasa=SURFACE_REL_SASA,
        salt_bridge_cutoff=SALT_BRIDGE_CUTOFF,
    )
    assert props is not None
    # All three residues are charged and (in this tiny model) surface-exposed.
    assert props["frac_charged_surface"] == pytest.approx(1.0)
    # net surface charge: Asp(-1) + Lys(+1) + Glu(-1) = -1
    assert props["surface_charge_at_pH7"] == pytest.approx(-1.0, abs=0.2)
    # exactly one Asp–Lys salt bridge across 3 residues
    assert props["n_salt_bridges_per100"] == pytest.approx(100 / 3, abs=1e-6)
    assert set(props) == {
        "surface_charge_at_pH7",
        "surface_gravy",
        "frac_charged_surface",
        "n_salt_bridges_per100",
    }


def test_compute_structure_properties_missing_file_returns_none():
    assert (
        sp.compute_structure_properties(
            "/no/such/file.pdb",
            surface_rel_sasa=SURFACE_REL_SASA,
            salt_bridge_cutoff=SALT_BRIDGE_CUTOFF,
        )
        is None
    )


def test_compute_structure_properties_garbage_returns_none(tmp_path):
    bad = tmp_path / "bad.pdb"
    bad.write_text("this is not a pdb\n")
    assert (
        sp.compute_structure_properties(
            str(bad),
            surface_rel_sasa=SURFACE_REL_SASA,
            salt_bridge_cutoff=SALT_BRIDGE_CUTOFF,
        )
        is None
    )


def test_salt_bridge_cutoff_respected(synthetic_pdb):
    # With a 0 Å cutoff, no pair can qualify.
    props = sp.compute_structure_properties(
        synthetic_pdb,
        surface_rel_sasa=SURFACE_REL_SASA,
        salt_bridge_cutoff=0.0,
    )
    assert props["n_salt_bridges_per100"] == pytest.approx(0.0)


def test_domain_range_restricts_surface_to_unit(synthetic_pdb):
    # Restrict to residues 1-2 (Asp1 + Lys2); Glu3 (far away) is excluded.
    props = sp.compute_structure_properties(
        synthetic_pdb,
        surface_rel_sasa=SURFACE_REL_SASA,
        salt_bridge_cutoff=SALT_BRIDGE_CUTOFF,
        domain_range=(1, 2),
    )
    assert props is not None
    # surface charge over {Asp(-1), Lys(+1)} = 0; both charged
    assert props["surface_charge_at_pH7"] == pytest.approx(0.0, abs=0.2)
    assert props["frac_charged_surface"] == pytest.approx(1.0)
    # one Asp1–Lys2 bridge over 2 unit residues
    assert props["n_salt_bridges_per100"] == pytest.approx(100 / 2, abs=1e-6)


def test_cross_unit_salt_bridge_is_counted(synthetic_pdb):
    # Unit = Asp1 only; the Asp1–Lys2 bridge crosses the unit boundary (Lys2
    # outside) but must still count because Asp1 is in the unit.
    props = sp.compute_structure_properties(
        synthetic_pdb,
        surface_rel_sasa=SURFACE_REL_SASA,
        salt_bridge_cutoff=SALT_BRIDGE_CUTOFF,
        domain_range=(1, 1),
    )
    assert props is not None
    assert props["surface_charge_at_pH7"] == pytest.approx(-1.0, abs=0.2)
    assert props["n_salt_bridges_per100"] == pytest.approx(100.0, abs=1e-6)  # 1 bridge / 1 residue


def test_domain_range_no_match_returns_none(synthetic_pdb):
    assert (
        sp.compute_structure_properties(
            synthetic_pdb,
            surface_rel_sasa=SURFACE_REL_SASA,
            salt_bridge_cutoff=SALT_BRIDGE_CUTOFF,
            domain_range=(900, 999),
        )
        is None
    )


def test_explorer_model_context_reuse_matches_pipeline_domains(
    synthetic_pdb, tmp_path, monkeypatch
):
    import sys
    from pathlib import Path

    sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
    from validation_og_explorer import data

    expected = {
        span: sp.compute_structure_properties(
            synthetic_pdb, surface_rel_sasa=0.25, salt_bridge_cutoff=4.0, domain_range=span
        )
        for span in [(1, 1), (2, 3)]
    }
    calls = []
    parse = sp._first_chain_residues

    def counted(path):
        calls.append(path)
        return parse(path)

    monkeypatch.setattr(sp, "_first_chain_residues", counted)
    for start, end in expected:
        actual = data.structure_values(
            synthetic_pdb,
            "DKE",
            start,
            end,
            0.25,
            4.0,
            cache=tmp_path,
            context_key=[data.digest(synthetic_pdb), "DKE", 4.0],
        )
        for key, value in expected[start, end].items():
            assert actual["domain"][key] == pytest.approx(value)
    assert len(calls) == 1  # one SASA/contact calculation, including cross-domain bridges
