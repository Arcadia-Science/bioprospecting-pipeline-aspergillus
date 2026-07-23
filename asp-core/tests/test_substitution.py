"""Tests for the shared residue-substitution distances."""

from __future__ import annotations

import asp_core as ac


def test_grantham_identity_symmetry_and_gaps():
    """Non-standard residues and gaps yield None; identity is 0; symmetric."""
    assert ac.grantham("A", "A") == 0.0
    assert ac.grantham("D", "K") == ac.grantham("K", "D")
    assert ac.grantham(None, "A") is None
    assert ac.grantham("X", "A") is None
    assert ac.grantham("-", "A") is None


def test_grantham_scaled_matches_published_cw_max():
    """C<->W is the maximal pair; scaled it reproduces Grantham (1974) D=215."""
    assert ac.grantham_scaled("A", "A") == 0.0
    assert abs(round(ac.grantham_scaled("C", "W")) - 215) <= 2
    assert ac.G_MAX == ac.grantham("C", "W")


def test_driver_distance_charge_flip_is_large_and_symmetric():
    """A charge flip (D<->K) exceeds a conservative swap (L<->I); symmetric."""
    assert ac.driver_distance("A", "A") == 0.0
    assert ac.driver_distance("D", "K") == ac.driver_distance("K", "D")
    assert ac.driver_distance("D", "K") > ac.driver_distance("L", "I")
    assert ac.driver_distance(None, "A") is None


def test_physchem_divergence_shape_and_bounds():
    assert ac.physchem_divergence("A", "A") == {"grantham": 0.0, "driver_divergence": 0.0}
    assert ac.physchem_divergence("-", "A") == {"grantham": None, "driver_divergence": None}
    div = ac.physchem_divergence("D", "K")
    assert set(div) == {"grantham", "driver_divergence"}
    assert 0.0 < div["grantham"] <= 215.0
    assert 0.0 < div["driver_divergence"] <= 100.0
