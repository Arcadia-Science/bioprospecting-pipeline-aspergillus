"""Unit tests for the pure conservation / divergent-column building blocks that
feed the divergent CSV, including the persisted physchem-divergence columns."""

from __future__ import annotations

import asp_core as ac
from aspergillus_bioutility.lib import domain_scoping as ds


def test_conservation_profile_basic():
    profile = ds._conservation_profile(["DDDD", "DDDD", "DDKD"])
    assert profile[0]["consensus"] == "D" and profile[0]["conservation"] == 1.0
    col2 = profile[2]
    assert col2["consensus"] == "D"
    assert col2["conservation"] == 2 / 3


def test_divergent_positions_feed_persisted_physchem_columns():
    """A charge-flip at a background-conserved column is a divergent hit whose
    consensus_aa/target_aa drive the persisted grantham/driver_divergence."""
    alignment = {"m1": "DDDD", "m2": "DDDD", "m3": "DDDD", "tgt": "DDKD"}
    hits = ds._divergent_for_target(alignment, "tgt", 0.9)
    assert hits, "expected a divergent-conserved position"
    hit = next(h for h in hits if h["target_aa"] == "K")
    assert hit["consensus_aa"] == "D"

    phys = ac.physchem_divergence(hit["consensus_aa"], hit["target_aa"])
    assert phys["grantham"] is not None and phys["grantham"] > 0
    assert phys["driver_divergence"] is not None and phys["driver_divergence"] > 0
