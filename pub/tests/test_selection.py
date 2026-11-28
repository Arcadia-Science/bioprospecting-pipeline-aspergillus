"""Historical family selection must explain exact IDs, not merely fit the count."""

from __future__ import annotations
from pathlib import Path

import pytest

from pub.src.selection import audit_selection, command_thresholds, reconstruct
from pub.src.sources import offline_inputs, offline_noveltree


def test_historical_thresholds_and_disjoint_exclusions():
    thresholds = command_thresholds(
        "og_tax_summary.py counts.tsv samples.csv \\\n        4 2 0.50 10\n"
    )
    families = {
        name: {"num_spp": species, "total_copy_num": proteins}
        for name, species, proteins in [
            ("small", 2, 3),
            ("both", 1, 2),
            ("one_species", 1, 4),
            ("eligible", 2, 4),
            ("species_boundary", 45, 450),
            ("too_many_copies", 45, 451),
            ("too_few_for_species", 44, 44),
        ]
    }
    stats, groups = reconstruct(families, 90, thresholds)
    assert groups == {
        "too_few_sequences": {"small", "both"},
        "one_species_only": {"one_species"},
        "gene": {"eligible", "too_many_copies", "too_few_for_species"},
        "species": {"species_boundary"},
    }
    assert stats["reconstructed_eligible_families"] == 4
    assert stats["species_tree_minimum_species"] == 45


@pytest.mark.parametrize("arguments", ["4 2 0.50", "0 2 0.5 10", "4 2 2 10", "4 2 0.5 nan"])
def test_bad_historical_command_rejected(arguments):
    with pytest.raises(ValueError):
        command_thresholds(f"og_tax_summary.py counts.tsv samples.csv {arguments}")


def test_saved_selection_evidence_matches_exact_lists_when_cached():
    root = Path(__file__).parents[1]
    if not (root / "cache/inputs").exists():
        pytest.skip("Production source cache is local-only")
    _, _, base = offline_inputs(root)
    config, _, inputs = offline_noveltree(root)
    stats = audit_selection(base, inputs, config)
    assert stats["excluded_fewer_than_minimum_sequences"] == 7682
    assert stats["excluded_enough_sequences_but_too_few_species"] == 59
    assert stats["reconstructed_gene_tree_families"] == 8175
    assert stats["reconstructed_species_tree_families"] == 8370
