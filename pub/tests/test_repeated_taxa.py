import json
from pathlib import Path

import numpy as np
import pandas as pd
from asp_core.artifacts import sha256

from pub.src.outliers import MODALITIES
from pub.src.plot_export import figure_filename
from pub.src.repeated_taxa import (
    PROPERTIES,
    matched_controls,
    paired_agreement,
    representative_schedule,
    retained_coverage,
)
from pub.src.repeated_taxa_pilot import compare_scores, structural_scores
from pub.src.repeated_taxa_report import FIGURE, agreement_caption, unmatched_species_note


def test_representative_choices_and_controls_keep_equal_section_counts():
    sections = ["X", "X", "X", "Y", "Y", "Y", "Y"]
    taxa = {
        str(i): {"identity": taxon, "section": section}
        for i, (taxon, section) in enumerate(
            zip(["A", "A", "B", "C", "C", "C", "unresolved"], sections, strict=True)
        )
    }
    keep = representative_schedule(taxa, excluded=["6"])
    baseline = np.array([True, True, True, True, True, True, False])
    control = matched_controls(keep, baseline, sections, np.random.default_rng(3))

    assert keep.shape == (6, 7)
    assert len(np.unique(keep, axis=0)) == 6
    assert keep[:, 2].all()
    np.testing.assert_array_equal(keep[:, :2].sum(axis=1), 1)
    np.testing.assert_array_equal(keep[:, 3:6].sum(axis=1), 1)
    np.testing.assert_array_equal(control[:, :3].sum(axis=1), 2)
    np.testing.assert_array_equal(control[:, 3:6].sum(axis=1), 1)
    assert not keep[:, 6].any() and not control[:, 6].any()


def test_gate_counts_base_groups_and_families_with_multiple_groups():
    carriers = np.array([[2, 1, 1], [0, 2, 2], [1, 2, 0]], dtype=np.int16)
    keep = np.array([[True, True, True], [False, True, True], [True, False, True]])
    counts = retained_coverage(carriers, [0, 2], keep, gate=3)
    assert counts.gate_passing_base_groups.to_list() == [3, 1, 1]
    assert counts.gate_passing_orthogroups.to_list() == [2, 1, 1]


def test_pairs_match_section_and_exact_group_and_exclude_unresolved_flag_copies():
    taxon = {
        "a1": {"identity": "A", "section": "X"},
        "a2": {"identity": "A", "section": "X"},
        "b": {"identity": "B", "section": "X"},
        "c": {"identity": "C", "section": "Y"},
    }
    values = {"a1": 0, "a2": 1, "b": 4, "c": 8}
    members = pd.DataFrame(
        [
            {
                "og": "OG1",
                "domain": domain,
                "accession": label,
                "proteome": label,
                **dict.fromkeys(PROPERTIES, values[label]),
            }
            for domain, labels in (
                ("domain1_copy1", taxon),
                ("domain1_copy2", ("a1", "a2", "c")),
            )
            for label in labels
        ]
    )
    flags = pd.DataFrame(
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": label,
                **{f"{mod}_scored": True for mod in MODALITIES},
                **{f"{mod}_flagged": label == "a1" for mod in MODALITIES},
            }
            for label in taxon
        ]
    )
    pairs = {("OG1", "domain1_copy1"): set(taxon), ("OG1", "domain1_copy2"): {"a1", "a2", "c"}}
    unique_flags = {("OG1", "domain1", label) for label in ("a1", "a2", "b")}
    stats, strata = paired_agreement(members, flags, taxon, pairs, unique_flags)

    assert stats["counts"]["strata"] == 1
    assert stats["counts"]["within_only_strata"] == 1
    assert stats["within_only_by_taxon"]["A"] == {"groups": 1, "pairs": 1}
    assert stats["counts"]["within_pairs"] == 1
    assert stats["counts"]["between_pairs"] == 2
    assert stats["counts"]["within_proteins"] == 2
    assert stats["counts"]["between_proteins"] == 3
    assert stats["counts"]["proteomes"] == 3
    assert set(strata.within) == {1}
    assert set(strata.between) == {3.5}
    assert set(strata.within_range) == {1}
    assert set(strata.group_range) == {8}
    assert stats["counts"]["whole_group_proteins"] == 4
    assert stats["counts"]["whole_group_proteomes"] == 4
    taxon_stats = stats["by_taxon"]["A"]
    assert taxon_stats["within_assemblies"] == 2
    assert taxon_stats["within_proteins"] == 2
    assert set(taxon_stats["within_ranges"].values()) == {1}
    assert set(taxon_stats["whole_group_ranges"].values()) == {8}
    assert stats["flags"]["structural"]["within"]["one_flagged"] == 1
    assert stats["flags"]["structural"]["between"]["jointly_scored"] == 2

    unique_flags.remove(("OG1", "domain1", "b"))
    stats, _ = paired_agreement(members, flags, taxon, pairs, unique_flags)
    assert stats["flags"]["structural"]["within"]["jointly_scored"] == 0

    same_proteins = members[members.domain.eq("domain1_copy1")].assign(domain="domain2")
    members = pd.concat([members, same_proteins], ignore_index=True)
    pairs["OG1", "domain2"] = set(taxon)
    stats, _ = paired_agreement(members, flags, taxon, pairs, unique_flags)
    assert stats["counts"]["strata"] == 2
    assert stats["counts"]["within_pairs"] == 2
    assert stats["counts"]["within_proteins"] == 2
    assert stats["counts"]["between_proteins"] == 3
    assert stats["by_taxon"]["A"]["within_proteins"] == 2
    assert stats["by_taxon"]["A"]["strata"] == 2


def test_structural_score_replay_holds_saved_length_status_fixed():
    matrix = np.array([[np.nan, 0.8, 0.2], [0.8, np.nan, 0.4], [0.2, 0.4, np.nan]])
    means, z = structural_scores(matrix, np.array([True, True, False]), minimum=2)
    np.testing.assert_allclose(means, [0.8, 0.8, 0.3])
    np.testing.assert_allclose(z, [0.0, 0.0, np.nan])
    _, z = structural_scores(matrix, np.array([True, True, False]), minimum=3)
    assert np.isnan(z).all()


def test_structural_score_comparison_partitions_attrition_and_flag_changes():
    original = np.array([4, 4, 4, 2, 1, np.nan])
    retain = np.array([False, True, True, True, True, True])
    recalculated = np.array([np.nan, np.nan, 1, 4, 2, 4])
    counts = compare_scores(original, recalculated, retain, gate_open=True, threshold=3.5)

    assert counts["baseline_scored"] == 5
    assert counts["removed"] == 1
    assert counts["score_unavailable"] == 1
    assert counts["comparable_scored"] == 3
    assert counts["flags_gained"] == counts["flags_lost"] == 1

    counts = compare_scores(original, np.full(6, np.nan), retain, gate_open=False, threshold=3.5)
    assert counts["gate_closed"] == 4
    assert counts["score_unavailable"] == 0


def test_committed_repeated_taxa_snapshot_reconciles():
    root = Path(__file__).resolve().parents[1]
    stats_path = root / "stats/repeatedtaxa.json"
    stats = json.loads(stats_path.read_text())
    manifest = json.loads((root / "manifests/repeatedtaxa_figures.json").read_text())
    assert manifest["stats_sha256"] == sha256(stats_path)
    assert manifest["inputs"] == stats["inputs"]
    assert manifest["exports"] == stats["exports"]
    for name, digest in manifest["inputs"].items():
        if not name.startswith("exports/"):
            assert digest == sha256(root / name)
    for name, digest in manifest["code"].items():
        assert digest == sha256(root / "src" / name)
    cases = json.loads((root / "manifests/case_figures.json").read_text())
    assert not any(name.startswith("repeated_taxa") for name in cases["code"])
    assert set(manifest["figure_files"]) == {
        figure_filename(FIGURE, suffix) for suffix in ("svg", "pdf", "png")
    }
    for name, record in manifest["figure_files"].items():
        assert record["sha256"] == sha256(root / "figures" / name)
    coverage = stats["coverage"]
    expected = int(np.prod(list(stats["taxonomy"]["repeated_taxa"].values())))
    assert coverage["one_per_species"]["trials"] == coverage["matched_removals"]["trials"]
    assert coverage["one_per_species"]["trials"] == expected

    by_taxon = stats["agreement"]["by_taxon"]
    assert (
        sum(row["within_pairs"] for row in by_taxon.values())
        == (stats["agreement"]["counts"]["within_pairs"])
    )
    length = stats["agreement"]["length_differences"]
    assert length["property_gap_quantile"] == 0.95
    assert length["minimum_residues"] == 10
    for comparison in length["properties"].values():
        assert (
            sum(r["pairs"] for r in comparison.values())
            == stats["agreement"]["counts"]["within_pairs"]
        )
    domain_gravy = length["properties"]["domain_gravy_kyte_doolittle"]
    full_gravy = length["properties"]["full_gravy_kyte_doolittle"]
    assert (
        domain_gravy["upper_tail"]["domain_length"],
        domain_gravy["other"]["domain_length"],
    ) == (1395, 3763)
    assert (full_gravy["upper_tail"]["full_length"], full_gravy["other"]["full_length"]) == (
        2179,
        7127,
    )
    for name, row in by_taxon.items():
        assert 2 <= row["within_assemblies"] <= stats["taxonomy"]["repeated_taxa"][name]
        assert all(row["within_ranges"][p] <= row["whole_group_ranges"][p] for p in PROPERTIES)
    unmatched = stats["agreement"]["within_only_by_taxon"]
    assert (
        sum(row["groups"] for row in unmatched.values())
        == (stats["agreement"]["counts"]["within_only_strata"])
    )
    assert (
        sum(row["pairs"] for row in unmatched.values())
        == (stats["agreement"]["counts"]["within_only_pairs"])
    )
    svg = (root / "figures" / figure_filename(FIGURE, "svg")).read_text()
    caption = agreement_caption(stats)
    for name, row in by_taxon.items():
        short_name = name.replace("Aspergillus ", "A. ", 1)
        assert short_name in svg
        sampled = stats["taxonomy"]["repeated_taxa"][name]
        assert f'{row["within_assemblies"]}/{sampled} assemblies' in svg
        assert f'{row["within_proteins"]:,} proteins' in svg
        pair_count = f"{row['within_pairs']:,} within-species pairs"
        assert pair_count not in svg
        assert f"<i>{short_name}</i> ({pair_count} in {row['strata']:,} matched groups)" in caption
    assert "Repeated species outside the matched comparison" in unmatched_species_note(stats)
