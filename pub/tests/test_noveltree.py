"""Membership and tree errors must be caught before any publication figure is made."""

from __future__ import annotations
import csv
import json
from pathlib import Path

import numpy as np
import pytest

from pub.src.noveltree import analyze, species_tree


def write_table(path, rows, delimiter="\t"):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter=delimiter)
        writer.writeheader()
        writer.writerows(rows)


@pytest.fixture
def novel(tmp_path):
    species = ["Aspergillus-a", "Aspergillus-b", "Aspergillus-c"]
    matrix = np.array([[1, 1, 1], [1, 1, 0], [2, 1, 0], [2, 1, 1], [0, 0, 2]])
    ids = [f"OG{i}" for i in range(len(matrix))]
    base = {name: tmp_path / name for name in ["families", "samples", "submitted"]}
    inputs = {
        name: tmp_path / name
        for name in [
            "gene_counts",
            "memberships",
            "unassigned",
            "universal_single_copy",
            "species_tree",
        ]
    }
    write_table(
        base["families"],
        [
            {"orthogroup": og, "num_spp": int((row > 0).sum()), "total_copy_num": int(row.sum())}
            for og, row in zip(ids, matrix, strict=True)
        ],
        ",",
    )
    write_table(base["samples"], [{"species": s, "input_data": s} for s in species], ",")
    base["submitted"].write_text("OG0\nOG2\nOG3\n")
    write_table(
        inputs["gene_counts"],
        [
            {"Orthogroup": og, **dict(zip(species, row, strict=True)), "Total": row.sum()}
            for og, row in zip(ids, matrix, strict=True)
        ],
    )
    write_table(
        inputs["memberships"],
        [
            {
                "Orthogroup": og,
                **{
                    s: ", ".join(f"{s}_{og}-{j}" for j in range(n))
                    for s, n in zip(species, row, strict=True)
                },
            }
            for og, row in zip(ids, matrix, strict=True)
        ],
    )
    write_table(
        inputs["unassigned"],
        [
            {
                "Orthogroup": "orphan",
                species[0]: species[0] + "_orphan",
                species[1]: "",
                species[2]: "",
            }
        ],
    )
    inputs["universal_single_copy"].write_text("OG0\n")
    inputs["species_tree"].write_text(
        "(Aspergillus-a:1,(Aspergillus-b:0.5,Aspergillus-c:0.5):0.5);"
    )
    return base, inputs, species


def test_memberships_and_single_copy_denominators(novel):
    base, inputs, _ = novel
    stats, data = analyze(base, inputs)
    assert stats["assigned_protein_ids"] == 14
    assert stats["input_protein_ids"] == 15
    assert stats["unassigned_protein_ids"] == 1
    assert stats["cohorts"]["all_families"]["copy_categories"] == {
        "single_copy_all_species": 1,
        "single_copy_subset": 1,
        "multicopy_all_species": 1,
        "multicopy_subset": 2,
    }
    assert stats["cohorts"]["submitted"]["families"] == 3
    assert sum(row["input_protein_ids"] for row in stats["per_species"]) == 15
    assert stats["tree"]["tips"] == 3
    assert stats["tree"]["absolute_time_unit_verified"] is False
    assert len(data["ids"]) == 5  # unassigned rows do not enter the family universe


def test_duplicate_sequence_across_families_rejected(novel):
    base, inputs, _ = novel
    p = inputs["memberships"]
    p.write_text(p.read_text().replace("Aspergillus-a_OG1-0", "Aspergillus-a_OG0-0"))
    with pytest.raises(ValueError, match="Duplicate sequence"):
        analyze(base, inputs)


def test_root_stem_is_not_added_to_root_tip_distances(novel):
    base, inputs, _ = novel
    p = inputs["species_tree"]
    p.write_text(p.read_text().replace(");", "):3;"))
    stats, _ = analyze(base, inputs)
    assert stats["tree"]["minimum_root_tip_distance"] == 1
    assert stats["tree"]["maximum_root_tip_distance"] == 1


def test_unassigned_sequence_cannot_also_be_assigned(novel):
    base, inputs, _ = novel
    p = inputs["unassigned"]
    p.write_text(p.read_text().replace("Aspergillus-a_orphan", "Aspergillus-a_OG0-0"))
    with pytest.raises(ValueError, match="Duplicate sequence"):
        analyze(base, inputs)


def test_member_species_mismatch_rejected(novel):
    base, inputs, _ = novel
    p = inputs["memberships"]
    p.write_text(p.read_text().replace("Aspergillus-a_OG1-0", "Aspergillus-b_bad"))
    with pytest.raises(ValueError, match="species column"):
        analyze(base, inputs)


def test_cell_level_membership_disagreement_rejected(novel):
    base, inputs, _ = novel
    p = inputs["memberships"]
    p.write_text(p.read_text().replace("Aspergillus-a_OG2-0, ", ""))
    with pytest.raises(ValueError, match="cell disagreement"):
        analyze(base, inputs)


def test_single_copy_in_subset_is_not_universal(novel):
    base, inputs, _ = novel
    inputs["universal_single_copy"].write_text("OG0\nOG1\n")
    with pytest.raises(ValueError, match="single-copy list"):
        analyze(base, inputs)


@pytest.mark.parametrize(
    "newick,match",
    [
        ("(Aspergillus-a:1,Aspergillus-b:1,other:1);", "tree vs validated"),
        ("(Aspergillus-a:1,Aspergillus-b:1,Aspergillus-a:1);", "duplicate"),
        ("(Aspergillus-a:-1,Aspergillus-b:1,Aspergillus-c:1);", "branch length"),
        ("(Aspergillus-a,Aspergillus-b:1,Aspergillus-c:1);", "branch length"),
    ],
)
def test_invalid_species_trees_rejected(novel, newick, match):
    _, inputs, species = novel
    inputs["species_tree"].write_text(newick)
    with pytest.raises(ValueError, match=match):
        species_tree(inputs["species_tree"], species)


def test_count_totals_and_duplicate_headers_rejected(novel):
    base, inputs, _ = novel
    p = inputs["gene_counts"]
    original = p.read_text()
    p.write_text(original.replace("OG0\t1\t1\t1\t3", "OG0\t1\t1\t1\t4"))
    with pytest.raises(ValueError, match="total mismatch"):
        analyze(base, inputs)
    p.write_text(original.replace("Aspergillus-c", "Aspergillus-b"))
    with pytest.raises(ValueError, match="columns"):
        analyze(base, inputs)


def test_publication_plots_preserve_all_observations(novel, tmp_path, monkeypatch):
    import matplotlib

    matplotlib.use("Agg")
    from aspergillus_bioutility.lib.figures.style import build_style

    from pub.src import noveltree_figures

    # CI has no brand package/fonts. Test data geometry with an explicit test-only stub.
    monkeypatch.setattr(noveltree_figures, "arcadia_style", lambda: build_style("default")[0])
    base, inputs, species = novel
    stats, data = analyze(base, inputs)
    config = {"hexbin_gridsize": 10, "tree_axis_label": "Saved tree units"}
    save = noveltree_figures.save

    def inspect_reference(fig, directory, name):
        if name == noveltree_figures.FIGURE_IDS[0]:
            references = [
                line
                for ax in fig.axes
                for line in ax.lines
                if line.get_label() == "One protein per represented species"
            ]
            assert len(references) == 2
            for line in references:
                # On log-y axes the biological y=x reference is a curve, not
                # a straight segment connecting only its endpoints.
                np.testing.assert_array_equal(line.get_xdata(), np.arange(1, len(species) + 1))
                np.testing.assert_array_equal(line.get_ydata(), line.get_xdata())
        return save(fig, directory, name)

    monkeypatch.setattr(noveltree_figures, "save", inspect_reference)
    result = noveltree_figures.make_figures(tmp_path / "figures", config, stats, data)
    assert result["hexbin_observations"] == {"all_families": 5, "submitted": 3}
    assert set(result["tree_tip_order"]) == set(species)
    assert len(result["files"]) == 9
    assert {p.suffix for p in result["files"]} == {".png", ".pdf", ".svg"}
    assert all(p.stat().st_size > 0 for p in result["files"])


def test_saved_figure_inventory_has_no_private_artifacts():
    root = Path(__file__).parents[1]
    manifest = root / "manifests/noveltree_figures.json"
    if not manifest.exists():
        pytest.skip("Production figure snapshot has not been built")
    records = json.loads(manifest.read_text())
    from asp_core.artifacts import sha256

    for name, row in records["figure_files"].items():
        assert Path(name).name == name and Path(name).suffix in {".png", ".pdf", ".svg"}
        assert sha256(root / "figures" / name) == row["sha256"]
    for name, digest in records["code"].items():
        assert sha256(root / "src" / name) == digest, "Rebuild figure provenance after code changes"
    assert sha256(root / "stats/noveltree.json") == records["stats_sha256"]
