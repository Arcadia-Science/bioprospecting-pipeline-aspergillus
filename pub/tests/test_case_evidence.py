from __future__ import annotations

import pandas as pd
import pytest

from pub.src.case_evidence import validate_evidence


def test_blank_architecture_rows_include_in_window_exclusions():
    from pub.src.case_figures import blank_architecture_rows
    from pub.src.case_report import architecture_caption

    lengths = {"short": 80, "long": 120, "missing": 100, "shown": 100}
    bounds = {"n_sd": 0.5, "pad_aa": 0}
    rows = blank_architecture_rows(lengths, {"shown"}, lengths, bounds)

    assert rows == {"blank": 3, "below": 1, "above": 1, "within": 1}
    assert "3 tree tips outside the physicochemical cohort" in architecture_caption(rows)
    assert "1 falls below, 1 falls above and 1 falls within" in architecture_caption(rows)
    complete = blank_architecture_rows(lengths, lengths, lengths, bounds)
    assert architecture_caption(complete) == "Every tree tip has a protein architecture row."


def test_midpoint_display_preserves_saved_tree_and_all_tip_distances():
    from io import StringIO
    from itertools import combinations

    from Bio import Phylo

    from pub.src.case_figures import midpoint_display_tree

    saved = Phylo.read(StringIO("((A:1,B:2):1,(C:1,D:7):2);"), "newick")
    original = saved.format("newick")
    displayed = midpoint_display_tree(saved)
    names = [tip.name for tip in saved.get_terminals()]
    distances = {(a, b): saved.distance(a, b) for a, b in combinations(names, 2)}
    assert displayed.rooted
    assert saved.format("newick") == original
    assert {tip.name for tip in displayed.get_terminals()} == set(names)
    for (a, b), distance in distances.items():
        assert displayed.distance(a, b) == pytest.approx(distance)
    a, b = max(distances, key=distances.get)
    assert displayed.distance(displayed.root, a) == pytest.approx(distances[a, b] / 2)
    assert displayed.distance(displayed.root, b) == pytest.approx(distances[a, b] / 2)


def fixture_evidence(tmp_path):
    paths = {k: tmp_path / k for k in ("alignment", "tree", "distances", "tm_pairs")}
    paths["alignment"].write_text(">A\n-AA-\n>B\nCC--\n")
    paths["tree"].write_text("(A:0.1,B:0.2);")
    pd.DataFrame([[0, 0.3], [0.3, 0]], index=["A", "B"], columns=["A", "B"]).to_csv(
        paths["distances"]
    )
    pd.DataFrame(
        [
            dict(
                orthogroup="OG1",
                domain_label="domain1",
                acc_a="A",
                acc_b="B",
                tm_norm_chain1=0.6,
                tm_norm_chain2=0.8,
                tm_avg=0.7,
            )
        ]
    ).to_csv(paths["tm_pairs"], index=False)
    records = [
        dict(accession="A", sequence="MAAW", start=2, end=3),
        dict(accession="B", sequence="CC", start=1, end=2),
    ]
    return paths, records


def test_saved_evidence_matches_exact_domain_sequences_and_tree_distances(tmp_path):
    paths, records = fixture_evidence(tmp_path)
    evidence, counts = validate_evidence(paths, records, "OG1", "domain1")
    assert counts == {"alignment_n": 2, "tree_n": 2, "tm_pairs_n": 1}
    assert evidence["tree"].distance("A", "B") == pytest.approx(0.3)
    records[0]["start"] = 1
    with pytest.raises(ValueError, match="FASTA slice"):
        validate_evidence(paths, records, "OG1", "domain1")


@pytest.mark.parametrize(
    "fault",
    [
        "duplicate_sequence",
        "wrong_distance",
        "reverse_duplicate_pair",
        "wrong_pair_mean",
        "self_pair",
        "unknown_pair",
        "wrong_context",
    ],
)
def test_inconsistent_evidence_cannot_be_plotted(tmp_path, fault):
    paths, records = fixture_evidence(tmp_path)
    if fault == "duplicate_sequence":
        with paths["alignment"].open("a") as f:
            f.write(">A\nAA\n")
    elif fault == "wrong_distance":
        pd.DataFrame([[0, 0.4], [0.4, 0]], index=["A", "B"], columns=["A", "B"]).to_csv(
            paths["distances"]
        )
    else:
        frame = pd.read_csv(paths["tm_pairs"])
        if fault == "reverse_duplicate_pair":
            reverse = frame.copy()
            reverse["acc_a"] = "B"
            reverse["acc_b"] = "A"
            frame = pd.concat([frame, reverse])
        elif fault == "wrong_pair_mean":
            frame["tm_avg"] = 0.9
        elif fault == "self_pair":
            frame["acc_b"] = "A"
        elif fault == "unknown_pair":
            frame["acc_a"] = "C"
        elif fault == "wrong_context":
            frame["domain_label"] = "domain2"
        frame.to_csv(paths["tm_pairs"], index=False)
    with pytest.raises(ValueError):
        validate_evidence(paths, records, "OG1", "domain1")
