from __future__ import annotations

import pandas as pd
import pytest

from pub.src.case_evidence import validate_evidence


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
