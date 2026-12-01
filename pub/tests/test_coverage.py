"""Coverage counts must retain missingness, copies, coordinate frames and denominators."""

from __future__ import annotations
import csv
import gzip
import json
from pathlib import Path

import pytest

from pub.src.coverage import (
    analyze_coverage,
    manifest_rows,
    model_lengths,
    score_rows,
    union_length,
)


def write(path, data, delimiter="\t"):
    with path.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(data[0]), delimiter=delimiter)
        writer.writeheader()
        writer.writerows(data)
    return path


@pytest.fixture
def coverage_data(tmp_path):
    base = {}
    base["samples"] = write(tmp_path / "samples", [{"species": "s1"}, {"species": "s2"}], ",")
    base["families"] = write(
        tmp_path / "families",
        [
            {"orthogroup": "OG1", "num_spp": 2, "total_copy_num": 3},
            {"orthogroup": "OG2", "num_spp": 2, "total_copy_num": 4},
        ],
        ",",
    )
    base["domains"] = write(
        tmp_path / "index",
        [
            {
                "orthogroup": "OG1",
                "status": "ok",
                "n_domain_rows": 5,
                "n_ambiguous": 2,
                "gate_open": True,
                "max_domain_members": 2,
                "n_members": 3,
                "n_with_structure": 3,
                "n_structureless": 0,
            },
            {
                "orthogroup": "OG2",
                "status": "no_hits",
                "n_domain_rows": 0,
                "n_ambiguous": 0,
                "gate_open": False,
                "max_domain_members": 0,
                "n_members": 4,
                "n_with_structure": 0,
                "n_structureless": 0,
            },
        ],
        ",",
    )
    base["pipeline_config"] = tmp_path / "config"
    base["pipeline_config"].write_text("run:\n  gating:\n    min_domain_members: 2\n")
    base["whole_protein_properties"] = write(
        tmp_path / "whole", [{"orthogroup": "OG1", "n_complete_members": 0}], ","
    )
    base["domain_properties"] = write(
        tmp_path / "property", [{"orthogroup": "OG1", "n_domains_with_outliers_run": 1}], ","
    )
    novel = {
        "memberships": write(
            tmp_path / "members",
            [
                {"Orthogroup": "OG1", "s1": "s1_tr|A|a, s1_tr|C|c", "s2": "s2_tr|B|b"},
                {"Orthogroup": "OG2", "s1": "s1_tr|D|d, s1_tr|E|e", "s2": "s2_tr|F|f, s2_tr|G|g"},
            ],
        )
    }
    domains = [
        {
            "accession": a,
            "domain_label": d,
            "start": s,
            "end": e,
            "length": e - s + 1,
            "ambiguous": amb,
            "has_structure": True,
            "cath": "1.2.3.4",
        }
        for a, d, s, e, amb in [
            ("A", "domain1", 1, 10, False),
            ("A", "domain1_copy2", 11, 20, False),
            ("B", "domain1", 1, 10, False),
            ("B", "domain2", 11, 20, True),
            ("C", "domain1", 1, 10, True),
        ]
    ]
    inputs = {
        kind: {}
        for kind in ["manifest", "gate", "complete", "hits", "physchem", "patristic", "structural"]
    }
    inputs["manifest"]["OG1"] = write(tmp_path / "manifest", domains)
    empty = tmp_path / "empty"
    empty.write_text("# no domains found\n")
    inputs["manifest"]["OG2"] = empty
    gate = tmp_path / "gate"
    gate.write_text(
        json.dumps(
            {
                "orthogroup": "OG1",
                "per_domain_members": {"domain1": 2},
                "max_domain_members": 2,
                "min_members": 2,
                "gate_open": True,
            }
        )
    )
    inputs["gate"]["OG1"] = gate
    complete = tmp_path / "complete"
    complete.write_text("orthogroup\taccession\n")
    inputs["complete"]["OG1"] = complete
    hits = tmp_path / "hits.gz"
    with gzip.open(hits, "wt") as f:
        f.write("qlen\taccession\n20\tA\n20\tA\n40\tB\n20\tC\n")
    inputs["hits"]["OG1"] = hits
    inputs["physchem"]["OG1"] = write(
        tmp_path / "physchem",
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "protein_id": f"A|{d}|foldseek_cath|{coords}",
                "parent_protein": "A",
                "physchem_peripherality_z": v,
            }
            for d, coords, v in [("domain1", "1-10", 1), ("domain1_copy2", "11-20", 2)]
        ],
        ",",
    )
    inputs["structural"]["OG1"] = write(
        tmp_path / "structural",
        [
            {
                "orthogroup": "OG1",
                "domain": "domain1",
                "accession": "B",
                "structural_peripherality_z": "nan",
                "structural_peripherality_z_rescaled": "nan",
                "length_filtered": True,
            }
        ],
        ",",
    )
    return base, novel, inputs


def test_counts_copies_unknown_structures_and_score_denominators(coverage_data):
    stats, ledger = analyze_coverage(*coverage_data)
    c = stats["counts"]
    assert c["domain_instances"] == 5
    assert c["parent_domain_memberships"] == 4
    assert c["annotated_parent_memberships"] == 3
    assert c["structure_counts_known_ogs"] == 1  # no-hits zeros are not absence evidence
    assert stats["availability"]["physchem"]["scored"] == 1  # two copies, one parent/domain
    assert stats["availability"]["physchem"]["ambiguous_only"] == 2
    assert stats["availability"]["structural"]["length_filtered"] == 1
    assert stats["availability"]["patristic"]["score_table_missing"] == 2
    assert all(sum(states.values()) == 4 for states in stats["availability"].values())
    assert sum(stats["residue_coverage"]["all_domains"]) == 3
    assert stats["residue_coverage"]["all_domains"][-1] == 1
    assert stats["residue_coverage"]["unambiguous_domains"][0] == 1
    assert ledger[0]["physchem_scored_parents"] == 1
    # Both dataset-overview panel D series use OG1; the no-hit OG2 belongs only in exclusion totals.
    assert stats["histograms"]["base_domains_per_screened_og"] == {"2": 1}
    assert stats["histograms"]["base_domains_per_og"] == {"0": 1, "2": 1}
    assert stats["histograms"]["comparable_domains_per_og"] == {"1": 1}
    # OG1 has two assigned family domains; only one is carried by enough proteins to screen.
    assert stats["family_domains"]["assigned"] == 2
    assert stats["family_domains"]["screenable"] == 1
    # Every fixture domain shares one CATH label, so both two-domain proteins repeat it.
    assert stats["histograms"]["domains_per_annotated_protein"] == {"1": 1, "2": 2}
    assert stats["histograms"]["repeat_domains_per_annotated_protein"] == {"2": 2}


def test_overlapping_intervals_do_not_double_count_residues():
    assert union_length([(1, 10), (5, 15), (16, 20), (30, 35)]) == 26


def test_duplicate_domains_and_bad_coordinates_rejected(coverage_data):
    path = coverage_data[2]["manifest"]["OG1"]
    original = path.read_text()
    path.write_text(original + original.splitlines()[1] + "\n")
    with pytest.raises(ValueError, match="Duplicate domain"):
        manifest_rows(path, "OG1")
    path.write_text(original.replace("\t1\t10\t10", "\t0\t10\t10"))
    with pytest.raises(ValueError, match="coordinates"):
        manifest_rows(path, "OG1")


def test_conflicting_chain_lengths_rejected(tmp_path):
    path = tmp_path / "hits.gz"
    with gzip.open(path, "wt") as f:
        f.write("accession\tqlen\nA\t20\nA\t21\n")
    with pytest.raises(ValueError, match="Inconsistent"):
        model_lengths(path, {"A"})


def test_scores_must_match_exact_physchem_copy_coordinates(coverage_data):
    inputs = coverage_data[2]
    p = inputs["physchem"]["OG1"]
    p.write_text(p.read_text().replace("11-20", "12-21"))
    with pytest.raises(ValueError, match="slice differs"):
        score_rows(p, "physchem", "OG1", manifest_rows(inputs["manifest"]["OG1"], "OG1"))


def test_gate_recomputed_from_unique_unambiguous_parents(coverage_data):
    p = coverage_data[2]["gate"]["OG1"]
    data = json.loads(p.read_text())
    data["per_domain_members"]["domain1"] = 3
    p.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="gate mismatch"):
        analyze_coverage(*coverage_data)


def test_saved_coverage_outputs_and_provenance_reconcile():
    from asp_core.artifacts import sha256

    from pub.src.coverage_sources import read_lock

    root = Path(__file__).parents[1]
    path = root / "manifests/coverage_figures.json"
    if not path.exists():
        pytest.skip("Production coverage snapshot has not been built")
    manifest = json.loads(path.read_text())
    _, records = read_lock(root)
    assert len(records) == 69788
    for name, record in manifest["figure_files"].items():
        assert Path(name).name == name and Path(name).suffix in {".svg", ".pdf", ".png"}
        assert sha256(root / "figures" / name) == record["sha256"]
    for name, digest in manifest["code"].items():
        assert sha256(root / "src" / name) == digest, "Rebuild coverage after code changes"
    assert sha256(root / "stats/coverage.json") == manifest["stats_sha256"]
    stats = json.loads((root / "stats/coverage.json").read_text())
    assert all(
        sum(states.values()) == stats["counts"]["parent_domain_memberships"]
        for states in stats["availability"].values()
    )
    assert sum(stats["residue_coverage"]["all_domains"]) == (
        stats["counts"]["annotated_parent_memberships"]
        - stats["counts"].get("annotated_parents_missing_model_length", 0)
    )
