from __future__ import annotations
import copy
import itertools
import json
from pathlib import Path

import pandas as pd
import pytest

from pub.src.downstream import MODALITIES, family_states, pair_patterns


def member(og, domain, acc, flags=(), scored=MODALITIES):
    return dict(
        orthogroup=og,
        domain=domain,
        accession=acc,
        **{m + "_flagged": m in flags for m in MODALITIES},
        **{m + "_scored": m in scored for m in MODALITIES},
    )


def test_family_upset_counts_domains_not_ordinary_members_inside_flagged_domains():
    ogs = pd.DataFrame(
        [
            dict(orthogroup=f"OG{i}", cohort=c)
            for i, c in enumerate(
                [
                    "outside_core",
                    "excluded_oversized",
                    "gate_excluded",
                    "gate_passed",
                    "gate_passed",
                    "gate_passed",
                    "gate_passed",
                ]
            )
        ]
    )
    rows = [
        member("OG3", "domain1", "A", flags=("physchem",)),
        member("OG3", "domain1", "B"),
        member("OG4", "domain1", "C", flags=("structural",)),
        member("OG4", "domain2", "D"),
        member("OG5", "domain1", "E", scored=("physchem",)),
    ]
    stats, frame = family_states(ogs, pd.DataFrame(rows))
    frame = frame.set_index("orthogroup")
    assert frame.loc["OG3", "pattern"] == "1000"  # an ordinary member is not an unflagged group
    assert frame.loc["OG4", "pattern"] == "0011"  # a separate unflagged domain is represented
    assert frame.loc["OG5", "pattern"] == "0000"  # missing screens cannot establish jointly scored
    assert frame.loc["OG5", "state"] == "scored_no_flags"
    assert frame.loc["OG6", "state"] == "passed_no_scores"
    assert sum(stats["patterns"].values()) == sum(stats["states"].values()) == 7
    assert stats["zero_pattern_states"]["scored_no_flags"] == 1
    rows.append(member("OG0", "domain1", "F"))
    with pytest.raises(ValueError, match="outside passed"):
        family_states(ogs, pd.DataFrame(rows))


def test_unscored_flags_and_duplicate_memberships_fail():
    ogs = pd.DataFrame([dict(orthogroup="OG1", cohort="gate_passed")])
    bad = member("OG1", "domain1", "A", flags=("structural",), scored=("physchem",))
    with pytest.raises(ValueError, match="Unscored"):
        family_states(ogs, pd.DataFrame([bad]))
    good = member("OG1", "domain1", "A")
    with pytest.raises(ValueError, match="Duplicate"):
        family_states(ogs, pd.DataFrame([good, good]))


def pair_fixture():
    config = json.loads(
        (Path(__file__).resolve().parents[1] / "config/downstream.json").read_text()
    )
    config["property_keys"] = ["a", "constant"]
    records = [
        dict(accession=str(i), quality_pass=True, values={"domain": {"a": v, "constant": 1}})
        for i, v in enumerate([0, 0, 0, 10])
    ]
    pairs = pd.DataFrame(
        [
            dict(
                acc_a=a, acc_b=b, shorter_identity=0.2 if (a, b) == ("0", "1") else 0.9, tm_avg=0.95
            )
            for a, b in itertools.combinations([str(i) for i in range(4)], 2)
        ]
    )
    return pairs, records, config


def test_pair_rules_use_tied_ranks_keep_raw_differences_and_do_not_force_hits():
    pairs, records, config = pair_fixture()
    stats, table = pair_patterns(pairs, records, config)
    assert stats["eligible_pairs"] == 6
    assert stats["divergent_properties"] == 3
    assert stats["retained_properties"] == 1
    assert table.loc[table.acc_b.eq("3"), "property_rank_distance"].tolist() == pytest.approx(
        [1 / 3] * 3
    )
    assert table.loc[table.divergent_properties, "a_abs_difference"].tolist() == [10] * 3
    records[3]["quality_pass"] = False
    stats, table = pair_patterns(pairs, records, config)
    assert stats["eligible_pairs"] == 3 and stats["divergent_properties"] == 0
    assert table.property_rank_distance.eq(0).all()


def test_missing_properties_and_failed_quality_are_exclusions_not_zero_distance():
    pairs, records, config = pair_fixture()
    original = copy.deepcopy(records)
    records[1]["values"]["domain"]["a"] = None
    records[2]["quality_pass"] = False
    stats, table = pair_patterns(pairs, records, config)
    assert stats["eligible_members"] == 2 and stats["eligible_pairs"] == 1
    assert set(table.acc_a) | set(table.acc_b) == {"0", "3"}
    for r in records:
        r["quality_pass"] = False
    stats, table = pair_patterns(pairs, records, config)
    assert stats["eligible_pairs"] == 0 and table.empty
    assert "retained_properties" in table
    pairs.loc[0, "shorter_identity"] = 2
    with pytest.raises(ValueError, match="similarity"):
        pair_patterns(pairs, original, config)


def test_duplicate_and_self_pairs_cannot_inflate_counts():
    pairs, records, config = pair_fixture()
    with pytest.raises(ValueError, match="Duplicate or self"):
        pair_patterns(pd.concat([pairs, pairs.iloc[:1]]), records, config)
    pairs.loc[0, "acc_b"] = pairs.loc[0, "acc_a"]
    with pytest.raises(ValueError, match="Duplicate or self"):
        pair_patterns(pairs, records, config)


def test_production_downstream_totals_and_provenance_reconcile():
    from asp_core.artifacts import sha256

    root = Path(__file__).resolve().parents[1]
    stats = json.loads((root / "stats/downstream.json").read_text())
    audit = json.loads((root / "stats/audit.json").read_text())
    outliers = json.loads((root / "stats/outliers.json").read_text())
    families = stats["families"]
    assert families["total"] == audit["counts"]["noveltree_families"]
    assert (
        sum(families["states"].values()) == sum(families["patterns"].values()) == families["total"]
    )
    assert sum(families["zero_pattern_states"].values()) == families["patterns"]["0000"]
    assert families["states"]["has_flags"] == outliers["any_flagged"]["families"]
    for c in stats["cases"]:
        assert c["eligible_pairs"] <= c["eligible_members"] * (c["eligible_members"] - 1) // 2
        assert c["divergent_properties"] + c["retained_properties"] <= c["eligible_pairs"]
    manifest = json.loads((root / "manifests/downstream_figures.json").read_text())
    assert manifest["stats_sha256"] == sha256(root / "stats/downstream.json")
    for name, digest in manifest["code"].items():
        assert sha256(root / "src" / name) == digest
    for name, record in manifest["figure_files"].items():
        assert sha256(root / "figures" / name) == record["sha256"]
