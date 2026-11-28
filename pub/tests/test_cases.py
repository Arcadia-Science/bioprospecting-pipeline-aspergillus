from __future__ import annotations
import copy
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pub.src.case_comparisons import choose_comparators, compare_ranks
from pub.src.case_selection import candidate_pool, focal_quality

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.parametrize(
    "pairs",
    [
        [],
        [dict(domain=1, full=1)],
        [dict(domain=i, full=i) for i in range(20)],
        [dict(domain=i, full=19 - i) for i in range(20)],
        [dict(domain=i // 4, full=(19 - i) // 3) for i in range(20)],
        [dict(domain=None, full=2), dict(domain=1, full=None)],
        [dict(domain=1, full=i) for i in range(5)],
    ],
)
def test_rank_summary_matches_explorer_with_ties_missingness_and_flips(pairs):
    source = (ROOT / "scripts/validation_og_explorer/assets/app.js").read_text()
    code = source[source.index("function midPercentiles") : source.index("function linearFit")]
    result = subprocess.check_output(
        [
            "node",
            "-e",
            code + "\nconsole.log(JSON.stringify(compareRanks(" + json.dumps(pairs) + ")));",
        ],
        text=True,
    )
    assert compare_ranks(pairs) == json.loads(result)


def test_tail_flips_and_tied_center():
    rows = [dict(domain=i, full=20 - i) for i in range(21)]
    result = compare_ranks(rows)
    assert result["tau"] == -1
    assert result["flips"] == 6
    assert result["low"] == {"total": 3, "kept": 0}
    assert compare_ranks([dict(domain=0, full=0)] * 10)["tau"] is None


def fixture_selection():
    config = json.loads((ROOT / "pub/config/cases.json").read_text())
    config.update(minimum_group_members=1, maximum_group_members=20)
    rows = []
    for i, pattern in enumerate((4, 4, 2, 1, 7, 7)):
        row = dict(
            orthogroup=f"OG{i:07d}",
            domain="domain1",
            accession=str(i),
            has_structure=True,
            length_filtered=False,
            composite_zscore=0,
            in_high_difficulty_alignment=False,
        )
        for j, m in enumerate(("physchem", "patristic", "structural")):
            row.update(
                {
                    m + "_z": 4.0 if pattern & (4 >> j) else 0.0,
                    m + "_z_rescaled": 4.0 if pattern & (4 >> j) else 0.0,
                    m + "_source_domain": "domain1",
                    m + "_rescaled_source_domain": "domain1",
                    m + "_degenerate_scale": False,
                    m + "_effect_pct": 0.99,
                }
            )
        rows.append(row)
    return pd.DataFrame(rows), pd.Series({r["orthogroup"]: 30 for r in rows}), config


def test_selection_patterns_ties_and_missing_scores_are_explicit():
    frame, sizes, config = fixture_selection()
    pools, audit = candidate_pool(frame, sizes, config)
    assert pools["physicochemical"].accession.tolist() == ["0", "1"]
    assert pools["agreement"].accession.tolist() == ["4", "5"]
    assert audit["triage_memberships"] == 6
    frame.loc[0, "structural_z_rescaled"] = np.nan
    frame.loc[4, "patristic_rescaled_source_domain"] = "domain1_copy2"
    frame.loc[5, "structural_degenerate_scale"] = True
    pools, audit = candidate_pool(frame, sizes, config)
    assert pools["physicochemical"].accession.tolist() == ["1"]
    assert pools["agreement"].empty
    frame.loc[5, "structural_degenerate_scale"] = False
    frame.loc[5, "structural_effect_pct"] = np.nan
    assert candidate_pool(frame, sizes, config)[0]["agreement"].empty
    assert sum(r["removed"] for r in audit["sequential_funnel"]) == 3
    with pytest.raises(ValueError, match="absent"):
        candidate_pool(frame, sizes.iloc[1:], config)


def test_focal_quality_does_not_hide_domain_full_confidence_difference():
    config = fixture_selection()[2]
    record = {"full_length_outlier": False}
    confidence = dict(domain_mean_plddt=80, domain_confident_fraction=0.8, full_mean_plddt=50)
    assert focal_quality(record, confidence, config) == []
    confidence["domain_confident_fraction"] = 0.6
    assert len(focal_quality(record, confidence, config)) == 1
    assert focal_quality(record, {}, config)
    record["full_length_outlier"] = True
    assert len(focal_quality(record, {}, config)) == 2


def test_comparators_exclude_flags_and_warnings_and_break_ties_by_accession():
    records = []
    for i in range(6):
        records.append(
            dict(
                accession=str(i),
                quality_pass=True,
                screen_z=dict.fromkeys(("physchem", "patristic", "structural"), 0.0),
                raw=dict.fromkeys(("physchem", "patristic", "structural"), i),
                values={"domain": {"gravy_kyte_doolittle": i}},
            )
        )
    records[0]["screen_z"]["physchem"] = 4
    records[5]["quality_pass"] = False
    chosen = choose_comparators(records, records[0])
    assert chosen == {"focal": "0", "central": "2", "hydrophobicity_contrast": "4"}
    assert choose_comparators(list(reversed(records)), records[0]) == chosen
    broken = copy.deepcopy(records)
    for r in broken[2:]:
        r["quality_pass"] = False
    with pytest.raises(ValueError, match="Fewer than two"):
        choose_comparators(broken, broken[0])
