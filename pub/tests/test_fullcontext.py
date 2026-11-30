"""Run-wide domain/full-protein comparison: parity, warnings, tails and gap counting."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from asp_core.artifacts import sha256

from pub.src import fullcontext
from pub.src.fullcontext import (
    analyze_group,
    clean,
    configuration,
    gap_summary,
    length_bounds,
    sequence_values,
)
from pub.src.sources import cache_path

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def cfg():
    return dict(configuration(ROOT), minimum_members=3)


def group(sequences, spans):
    rows = []
    for acc, (start, end) in spans.items():
        values = sequence_values(sequences[acc][start - 1 : end])
        rows.append(
            dict(accession=acc, protein_id=f"{acc}|domain1|foldseek_cath|{start}-{end}", **values)
        )
    return pd.DataFrame(rows).set_index("accession")


def test_cleaning_matches_pipeline_rule():
    assert clean("ac-d.x*BZuK") == "ACDK"
    assert sequence_values("ACDE") is None  # below ProtParam minimum


def test_parity_length_warning_and_tail_retention(cfg):
    base = "MKTAYIAKQRQISFVKSHFSRQ"
    sequences = {
        "a": base + "LLLLLLLLLL",
        "b": base + "DDDDDDDDDD",
        "c": base + "KKKKKKKKKK",
        "d": base + "AAAAAAAAAA",
        "e": base + "GGGGGGGGGG",
    }
    eligible = group(sequences, {k: (1, len(base)) for k in sequences})
    counts, summary, table = analyze_group(eligible, sequences, {"a"}, cfg)
    assert counts["members_after_exclusions"] == 5
    # Identical domains: every member is tied at the domain level.
    assert summary["gravy_kyte_doolittle"]["spearman"] is None
    gaps = summary["gravy_kyte_doolittle"]["gaps"]
    assert gaps["pairs"] == 10 and gaps["larger"] == 10
    assert table.loc[table.accession.eq("a"), "physchem_flag"].item()
    # A saved domain value that the slice cannot reproduce is excluded, not corrected.
    broken = eligible.copy()
    broken.loc["b", "isoelectric_point"] += 0.5
    counts, _, table = analyze_group(broken, sequences, set(), cfg)
    assert counts["domain_parity_failed"] == 1 and "b" not in set(table.accession)
    # Missing sequence and too-few members are explicit states.
    counts, summary, _ = analyze_group(eligible, {"a": sequences["a"]}, set(), cfg)
    assert counts["missing_full_sequence"] == 4 and summary is None


def test_length_bounds_and_gap_tolerance(cfg):
    low, high = length_bounds(np.array([100.0, 100.0, 110.0, 90.0]), cfg)
    sd = np.std([100, 100, 110, 90], ddof=1)
    assert low == round(100 - 2 * sd - 5, 1) and high == round(100 + 2 * sd + 5, 1)
    result = gap_summary(np.array([0.0, 1.0, 2.0]), np.array([0.0, 1.0, 4.0]), 1e-9)
    # pairs (0,1): tied; (0,2): 2->4 larger; (1,2): 1->3 larger
    assert result == dict(pairs=3, smaller=0, tied=1, larger=2, median_change=2.0)


def test_corrupt_property_input_is_rejected_before_analysis(tmp_path, monkeypatch, cfg):
    def record(payload):
        path = tmp_path / "staging"
        path.write_bytes(payload)
        r = dict(sha256=sha256(path), bytes=len(payload), og="OG0000001", uri="s3://test/input")
        target = cache_path(tmp_path, r)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(payload)
        return r

    fasta = record(b">a\nMKTAYIAKQRQISFVKSHFSRQ\n")
    eligibility = record(b"placeholder\n1\n")
    raw = record(b"original\n1\n")
    cache_path(tmp_path, raw).write_bytes(b"tampered\n1\n")
    monkeypatch.setattr(fullcontext, "configuration", lambda root: cfg)
    monkeypatch.setattr(fullcontext, "cohort_configuration", lambda root: {})
    monkeypatch.setattr(fullcontext.fullcontext_sources, "read_lock", lambda root: ({}, [fasta]))
    monkeypatch.setattr(
        fullcontext,
        "contexts",
        lambda root: (
            {"OG0000001": {"domain": raw}},
            {(k, "OG0000001"): eligibility for k in ("manifest", "physchem", "structural")},
        ),
    )
    with pytest.raises(ValueError, match="checksum"):
        fullcontext.analyze(tmp_path)


def test_committed_fullcontext_inputs_and_outputs_reconcile():
    import gzip
    import json

    lock = json.loads((ROOT / "manifests/fullcontext_sources.json").read_text())
    index = ROOT / "manifests/fullcontext_objects.jsonl.gz"
    assert sha256(index) == lock["objects_sha256"]
    with gzip.open(index, "rt") as stream:
        records = [json.loads(line) for line in stream]
    assert len(records) == lock["object_count"]
    assert sum(r["bytes"] for r in records) == lock["total_source_bytes"]
    manifest = json.loads((ROOT / "manifests/fullcontext_figures.json").read_text())
    for key, name in (("pairs_stats", "pairs"), ("context_stats", "context")):
        assert manifest["inputs"][key] == sha256(ROOT / f"stats/{name}.json")
    assert manifest["stats_sha256"] == sha256(ROOT / "stats/fullcontext.json")
    for name, digest in manifest["code"].items():
        assert digest == sha256(ROOT / "src" / name)
    for name, record in manifest["figure_files"].items():
        assert record["sha256"] == sha256(ROOT / "figures" / name)
    stats = json.loads((ROOT / "stats/fullcontext.json").read_text())
    exclusions = stats["exclusions"]
    assert exclusions["eligible_members"] == sum(
        exclusions[k]
        for k in (
            "missing_full_sequence",
            "span_beyond_sequence",
            "too_short",
            "domain_parity_failed",
            "full_length_warning",
            "members_after_exclusions",
        )
    )
    for p in stats["properties"].values():
        assert p["evaluable_groups"] + p["constant_groups"] == stats["analyzed"]["groups"]
        assert sum(b["groups"] for b in p["spearman_by_coverage"]) == p["evaluable_groups"]
        tail = p["tail"]
        assert sum(b["total"] for b in tail["by_member_coverage"]) == tail["members"]
        assert sum(b["retained"] for b in tail["by_member_coverage"]) == tail["retained"]
        assert tail["flagged_retained"] <= tail["flagged_members"] <= tail["members"]
        gaps = p["gaps"]
        assert sum(gaps[k] for k in ("smaller", "tied", "larger")) == gaps["pairs"]


def test_tied_ranks_do_not_force_ten_percent_tails():
    from pub.src.fullcontext import binned, percentiles

    ranks = percentiles([0, 0, 1, 2, 3, 4, 5, 6, 7, 8])
    assert ranks[0] == ranks[1] == pytest.approx(0.5 / 9)
    assert ((ranks <= 0.1) | (ranks >= 0.9)).sum() == 3
    assert (percentiles([1, 1, 1]) == 0.5).all()
    rows = binned(np.array([0.25, 1.0]), [1, 0], [1, 1], [0, 0.25, 1.0000001])
    assert rows[0]["fraction"] is None  # absent observations are not zero retention
    assert rows[1]["total"] == 2 and rows[1]["fraction"] == 0.5
