"""Longer-hit selection within a fixed score window, retaining selected provenance."""

from dataclasses import asdict
from pathlib import Path

import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import cath_domain_splitting as cath


def hit(start, end, bits, target="seed", family="A", coverage=1.0):
    span = end - start + 1
    return dict(
        query="protein",
        qstart=start,
        qend=end,
        bits=bits,
        theader=target,
        cath=family,
        tstart=1,
        tend=span,
        tlen=span / coverage,
    )


def tile(rows, params=None):
    return cath.tile_domains(pd.DataFrame(rows), 700, params or cath.Params())


def test_a0a0f8v2q4_prefers_long_hit_with_its_own_provenance():
    rows = [
        dict(
            query="A0A0F8V2Q4",
            qstart=85,
            qend=307,
            bits=804,
            tstart=1,
            tend=195,
            tlen=196,
            theader="1v0pA02",
            cath="1.10.510.10",
        ),
        dict(
            query="A0A0F8V2Q4",
            qstart=6,
            qend=305,
            bits=794,
            tstart=4,
            tend=298,
            tlen=298,
            theader="af_Q8IJQ1_9_306_1.10.510.10",
            cath="1.10.510.10",
        ),
        dict(
            query="A0A0F8V2Q4",
            qstart=2,
            qend=86,
            bits=304,
            tstart=24,
            tend=106,
            tlen=106,
            theader="af_O61847_20_125_3.30.200.20",
            cath="3.30.200.20",
        ),
    ]
    segments = cath.tile_domains(pd.DataFrame(rows), 323, cath.Params())
    assert len(segments) == 1
    s = segments[0]
    assert (s.start, s.end, s.raw_start, s.raw_end) == (6, 305, 6, 305)
    assert (s.target, s.source_bits, s.cath) == ("af_Q8IJQ1_9_306_1.10.510.10", 794, "1.10.510.10")


@pytest.mark.parametrize("bits,expected", [(350, "long"), (349, "seed")])
def test_score_window_includes_exact_boundary(bits, expected):
    segments = tile([hit(101, 200, 400), hit(1, 250, bits, "long")])
    assert [s.target for s in segments] == [expected]


def test_score_window_does_not_chain_through_replacements():
    segments = tile([hit(101, 200, 400), hit(1, 250, 360, "long"), hit(1, 300, 320, "longest")])
    assert [(s.target, s.source_bits) for s in segments] == [("long", 360)]


@pytest.mark.parametrize("start,expected", [(121, "long"), (122, "seed")])
def test_alternative_must_cover_eighty_percent_of_seed(start, expected):
    segments = tile([hit(101, 200, 400), hit(start, start + 149, 380, "long")])
    assert [s.target for s in segments] == [expected]


def test_separate_domain_copy_cannot_replace_seed():
    # The unrelated region must still be awarded to its higher-scoring B hit.
    segments = tile(
        [hit(101, 200, 400), hit(400, 650, 395, "other", "B"), hit(400, 650, 390, "distant_A")]
    )
    assert [s.target for s in segments] == ["seed", "other"]


def test_different_cath_cannot_replace_seed():
    segments = tile([hit(101, 200, 400), hit(1, 250, 390, "long_B", "B")])
    assert [s.target for s in segments] == ["seed"]


@pytest.mark.parametrize(
    "bad",
    [
        hit(1, 300, 390, "bad", coverage=0.5),  # pre-trim target coverage
        hit(70, 300, 390, "bad"),  # 31-aa overlap with occupied tile
        hit(81, 300, 390, "bad", coverage=0.8),  # coverage falls below .75 after trimming
    ],
)
def test_invalid_longest_candidate_does_not_prevent_valid_fallback(bad):
    segments = tile(
        [hit(1, 100, 600, "occupied", "B"), hit(121, 220, 400), bad, hit(101, 290, 380, "valid")]
    )
    assert [s.target for s in segments] == ["occupied", "valid"]


def test_choose_longest_retained_span_not_longest_raw_span():
    segments = tile(
        [
            hit(1, 100, 600, "occupied", "B"),
            hit(121, 220, 400),
            hit(81, 290, 390, "longest_raw"),
            hit(101, 295, 380, "longest_retained"),
        ]
    )
    assert [(s.start, s.end, s.target) for s in segments] == [
        (1, 100, "occupied"),
        (101, 295, "longest_retained"),
    ]


def test_equal_retained_lengths_prefer_higher_score():
    segments = tile(
        [
            hit(1, 100, 600, "occupied", "B"),
            hit(121, 220, 400),
            hit(81, 290, 390, "higher_score"),
            hit(101, 290, 380, "lower_score"),
        ]
    )
    selected = segments[1]
    assert (selected.target, selected.start, selected.end) == ("higher_score", 101, 290)
    assert (selected.raw_start, selected.raw_end, selected.source_bits) == (81, 290, 390)


def test_keep_seed_when_trimming_removes_length_advantage():
    segments = tile(
        [hit(1, 130, 600, "occupied", "B"), hit(131, 230, 400), hit(111, 230, 390, "long_raw")]
    )
    assert [s.target for s in segments] == ["occupied", "seed"]


def test_exact_ties_are_deterministic_across_input_order():
    rows = [hit(101, 200, 400), hit(1, 250, 380, "Z"), hit(1, 250, 380, "A")]
    first, second = tile(rows), tile(rows[::-1])
    assert [asdict(s) for s in first] == [asdict(s) for s in second]
    assert first[0].target == "A"


def test_selected_score_is_used_by_step4():
    rows = [hit(101, 200, 400), hit(1, 250, 360, "long"), hit(1, 250, 315, "competitor", "B")]
    domains = pd.DataFrame([asdict(s) for s in tile(rows)])
    merged = cath.merge_competing_superfamilies(domains, pd.DataFrame(rows), cath.Params())
    # 315 is within 50 bits of the selected 360, but not the original 400.
    assert merged.cath.tolist() == ["A-B"]


@pytest.mark.parametrize(
    "window,overlap,expected", [(None, None, "long"), (49, 0.8, "seed"), (50, 0.81, "seed")]
)
def test_selection_settings_flow_from_config(tmp_path, window, overlap, expected):
    raw = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    d = raw["analysis"]["domain_splitting"]
    for name, value in [("tiling_bits_window", window), ("tiling_min_seed_overlap", overlap)]:
        if value is None:
            d.pop(name)  # compatibility defaults for prior config files
        else:
            d[name] = value
    path = tmp_path / "pipeline.yaml"
    path.write_text(yaml.safe_dump(raw))
    params = cath._params_from_cfg(load_config(path))
    segments = tile([hit(101, 200, 400), hit(121, 270, 350, "long")], params)
    assert [s.target for s in segments] == [expected]


@pytest.mark.parametrize(
    "setting,value",
    [
        ("tiling_bits_window", -1),
        ("tiling_bits_window", float("inf")),
        ("tiling_bits_window", float("nan")),
        ("tiling_min_seed_overlap", 0),
        ("tiling_min_seed_overlap", 1.01),
        ("tiling_min_seed_overlap", float("nan")),
    ],
)
def test_invalid_selection_settings_rejected(tmp_path, setting, value):
    raw = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    raw["analysis"]["domain_splitting"][setting] = value
    path = tmp_path / "pipeline.yaml"
    path.write_text(yaml.safe_dump(raw))
    with pytest.raises(ValueError, match=setting):
        load_config(path)
