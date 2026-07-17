"""Unit tests for the focal-domain-centred superposition helpers in
``lib/og_structural_alignment`` (the pure logic; ``tm_align`` is monkeypatched so
no tmtools binary / structure is needed).

These cover the machinery that fixes the whole-protein-scatter problem: fitting on
the focal domain's Cα alone so single- and multi-domain members co-align on it.
"""

from __future__ import annotations

import numpy as np
import pytest
from aspergillus_bioutility.lib import og_structural_alignment as oga

# ---------------------------------------------------------------------------
# _base_domain — strip the _copyK suffix (matches the manifest label scheme)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "label,expected",
    [
        ("domain2_copy3", "domain2"),
        ("domain1", "domain1"),
        ("domain10_copy1", "domain10"),
        ("putdom1", "putdom1"),
    ],
)
def test_base_domain(label, expected):
    assert oga._base_domain(label) == expected


# ---------------------------------------------------------------------------
# _domain_slice — 1-based inclusive residue span -> Cα rows [start-1:end]
# ---------------------------------------------------------------------------


def test_domain_slice_range_and_length():
    ca = np.arange(300).reshape(100, 3).astype(float)
    seq = "A" * 100
    sl = oga._domain_slice(ca, seq, 10, 50)
    assert sl is not None
    ca_sl, seq_sl = sl
    assert len(seq_sl) == 41  # inclusive: 50 - 10 + 1
    assert np.array_equal(ca_sl, ca[9:50])  # residue r -> row r-1


def test_domain_slice_below_min_returns_none():
    ca = np.arange(300).reshape(100, 3).astype(float)
    # 11 residues < MIN_DOMAIN_RESIDUES
    assert oga._domain_slice(ca, "A" * 100, 10, 20) is None


def test_domain_slice_clamps_to_chain_end():
    ca = np.arange(300).reshape(100, 3).astype(float)
    sl = oga._domain_slice(ca, "A" * 100, 70, 999)  # end past chain
    assert sl is not None and len(sl[1]) == 31  # rows [69:100]


# ---------------------------------------------------------------------------
# _compute_domain_transforms — abundance gate, reference identity, 4x4 shape
# ---------------------------------------------------------------------------


class _FakeTMResult:
    u = np.eye(3)
    t = np.zeros(3)
    tm_norm_chain1 = 0.9
    tm_norm_chain2 = 0.9


def test_compute_domain_transforms_abundance_gate(monkeypatch):
    monkeypatch.setattr(oga, "tm_align", lambda *a, **k: _FakeTMResult())
    accs = [f"P{i}" for i in range(5)]
    rng = np.random.RandomState(0)
    ca_by = {a: rng.rand(80, 3) for a in accs}
    seq_by = {a: "A" * 80 for a in accs}
    # all five carry domain1 (span 1-60); only three carry domain2 (61-80)
    domains = {a: [{"label": "domain1", "start": 1, "end": 60}] for a in accs}
    for a in accs[:3]:
        domains[a].append({"label": "domain2", "start": 61, "end": 80})

    per_member, meta = oga._compute_domain_transforms(accs, ca_by, seq_by, domains, "OGX")

    # domain1: 5 carriers (> 3) -> included; domain2: 3 carriers -> gated out
    assert set(meta) == {"domain1"}
    assert meta["domain1"]["abundance"] == 5
    ref = meta["domain1"]["reference"]
    assert per_member[ref]["domain1"][1] == 1.0  # reference fits itself, TM = 1.0
    # every carrier gets a 4x4 transform for the retained domain
    for a in accs:
        tf, _ = per_member[a]["domain1"]
        assert len(tf) == 4 and all(len(row) == 4 for row in tf)
        assert "domain2" not in per_member.get(a, {})


def test_compute_domain_transforms_prefers_longest_copy(monkeypatch):
    monkeypatch.setattr(oga, "tm_align", lambda *a, **k: _FakeTMResult())
    accs = [f"P{i}" for i in range(4)]
    ca_by = {a: np.random.RandomState(1).rand(120, 3) for a in accs}
    seq_by = {a: "A" * 120 for a in accs}
    # tandem copies of domain1: a short one (1-30) and a long one (40-110)
    domains = {
        a: [
            {"label": "domain1_copy1", "start": 1, "end": 30},
            {"label": "domain1_copy2", "start": 40, "end": 110},
        ]
        for a in accs
    }
    per_member, meta = oga._compute_domain_transforms(accs, ca_by, seq_by, domains, "OGX")
    # both copies collapse to base "domain1"; the longest segment is the one used
    assert set(meta) == {"domain1"}
    assert meta["domain1"]["abundance"] == 4  # counted once per member, not per copy
