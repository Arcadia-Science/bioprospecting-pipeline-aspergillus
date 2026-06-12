"""Tests for the tm_scores lib."""

from __future__ import annotations

import pytest

from aspergillus_bioutility.lib import tm_scores as lib


# ---------------------------------------------------------------------------
# parse_uniprot_acc
# ---------------------------------------------------------------------------

def test_parse_uniprot_acc_middle_pipe_field():
    assert lib.parse_uniprot_acc(
        "Aspergillus-fischeri_tr|A0A1U8QFC3|A1CZQ9-NEOFI"
    ) == "A0A1U8QFC3"


def test_parse_uniprot_acc_no_match_returns_none():
    assert lib.parse_uniprot_acc("no_pipes_here") is None
    assert lib.parse_uniprot_acc("only_one|pipe") is None


# ---------------------------------------------------------------------------
# pairwise_similarity
# ---------------------------------------------------------------------------

def test_pairwise_similarity_identical_sequences():
    s = "ACDEFGHIKLMNPQRSTVWY"
    r = lib.pairwise_similarity(s, s)
    assert r["column_identity"] == 1.0
    assert r["shorter_identity"] == 1.0
    # BLOSUM62 self-vs-self is 1.0 by construction
    assert r["blosum62_norm"] == pytest.approx(1.0, abs=1e-9)
    assert r["aligned_cols"] == len(s)
    assert r["both_residue_cols"] == len(s)


def test_pairwise_similarity_completely_different_sequences():
    a = "AAAAAAAAAA"
    b = "WWWWWWWWWW"
    r = lib.pairwise_similarity(a, b)
    assert r["column_identity"] == 0.0
    assert r["shorter_identity"] == 0.0
    # BLOSUM62 A/W is strongly negative, so blosum62_norm should be negative too
    assert r["blosum62_norm"] < 0.0


def test_pairwise_similarity_gap_in_one_seq_is_aligned_col():
    # 'A' vs '-' → aligned col (one side residue) but NOT a both-residue col
    a = "A-A"
    b = "AAA"
    r = lib.pairwise_similarity(a, b)
    assert r["aligned_cols"] == 3
    assert r["both_residue_cols"] == 2
    # Two matches over 3 aligned cols
    assert r["column_identity"] == pytest.approx(2 / 3)
    # Two matches over the shorter ungapped length (2)
    assert r["shorter_identity"] == 1.0


def test_pairwise_similarity_double_gap_is_dropped():
    # '-' vs '-' should not count as an aligned col
    a = "A-A"
    b = "A-A"
    r = lib.pairwise_similarity(a, b)
    assert r["aligned_cols"] == 2
    assert r["both_residue_cols"] == 2


def test_pairwise_similarity_mismatched_lengths_raises():
    with pytest.raises(ValueError, match="same aligned length"):
        lib.pairwise_similarity("AAA", "AAAA")


# ---------------------------------------------------------------------------
# pairwise_tm_detailed — only the unhappy paths can be unit-tested without
# real PDB inputs; the happy path is exercised by the legacy-data validation.
# ---------------------------------------------------------------------------

def test_pairwise_tm_returns_none_on_missing_pdb(tmp_path):
    fake_a = tmp_path / "ghost_a.pdb"
    fake_b = tmp_path / "ghost_b.pdb"
    # PDBParser raises when the file doesn't exist → our wrapper returns None
    assert lib.pairwise_tm_detailed(fake_a, fake_b) is None
