"""Smoke tests for the structural peripherality lib.

We don't run real TM-align (slow + requires actual PDBs) — we mock the
pairwise TM-score so the test verifies the algorithm + output shape.
"""

from __future__ import annotations
from pathlib import Path

import numpy as np
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import structural_peripherality as lib


@pytest.fixture
def local_cfg(tmp_path):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    return load_config(p)


def test_mad_z_matches_patristic_implementation():
    """Same Iglewicz-Hoaglin helper as the other modalities."""
    v = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 10.0])
    z = lib._mad_z(v)
    assert abs(z[-1]) > 2.0


def test_compute_for_domain_flags_low_tm_member(local_cfg, monkeypatch, tmp_path):
    """A member whose pairwise TM to every other member is much lower than
    the rest of the domain should get a high positive
    `structural_peripherality_z` and `is_structural_outlier == True`.

    Uses 20 members rather than 10 because with N=10 + a single outlier the
    bulk's per-member values are all identical -> MAD=0 -> SD-fallback z is
    mathematically capped at 3.0 (a property of the geometry, not the gap
    size), which sits below the 3.5 outlier threshold."""
    n_members = 20
    outlier_acc = f"A{n_members - 1}"
    members = [(f"A{i}", f"s3://fake/A{i}.pdb") for i in range(n_members)]

    def fake_tm(pdb_a, pdb_b):
        if outlier_acc in str(pdb_a) or outlier_acc in str(pdb_b):
            return 0.4
        return 0.9

    def fake_download(uri, dest, *, cfg):
        # Create empty placeholder so subsequent _tm_score has a real Path.
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.touch()
        return dest

    monkeypatch.setattr(lib, "_tm_score", fake_tm)
    monkeypatch.setattr(lib, "_download_pdb_to", fake_download)

    # The full pair-detail worker calls into tm_scores.pairwise_tm_detailed,
    # not the scalar `_tm_score`. Patch the detailed version too so the test
    # doesn't need real PDBs.
    def fake_tm_detailed(pdb_a, pdb_b):
        is_outlier = outlier_acc in str(pdb_a) or outlier_acc in str(pdb_b)
        score = 0.4 if is_outlier else 0.9
        return {
            "tm_norm_chain1": score, "tm_norm_chain2": score,
            "tm_avg": score, "rmsd": 1.5,
        }

    monkeypatch.setattr(
        "aspergillus_bioutility.lib.tm_scores.pairwise_tm_detailed", fake_tm_detailed
    )

    # `compute_for_domain` also tries to fetch the MAFFT alignment from S3
    # to compute sequence-identity. Stub it out to None — the seq-identity
    # columns will be NaN, which is fine for this test.
    monkeypatch.setattr(lib, "_load_domain_alignment", lambda *a, **k: None)

    workdir = tmp_path / "workdir"
    workdir.mkdir()
    peri_df, pairs_df = lib.compute_for_domain(
        "OG0000001", "domain1", members, workdir, cfg=local_cfg, threads=1,
    )
    assert not peri_df.empty
    assert len(peri_df) == n_members
    # The outlier should be the structural-peripherality outlier
    a_outlier = peri_df[peri_df["accession"] == outlier_acc].iloc[0]
    assert bool(a_outlier["is_structural_outlier"]) is True
    assert a_outlier["structural_peripherality_z"] >= lib.DEFAULT_STRUCTURAL_Z_THRESHOLD
    # Outlier's mean TM = 0.4 (aligns to N-1 others at 0.4 each).
    assert a_outlier["mean_tm"] < 0.5
    rest = peri_df[peri_df["accession"] != outlier_acc]
    assert (rest["mean_tm"] > 0.8).all()
    # Per-pair CSV: N choose 2
    assert len(pairs_df) == n_members * (n_members - 1) // 2
    assert {"orthogroup", "domain_label", "acc_a", "acc_b",
            "tm_norm_chain1", "tm_norm_chain2", "tm_avg", "rmsd"} <= set(pairs_df.columns)


def test_compute_for_domain_emits_nan_rows_when_too_few_members(local_cfg, tmp_path):
    """Below MIN_MEMBERS the per-domain function emits one row per member
    with z=NaN + is_structural_outlier=False so the protein remains visible
    in the cross-modality outer join (matching patristic_peripherality's
    convention). The pairs CSV is still empty — no TM-align with <MIN."""
    members = [("A", "s3://fake/A.pdb"), ("B", "s3://fake/B.pdb")]  # only 2
    peri_df, pairs_df = lib.compute_for_domain(
        "OG0000001", "domain1", members, tmp_path, cfg=local_cfg,
    )
    assert len(peri_df) == 2
    assert peri_df["structural_peripherality_z"].isna().all()
    assert (~peri_df["is_structural_outlier"]).all()
    assert pairs_df.empty


def test_length_window_matches_domain_properties_convention():
    """Window is mean +/- (N_SD * SD + PAD_AA). Tolerates n=1 by collapsing
    to a zero-width window around the single value (no outliers possible)."""
    lengths = [100, 102, 98, 101, 99, 100, 200]  # last is a clear outlier
    mean, std, lo, hi = lib._length_window(lengths)
    assert lo < mean < hi
    # The 200 should sit outside; the cluster around ~100 should sit inside.
    assert not (lo <= 200 <= hi)
    assert lo <= 100 <= hi


def test_compute_for_domain_flags_length_outliers_in_pairs(local_cfg, monkeypatch, tmp_path):
    """The pair CSV gains outlier_a / outlier_b / outlier_pair columns from the
    ungapped MSA lengths. The PERIPHERALITY computation itself still uses
    every pair (legacy behaviour); only the flag is added for downstream
    plotting / triage."""
    members = [(f"A{i}", f"s3://fake/A{i}.pdb") for i in range(10)]

    # Alignment lengths: A0..A8 ~ 100 aa, A9 = 500 aa. With 9 tight members
    # + 1 extreme outlier the SD-based window cleanly excludes the outlier.
    fake_align = {
        "A0": "A" * 100, "A1": "A" * 100, "A2": "A" * 101,
        "A3": "A" * 99, "A4": "A" * 100, "A5": "A" * 100,
        "A6": "A" * 101, "A7": "A" * 99, "A8": "A" * 100,
        "A9": "A" * 500,
    }
    # Pad to the same MSA width so pairwise_similarity can compute columns.
    width = max(len(s) for s in fake_align.values())
    fake_align = {acc: s + "-" * (width - len(s)) for acc, s in fake_align.items()}
    monkeypatch.setattr(lib, "_load_domain_alignment", lambda *a, **k: fake_align)

    def fake_download(uri, dest, *, cfg):
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.touch()
        return dest
    monkeypatch.setattr(lib, "_download_pdb_to", fake_download)

    def fake_tm_detailed(pdb_a, pdb_b):
        return {"tm_norm_chain1": 0.8, "tm_norm_chain2": 0.8,
                "tm_avg": 0.8, "rmsd": 1.0}
    monkeypatch.setattr(
        "aspergillus_bioutility.lib.tm_scores.pairwise_tm_detailed", fake_tm_detailed
    )

    workdir = tmp_path / "workdir"
    workdir.mkdir()
    peri_df, pairs_df = lib.compute_for_domain(
        "OG0000001", "domain1", members, workdir, cfg=local_cfg, threads=1,
    )
    assert not pairs_df.empty
    expected_cols = {"outlier_a", "outlier_b", "outlier_pair",
                     "length_mean", "length_std"}
    assert expected_cols <= set(pairs_df.columns)
    # A9 (length 500) must be flagged in every pair it participates in.
    a9_pairs = pairs_df[(pairs_df["acc_a"] == "A9") | (pairs_df["acc_b"] == "A9")]
    assert (a9_pairs["outlier_pair"].astype(bool)).all()
    # Pairs that don't include A9 must NOT be flagged.
    non_a9 = pairs_df[(pairs_df["acc_a"] != "A9") & (pairs_df["acc_b"] != "A9")]
    assert (~non_a9["outlier_pair"].astype(bool)).all()
    # The peripherality (per-member) table should ALSO include the length-stats
    # signal so downstream callers can see at a glance how many valid members
    # contributed to the MAD-z baseline. The flag itself lives in the pair CSV
    # (one length-outlier member taints every pair it participates in), but the
    # per-member table is where triage joins on accession.
    assert "n_valid_members" in peri_df.columns
    assert peri_df["n_valid_members"].notna().all()
    # All 10 members had successful TM-align in the mock -> n_valid_members == 10.
    assert (peri_df["n_valid_members"] == 10).all()
