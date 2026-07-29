"""Tests for the MSA-complexity step (lib/msa_complexity.py).

Covers the per-OG metric row, the S3-write/skip-read-back contract, the
too-few-seqs guard, and the corpus-relative composite computed at aggregate
time (which MUST NOT be computed per-OG).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import domain_common as ds
from aspergillus_bioutility.lib import msa_complexity as mc

# A tiny, well-formed aligned FASTA: 4 seqs x 6 cols, one gap, one variable col.
_MSA = ">a\nMKVLAG\n" ">b\nMKVLAG\n" ">c\nMK-LAG\n" ">d\nMKVLAC\n"


def _write_msa(tmp_path, text=_MSA, name="OG0000001_famsa.fa"):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


def test_load_and_metrics_shape(tmp_path):
    uri = _write_msa(tmp_path)
    ids, encoded = mc.load_msa_as_array(uri)
    assert ids == ["a", "b", "c", "d"]
    assert encoded.shape == (4, 6)
    row = mc.aggregate_msa("OG0000001", uri, encoded, 0.2, 0.8, 0.5, 200)
    assert row["orthogroup"] == "OG0000001"
    assert row["n_seqs"] == 4
    assert row["n_cols"] == 6
    # one gap out of 24 cells
    assert row["overall_gap_fraction"] == pytest.approx(1 / 24)
    # composite MUST NOT be present at the per-OG level
    assert "composite_difficulty" not in row
    assert "composite_zscore" not in row


def test_compute_for_og_too_few_seqs_returns_none(tmp_path, monkeypatch):
    uri = _write_msa(tmp_path, text=">a\nMKVL\n>b\nMK-L\n", name="OG0000009_famsa.fa")
    monkeypatch.setattr(ds, "msa_uri_for_orthogroup", lambda og, *, cfg: uri)
    assert mc.compute_for_og("OG0000009", cfg=load_config()) is None


def test_process_orthogroup_writes_then_skips(tmp_path, monkeypatch):
    uri = _write_msa(tmp_path)
    out = tmp_path / "out" / "OG0000001_msa_complexity.csv"
    monkeypatch.setattr(ds, "msa_uri_for_orthogroup", lambda og, *, cfg: uri)
    monkeypatch.setattr(paths, "msa_complexity", lambda og, *, cfg=None: str(out))

    first = mc.process_orthogroup("OG0000001", cfg=None)
    assert first["status"] == "ok"
    assert first["skipped"] is False
    assert first["paths_written"] == [str(out)]
    assert first["n_seqs"] == 4
    assert out.exists()

    # Second call: skip-if-exists, but the metric row is READ BACK so the
    # fragment still carries the metrics for the aggregate.
    second = mc.process_orthogroup("OG0000001", cfg=None)
    assert second["status"] == "already_done"
    assert second["skipped"] is True
    assert second["paths_written"] == []
    assert second["n_seqs"] == 4
    assert second["orthogroup"] == "OG0000001"

    # force re-computes.
    third = mc.process_orthogroup("OG0000001", cfg=None, force=True)
    assert third["status"] == "ok"


def test_process_orthogroup_too_few_seqs(tmp_path, monkeypatch):
    uri = _write_msa(tmp_path, text=">a\nMKVL\n>b\nMK-L\n", name="OG0000009_famsa.fa")
    out = tmp_path / "OG0000009_msa_complexity.csv"
    monkeypatch.setattr(ds, "msa_uri_for_orthogroup", lambda og, *, cfg: uri)
    monkeypatch.setattr(paths, "msa_complexity", lambda og, *, cfg=None: str(out))
    res = mc.process_orthogroup("OG0000009", cfg=None)
    assert res["status"] == "too_few_seqs"
    assert res["paths_written"] == []
    assert not out.exists()


def test_compute_composite_corpus_relative():
    # Two OGs: one clearly harder (high entropy/gap/length_cv, low identity).
    easy = {
        "orthogroup": "OG_easy",
        "mean_entropy_norm": 0.1,
        "overall_gap_fraction": 0.05,
        "length_cv": 0.1,
        "mean_pairwise_identity": 0.9,
    }
    hard = {
        "orthogroup": "OG_hard",
        "mean_entropy_norm": 0.9,
        "overall_gap_fraction": 0.5,
        "length_cv": 0.8,
        "mean_pairwise_identity": 0.2,
    }
    out = mc.compute_composite(pd.DataFrame([easy, hard])).set_index("orthogroup")
    assert out.loc["OG_hard", "composite_difficulty"] > out.loc["OG_easy", "composite_difficulty"]
    # z-scores are symmetric for 2 rows.
    assert out.loc["OG_hard", "composite_zscore"] == pytest.approx(1.0)
    assert out.loc["OG_easy", "composite_zscore"] == pytest.approx(-1.0)


def test_compute_composite_renormalizes_over_present_components():
    # A row with NaN pairwise identity should still get a composite from the
    # other 3 components (weights renormalized) — not NaN.
    rows = [
        {
            "orthogroup": "OG1",
            "mean_entropy_norm": 0.4,
            "overall_gap_fraction": 0.2,
            "length_cv": 0.3,
            "mean_pairwise_identity": np.nan,
        },
        {
            "orthogroup": "OG2",
            "mean_entropy_norm": 0.6,
            "overall_gap_fraction": 0.3,
            "length_cv": 0.5,
            "mean_pairwise_identity": 0.4,
        },
    ]
    out = mc.compute_composite(pd.DataFrame(rows)).set_index("orthogroup")
    assert np.isfinite(out.loc["OG1", "composite_difficulty"])


def test_aggregate_index_concats_and_adds_composite(tmp_path):
    # Two per-OG fragments (full metric rows, as written by process_orthogroup).
    def _frag(og, ent, gap, cv, pid):
        row = {
            "orthogroup": og,
            "status": "ok",
            "n_seqs": 10,
            "mean_entropy_norm": ent,
            "overall_gap_fraction": gap,
            "length_cv": cv,
            "mean_pairwise_identity": pid,
        }
        p = tmp_path / f"{og}.csv"
        pd.DataFrame([row]).to_csv(p, index=False)
        return p

    frags = [_frag("OG0000001", 0.2, 0.1, 0.2, 0.8), _frag("OG0000002", 0.8, 0.4, 0.7, 0.3)]
    target = tmp_path / "msa_complexity_index.csv"
    mc.aggregate_index(frags, target, ["OG0000001", "OG0000002"])

    df = pd.read_csv(target)
    assert set(df["orthogroup"]) == {"OG0000001", "OG0000002"}
    assert "composite_difficulty" in df.columns
    assert "composite_zscore" in df.columns
    # sorted hardest-first
    assert df.iloc[0]["orthogroup"] == "OG0000002"
