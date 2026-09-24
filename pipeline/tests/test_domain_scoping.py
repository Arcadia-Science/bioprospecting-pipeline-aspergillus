"""Unit tests for the pure conservation / divergent-column building blocks that
feed the divergent CSV, including the persisted physchem-divergence columns."""

from __future__ import annotations

import asp_core as ac
from aspergillus_bioutility.lib import domain_scoping as ds


def test_conservation_profile_basic():
    profile = ds._conservation_profile(["DDDD", "DDDD", "DDKD"])
    assert profile[0]["consensus"] == "D" and profile[0]["conservation"] == 1.0
    col2 = profile[2]
    assert col2["consensus"] == "D"
    assert col2["conservation"] == 2 / 3


def test_divergent_positions_feed_persisted_physchem_columns():
    """A charge-flip at a background-conserved column is a divergent hit whose
    consensus_aa/target_aa drive the persisted grantham/driver_divergence."""
    alignment = {"m1": "DDDD", "m2": "DDDD", "m3": "DDDD", "tgt": "DDKD"}
    hits = ds._divergent_for_target(alignment, "tgt", 0.9)
    assert hits, "expected a divergent-conserved position"
    hit = next(h for h in hits if h["target_aa"] == "K")
    assert hit["consensus_aa"] == "D"

    phys = ac.physchem_divergence(hit["consensus_aa"], hit["target_aa"])
    assert phys["grantham"] is not None and phys["grantham"] > 0
    assert phys["driver_divergence"] is not None and phys["driver_divergence"] > 0


def test_empty_hits_persist_bounds_and_skip_only_complete_outputs(tmp_path, monkeypatch):
    import pandas as pd
    from aspergillus_bioutility.config import load_config

    cfg = load_config()
    monkeypatch.setattr(ds, "find_domain_fastas", lambda *a, **k: [(1, "unused")])
    for name in (
        "domain_conservation",
        "domain_divergent_positions",
        "domain_structural_conservation",
        "domain_structural_divergent",
    ):
        monkeypatch.setattr(
            ds.paths, name, lambda *a, _name=name, **k: str(tmp_path / (_name + ".csv"))
        )
    calls = []

    def compute(*args):
        calls.append(1)
        return ([{"alignment_col": 0}], [], [{"alignment_col": 0}], [])

    monkeypatch.setattr(ds, "_process_one_domain", compute)
    ds.process_orthogroup("OG1", cfg=cfg)
    div = tmp_path / "domain_divergent_positions.csv"
    struct = tmp_path / "domain_structural_divergent.csv"
    assert pd.read_csv(div).empty and pd.read_csv(struct).empty
    assert pd.read_csv(str(div) + ".meta.csv").iloc[0].conservation_min == min(
        cfg.analysis.thresholds.domain_scoping.conservation
    )
    assert (
        pd.read_csv(str(struct) + ".meta.csv").iloc[0].min_deviation
        == cfg.analysis.thresholds.domain_scoping.struct_dev_min
    )
    ds.process_orthogroup("OG1", cfg=cfg)
    assert len(calls) == 1
    (tmp_path / "domain_divergent_positions.csv.meta.csv").unlink()
    ds.process_orthogroup("OG1", cfg=cfg)
    assert len(calls) == 2
