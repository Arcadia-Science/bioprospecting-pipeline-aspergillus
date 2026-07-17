"""Smoke tests for the patristic peripherality lib.

The heavy data (square distance matrices) lives on S3 in production; here we
just verify the MAD-z math and the per-(OG, domain, leaf) output shape on a
small synthetic matrix.
"""

from __future__ import annotations
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import patristic_peripherality as lib


@pytest.fixture
def local_cfg(tmp_path):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    return load_config(p)


def test_mad_z_constant_input_returns_zeros():
    """All-equal input has MAD=0 and SD=0 → fallback returns zeros."""
    assert np.allclose(lib._mad_z(np.array([5.0, 5.0, 5.0, 5.0])), 0.0)


def test_mad_z_obvious_outlier_gets_high_z():
    """One value far from the rest should get a meaningfully high |z| even
    when MAD=0 forces the SD fallback (which is what happens with mostly-
    identical input + one outlier)."""
    v = np.array([1.0, 1.0, 1.0, 1.0, 1.0, 10.0])
    z = lib._mad_z(v)
    assert abs(z[-1]) > 2.0  # SD fallback gives ~2.7
    assert all(abs(z[:-1]) < 1.0)


def test_compute_for_og_aggregates_domains(local_cfg, monkeypatch):
    """Given two synthetic patristic matrices (one per domain), the lib should
    return one long-form DataFrame with both domains stacked + per-leaf z."""
    # Domain 1: 20 leaves, one obvious outlier (the last leaf sits far from
    # the rest). 20 chosen because with N=5 + one extreme outlier the SD-z
    # fallback (MAD=0) is geometrically capped at z=sqrt(N-1)=2.0, which is
    # below DEFAULT_PATRISTIC_Z_THRESHOLD=3.5. N=20 gives z≈sqrt(19)≈4.36.
    n_leaves1 = 20
    leaves1 = [f"L{i}" for i in range(1, n_leaves1 + 1)]
    outlier_leaf = leaves1[-1]
    m1_arr = np.full((n_leaves1, n_leaves1), 0.1)
    np.fill_diagonal(m1_arr, 0.0)
    # Last column/row carries the outlier signal
    m1_arr[-1, :] = 5.0
    m1_arr[:, -1] = 5.0
    m1_arr[-1, -1] = 0.0
    m1 = pd.DataFrame(m1_arr, index=leaves1, columns=leaves1)
    # Domain 2: 4 leaves, evenly spaced (no outlier)
    leaves2 = ["L1", "L2", "L3", "L6"]
    m2 = pd.DataFrame(
        np.eye(4) * 0 + 0.2 - np.eye(4) * 0.2,
        index=leaves2,
        columns=leaves2,
    )

    # Mock domain discovery + matrix loading. compute_for_og now lists the
    # matrix directory rather than probing a fixed integer range, so we mock
    # `_find_domain_matrix_numbers` directly. The previous probe-loop mock
    # (fake_exists with domain1/domain2 substrings) is no longer used.
    def fake_load_matrix(uri):
        if "domain1" in str(uri):
            return m1
        if "domain2" in str(uri):
            return m2
        return None

    monkeypatch.setattr(lib, "_find_domain_matrix_numbers", lambda og, *, cfg: [1, 2])
    monkeypatch.setattr(lib, "_load_matrix", fake_load_matrix)

    df = lib.compute_for_og("OG0000001", cfg=local_cfg)
    assert not df.empty
    assert set(df["domain"]) == {"domain1", "domain2"}
    # Both domains' leaves are represented
    assert len(df) == len(leaves1) + len(leaves2)

    # In domain1, the engineered outlier leaf should be the highest |z|
    d1 = df[df["domain"] == "domain1"].set_index("leaf")
    top = d1["patristic_peripherality_z"].abs().idxmax()
    assert top == outlier_leaf
    assert bool(d1.loc[outlier_leaf, "is_patristic_outlier"]) is True


def test_compute_for_og_handles_multi_slot_domain_gaps(local_cfg, monkeypatch):
    """The previous probe-loop broke when two-or-more consecutive domain numbers
    were missing and then a higher-numbered domain existed (e.g. {1, 2, 6}).
    listdir-based discovery makes the gap irrelevant."""
    leaves = ["L1", "L2", "L3", "L4"]
    m = pd.DataFrame(np.eye(4) * 0.0 + 0.2 - np.eye(4) * 0.2, index=leaves, columns=leaves)

    def fake_load_matrix(uri):
        # Returns the same matrix for any requested domain (test only cares
        # that all the listed domains are reached).
        return m

    # Pretend the bucket lists domains 1, 2, AND 6 — the old probe loop
    # would have broken at d=3/4 and silently dropped domain 6.
    monkeypatch.setattr(lib, "_find_domain_matrix_numbers", lambda og, *, cfg: [1, 2, 6])
    monkeypatch.setattr(lib, "_load_matrix", fake_load_matrix)

    df = lib.compute_for_og("OG0000099", cfg=local_cfg)
    assert set(df["domain"]) == {"domain1", "domain2", "domain6"}
