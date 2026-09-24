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


def test_dual_z_adds_a_rescaled_column_without_moving_the_original(local_cfg, monkeypatch):
    """The rescale is ADDITIVE: `patristic_peripherality_z` must stay bit-identical
    to MAD-z of the raw `mean_dist`, and the sqrt scale must land in a SECOND
    column. Overwriting the original is the one mistake the design exists to
    prevent, and a passing suite would not otherwise catch it."""
    # An additive distance matrix d[i,j] = b[i] + b[j] gives every leaf a
    # DISTINCT mean_dist with real spread, so the MAD is non-zero and `raw` and
    # `sqrt` genuinely disagree. A matrix of tied distances would send `_mad_z`
    # down its SD fallback, where the two scales collapse onto the same answer
    # and the test would prove nothing.
    n = 20
    leaves = [f"L{i}" for i in range(1, n + 1)]
    b = np.linspace(0.05, 0.6, n)
    b[-1] = 4.0  # one genuinely distant leaf
    arr = b[:, None] + b[None, :]
    np.fill_diagonal(arr, 0.0)
    m = pd.DataFrame(arr, index=leaves, columns=leaves)

    monkeypatch.setattr(lib, "_find_domain_matrix_numbers", lambda og, *, cfg: [1])
    monkeypatch.setattr(lib, "_load_matrix", lambda uri: m)
    df = lib.compute_for_og("OG0000001", cfg=local_cfg).set_index("leaf")

    # Recompute both independently from the persisted raw statistic.
    dist = df["mean_dist"].to_numpy(float)
    expected_old = lib._mad_z(dist)
    expected_new = lib._mad_z(np.sqrt(dist))

    assert np.allclose(df["patristic_peripherality_z"].to_numpy(float), expected_old)
    assert np.allclose(df["patristic_peripherality_z_rescaled"].to_numpy(float), expected_new)
    # The two columns must actually differ, or the test proves nothing.
    assert not np.allclose(
        df["patristic_peripherality_z"].to_numpy(float),
        df["patristic_peripherality_z_rescaled"].to_numpy(float),
    )
    # Purely subtractive: the rescale may never GAIN a flag.
    gained = df["is_patristic_outlier_rescaled"] & ~df["is_patristic_outlier"]
    assert not gained.any()


def test_patristic_z_input_scales_are_monotone_and_pass_nan():
    """All three options must agree on the ORDER of leaves and differ only in
    spacing — that is what makes the rescale a re-standardisation rather than a
    different ranking."""
    v = np.array([0.01, 0.25, 1.0, 4.0, np.nan])
    for scale in ("raw", "sqrt", "log"):
        out = lib._patristic_z_input(v, scale=scale)
        assert np.isnan(out[-1]), f"{scale} must pass NaN through"
        finite = out[:-1]
        assert np.all(np.diff(finite) > 0), f"{scale} must be monotone increasing"
    with pytest.raises(ValueError):
        lib._patristic_z_input(v, scale="nope")


def test_raw_is_unclipped_so_the_original_z_is_exact_by_construction():
    """The `raw` branch must be the exact `mean_dist` the z was always computed
    from. Same regression as structural's `neg_tm`: the clip sat before the
    branch and silently touched the column the additive design promises to leave
    alone."""
    d = np.array([0.0, 1e-15, 0.25, 4.0])
    assert np.array_equal(lib._patristic_z_input(d, scale="raw"), d)
    # sqrt needs no clip either — the root of a non-negative is always defined.
    assert np.allclose(lib._patristic_z_input(d, scale="sqrt"), np.sqrt(d))
    # log still clips, because log(0) is -inf.
    assert np.all(np.isfinite(lib._patristic_z_input(d, scale="log")))
