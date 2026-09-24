"""Smoke tests for the structural peripherality lib.

We don't run real TM-align (slow + requires actual PDBs) — we mock the
pairwise TM-score so the test verifies the algorithm + output shape.
"""

from __future__ import annotations
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import structural_peripherality as lib
from aspergillus_bioutility.lib.structure_comparison import TMComparison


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

    def fake_download(uri, dest, *, cfg):
        # Create empty placeholder so subsequent TM-align workers see a real Path.
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.touch()
        return dest

    monkeypatch.setattr(lib, "_download_pdb_to", fake_download)

    # The all-vs-all TM now runs through structure_comparison.all_vs_all_tm
    # (imported into this module's namespace); patch it so the test doesn't
    # need real PDBs. It returns one (i, j, TMComparison) per upper-triangle
    # pair, in combinations order, exactly as the real harness does.
    def fake_all_vs_all(pdb_paths, threads=1, want_transform=False):
        rows = []
        for i, j in combinations(range(len(pdb_paths)), 2):
            is_outlier = outlier_acc in str(pdb_paths[i]) or outlier_acc in str(pdb_paths[j])
            score = 0.4 if is_outlier else 0.9
            rows.append((i, j, TMComparison(score, score, score, 1.5)))
        return rows

    monkeypatch.setattr(lib, "all_vs_all_tm", fake_all_vs_all)

    # `compute_for_domain` also tries to fetch the MAFFT alignment from S3
    # to compute sequence-identity. Stub it out to None — the seq-identity
    # columns will be NaN, which is fine for this test.
    monkeypatch.setattr(lib, "_load_domain_alignment", lambda *a, **k: None)

    workdir = tmp_path / "workdir"
    workdir.mkdir()
    peri_df, pairs_df = lib.compute_for_domain(
        "OG0000001",
        "domain1",
        members,
        workdir,
        cfg=local_cfg,
        threads=1,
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
    assert {
        "orthogroup",
        "domain_label",
        "acc_a",
        "acc_b",
        "tm_norm_chain1",
        "tm_norm_chain2",
        "tm_avg",
        "rmsd",
    } <= set(pairs_df.columns)


def test_compute_for_domain_emits_nan_rows_when_too_few_members(local_cfg, tmp_path):
    """Below MIN_MEMBERS the per-domain function emits one row per member
    with z=NaN + is_structural_outlier=False so the protein remains visible
    in the cross-modality outer join (matching patristic_peripherality's
    convention). The pairs CSV is still empty — no TM-align with <MIN."""
    members = [("A", "s3://fake/A.pdb"), ("B", "s3://fake/B.pdb")]  # only 2
    peri_df, pairs_df = lib.compute_for_domain(
        "OG0000001",
        "domain1",
        members,
        tmp_path,
        cfg=local_cfg,
    )
    assert len(peri_df) == 2
    assert peri_df["structural_peripherality_z"].isna().all()
    assert (~peri_df["is_structural_outlier"]).all()
    assert pairs_df.empty


def test_length_window_matches_domain_properties_convention():
    """Window is mean +/- (N_SD * SD + PAD_AA). Tolerates n=1 by collapsing
    to a zero-width window around the single value (no outliers possible)."""
    lengths = [100, 102, 98, 101, 99, 100, 200]  # last is a clear outlier
    mean, std, lo, hi = lib._length_window(lengths, 2.0, 5)
    assert lo < mean < hi
    # The 200 should sit outside; the cluster around ~100 should sit inside.
    assert not (lo <= 200 <= hi)
    assert lo <= 100 <= hi


def test_compute_for_domain_flags_length_outliers_in_pairs(local_cfg, monkeypatch, tmp_path):
    """Length outliers receive two consistent signals:

    1. The all-vs-all pair CSV flags every pair they participate in
       (`outlier_a` / `outlier_b` / `outlier_pair`) for downstream
       per-pair analyses that want to keep them.
    2. The per-member peripherality CSV EXCLUDES them from MAD-z —
       `length_filtered=True`, z=NaN, `is_structural_outlier=False`,
       and `n_valid_members` reflects the length-filtered population.
       TM-align is too length-sensitive to leave size outliers in the
       baseline (they'd score low against the bulk regardless of structural
       similarity, dragging the median TM down and turning every size
       outlier into a structural outlier).
    """
    members = [(f"A{i}", f"s3://fake/A{i}.pdb") for i in range(10)]

    # Alignment lengths: A0..A8 ~ 100 aa, A9 = 500 aa. With 9 tight members
    # + 1 extreme outlier the SD-based window cleanly excludes the outlier.
    fake_align = {
        "A0": "A" * 100,
        "A1": "A" * 100,
        "A2": "A" * 101,
        "A3": "A" * 99,
        "A4": "A" * 100,
        "A5": "A" * 100,
        "A6": "A" * 101,
        "A7": "A" * 99,
        "A8": "A" * 100,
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

    def fake_all_vs_all(pdb_paths, threads=1, want_transform=False):
        return [
            (i, j, TMComparison(0.8, 0.8, 0.8, 1.0))
            for i, j in combinations(range(len(pdb_paths)), 2)
        ]

    monkeypatch.setattr(lib, "all_vs_all_tm", fake_all_vs_all)

    workdir = tmp_path / "workdir"
    workdir.mkdir()
    peri_df, pairs_df = lib.compute_for_domain(
        "OG0000001",
        "domain1",
        members,
        workdir,
        cfg=local_cfg,
        threads=1,
    )
    assert not pairs_df.empty
    expected_cols = {"outlier_a", "outlier_b", "outlier_pair", "length_mean", "length_std"}
    assert expected_cols <= set(pairs_df.columns)
    # A9 (length 500) must be flagged in every pair it participates in.
    a9_pairs = pairs_df[(pairs_df["acc_a"] == "A9") | (pairs_df["acc_b"] == "A9")]
    assert (a9_pairs["outlier_pair"].astype(bool)).all()
    # Pairs that don't include A9 must NOT be flagged.
    non_a9 = pairs_df[(pairs_df["acc_a"] != "A9") & (pairs_df["acc_b"] != "A9")]
    assert (~non_a9["outlier_pair"].astype(bool)).all()
    # The peripherality (per-member) table reflects the length-outlier
    # exclusion. n_valid_members is the size of the MAD-z baseline AFTER
    # dropping length outliers — 9 here, not 10, because A9 (500 aa) sits
    # outside the mean ± (2·SD + 5 aa) window the other members define.
    assert {"n_valid_members", "length_filtered"} <= set(peri_df.columns)
    assert peri_df["n_valid_members"].notna().all()
    assert (peri_df["n_valid_members"] == 9).all()
    # A9 row: flagged as length_filtered, z is NaN, not an outlier.
    a9_row = peri_df[peri_df["accession"] == "A9"].iloc[0]
    assert bool(a9_row["length_filtered"]) is True
    assert pd.isna(a9_row["structural_peripherality_z"])
    assert bool(a9_row["is_structural_outlier"]) is False
    # Every other row: length_filtered False, and z is finite (since the mock
    # gives every pair tm_avg=0.8 -> every kept member has mean_tm=0.8 -> MAD
    # is 0 and _mad_z falls back to a non-trivial finite value).
    non_a9 = peri_df[peri_df["accession"] != "A9"]
    assert (~non_a9["length_filtered"].astype(bool)).all()


def test_domain_pdb_uris_skips_structureless_members(local_cfg, monkeypatch):
    """Members marked has_structure=False in the manifest (taxa with no AlphaFold
    model, placed into the sequence modalities by projection) must NOT be
    enumerated for PDB download — otherwise they 404 and seed all-NaN TM rows."""
    import io
    from contextlib import contextmanager

    manifest = (
        "accession\tdomain_label\tstart\tend\tlength\thas_structure\tsource\n"
        "STRUCT1\tdomain1\t1\t100\t100\tTrue\tTED_high\n"
        "STRUCT2\tdomain1\t1\t100\t100\tTrue\tTED_high\n"
        "Aspergillus-spHF37_RMJ1\tdomain1\t1\t100\t100\tFalse\tTED_high_hmmproj\n"
    )

    @contextmanager
    def fake_open(uri, mode="r"):
        yield io.StringIO(manifest)

    monkeypatch.setattr(lib.bio_io, "open_for_read", fake_open)
    out = lib._domain_pdb_uris_for_og("OG_TEST", cfg=local_cfg)
    accs = {acc for lst in out.values() for acc, _ in lst}
    assert accs == {"STRUCT1", "STRUCT2"}
    assert "Aspergillus-spHF37_RMJ1" not in accs


def test_domain_pdb_uris_skips_ambiguous_segments(local_cfg, monkeypatch):
    """fold-CATH supersplit flags mis-tiled chunks `ambiguous=True`; the structural step
    must not enumerate their (unwritten) PDBs — same rationale as the has_structure skip."""
    import io
    from contextlib import contextmanager

    manifest = (
        "accession\tdomain_label\tstart\tend\tlength\thas_structure\tsource\tambiguous\n"
        "A\tdomain1\t1\t150\t150\tTrue\tfoldseek_cath\tFalse\n"
        "B\tdomain1\t1\t150\t150\tTrue\tfoldseek_cath\tFalse\n"
        "C\tdomain1\t1\t400\t400\tTrue\tfoldseek_cath\tTrue\n"  # spans 2 slots -> excluded
    )

    @contextmanager
    def fake_open(uri, mode="r"):
        yield io.StringIO(manifest)

    monkeypatch.setattr(lib.bio_io, "open_for_read", fake_open)
    out = lib._domain_pdb_uris_for_og("OG_TEST", cfg=local_cfg)
    accs = {acc for lst in out.values() for acc, _ in lst}
    assert accs == {"A", "B"}
    assert "C" not in accs


def test_dual_z_adds_a_rescaled_column_without_moving_the_original(
    local_cfg, monkeypatch, tmp_path
):
    """The rescale is ADDITIVE: `structural_peripherality_z` must stay bit-identical
    to MAD-z of `-mean_tm`, and the log1m scale must land in a SECOND column.

    Overwriting the original is the one mistake the additive design exists to
    prevent, and it is exactly the mistake a passing suite would NOT otherwise
    catch — the old branch's rescale replaced the z and every test still passed.
    """
    import numpy as np

    # Distinct per-member TMs crowded against the cap, plus one divergent member.
    # Spread matters: with tied values `_mad_z` falls back to SD, where `neg_tm`
    # and `log1m` collapse onto the same answer and the test would prove nothing.
    n_members = 20
    members = [(f"A{i}", f"s3://fake/A{i}.pdb") for i in range(n_members)]
    per_member_tm = {f"A{i}": 0.99 - 0.004 * i for i in range(n_members)}
    per_member_tm[f"A{n_members - 1}"] = 0.45  # the divergent one

    def fake_download(uri, dest, *, cfg):
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.touch()
        return dest

    def fake_all_vs_all(pdb_paths, threads=1, want_transform=False):
        rows = []
        for i, j in combinations(range(len(pdb_paths)), 2):
            # Sliced domain PDBs are named `{accession}_{domain_label}.pdb`.
            ai = Path(str(pdb_paths[i])).stem.split("_")[0]
            aj = Path(str(pdb_paths[j])).stem.split("_")[0]
            score = min(per_member_tm[ai], per_member_tm[aj])
            rows.append((i, j, TMComparison(score, score, score, 1.5)))
        return rows

    monkeypatch.setattr(lib, "_download_pdb_to", fake_download)
    monkeypatch.setattr(lib, "all_vs_all_tm", fake_all_vs_all)
    monkeypatch.setattr(lib, "_load_domain_alignment", lambda *a, **k: None)

    workdir = tmp_path / "workdir"
    workdir.mkdir()
    peri_df, _ = lib.compute_for_domain(
        "OG0000001", "domain1", members, workdir, cfg=local_cfg, threads=1
    )

    scored = peri_df["structural_peripherality_z"].notna()
    tm = peri_df.loc[scored, "mean_tm"].to_numpy(float)
    expected_old = lib._mad_z(-tm)
    expected_new = lib._mad_z(np.log(1.0 - tm))

    assert np.allclose(
        peri_df.loc[scored, "structural_peripherality_z"].to_numpy(float), expected_old
    )
    assert np.allclose(
        peri_df.loc[scored, "structural_peripherality_z_rescaled"].to_numpy(float), expected_new
    )
    # The two columns must actually differ, or the fixture is not exercising it.
    assert not np.allclose(expected_old, expected_new)
    # Purely subtractive: the rescale may never GAIN a flag.
    gained = peri_df["is_structural_outlier_rescaled"] & ~peri_df["is_structural_outlier"]
    assert not gained.any()


def test_structural_z_input_scales_are_monotone_and_handle_the_tm_cap():
    """Both scales must be monotone DECREASING in mean_tm (low TM = peripheral),
    and the clip must keep an exact TM of 1.0 — which TM-align does return for
    identical structures — from producing log(0) = -inf."""
    import numpy as np

    v = np.array([0.30, 0.60, 0.90, 1.0, np.nan])
    for scale in ("neg_tm", "log1m"):
        out = lib._structural_z_input(v, scale=scale)
        assert np.isnan(out[-1]), f"{scale} must pass NaN through"
        finite = out[:-1]
        assert np.all(np.isfinite(finite)), f"{scale} must stay finite at TM=1.0"
        assert np.all(np.diff(finite) < 0), f"{scale} must be monotone decreasing"
    with pytest.raises(ValueError):
        lib._structural_z_input(v, scale="nope")


def test_neg_tm_is_unclipped_so_the_original_z_is_exact_by_construction():
    """The original-scale branch must be the EXACT arithmetic the z was always
    computed with — `-mean_tm`, with no clip.

    Regression. The clip was applied before the branch, so it also touched
    `neg_tm`, whose predecessor (`_mad_z(-mean_tms)`) never clipped. It happened
    to bind on no row of the current corpus (max mean_tm 0.9996), which is why
    verification passed — but TM-align returns exactly 1.0 for identical
    structures, and in a MAD-collapsed family a 1e-6 shift is not small next to
    the divisor. "No existing column changes value" has to hold by construction,
    not by which corpus is in front of us.
    """
    import numpy as np

    tm = np.array([1.0, 0.9999999, 0.5, 0.0])
    assert np.array_equal(lib._structural_z_input(tm, scale="neg_tm"), -tm)
    # The rescaled branch still clips, because log(0) is -inf.
    assert np.all(np.isfinite(lib._structural_z_input(tm)))


def test_copy_pair_tables_preserve_family_identity(local_cfg, monkeypatch):
    writes = {}
    monkeypatch.setattr(lib.bio_io, "exists", lambda uri: False)
    monkeypatch.setattr(
        lib,
        "_domain_pdb_uris_for_og",
        lambda *a, **k: {"domain1": [("P1", "a")], "domain1_copy2": [("P1", "b")]},
    )

    def compute(og, label, *a, **k):
        return (
            pd.DataFrame([{"domain": label, "accession": "P1", "is_structural_outlier": False}]),
            pd.DataFrame(
                [{"acc_a": "P1", "acc_b": "P2", "tm_avg": 0.9 if label == "domain1" else 0.2}]
            ),
        )

    monkeypatch.setattr(lib, "compute_for_domain", compute)
    monkeypatch.setattr(lib, "_write_csv", lambda df, uri: writes.update({uri: df.copy()}))
    lib.process_orthogroup("OG1", cfg=local_cfg)
    pairs = {uri: df for uri, df in writes.items() if uri.endswith("_pairs.csv")}
    assert len(pairs) == 2
    for label, score in (("domain1", 0.9), ("domain1_copy2", 0.2)):
        df = pairs[lib.paths.domain_tm_pairs("OG1", label, cfg=local_cfg)]
        assert df.domain.tolist() == [label]
        assert df.tm_avg.tolist() == [score]
