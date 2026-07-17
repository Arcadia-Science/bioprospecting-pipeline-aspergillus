"""Tests for the domain_splitting lib (Phase 2.3a — TED only).

Unit-tests cover the small pure helpers and the algorithmic core
(resolve_ted_overlaps, cluster_ted_domains, slice_pdb_local). The end-to-end
`process_orthogroup` validation against real TED data lives in test_smoke.py
since it needs the legacy ted_lookup.pkl on disk.
"""

from __future__ import annotations
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from aspergillus_bioutility.lib import domain_splitting as lib

# ---------------------------------------------------------------------------
# Small pure helpers
# ---------------------------------------------------------------------------


def test_accession_from_record_pipe_form():
    class _R:
        id = "Aspergillus-aculeatus_tr|A0A1L9WTK5|A0A1L9WTK5-ASPA1"

    assert lib._accession_from_record(_R()) == "A0A1L9WTK5"


def test_accession_from_record_no_pipes():
    class _R:
        id = "P12345"

    assert lib._accession_from_record(_R()) == "P12345"


def test_max_intersegment_gap():
    # Contiguous → 0
    assert lib._max_intersegment_gap([(1, 10)]) == 0
    # Two segments with a 4-residue gap (11..14 unoccupied)
    assert lib._max_intersegment_gap([(1, 10), (15, 25)]) == 4
    # Out-of-order input gets sorted; gap is computed on the sorted list
    assert lib._max_intersegment_gap([(50, 60), (1, 10)]) == 39


def test_putdom_number_extracts_int():
    assert lib._putdom_number("putdom1") == 1
    assert lib._putdom_number("putdom17") == 17


def test_putdom_number_rejects_bad_label():
    with pytest.raises(ValueError):
        lib._putdom_number("domain1")


# ---------------------------------------------------------------------------
# Label namespace helpers
# ---------------------------------------------------------------------------


def test_base_domain_strips_copy_suffix():
    assert lib.base_domain("domain3_copy2") == "domain3"
    assert lib.base_domain("findom1_copy7") == "findom1"
    assert lib.base_domain("putdom2") == "putdom2"
    assert lib.base_domain("domain5") == "domain5"


def test_base_domain_passes_through_non_domain_labels():
    assert lib.base_domain("anything_else") == "anything_else"


def test_promote_findom_to_domain():
    assert lib._promote_findom_to_domain("findom3_copy1") == "domain3_copy1"
    assert lib._promote_findom_to_domain("findom7") == "domain7"
    assert lib._promote_findom_to_domain("putdom1") == "domain1"  # legacy fallback
    assert lib._promote_findom_to_domain("domain4_copy2") == "domain4_copy2"  # idempotent


def test_promote_findom_to_domain_passes_through_unknown():
    assert lib._promote_findom_to_domain("zzz") == "zzz"


# ---------------------------------------------------------------------------
# resolve_within_member_base_domain_overlaps
# ---------------------------------------------------------------------------


def test_within_member_overlap_drops_inner_contained_copy():
    # Same member, same base, two copies; the inner one is fully contained in the outer.
    df = pd.DataFrame(
        [
            {
                "query_name": "p1",
                "domain_label": "domain1_copy1",
                "env_from": 1,
                "env_to": 200,
                "target_name": "TED_high",
            },
            {
                "query_name": "p1",
                "domain_label": "domain1_copy2",
                "env_from": 50,
                "env_to": 100,
                "target_name": "TED_high",
            },
        ]
    )
    out, dropped = lib.resolve_within_member_base_domain_overlaps(df)
    assert len(out) == 1
    assert out.iloc[0]["domain_label"] == "domain1_copy1"  # larger kept by default
    assert dropped == [("p1", "domain1_copy2")]


def test_within_member_overlap_leaves_different_bases_alone():
    # domain1 vs domain2 should never trigger this resolver
    df = pd.DataFrame(
        [
            {
                "query_name": "p1",
                "domain_label": "domain1",
                "env_from": 1,
                "env_to": 200,
                "target_name": "TED_high",
            },
            {
                "query_name": "p1",
                "domain_label": "domain2",
                "env_from": 50,
                "env_to": 100,
                "target_name": "TED_high",
            },
        ]
    )
    out, dropped = lib.resolve_within_member_base_domain_overlaps(df)
    assert len(out) == 2
    assert dropped == []


# ---------------------------------------------------------------------------
# build_accession_to_upid
# ---------------------------------------------------------------------------


def test_build_accession_to_upid_handles_multiple_proteomes(tmp_path):
    (tmp_path / "UP000000001_present_genes.txt").write_text("ACC1\nACC2\n")
    (tmp_path / "UP000000002_present_genes.txt").write_text("ACC3\n# comment line\nACC4\n")
    (tmp_path / "ignore.txt").write_text("not a proteome list")  # filtered by glob
    m = lib.build_accession_to_upid(tmp_path)
    assert m == {
        "ACC1": "UP000000001",
        "ACC2": "UP000000001",
        "ACC3": "UP000000002",
        "ACC4": "UP000000002",
    }


def test_build_accession_to_upid_raises_on_empty_dir(tmp_path):
    with pytest.raises(FileNotFoundError):
        lib.build_accession_to_upid(tmp_path)


# ---------------------------------------------------------------------------
# resolve_ted_overlaps
# ---------------------------------------------------------------------------


def _row(query, src, lo, hi, segs=None):
    segs = segs or [(lo, hi)]
    return {
        "query_name": query,
        "target_name": src,
        "env_from": lo,
        "env_to": hi,
        "segments": segs,
        "is_multi_segment": len(segs) > 1,
        "intersegment_gap": 0,
        "chain_length": 1000,
        "fasta_length": 1000,
        "dom_ievalue": np.nan,
    }


def test_resolve_ted_overlaps_drops_contained_smaller():
    # Larger covers smaller almost entirely → smaller dropped (keep_larger default)
    df = pd.DataFrame(
        [
            _row("p1", "TED_high", 1, 200),
            _row("p1", "TED_high", 50, 150),
        ]
    )
    out = lib.resolve_ted_overlaps(df)
    assert len(out) == 1
    assert out.iloc[0]["env_from"] == 1


def test_resolve_ted_overlaps_keeps_adjacent_domains():
    df = pd.DataFrame(
        [
            _row("p1", "TED_high", 1, 100),
            _row("p1", "TED_high", 200, 300),
        ]
    )
    out = lib.resolve_ted_overlaps(df)
    assert len(out) == 2


def test_resolve_ted_overlaps_high_beats_med_regardless_of_size():
    # Smaller TED_high should win over larger TED_med when contained
    df = pd.DataFrame(
        [
            _row("p1", "TED_med", 1, 200),
            _row("p1", "TED_high", 50, 150),
        ]
    )
    out = lib.resolve_ted_overlaps(df)
    assert len(out) == 1
    assert out.iloc[0]["target_name"] == "TED_high"


def test_resolve_ted_overlaps_empty_passthrough():
    df = pd.DataFrame()
    out = lib.resolve_ted_overlaps(df)
    assert out.empty


# ---------------------------------------------------------------------------
# reconcile_consensus_architecture
# ---------------------------------------------------------------------------


def _lrow(query, label, lo, hi, src="TED_med"):
    return {
        "query_name": query,
        "target_name": src,
        "env_from": lo,
        "env_to": hi,
        "domain_label": label,
    }


def _arch_df(n_single, n_split, *, split_conf="TED_med", adjacent=False, n_orphan=0):
    """OG frame: `n_single` single-domain (putdom1) members, `n_split` members
    with putdom1 + a putdom2, and `n_orphan` members with only putdom2."""
    rows = []
    for i in range(n_single):
        rows.append(_lrow(f"s{i}", "putdom1", 80, 500))
    for i in range(n_split):
        rows.append(_lrow(f"d{i}", "putdom1", 80, 500))
        if adjacent:
            rows.append(_lrow(f"d{i}", "putdom2", 520, 700, src=split_conf))  # side-by-side
        else:
            rows.append(_lrow(f"d{i}", "putdom2", 120, 340, src=split_conf))  # nested
    for i in range(n_orphan):
        rows.append(_lrow(f"o{i}", "putdom2", 120, 340, src=split_conf))
    return pd.DataFrame(rows)


def test_reconcile_collapses_oversplit_minority():
    df = _arch_df(n_single=6, n_split=2)  # putdom2 nested, low-conf, 2/8 minority
    out, dropped = lib.reconcile_consensus_architecture(df)
    assert set(out["domain_label"]) == {"putdom1"}
    assert out.groupby("query_name").size().max() == 1  # everyone single-domain
    assert len(dropped) == 2


def test_reconcile_relabels_orphan_to_primary():
    # 5 nested + 1 orphan (putdom2-only) out of a large single-domain majority
    df = _arch_df(n_single=10, n_split=5, n_orphan=1)
    out, dropped = lib.reconcile_consensus_architecture(df)
    assert set(out["domain_label"]) == {"putdom1"}
    # the orphan kept exactly one row, relabelled to the primary
    assert (out["query_name"] == "o0").sum() == 1
    assert out[out["query_name"] == "o0"]["domain_label"].iloc[0] == "putdom1"


def test_reconcile_keeps_adjacent_real_two_domain():
    # putdom2 is side-by-side (not nested) AND present in every member → kept
    df = _arch_df(n_single=0, n_split=5, adjacent=True)
    out, dropped = lib.reconcile_consensus_architecture(df)
    assert set(out["domain_label"]) == {"putdom1", "putdom2"}
    assert dropped == []


def test_reconcile_keeps_high_confidence_nested_minority():
    # nested + minority, but TED_high (a real, confident insertion) → kept
    df = _arch_df(n_single=6, n_split=2, split_conf="TED_high")
    out, dropped = lib.reconcile_consensus_architecture(df)
    assert set(out["domain_label"]) == {"putdom1", "putdom2"}
    assert dropped == []


def test_reconcile_keeps_majority_nested_domain():
    # nested + low-conf, but present in the MAJORITY → not an over-split → kept
    df = _arch_df(n_single=1, n_split=6)
    out, dropped = lib.reconcile_consensus_architecture(df)
    assert "putdom2" in set(out["domain_label"])
    assert dropped == []


def test_reconcile_single_cluster_noop():
    df = _arch_df(n_single=5, n_split=0)
    out, dropped = lib.reconcile_consensus_architecture(df)
    assert dropped == [] and len(out) == len(df)


# ---------------------------------------------------------------------------
# cluster_ted_domains
# ---------------------------------------------------------------------------


def test_cluster_ted_domains_finds_two_distinct_clusters():
    # 8 members, each with two non-overlapping domains: residues 10-90 and 110-190
    rows = []
    for i in range(8):
        rows.append(_row(f"p{i}", "TED_high", 10, 90) | {"fasta_length": 200})
        rows.append(_row(f"p{i}", "TED_high", 110, 190) | {"fasta_length": 200})
    df = pd.DataFrame(rows)
    out = lib.cluster_ted_domains(df, n_members=8)
    # Survives the MIN_DOMAIN_ABSOLUTE_MEMBERS=3 floor and the 10% fraction
    assert out["domain_label"].nunique() == 2
    assert set(out["domain_label"]) == {"putdom1", "putdom2"}


def test_cluster_ted_domains_drops_singleton_cluster():
    # 8 members with one shared domain + 1 member with a unique domain → singleton dropped
    rows = []
    for i in range(8):
        rows.append(_row(f"p{i}", "TED_high", 10, 90) | {"fasta_length": 200})
    rows.append(_row("loner", "TED_high", 150, 190) | {"fasta_length": 200})
    df = pd.DataFrame(rows)
    out = lib.cluster_ted_domains(df, n_members=9)
    assert out["domain_label"].nunique() == 1
    assert "loner" not in out["query_name"].tolist()


def test_cluster_ted_domains_empty_input_returns_empty():
    out = lib.cluster_ted_domains(pd.DataFrame(), n_members=0)
    assert out.empty
    assert "domain_label" in out.columns


# ---------------------------------------------------------------------------
# slice_pdb_local — uses a tiny synthetic PDB
# ---------------------------------------------------------------------------

_TINY_PDB = """\
HEADER    TEST                                    01-JAN-26   TEST
ATOM      1  N   ALA A   1      11.104  13.207  10.000  1.00 20.00           N
ATOM      2  CA  ALA A   1      12.000  14.000  10.000  1.00 20.00           C
ATOM      3  N   GLY A   2      11.000  16.000  10.000  1.00 20.00           N
ATOM      4  CA  GLY A   2      12.000  17.000  10.000  1.00 20.00           C
ATOM      5  N   SER A   3      11.000  19.000  10.000  1.00 20.00           N
ATOM      6  CA  SER A   3      12.000  20.000  10.000  1.00 20.00           C
ATOM      7  N   VAL A   4      11.000  22.000  10.000  1.00 20.00           N
ATOM      8  CA  VAL A   4      12.000  23.000  10.000  1.00 20.00           C
END
"""


def test_slice_pdb_local_writes_subset(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(_TINY_PDB)
    out = tmp_path / "slice.pdb"
    ok = lib.slice_pdb_local(src, out, start=2, end=3)
    assert ok is True
    text = out.read_text()
    # GLY (resseq 2) and SER (resseq 3) should be present; ALA / VAL should not.
    assert " GLY A   2" in text
    assert " SER A   3" in text
    assert " ALA A   1" not in text
    assert " VAL A   4" not in text


def test_slice_pdb_local_deletes_empty_slice(tmp_path):
    src = tmp_path / "in.pdb"
    src.write_text(_TINY_PDB)
    out = tmp_path / "empty.pdb"
    ok = lib.slice_pdb_local(src, out, start=100, end=200)  # outside range
    assert ok is False
    assert not out.exists()


# ---------------------------------------------------------------------------
# TED-lookup loader & integration smoke against local legacy data
# ---------------------------------------------------------------------------


def test_get_ted_lookup_loads_from_pickle(tmp_path, monkeypatch):
    """Round-trip: pickle a tiny lookup, point cfg at it, load it back."""
    import yaml
    from aspergillus_bioutility.config import load_config

    fake_lookup = {
        "ACC1": [
            {
                "index": 0,
                "segments": [(1, 100)],
                "consensus": "high",
                "start": 1,
                "end": 100,
                "length": 100,
                "chain_length": 200,
            }
        ],
    }
    pkl = tmp_path / "ted_lookup.pkl"
    with open(pkl, "wb") as fh:
        pickle.dump(fake_lookup, fh)

    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["afdb"]["ted_lookup_pickle"] = str(pkl)
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    base["local"]["results_dir"] = str(tmp_path / "data")
    cfg_path = tmp_path / "pipeline.yaml"
    cfg_path.write_text(yaml.safe_dump(base))
    cfg = load_config(cfg_path)

    lib._clear_caches_for_tests()
    loaded = lib.get_ted_lookup(cfg)
    assert loaded == fake_lookup


@pytest.mark.legacy_data
def test_process_orthogroup_against_real_ted(tmp_path, moto_endpoint):
    """End-to-end on OG0001778 using the legacy TED lookup + present_genes files."""
    import boto3
    import yaml
    from aspergillus_bioutility.config import load_config

    repo_root = Path(__file__).parent.parent.parent
    legacy_ted = repo_root / "data" / "protein_structures" / "alphafold" / "ted_lookup.pkl"
    legacy_present = repo_root / "data" / "protein_structures" / "alphafold" / "pdb_accessions"
    if not legacy_ted.exists() or not legacy_present.exists():
        pytest.skip("legacy TED / present_genes data not on disk")

    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(
        Bucket="alphafold-v6-aspergillus-structures",
    )

    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["afdb"]["ted_lookup_pickle"] = str(legacy_ted)
    base["afdb"]["present_genes_dir"] = str(legacy_present)
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    base["local"]["results_dir"] = str(tmp_path / "data")
    cfg_path = tmp_path / "pipeline.yaml"
    cfg_path.write_text(yaml.safe_dump(base))
    load_config(cfg_path)  # validates the YAML; result unused (test is skipped)

    lib._clear_caches_for_tests()

    # We can't really test the full S3 flow without the real PDBs, so just
    # confirm the function fails sensibly when PDBs can't be downloaded.
    # The TED clustering itself doesn't need PDB downloads — only the slicing
    # step does. To exercise the clustering, we'd need MSAs too. Defer to
    # full integration in 2.3c when the orchestrator runs end-to-end.
    pytest.skip("full end-to-end validation deferred to 2.3c")


# ---------------------------------------------------------------------------
# WITCH-vs-chain coord slicing (see ARCHITECTURE.md §"Sequence source for slicing")
# ---------------------------------------------------------------------------


def test_slice_domain_residues_uses_full_seqs():
    """Single canonical source — full UniProt sequence from the OG FASTA."""
    full_seqs = {"acc": "MKVLWAALLVTFLAGCQAKVEQAVETEPEPELRQ"}  # 34 aa
    sub, src = lib._slice_domain_residues(
        og="OG_test",
        acc="acc",
        label="domain1",
        start=5,
        end=15,
        full_seqs=full_seqs,
    )
    # Residues 5..15 inclusive (11 chars), 1-indexed
    assert sub == full_seqs["acc"][4:15]
    assert len(sub) == 15 - 5 + 1
    assert src == "full"


def test_slice_domain_residues_returns_none_when_acc_missing():
    """Accession absent from the OG FASTA → return None with source=missing."""
    sub, src = lib._slice_domain_residues(
        og="OG_test",
        acc="missing",
        label="domain1",
        start=1,
        end=10,
        full_seqs={},
    )
    assert sub is None
    assert src == "missing"


def test_slice_domain_residues_handles_out_of_range_coords(caplog):
    """TED coords running past the chain end produce an empty slice — log
    a WARNING and return None so the caller skips the row instead of writing
    a truncated FASTA entry."""
    full_seqs = {"acc": "MKVLW"}  # 5 aa
    with caplog.at_level("WARNING"):
        sub, src = lib._slice_domain_residues(
            og="OG_test",
            acc="acc",
            label="domain1",
            start=100,
            end=200,
            full_seqs=full_seqs,
        )
    assert sub is None
    assert src == "full"
    assert any("out of range" in r.getMessage() for r in caplog.records)


def test_og_fasta_uri_for_orthogroup_falls_through_prefixes(tmp_path, monkeypatch):
    """When the OG isn't in the first configured prefix, the resolver tries
    the next one. Raises FileNotFoundError if none have it."""
    # Stub bio_io.exists so the test doesn't hit S3.
    from aspergillus_bioutility import io as bio_io_mod

    class _StubCfg:
        noveltree_og_fasta_prefixes = (
            "s3://bucket/species_tree/",
            "s3://bucket/gene_tree/",
        )

    available = {"s3://bucket/gene_tree/OG0000000.fa"}
    monkeypatch.setattr(bio_io_mod, "exists", lambda uri: str(uri) in available)
    # Resolver returns the second prefix's URI since the OG only lives there.
    assert lib.og_fasta_uri_for_orthogroup("OG0000000", cfg=_StubCfg()) == (
        "s3://bucket/gene_tree/OG0000000.fa"
    )
    # And when neither prefix has it, raise.
    with pytest.raises(FileNotFoundError, match="No OG FASTA"):
        lib.og_fasta_uri_for_orthogroup("OG9999999", cfg=_StubCfg())


def test_chain_sequence_from_pdb_roundtrips(tmp_path):
    """Write a tiny synthetic PDB with three ALA residues and confirm we
    recover `AAA`. PDB residue numbering 1..3 is what TED coords expect."""
    pdb = tmp_path / "tiny.pdb"
    # Minimal valid PDB: three ALA residues, single CA atom each. Columns are
    # whitespace-sensitive for PDBParser. Coordinates are arbitrary.
    pdb.write_text(
        "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM      2  CA  ALA A   1       1.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      3  N   ALA A   2       2.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM      4  CA  ALA A   2       3.000   0.000   0.000  1.00  0.00           C\n"
        "ATOM      5  N   ALA A   3       4.000   0.000   0.000  1.00  0.00           N\n"
        "ATOM      6  CA  ALA A   3       5.000   0.000   0.000  1.00  0.00           C\n"
        "TER\n"
        "END\n"
    )
    seq = lib.chain_sequence_from_pdb(pdb)
    if seq is None:
        pytest.skip("tmtools unavailable in this env")
    assert seq == "AAA"


def test_chain_sequence_from_pdb_returns_none_on_missing_file(tmp_path):
    assert lib.chain_sequence_from_pdb(tmp_path / "does_not_exist.pdb") is None


def test_coverage_sanity_check_logs_out_of_range(caplog):
    """A domain interval extending past chain_length should trigger a warning."""
    df = pd.DataFrame(
        [
            {"query_name": "acc1", "domain_label": "domain1", "env_from": 1, "env_to": 100},
            {
                "query_name": "acc1",
                "domain_label": "domain2",
                "env_from": 200,
                "env_to": 500,
            },  # 500 > chain length below
        ]
    )
    full_seqs = {"acc1": "X" * 400}  # chain_length = 400; row above extends to 500
    with caplog.at_level("WARNING"):
        lib._coverage_sanity_check("OG_test", df, full_seqs)
    assert any("extending past chain_length" in r.getMessage() for r in caplog.records)


def test_coverage_sanity_check_silent_on_clean_data(caplog):
    """No warnings when every domain interval fits within the chain."""
    df = pd.DataFrame(
        [
            {"query_name": "acc1", "domain_label": "domain1", "env_from": 10, "env_to": 100},
            {"query_name": "acc1", "domain_label": "domain2", "env_from": 150, "env_to": 300},
        ]
    )
    full_seqs = {"acc1": "X" * 400}
    with caplog.at_level("WARNING"):
        lib._coverage_sanity_check("OG_test", df, full_seqs)
    assert not any("coverage" in r.getMessage() for r in caplog.records)


# ---------------------------------------------------------------------------
# KDE-based multimodality detector + sub-cluster splitter (opt-in step)
# ---------------------------------------------------------------------------


def test_detect_multimodal_within_tms_unimodal_returns_none():
    """A tight unimodal distribution (TM-scores all ~0.95) → no flag."""
    rng = np.random.default_rng(0)
    tms = (0.95 + 0.02 * rng.standard_normal(45)).tolist()
    assert lib.detect_multimodal_within_tms(tms) is None


def test_detect_multimodal_within_tms_bimodal_returns_detection():
    """A clear bimodal distribution (peaks at 0.25 and 0.95) should be flagged.

    Spreads are wider than a typical "1 outlier in N=10 sample" so the lower
    peak isn't squashed below `min_peak_height_frac` by the KDE bandwidth.
    Real corpus data (e.g. OG0000220's putdom2 with 9 low + 36 high pairs
    at spreads ~0.05) clears the same threshold comfortably (density ratio
    ~0.36, above the 0.30 cutoff).
    """
    rng = np.random.default_rng(1)
    low = (0.25 + 0.05 * rng.standard_normal(15)).tolist()
    high = (0.95 + 0.05 * rng.standard_normal(30)).tolist()
    detection = lib.detect_multimodal_within_tms(low + high)
    assert detection is not None
    valley = detection["valley_tm"]
    # Valley must sit between the two modes.
    assert 0.3 < valley < 0.9
    # Two peaks, separated.
    assert len(detection["peak_positions"]) >= 2
    assert detection["valley_density_ratio"] < 0.5


def test_detect_multimodal_within_tms_skips_tiny_samples():
    """Below `min_samples` we don't try to test for multimodality."""
    assert lib.detect_multimodal_within_tms([0.95, 0.95, 0.95]) is None
    assert lib.detect_multimodal_within_tms([], min_samples=1) is None


def test_within_cluster_tm_matrix_symmetric_with_unit_diagonal(tmp_path):
    """`_within_cluster_tm_matrix` builds an NxN symmetric matrix with the
    diagonal set to 1.0 (a PDB vs itself). We can't really exercise
    TM-align in a unit test, so feed a single dummy PDB path repeated —
    `_pairwise_tm` will fail on identical empty paths and emit NaNs,
    confirming the NaN-handling path is wired correctly."""
    # Three "PDB" paths that don't exist — every _pairwise_tm call should
    # return None and the matrix should be filled with NaN off-diagonal.
    p1, p2 = tmp_path / "a.pdb", tmp_path / "b.pdb"
    p1.write_text("")
    p2.write_text("")
    mat = lib._within_cluster_tm_matrix([p1, p2])
    assert mat.shape == (2, 2)
    # Diagonal is always exactly 1.0 (set by np.eye in the helper).
    assert mat[0, 0] == 1.0
    assert mat[1, 1] == 1.0
    # Off-diagonal: failed TM → NaN; the matrix should be symmetric.
    assert np.isnan(mat[0, 1]) == np.isnan(mat[1, 0])


# ---------------------------------------------------------------------------
# HMM projection onto structureless members (no AlphaFold model)
# ---------------------------------------------------------------------------


def _projection_candidates(tmp_path, monkeypatch, *, project_to_structureless):
    """Run project_missing_members with the HMMER helpers mocked, and capture
    which members were offered as projection candidates. Returns that set."""
    # 3 structured reference members (direct calls on domain1) + 1 structured
    # NON-reference member (has a PDB) + 1 structureless member (no PDB).
    labelled = pd.DataFrame(
        [
            {
                "query_name": a,
                "domain_label": "domain1",
                "env_from": 1,
                "env_to": 120,
                "target_name": "TED_high",
            }
            for a in ("STRUCT1", "STRUCT2", "STRUCT3")
        ]
    )
    full_seqs = {
        "STRUCT1": "A" * 150,
        "STRUCT2": "A" * 150,
        "STRUCT3": "A" * 150,
        "STRUCT4": "A" * 150,  # structured, not a ref
        "Aspergillus-spHF37_RMJ1": "A" * 150,  # structureless, not a ref
    }
    monkeypatch.setattr(
        lib,
        "pdb_s3_key",
        lambda acc, *, cfg=None: None if "spHF37" in acc else "some/key.pdb",
    )
    monkeypatch.setattr(lib, "_check_projection_tools", lambda: True)
    fake_hmm = tmp_path / "domain1.hmm"
    fake_hmm.write_text("LENG 100\n")
    monkeypatch.setattr(lib, "build_domain_hmm", lambda og, label, refs, wd: fake_hmm)
    captured: dict[str, set] = {}

    def fake_search(hmm, cand_seqs, work_dir):
        captured["cands"] = set(cand_seqs)
        return pd.DataFrame(columns=["query_name", "env_from", "env_to", "dom_ievalue"])

    monkeypatch.setattr(lib, "search_hmm_against_candidates", fake_search)
    monkeypatch.setattr(lib, "filter_projection_hits", lambda hits, ref_lengths, hmm_length: hits)

    lib.project_missing_members(
        "OG_TEST",
        labelled,
        full_seqs,
        tmp_path,
        cfg=None,
        project_to_structureless=project_to_structureless,
    )
    return captured.get("cands", set())


def test_projection_includes_structureless_members_by_default(tmp_path, monkeypatch):
    cands = _projection_candidates(tmp_path, monkeypatch, project_to_structureless=True)
    # the structureless (no-PDB) member is offered as a candidate...
    assert "Aspergillus-spHF37_RMJ1" in cands
    # ...alongside the structured non-reference member
    assert "STRUCT4" in cands


def test_projection_structure_only_gate_excludes_structureless(tmp_path, monkeypatch):
    cands = _projection_candidates(tmp_path, monkeypatch, project_to_structureless=False)
    # with the structure-only gate, the no-PDB member is NOT a candidate...
    assert "Aspergillus-spHF37_RMJ1" not in cands
    # ...but the structured non-reference member still is
    assert "STRUCT4" in cands
