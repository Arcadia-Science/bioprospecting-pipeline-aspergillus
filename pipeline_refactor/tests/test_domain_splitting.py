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
