"""Tests for the shared domain_common helpers.

Unit-tests cover the pure helpers and IO/geometry utilities the CATH splitter and
downstream steps build on: accession parsing, the domain-label grammar, the
accession→UPID loader, PDB slicing / chain reading, and the coverage audit.
"""

from __future__ import annotations
from dataclasses import replace
from pathlib import Path

import boto3
import pandas as pd
import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import domain_common as lib
from aspergillus_bioutility.lib.properties_outliers import load_complete_members
from botocore.exceptions import ClientError
from botocore.stub import Stubber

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


@pytest.mark.parametrize(("code", "status"), [("AccessDenied", 403), ("404", 404)])
def test_splitter_fails_when_an_inventoried_model_cannot_be_read(
    tmp_path, monkeypatch, code, status
):
    from aspergillus_bioutility.lib import cath_domain_splitting as splitter

    cfg = replace(
        load_config(run_id_override="2026_12_test"),
        afdb_bucket="test-structures",
        afdb_structures_prefix="models",
        afdb_present_genes_dir=tmp_path,
    )
    (tmp_path / "UP123_present_genes.txt").write_text("P1\nP2\nP3\n")
    client = boto3.client(
        "s3",
        endpoint_url="http://127.0.0.1:1",
        region_name="us-east-1",
        aws_access_key_id="test",
        aws_secret_access_key="test",
    )
    monkeypatch.setattr(lib, "_s3_client", lambda: client)
    monkeypatch.setattr(
        lib, "load_og_full_sequences", lambda *a, **k: dict.fromkeys(("P1", "P2", "P3"), "ACD")
    )
    monkeypatch.setattr(splitter, "ensure_cath_reference", lambda cfg: None)
    monkeypatch.setattr(splitter.bio_io, "exists", lambda uri: False)
    with Stubber(client) as stub:
        stub.add_client_error(
            "head_object",
            service_error_code=code,
            http_status_code=status,
            expected_params={"Bucket": "test-structures", "Key": "models/UP123/P1.pdb"},
        )
        with pytest.raises(ClientError, match=code) as err:
            splitter.process_orthogroup_cath("OG0000001", cfg=cfg)
        assert "s3://test-structures/models/UP123/P1.pdb" in err.value.__notes__[0]
        stub.assert_no_pending_responses()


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


@pytest.mark.parametrize(
    "lengths", [[97, 99, 100, 101, 104, 110], [95, 96, 97, 98, 99, 100, 101, 102, 103, 115]]
)
@pytest.mark.parametrize("overrides", [{}, {"length_sd": 1.0}, {"length_pad_aa": 1}])
def test_complete_member_output_uses_configured_length_window(
    tmp_path, monkeypatch, lengths, overrides
):
    config = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    config["analysis"]["filters"].update(overrides)
    config_path = tmp_path / "pipeline.yaml"
    config_path.write_text(yaml.safe_dump(config))
    cfg = load_config(config_path)
    complete_path = tmp_path / "complete_members.tsv"
    monkeypatch.setattr(lib.paths, "complete_members", lambda og, *, cfg: str(complete_path))
    accessions = [f"ACC{i}" for i in range(len(lengths))]
    labelled = pd.DataFrame(
        {
            "query_name": accessions,
            "domain_label": "domain1",
            "env_from": 1,
            "env_to": lengths,
            "target_name": "reference",
        }
    )

    lib.write_complete_members("OG0000001", labelled, cfg=cfg, with_pdb=set(accessions))

    expected = accessions[:-1] if overrides else accessions
    assert load_complete_members("OG0000001", cfg=cfg) == set(expected)
