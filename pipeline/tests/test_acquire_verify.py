"""Tests for `acquire_structures --verify` — the read-only S3 integrity audit
ported from afdb_download.ipynb §7."""

from __future__ import annotations

import boto3
import pandas as pd
import pytest
from aspergillus_bioutility.steps.acquire import acquire_structures as acq

BUCKET = "test-bucket"
STRUCT = "structures/"
SEQ = "sequences/"


def _cfg(tmp_path):
    work = tmp_path / "afdb_check_output"
    return acq.AcquireConfig(
        s3_bucket=BUCKET,
        structures_prefix=STRUCT,
        sequences_prefix=SEQ,
        present_genes_dir=tmp_path / "present_genes",
        work_dir=work,
        concurrency=1,
        overrides={},
        non_uniprot={"UP3": "9999"},
    )


def _mark_complete(cfg, up):
    cfg.present_genes_dir.mkdir(parents=True, exist_ok=True)
    (cfg.present_genes_dir / f"{up}_present_genes.txt").write_text("x\n")
    (cfg.present_genes_dir / f"{up}_missing_genes.txt").write_text("")


def _write_tsv(cfg, up, entries):
    cfg.proteome_tables_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"Entry": entries}).to_csv(
        cfg.proteome_tables_dir / f"{up}.tsv", sep="\t", index=False
    )


def _put_pdbs(s3, up, accs):
    for a in accs:
        s3.put_object(Bucket=BUCKET, Key=f"{STRUCT}{up}/{a}.pdb", Body=b"ATOM\n")


def _put_fasta(s3, up, accs):
    body = "".join(f">tr|{a}|{a}_X desc\nMKV\n" for a in accs).encode()
    s3.put_object(Bucket=BUCKET, Key=f"{SEQ}{up}.fasta", Body=body)


@pytest.fixture
def s3(moto_endpoint):
    client = boto3.client("s3")
    client.create_bucket(Bucket=BUCKET)
    return client


def test_verify_clean_missing_and_nonuniprot(tmp_path, s3):
    cfg = _cfg(tmp_path)

    # PDBs (structures present) and FASTA (structureless / missing accessions) are
    # DISJOINT by construction; their union should equal the TSV Entry set.
    # UP1: A,B have structures (PDB); C has none (FASTA) -> union == TSV -> clean.
    _write_tsv(cfg, "UP1", ["A", "B", "C"])
    _put_pdbs(s3, "UP1", ["A", "B"])
    _put_fasta(s3, "UP1", ["C"])
    _mark_complete(cfg, "UP1")

    # UP2: TSV expects A,B,C; only A (PDB) + nothing else -> B,C missing (genuine).
    _write_tsv(cfg, "UP2", ["A", "B", "C"])
    _put_pdbs(s3, "UP2", ["A"])
    _mark_complete(cfg, "UP2")

    # UP3: non-UniProt, empty TSV, all sequences in FASTA -> extra-only (informational).
    _write_tsv(cfg, "UP3", [])
    _put_fasta(s3, "UP3", ["HF37X"])
    _mark_complete(cfg, "UP3")

    n_problems = acq._write_verification_report(cfg, ["UP1", "UP2", "UP3"])
    assert n_problems == 1  # only UP2 is a genuine problem

    df = pd.read_csv(cfg.work_dir / "v6_verification.csv").set_index("up_id")
    assert bool(df.loc["UP1", "match"]) is True
    assert df.loc["UP2", "missing"] == 2
    assert bool(df.loc["UP2", "genuine_problem"]) is True
    assert bool(df.loc["UP3", "genuine_problem"]) is False
    assert df.loc["UP3", "extra"] == 1
    assert "non_uniprot" in str(df.loc["UP3", "note"])

    detail = cfg.work_dir / "verification_detail"
    # Machine-readable missing list only for UP2.
    assert (detail / "UP2_missing.txt").read_text().split() == ["B", "C"]
    assert not (detail / "UP1_missing.txt").exists()
    # Human detail file written for the non-clean rows, not for the clean one.
    assert (detail / "UP2_verification.txt").exists()
    assert not (detail / "UP1_verification.txt").exists()


def test_verify_detects_duplicates_and_overlap(tmp_path, s3):
    cfg = _cfg(tmp_path)
    # TSV has A,B; FASTA duplicates A; PDB has A,B so A overlaps PDB+FASTA.
    _write_tsv(cfg, "UP1", ["A", "B"])
    _put_pdbs(s3, "UP1", ["A", "B"])
    fasta = b">tr|A|A_X d\nMK\n>tr|A|A_Y d\nMK\n>tr|B|B_X d\nMK\n"
    s3.put_object(Bucket=BUCKET, Key=f"{SEQ}UP1.fasta", Body=fasta)
    _mark_complete(cfg, "UP1")

    n_problems = acq._write_verification_report(cfg, ["UP1"])
    assert n_problems == 1
    df = pd.read_csv(cfg.work_dir / "v6_verification.csv").set_index("up_id")
    assert df.loc["UP1", "fasta_duplicates"] == 1
    assert df.loc["UP1", "overlap_pdb_fasta"] == 2  # A and B both in PDB+FASTA


def test_verify_skips_incomplete_proteomes(tmp_path, s3):
    cfg = _cfg(tmp_path)
    _write_tsv(cfg, "UP1", ["A"])
    _put_pdbs(s3, "UP1", ["A"])
    # No *_present_genes.txt / *_missing_genes.txt -> not "completed", skipped.
    n_problems = acq._write_verification_report(cfg, ["UP1"])
    assert n_problems == 0
    assert not (cfg.work_dir / "v6_verification.csv").exists()


def test_missing_fasta_object_is_not_an_error(tmp_path, s3):
    cfg = _cfg(tmp_path)
    _write_tsv(cfg, "UP1", ["A"])
    _put_pdbs(s3, "UP1", ["A"])  # PDB present, FASTA object absent
    _mark_complete(cfg, "UP1")
    n_problems = acq._write_verification_report(cfg, ["UP1"])
    # A is covered by the PDB set, so nothing missing; absent FASTA != crash.
    assert n_problems == 0
    df = pd.read_csv(cfg.work_dir / "v6_verification.csv").set_index("up_id")
    assert df.loc["UP1", "s3_fasta"] == 0
    assert df.loc["UP1", "s3_pdb"] == 1
