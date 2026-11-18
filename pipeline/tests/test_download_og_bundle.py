"""Offline S3 integration tests for reproducible, inclusive OG bundles."""

from __future__ import annotations
import csv
import json
import sys
from pathlib import Path

import boto3
import pytest
import yaml
from botocore.exceptions import ClientError
from botocore.stub import Stubber
from moto import mock_aws

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import download_og_bundle as bundle  # noqa: E402

OG = "OG0001458"
ROOT = "s3://test-bundle/run"


@pytest.fixture
def source():
    with mock_aws():
        client = boto3.client("s3", region_name="us-east-1")
        client.create_bucket(Bucket="test-bundle")

        def put(key, text):
            client.put_object(Bucket="test-bundle", Key=key, Body=text.encode())

        cfg = {
            "noveltree": {
                "og_fasta_prefixes": ["s3://test-bundle/first", "s3://test-bundle/second"],
                "msa_prefix": "s3://test-bundle/alignments",
                "tree_prefix": "s3://test-bundle/trees",
                "properties_prefix": "s3://test-bundle/properties",
            },
            "afdb": {"bucket": "test-bundle", "structures_prefix": "structures"},
            "analysis": {
                "filters": {
                    "min_members": {
                        "physchem": 10,
                        "patristic": 4,
                        "structural": 4,
                    }
                }
            },
        }
        put("run/provenance/pipeline.yaml", yaml.safe_dump(cfg))
        put("run/provenance/git-commit.txt", "saved-analysis-commit")
        put(f"second/{OG}.fa", ">Species_tr|A|protein A\nACDEFG\n>B\nACDE\n>C\nACD\n>D\nAC\n")
        put(f"alignments/{OG}_famsa.fa", ">A\nACDEFG\n")
        put(f"trees/original/{OG}_iqt.treefile", "(A,B,C);")
        put(
            f"run/domain_splitting/manifests/{OG}_domains.tsv",
            "accession\tdomain_label\tstart\tend\tambiguous\n"
            "A\tdomain1\t1\t6\tFalse\nB\tdomain1\t1\t4\tTrue\n"
            "D\tdomain1\t1\t2\tFalse\n",
        )
        put(f"run/domain_splitting/gate/{OG}_gate.json", '{"gate_open":true}')
        put(
            f"run/structural_peripherality/{OG}_structural_peripherality.csv",
            "accession,domain,structural_peripherality_z,structural_peripherality_z_rescaled,"
            "length_filtered,n_members,n_valid_members,mean_tm\n"
            "A,domain1,0,0,False,10,10,0.8\nD,domain1,,,True,10,10,0.6\n",
        )
        put(
            f"run/patristic_peripherality/{OG}_patristic_peripherality.csv",
            "leaf,domain,patristic_peripherality_z,patristic_peripherality_z_rescaled,n_leaves\n"
            "A,domain1,,,3\nD,domain1,4.1,5.2,10\n",
        )
        put(
            f"run/domain_properties/{OG}_physchem_peripherality_by_domain.csv",
            "parent_protein,domain,protein_id,physchem_peripherality_z\n"
            "A,domain1,A|domain1|cath|1-6,\nD,domain1,D|domain1|cath|1-2,0\n",
        )
        put(
            f"run/domain_properties/{OG}_domain1_outliers.tsv",
            "protein_id\tscore_status\nA|domain1|cath|1-6\tno_feature_variation\n",
        )
        put("run/figures/outlier_summary.csv", f"og,accession\n{OG},A\n")
        put(f"run/figures/per_og/{OG}/pca.html", "<html>PCA</html>")
        put(f"run/domain_properties/{OG}0_properties.tsv", "not this OG")
        put("structures/UP0001/A.pdb", "ATOM saved structure")
        put("structures/UP0001/OTHER.pdb", "not this member")
        put(f"run/domain_splitting/domain_pdbs/{OG}_A_domain1.pdb", "ATOM domain")
        put(f"run/structural_alignment/bundles/{OG}_superposed.tar.gz", "structure archive")
        put(f"run/structural_alignment/results/{OG}_alignment.json", "{}")
        yield client, put, cfg


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def test_complete_bundle_keeps_unscored_members_and_records_reasons(source, tmp_path):
    client, _, _ = source
    out = tmp_path / "bundle"
    manifest = bundle.create_bundle(client, ROOT, OG + "\n", out, include_structures=True)
    assert bundle.verify(out) == manifest
    members = {r["accession"]: r for r in rows(out / OG / "members.csv")}
    assert set(members) == {"A", "B", "C", "D"}  # Not just the one gallery member.
    assert members["B"]["scoring_status"] == "fully_unscored"
    assert members["C"]["scoring_status"] == "fully_unscored"
    assert members["A"]["scoring_status"] == "partially_scored"
    assert "Ambiguous" in members["B"]["unscored_reasons"]
    assert "reason not recorded" in members["C"]["unscored_reasons"]
    assert "n_leaves=3" in members["A"]["unscored_reasons"]
    assert "No varying features" in members["A"]["unscored_reasons"]
    assert "structural length filter" in members["D"]["unscored_reasons"]
    readme = (out / OG / "README.md").read_text()
    assert f"# {OG}:" in readme and ROOT in readme
    assert "4 members" in readme and "2 fully unscored, 2 partially scored" in readme
    assert "`run/structural_peripherality/`" in readme
    assert "[../missing.csv](../missing.csv)" in readme
    assert "Reason not recorded" in readme
    scores = rows(out / OG / "scoring_status.csv")
    assert len(scores) == 4 * 3 * 2
    zero = [r for r in scores if r["accession"] == "A" and r["modality"] == "structural"]
    assert all(r["status"] == "scored" and r["z"] == "0" for r in zero)
    assert (out / OG / f"inputs/tree_prefix/original/{OG}_iqt.treefile").exists()
    assert (out / "shared/structures/UP0001/A.pdb").exists()
    assert (out / OG / f"run/domain_splitting/domain_pdbs/{OG}_A_domain1.pdb").exists()
    assert (out / OG / f"run/structural_alignment/bundles/{OG}_superposed.tar.gz").exists()
    assert not (out / "shared/structures/UP0001/OTHER.pdb").exists()
    assert not any(f"{OG}0" in entry["path"] for entry in manifest["files"])
    with pytest.raises(FileExistsError):
        bundle.create_bundle(client, ROOT, OG, out)
    (out / OG / "inputs/full_proteins.fa").write_text("corrupt")
    with pytest.raises(ValueError, match="mismatch"):
        bundle.verify(out)


def test_versioned_replay_restores_old_bytes(source, tmp_path):
    client, put, _ = source
    client.put_bucket_versioning(
        Bucket="test-bundle", VersioningConfiguration={"Status": "Enabled"}
    )
    put(f"second/{OG}.fa", ">A\nACDEFG\n>B\nACDE\n>C\nACD\n>D\nAC\n")
    out, restored = tmp_path / "first", tmp_path / "restored"
    bundle.create_bundle(client, ROOT, OG, out, include_structures=True)
    before = (out / OG / "inputs/full_proteins.fa").read_bytes()
    put(f"second/{OG}.fa", ">NEW\nCHANGED\n")
    bundle.replay(client, out / "manifest.json", restored)
    assert (restored / OG / "inputs/full_proteins.fa").read_bytes() == before
    assert (restored / OG / "README.md").read_bytes() == (out / OG / "README.md").read_bytes()
    assert bundle.verify(restored) == bundle.verify(out)


def test_unversioned_replay_refuses_changed_source(source, tmp_path):
    client, put, _ = source
    out = tmp_path / "first"
    bundle.create_bundle(client, ROOT, OG, out, include_structures=False)
    put(f"second/{OG}.fa", ">CHANGED\nAAAA\n")
    with pytest.raises(ClientError) as error:
        bundle.replay(client, out / "manifest.json", tmp_path / "restored")
    assert error.value.response["Error"]["Code"] == "PreconditionFailed"
    assert not (tmp_path / "restored/manifest.json").exists()


def test_first_fasta_prefix_wins_and_missing_membership_fails(source, tmp_path):
    client, put, _ = source
    put(f"first/{OG}.fa", ">FIRST\nAAAA\n")
    out = tmp_path / "first"
    bundle.create_bundle(client, ROOT, OG, out, include_structures=False)
    assert rows(out / OG / "members.csv")[0]["accession"] == "FIRST"
    missing = tmp_path / "missing"
    with pytest.raises(FileNotFoundError, match="membership is unknown"):
        bundle.create_bundle(client, ROOT, "OG0000002", missing)
    assert json.loads((missing / "manifest.json").read_text())["complete"] is False


def test_forbidden_is_not_reported_as_missing(source):
    client, _, _ = source
    with Stubber(client) as stub:
        stub.add_client_error("head_object", service_error_code="403", http_status_code=403)
        with pytest.raises(ClientError):
            bundle.head(client, "s3://test-bundle/forbidden")
    assert bundle.head(client, "s3://test-bundle/missing") is None


def test_domain_copies_are_not_assigned_each_others_scores(source, tmp_path):
    client, put, _ = source
    put(
        f"run/domain_splitting/manifests/{OG}_domains.tsv",
        "accession\tdomain_label\tambiguous\nA\tdomain1_copy1\tFalse\n" "A\tdomain1_copy2\tTrue\n",
    )
    put(
        f"run/domain_properties/{OG}_physchem_peripherality_by_domain.csv",
        "parent_protein,domain,protein_id,physchem_peripherality_z\n"
        "A,domain1,A|domain1_copy1|cath|1-6,2\n",
    )
    out = tmp_path / "copies"
    bundle.create_bundle(client, ROOT, OG, out, include_structures=False)
    scores = rows(out / OG / "scoring_status.csv")
    copy2 = [r for r in scores if r["accession"] == "A" and r["domain"] == "domain1_copy2"]
    assert len(copy2) == 6
    assert all(r["status"] == "unscored" and "Ambiguous" in r["reason"] for r in copy2)


@pytest.mark.parametrize("path", ["../escape", "/absolute", "a/../../escape", "a\\escape"])
def test_unsafe_paths_are_rejected(tmp_path, path):
    with pytest.raises(ValueError, match="Unsafe"):
        bundle.local_path(tmp_path, path)


def test_og_validation_and_symlink_escape(tmp_path):
    assert bundle.read_ogs(f"# Comment\n{OG}\n{OG} # duplicate\n") == [OG]
    with pytest.raises(ValueError):
        bundle.read_ogs("OG00014580")
    out = tmp_path / "bundle"
    out.mkdir()
    (out / "escape").symlink_to(tmp_path, target_is_directory=True)
    with pytest.raises(ValueError, match="escapes"):
        bundle.local_path(out, "escape/file")


def test_rescaled_absence_and_closed_gate_are_explicit(source, tmp_path):
    client, put, _ = source
    put(
        f"run/patristic_peripherality/{OG}_patristic_peripherality.csv",
        "leaf,domain,patristic_peripherality_z,n_leaves\nA,domain1,0,10\n",
    )
    out = tmp_path / "old"
    bundle.create_bundle(client, ROOT, OG, out, include_structures=False)
    scores = rows(out / OG / "scoring_status.csv")
    selected = [r for r in scores if r["accession"] == "A" and r["modality"] == "patristic"]
    assert selected[0]["status"] == "scored"
    assert selected[1]["reason"] == "Score column not saved in this run"
    put(f"run/domain_splitting/gate/{OG}_gate.json", '{"gate_open":false}')
    closed = tmp_path / "closed"
    bundle.create_bundle(client, ROOT, OG, closed, include_structures=False)
    assert any("gate is closed" in r["reason"] for r in rows(closed / OG / "scoring_status.csv"))


def test_integrity_failure_does_not_install_file(source, tmp_path):
    client, _, _ = source
    entry = bundle.fetch(client, f"s3://test-bundle/second/{OG}.fa", tmp_path / "original")
    entry["sha256"] = "0" * 64
    with pytest.raises(ValueError, match="differs from recorded content"):
        bundle.fetch(client, entry["uri"], tmp_path / "bad", expected=entry)
    assert not (tmp_path / "bad").exists()
    assert not (tmp_path / "bad.part").exists()


def test_verify_cli_needs_no_aws_client_and_small_property_group_is_explained(
    source, tmp_path, monkeypatch
):
    client, put, _ = source
    client.delete_object(
        Bucket="test-bundle", Key=f"run/domain_properties/{OG}_physchem_peripherality_by_domain.csv"
    )
    put(f"run/domain_properties/{OG}_domain1_outliers.tsv", "protein_id\tscore_status\n")
    put(
        f"run/domain_properties/{OG}_domain1_properties.tsv",
        "protein_id\tlength\nA|domain1|cath|1-6\t6\n",
    )
    out = tmp_path / "small"
    bundle.create_bundle(client, ROOT, OG, out, include_structures=False)
    scores = rows(out / OG / "scoring_status.csv")
    a = [r for r in scores if r["accession"] == "A" and r["modality"] == "physchem"]
    assert all("Only 1 property rows" in r["reason"] for r in a)
    monkeypatch.setattr(bundle.boto3, "client", lambda *a, **kw: pytest.fail("AWS access"))
    bundle.main(["verify", str(out)])


@pytest.mark.parametrize("include_structures", [False, True])
def test_cli_structures_are_opt_in(source, tmp_path, monkeypatch, include_structures):
    client, _, _ = source
    original_inventory = bundle.inventory

    def inventory(s3, uri):
        if not include_structures:
            assert uri != "s3://test-bundle/structures", "Default must not list structure inventory"
        return original_inventory(s3, uri)

    monkeypatch.setattr(bundle, "inventory", inventory)
    monkeypatch.setattr(bundle.boto3, "client", lambda *args, **kwargs: client)
    ogs = tmp_path / "ogs.txt"
    ogs.write_text(OG)
    out = tmp_path / "bundle"
    args = ["download", "--run-root", ROOT, "--ogs", str(ogs), "--out", str(out)]
    bundle.main(args + (["--include-structures"] if include_structures else []))
    manifest = bundle.verify(out)
    assert manifest["options"]["include_structures"] is include_structures
    for path in (
        "shared/structures/UP0001/A.pdb",
        f"{OG}/run/domain_splitting/domain_pdbs/{OG}_A_domain1.pdb",
        f"{OG}/run/structural_alignment/bundles/{OG}_superposed.tar.gz",
    ):
        assert (out / path).exists() is include_structures
    assert (out / OG / f"run/structural_alignment/results/{OG}_alignment.json").exists()
    assert (out / OG / f"run/structural_peripherality/{OG}_structural_peripherality.csv").exists()
    if not include_structures:
        assert "Structure files were omitted" in (out / OG / "README.md").read_text()
        assert any("Structure file omitted" in item["reason"] for item in manifest["missing"])


def test_export_uses_shared_verified_store_and_preserves_manifest(source, tmp_path, monkeypatch):
    from asp_core.artifacts import ArtifactStore

    client, _, _ = source
    store = ArtifactStore(client, tmp_path / "artifacts")
    uri = f"{ROOT}/provenance/pipeline.yaml"
    store.get(uri)  # already retrieved by another consumer
    original = client.get_object
    fetched = []

    def get(**kwargs):
        fetched.append(kwargs["Key"])
        return original(**kwargs)

    monkeypatch.setattr(client, "get_object", get)
    manifest = bundle.create_bundle(client, ROOT, OG, tmp_path / "export", store=store)
    assert "run/provenance/pipeline.yaml" not in fetched
    assert bundle.verify(tmp_path / "export") == manifest
    assert next(f for f in manifest["files"] if f.get("uri") == uri)["sha256"]
