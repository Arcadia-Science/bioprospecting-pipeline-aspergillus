"""Run-ID protection against accidental reuse, using an isolated S3 backend."""

import json
from dataclasses import replace

import boto3
import pytest
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.steps.check_run_id import MARKER, check_run_id
from aspergillus_bioutility.steps.task_outputs import _finish_outputs
from botocore.exceptions import ClientError


@pytest.fixture
def run_store(moto_endpoint, tmp_path):
    s3 = boto3.client("s3")
    s3.create_bucket(Bucket="run-guard-test")
    cfg = replace(
        load_config(run_id_override="2026_09_guard"),
        s3_bucket="run-guard-test",
        s3_prefix="runs/2026_09_guard",
        afdb_present_genes_dir=tmp_path / "present",
        cath_db_local=tmp_path / "cath",
        cath_domain_list_local=tmp_path / "doms",
    )
    return s3, cfg


def test_fresh_run_reserves_prefix_and_repeated_launch_requires_resume(run_store):
    s3, cfg = run_store
    # The documented preparation uploads input files before the first launch.
    s3.put_object(
        Bucket=cfg.s3_bucket, Key=cfg.s3_prefix + "/provenance/ogs.txt", Body=b"OG0000001"
    )
    check_run_id(cfg, session_id="first-session", resume=False)
    key = cfg.s3_prefix + "/" + MARKER
    original = s3.get_object(Bucket=cfg.s3_bucket, Key=key)["Body"].read()
    marker = json.loads(original)
    assert marker["session_id"] == "first-session"
    assert marker["config_hash"] == cfg.fingerprint()
    assert marker["mode"] == cfg.mode
    # Retrying the preflight within the same Nextflow session is safe.
    check_run_id(cfg, session_id="first-session", resume=False)
    with pytest.raises(ValueError, match="-resume first-session") as err:
        check_run_id(cfg, session_id="new-session", resume=False)
    assert cfg.run_id in str(err.value)
    assert "choose a new --run_id" in str(err.value)
    check_run_id(cfg, session_id="first-session", resume=True)
    assert s3.get_object(Bucket=cfg.s3_bucket, Key=key)["Body"].read() == original


def test_resume_rejects_changed_config_mode_session_and_destination(run_store, tmp_path):
    _, cfg = run_store
    check_run_id(cfg, session_id="old", resume=False, mode="domain_only")
    check_run_id(cfg, session_id="old", resume=True, mode="domain_only")
    with pytest.raises(ValueError, match="Configuration or mode changed"):
        check_run_id(cfg, session_id="old", resume=True, mode="full")
    changed = replace(cfg, noveltree_msa_prefix="s3://another-source/msa/")
    with pytest.raises(ValueError, match="Configuration or mode changed"):
        check_run_id(changed, session_id="old", resume=True, mode="domain_only")
    with pytest.raises(ValueError, match="another Nextflow session"):
        check_run_id(cfg, session_id="different", resume=True, mode="domain_only")
    with pytest.raises(ValueError, match="No existing run to resume"):
        check_run_id(replace(cfg, s3_prefix="different/run"), session_id="old", resume=True)
    with pytest.raises(ValueError, match="run ID in the marker"):
        check_run_id(replace(cfg, run_id="2026_09_wrong"), session_id="old", resume=True)
    with pytest.raises(ValueError, match="reference data"):
        check_run_id(
            replace(cfg, cath_db_local=tmp_path / "different-db"),
            session_id="old",
            resume=True,
            mode="domain_only",
        )


def test_resume_rejects_changed_cohort_and_reference_bytes(run_store, tmp_path):
    _, cfg = run_store
    reference = tmp_path / "cath.txt"
    reference.write_text("abc")
    cfg = replace(cfg, cath_domain_list_local=reference)
    check_run_id(cfg, session_id="old", resume=False, cohort_hash="a")
    with pytest.raises(ValueError, match="orthogroup list"):
        check_run_id(cfg, session_id="old", resume=True, cohort_hash="b")
    reference.write_text("def")
    with pytest.raises(ValueError, match="reference data"):
        check_run_id(cfg, session_id="old", resume=True, cohort_hash="a")


def test_resume_rejects_a_replacement_at_the_same_output_key(run_store):
    s3, cfg = run_store
    check_run_id(cfg, session_id="old", resume=False)
    key = f"{cfg.s3_prefix}/summaries/domain_index.csv"
    uri = f"s3://{cfg.s3_bucket}/{key}"
    s3.put_object(Bucket=cfg.s3_bucket, Key=key, Body=b"original")
    _finish_outputs(s3, cfg, "old", "aggregate/domain_splitting", {uri})
    check_run_id(cfg, session_id="old", resume=True)
    s3.put_object(Bucket=cfg.s3_bucket, Key=key, Body=b"replaced")
    with pytest.raises(ValueError, match=f"Recorded Nextflow output changed: {uri}"):
        check_run_id(cfg, session_id="old", resume=True)


@pytest.mark.parametrize("interrupted_at", ["delete", "receipt"])
def test_resume_recovers_interrupted_output_cleanup(run_store, monkeypatch, interrupted_at):
    s3, cfg = run_store
    bucket = cfg.s3_bucket
    run_prefix = cfg.s3_prefix
    session, task = "old", "domain_splitting/OG0000001"
    s3_prefix = f"s3://{bucket}/"
    retained = f"{run_prefix}/results/a"
    obsolete = f"{run_prefix}/results/b"
    receipt = f"{run_prefix}/_nextflow_outputs/{session}/{task}.json"
    staged = f"{run_prefix}/_nextflow_staging/{session}/{task}/write/results/a"
    check_run_id(cfg, session_id=session, resume=False)
    original = s3.put_object(Bucket=bucket, Key=retained, Body=b"retained")["ETag"]
    s3.put_object(Bucket=bucket, Key=obsolete, Body=b"obsolete")
    _finish_outputs(s3, cfg, session, task, {s3_prefix + retained, s3_prefix + obsolete})
    s3.put_object(Bucket=bucket, Key=staged, Body=b"retained")

    put_object = s3.put_object

    def interrupt_final_receipt(**kwargs):
        if kwargs["Key"] == receipt and "pending_cleanup" not in json.loads(kwargs["Body"]):
            raise RuntimeError("worker interrupted")
        return put_object(**kwargs)

    def interrupt_deletion(**kwargs):
        raise RuntimeError("worker interrupted")

    with monkeypatch.context() as patch:
        if interrupted_at == "delete":
            patch.setattr(s3, "delete_objects", interrupt_deletion)
        else:
            patch.setattr(s3, "put_object", interrupt_final_receipt)
        with pytest.raises(RuntimeError, match="worker interrupted"):
            _finish_outputs(s3, cfg, session, task, {s3_prefix + retained})

    s3.put_object(Bucket=bucket, Key=retained, Body=b"unexpected replacement")
    with pytest.raises(
        ValueError, match=f"Recorded Nextflow output changed: {s3_prefix}{retained}"
    ):
        check_run_id(cfg, session_id=session, resume=True)

    s3.put_object(Bucket=bucket, Key=retained, Body=b"retained")
    check_run_id(cfg, session_id=session, resume=True)
    with s3.get_object(Bucket=bucket, Key=receipt)["Body"] as body:
        assert json.load(body) == {retained: original}
    for key in (obsolete, staged):
        assert s3.list_objects_v2(Bucket=bucket, Prefix=key)["KeyCount"] == 0


@pytest.mark.parametrize(
    "artifact", ["summaries/domain_index.csv", "domain_splitting/a.json", "result.csv"]
)
def test_legacy_results_require_resume_and_are_not_modified(run_store, artifact):
    s3, cfg = run_store
    key = cfg.s3_prefix + "/" + artifact
    s3.put_object(Bucket=cfg.s3_bucket, Key=key, Body=b"original")
    with pytest.raises(ValueError, match="already exists"):
        check_run_id(cfg, session_id="new", resume=False)
    with pytest.raises(ValueError, match="allow_legacy_resume"):
        check_run_id(cfg, session_id="old", resume=True)
    root = f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}"
    with pytest.raises(ValueError, match="belongs to"):
        check_run_id(
            cfg, session_id="old", resume=True, allow_legacy_resume=True, expected_root=root + "x"
        )
    check_run_id(cfg, session_id="old", resume=True, allow_legacy_resume=True, expected_root=root)
    assert s3.get_object(Bucket=cfg.s3_bucket, Key=key)["Body"].read() == b"original"
    assert s3.list_objects_v2(Bucket=cfg.s3_bucket)["KeyCount"] == 1


def test_other_run_prefix_is_not_a_collision(run_store):
    s3, cfg = run_store
    s3.put_object(Bucket=cfg.s3_bucket, Key=cfg.s3_prefix + "_other/result.csv", Body=b"old")
    check_run_id(cfg, session_id="new", resume=False)


def test_concurrent_claim_cannot_overwrite_winner(run_store, monkeypatch):
    s3, cfg = run_store
    original_put = s3.put_object

    def racing_put(**kwargs):
        original_put(Bucket=kwargs["Bucket"], Key=kwargs["Key"], Body=b'{"session_id":"winner"}')
        return original_put(**kwargs)

    monkeypatch.setattr(s3, "put_object", racing_put)
    monkeypatch.setattr(boto3, "client", lambda _: s3)
    with pytest.raises(ValueError, match="-resume winner"):
        check_run_id(cfg, session_id="loser", resume=False)


def test_access_failure_is_not_treated_as_an_unused_run(run_store, monkeypatch):
    s3, cfg = run_store

    def denied(**kwargs):
        raise ClientError({"Error": {"Code": "AccessDenied"}}, "GetObject")

    monkeypatch.setattr(s3, "get_object", denied)
    monkeypatch.setattr(boto3, "client", lambda _: s3)
    with pytest.raises(ClientError, match="AccessDenied"):
        check_run_id(cfg, session_id="new", resume=False)
