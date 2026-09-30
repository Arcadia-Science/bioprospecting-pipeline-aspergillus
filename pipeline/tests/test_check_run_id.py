"""Run-ID protection against accidental reuse, using an isolated S3 backend."""

import json
from dataclasses import replace

import boto3
import pytest
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.steps.check_run_id import MARKER, check_run_id
from botocore.exceptions import ClientError


@pytest.fixture
def run_store(moto_endpoint):
    s3 = boto3.client("s3")
    s3.create_bucket(Bucket="run-guard-test")
    cfg = replace(
        load_config(run_id_override="2026_09_guard"),
        s3_bucket="run-guard-test",
        s3_prefix="runs/2026_09_guard",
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
    assert json.loads(original)["session_id"] == "first-session"
    # Retrying the preflight within the same Nextflow session is safe.
    check_run_id(cfg, session_id="first-session", resume=False)
    with pytest.raises(ValueError, match="-resume first-session") as err:
        check_run_id(cfg, session_id="new-session", resume=False)
    assert cfg.run_id in str(err.value)
    assert "choose a new --run_id" in str(err.value)
    check_run_id(cfg, session_id="first-session", resume=True)
    assert s3.get_object(Bucket=cfg.s3_bucket, Key=key)["Body"].read() == original


@pytest.mark.parametrize(
    "artifact", ["summaries/domain_index.csv", "domain_splitting/a.json", "result.csv"]
)
def test_legacy_results_require_resume_and_are_not_modified(run_store, artifact):
    s3, cfg = run_store
    key = cfg.s3_prefix + "/" + artifact
    s3.put_object(Bucket=cfg.s3_bucket, Key=key, Body=b"original")
    with pytest.raises(ValueError, match="already exists"):
        check_run_id(cfg, session_id="new", resume=False)
    check_run_id(cfg, session_id="old", resume=True)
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
