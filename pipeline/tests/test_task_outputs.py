"""Exercise the Nextflow output wrapper with real object listings in mock S3."""

import json
from dataclasses import replace

import boto3
import pytest
import s3fs
from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib.domain_rf import find_domain_fastas
from aspergillus_bioutility.steps import run_step, task_outputs


@pytest.mark.parametrize(("first_status", "retry_domains"), [(1, (1,)), (0, ())])
def test_task_replaces_its_outputs(
    tmp_path, moto_endpoint, monkeypatch, first_status, retry_domains
):
    cfg = replace(load_config(), s3_bucket="test-task-outputs", s3_prefix="runs/task-output-test")
    s3 = boto3.client("s3")
    s3.create_bucket(Bucket=cfg.s3_bucket)
    session = "workflow-test-session"
    og = "OG0000001"
    other_og = "OG0000002"
    monkeypatch.setattr(task_outputs, "load_config", lambda *args, **kwargs: cfg)

    def run(orthogroup, domains, status):
        def fake_step(_argv):
            for domain in domains:
                with bio_io.open_for_write(paths.domain_fasta(orthogroup, domain, cfg=cfg)) as out:
                    out.write(f"{orthogroup} {domain} test data\n")
            return status

        monkeypatch.setattr(run_step, "main", fake_step)
        return task_outputs.main(
            [
                "--config",
                str(tmp_path / "config.yml"),
                "--run-id",
                cfg.run_id,
                "--session-id",
                session,
                "--task",
                f"domain_splitting/{orthogroup}",
                "run_step",
            ]
        )

    assert run(og, (1, 2), first_status) == first_status
    assert run(other_og, (2,), 0) == 0
    assert run(og, retry_domains, 0) == 0

    # A downstream Nextflow task starts in a separate process with a fresh S3 listing.
    s3fs.S3FileSystem.clear_instance_cache()
    assert [domain for domain, _ in find_domain_fastas(og, cfg=cfg)] == list(retry_domains)
    assert [domain for domain, _ in find_domain_fastas(other_og, cfg=cfg)] == [2]
    assert (
        s3.list_objects_v2(Bucket=cfg.s3_bucket, Prefix=f"{cfg.s3_prefix}/_nextflow_staging/")[
            "KeyCount"
        ]
        == 0
    )
    receipt = s3.get_object(
        Bucket=cfg.s3_bucket,
        Key=f"{cfg.s3_prefix}/_nextflow_outputs/{session}/domain_splitting/{og}.json",
    )
    with receipt["Body"] as body:
        assert set(json.load(body)) == {
            paths.domain_fasta(og, domain, cfg=cfg).removeprefix(f"s3://{cfg.s3_bucket}/")
            for domain in retry_domains
        }
    task_outputs.validate_outputs(s3, cfg, session)
