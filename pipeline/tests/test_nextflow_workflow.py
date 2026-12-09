"""Exercise actual Nextflow parameter routing, with offline Python task doubles."""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

NEXTFLOW = shutil.which("nextflow")
WORKFLOW = Path(__file__).resolve().parents[1] / "nextflow" / "main.nf"
pytestmark = [pytest.mark.slow, pytest.mark.skipif(not NEXTFLOW, reason="nextflow unavailable")]


def _run(tmp_path, *options, env=None):
    # Python task doubles do not need four CPUs. Give the test executor enough
    # slots to exercise the configured allocations on small CI runners.
    executor_config = tmp_path / "executor.config"
    executor_config.write_text("executor.cpus = 4\n")
    return subprocess.run(
        [
            NEXTFLOW,
            "-c",
            str(executor_config),
            "run",
            str(WORKFLOW),
            "-profile",
            "local",
            "-work-dir",
            str(tmp_path / "work"),
            "--outdir",
            str(tmp_path / "published"),
            "--run_id",
            "2026_09_workflow_test",
            *options,
        ],
        cwd=tmp_path,
        env=env,
        text=True,
        capture_output=True,
        timeout=120,
    )


@pytest.mark.parametrize(
    "cli_mode, cap, skip_triage, all_gated",
    [
        (None, 1, True, False),
        ("full", 0, False, False),
        ("full", None, True, True),
        (None, None, False, False),
    ],
)
def test_custom_config_reaches_every_stage_and_drivers_are_run_scoped(
    tmp_path, cli_mode, cap, skip_triage, all_gated
):
    # Run the real DAG; replace biological/network work at the process boundary.
    # Every task records the actual CLI arguments Nextflow rendered for it.
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    fake_python = fake_bin / "python"
    fake_python.write_text(
        f"#!{sys.executable}\n"
        "import json, pathlib, sys, yaml\n"
        "args = sys.argv[1:]\n"
        "if args[:2] == ['-m', 'aspergillus_bioutility.steps.task_outputs']:\n"
        "    i = args.index('--task') + 2\n"
        "    args = ['-m', 'aspergillus_bioutility.steps.' + args[i], *args[2:6], *args[i+1:]]\n"
        "pathlib.Path('task-args.json').write_text(json.dumps(args))\n"
        "if '--settings-out' in args:\n"
        "    cfg = yaml.safe_load(pathlib.Path(args[args.index('--config') + 1]).read_text())\n"
        "    mode = args[args.index('--mode') + 1] if '--mode' in args else cfg['mode']\n"
        "    out = pathlib.Path(args[args.index('--settings-out') + 1])\n"
        "    out.write_text(json.dumps({'mode': mode, 'max_per_og': cfg['max_per_og']}))\n"
        "    pathlib.Path('resolved_ogs.txt').write_text('OG0000002\\nOG0000001\\n')\n"
        "elif '--out' in args:\n"
        "    out = pathlib.Path(args[args.index('--out') + 1])\n"
        "    og = args[args.index('--og') + 1] if '--og' in args else 'OG0000001'\n"
        f"    out.write_text(f'orthogroup,gate_open\\n{{og}},{str(not all_gated).lower()}\\n')\n"
    )
    fake_python.chmod(0o755)
    custom = tmp_path / "custom settings.yaml"
    custom.write_text(json.dumps({"mode": "domain_only", "max_per_og": cap}))
    env = {**os.environ, "PATH": f"{fake_bin}{os.pathsep}{os.environ['PATH']}"}
    override = ["--mode", cli_mode] if cli_mode else []
    if skip_triage:
        override += ["--skip_triage", "true"]
    result = _run(tmp_path, "--config", str(custom), *override, env=env)
    assert result.returncode == 0, result.stdout + result.stderr
    records = [json.loads(p.read_text()) for p in (tmp_path / "work").rglob("task-args.json")]
    modules = {args[1] for args in records if args[0] == "-m"}
    expected = {
        "aspergillus_bioutility.steps.check_run_id",
        "aspergillus_bioutility.steps.run_step",
        "aspergillus_bioutility.steps.aggregate_step",
        "aspergillus_bioutility.steps.figures_aggregate",
    }
    if not skip_triage:
        expected.add("aspergillus_bioutility.steps.triage_outliers")
    eligible = [] if all_gated else ["OG0000001", "OG0000002"][:cap]
    if eligible:
        expected.add("aspergillus_bioutility.steps.figure_og")
    assert modules == expected
    steps = [
        args for args in records if args[:2] == ["-m", "aspergillus_bioutility.steps.run_step"]
    ]
    assert {args[args.index("--mode") + 1] for args in steps} == {cli_mode or "domain_only"}
    assert any("tm_scores" in args for args in steps) == (cli_mode == "full" and not all_gated)
    assert any("--discordance" in args for args in records) == (cli_mode == "full")
    split = next(args for args in steps if "domain_splitting" in args)
    assert split[split.index("--threads") + 1] == "4"
    assert "--force" in split
    figures = [
        args for args in records if args[:2] == ["-m", "aspergillus_bioutility.steps.figure_og"]
    ]
    assert sorted(args[args.index("--og") + 1] for args in figures) == eligible
    for args in records:
        if args[0] == "-m":
            assert args[args.index("--config") + 1] == str(custom)
        if "--driver-source" in args:
            assert args[args.index("--driver-source") + 1] == "s3"
            assert args[args.index("--mode") + 1] == (cli_mode or "domain_only")
    if not all_gated:
        rf_reduce = next(
            args
            for args in records
            if "domain_rf" in args and "aspergillus_bioutility.steps.aggregate_step" in args
        )
        assert Path(rf_reduce[rf_reduce.index("--out") + 1]).name == "domain_vs_og_rf.csv"


def test_run_id_guard_rejects_fresh_reuse_but_resume_preserves_task_cache(tmp_path, moto_endpoint):
    import boto3
    import yaml

    s3 = boto3.client("s3")
    s3.create_bucket(Bucket="workflow-run-guard")
    cohort_uri = "s3://workflow-run-guard/inputs/ogs.txt"
    s3.put_object(Bucket="workflow-run-guard", Key="inputs/ogs.txt", Body=b"OG0000002\n")
    s3.put_object(Bucket="workflow-run-guard", Key="alignments/OG0000001.fa", Body=b">P1\nACD\n")
    s3.put_object(
        Bucket="workflow-run-guard", Key="alignments/OG0000002.fa", Body=b">P1\nACD\n>P2\nACE\n"
    )
    config = yaml.safe_load((WORKFLOW.parent.parent / "pipeline.yaml").read_text())
    config["mode"] = "domain_only"
    config["s3"] = {"bucket": "workflow-run-guard", "prefix": "runs/{run_id}"}
    config["noveltree"]["msa_prefix"] = "s3://workflow-run-guard/alignments"
    config["run"]["gating"]["max_og_members"] = 1
    config["local"]["results_dir"] = str(tmp_path / "data")
    config["local"]["cache_dir"] = str(tmp_path / "cache")
    config["afdb"]["present_genes_dir"] = str(tmp_path / "reference")
    config["cath"] = {
        "db_local": str(tmp_path / "cath"),
        "domain_list_local": str(tmp_path / "doms"),
    }
    custom = tmp_path / "config with spaces.yaml"
    custom.write_text(yaml.safe_dump(config))
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    fake = fake_bin / "python"
    # Execute the actual guard and output wrapper against moto; replace the
    # biological work with a single artifact and a closed gate.
    fake.write_text(
        f"#!{sys.executable}\n"
        "import os, pathlib, sys\n"
        "args = sys.argv[1:]\n"
        "if args[1] == 'aspergillus_bioutility.steps.task_outputs' and 'run_step' in args:\n"
        "    from aspergillus_bioutility import io, paths\n"
        "    from aspergillus_bioutility.config import load_config\n"
        "    from aspergillus_bioutility.steps import run_step, task_outputs\n"
        "    def fake_step(argv):\n"
        "        cfg = load_config(argv[1], run_id_override=argv[3])\n"
        "        with io.open_for_write(paths.domain_manifest('OG0000001', cfg=cfg)) as handle:\n"
        "            handle.write('synthetic domain manifest')\n"
        "        out = pathlib.Path(argv[argv.index('--out')+1])\n"
        "        out.write_text('orthogroup,gate_open\\nOG0000001,false\\n')\n"
        "        return 0\n"
        "    run_step.main = fake_step\n"
        "    sys.exit(task_outputs.main(args[2:]))\n"
        "os.execv(sys.executable, [sys.executable, *args])\n"
    )
    fake.chmod(0o755)
    env = {**os.environ, "PATH": f"{fake_bin}{os.pathsep}{os.environ['PATH']}"}
    options = (
        "--config",
        str(custom),
        "--orthogroups",
        cohort_uri,
        "--skip_triage",
        "true",
        "--skip_figures",
        "true",
    )
    oversized = _run(tmp_path, *options, env=env)
    assert oversized.returncode != 0
    assert "exceed the 1-member ceiling" in oversized.stdout + oversized.stderr
    assert s3.list_objects_v2(Bucket="workflow-run-guard", Prefix="runs/")["KeyCount"] == 0

    s3.put_object(Bucket="workflow-run-guard", Key="inputs/ogs.txt", Body=b"OG0000001\n")
    first = _run(tmp_path, *options, env=env)
    assert first.returncode == 0, first.stdout + first.stderr
    session = re.search(r"Session UUID: ([\w-]+)", (tmp_path / ".nextflow.log").read_text())[1]

    rejected = _run(tmp_path, *options, env=env)
    assert rejected.returncode != 0
    output = rejected.stdout + rejected.stderr
    assert "Refusing to reuse results" in output
    assert f"-resume {session}" in output
    assert "process > RESOLVE_OGS" not in output

    resumed = _run(tmp_path, *options, "-resume", session, env=env)
    assert resumed.returncode == 0, resumed.stdout + resumed.stderr
    import csv

    rows = list(
        csv.DictReader(
            (tmp_path / "published/data/nextflow_reports/trace.txt").open(), delimiter="\t"
        )
    )
    assert next(r for r in rows if r["name"].startswith("CHECK_RUN_ID"))["status"] == "COMPLETED"
    downstream = [r for r in rows if not r["name"].startswith("CHECK_RUN_ID")]
    assert downstream
    assert all(r["status"] == "CACHED" for r in downstream), downstream

    s3.put_object(Bucket="workflow-run-guard", Key="inputs/ogs.txt", Body=b"OG0000002\n")
    changed = _run(tmp_path, *options, "-resume", session, env=env)
    assert changed.returncode != 0
    assert (
        "orthogroup list, reference data, or worker image changed"
        in changed.stdout + changed.stderr
    )

    # The same session cannot fall back to an unmarked run at another root.
    config["s3"]["prefix"] = "old/{run_id}"
    custom.write_text(yaml.safe_dump(config))
    s3.put_object(
        Bucket="workflow-run-guard",
        Key="old/2026_09_workflow_test/summaries/domain_index.csv",
        Body=b"orthogroup\nOG0000002\n",
    )
    redirected = _run(
        tmp_path, *options, "-resume", session, "--allow_legacy_resume", "true", env=env
    )
    assert redirected.returncode != 0
    assert "belongs to s3://workflow-run-guard/runs/" in redirected.stdout + redirected.stderr

    config["s3"]["prefix"] = "runs/{run_id}"
    custom.write_text(yaml.safe_dump(config))
    s3.put_object(Bucket="workflow-run-guard", Key="inputs/ogs.txt", Body=b"OG0000001\n")
    s3.delete_object(
        Bucket="workflow-run-guard",
        Key="runs/2026_09_workflow_test/domain_splitting/manifests/OG0000001_domains.tsv",
    )
    missing = _run(tmp_path, *options, "-resume", session, env=env)
    output = missing.stdout + missing.stderr
    assert missing.returncode != 0
    assert "Recorded Nextflow output is missing" in output
    assert "OG0000001_domains.tsv" in output
    assert "process > DOMAIN_SPLITTING" not in output


@pytest.mark.parametrize(
    ("option", "value", "message"),
    [
        ("--driver_source", "local", "local publishDir copies are asynchronous"),
        ("--run_step_config", "other.yaml", "--run_step_config is retired"),
    ],
)
def test_unsafe_driver_or_divergent_config_rejected_before_tasks(tmp_path, option, value, message):
    result = _run(tmp_path, "-stub-run", option, value)
    assert result.returncode != 0
    assert message in result.stdout + result.stderr
    assert not list((tmp_path / "work").rglob(".command.sh"))
