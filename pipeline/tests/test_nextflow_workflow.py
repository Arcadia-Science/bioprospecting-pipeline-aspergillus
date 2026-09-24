"""Exercise actual Nextflow parameter routing, with offline Python task doubles."""

import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

NEXTFLOW = shutil.which("nextflow")
WORKFLOW = Path(__file__).resolve().parents[1] / "nextflow" / "main.nf"
pytestmark = [pytest.mark.slow, pytest.mark.skipif(not NEXTFLOW, reason="nextflow unavailable")]


def _run(tmp_path, *options, env=None):
    return subprocess.run(
        [
            NEXTFLOW,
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
            "--mode",
            "domain_only",
            *options,
        ],
        cwd=tmp_path,
        env=env,
        text=True,
        capture_output=True,
        timeout=120,
    )


def test_custom_config_reaches_every_stage_and_drivers_are_run_scoped(tmp_path):
    # Run the real DAG; replace biological/network work at the process boundary.
    # Every task records the actual CLI arguments Nextflow rendered for it.
    fake_bin = tmp_path / "bin"
    fake_bin.mkdir()
    fake_python = fake_bin / "python"
    fake_python.write_text(
        f"#!{sys.executable}\n"
        "import json, pathlib, sys\n"
        "args = sys.argv[1:]\n"
        "pathlib.Path('task-args.json').write_text(json.dumps(args))\n"
        "if args == ['-']:\n"
        "    pathlib.Path('resolver.py').write_text(sys.stdin.read())\n"
        "    pathlib.Path('ogs.txt').write_text('OG0000001\\n')\n"
        "elif '--out' in args:\n"
        "    out = pathlib.Path(args[args.index('--out') + 1])\n"
        "    out.write_text('orthogroup,gate_open\\nOG0000001,true\\n')\n"
    )
    fake_python.chmod(0o755)
    custom = tmp_path / "custom.yaml"
    custom.write_text("run_id: 2026_09_workflow_test\n")
    env = {**os.environ, "PATH": f"{fake_bin}{os.pathsep}{os.environ['PATH']}"}
    result = _run(tmp_path, "--config", str(custom), env=env)
    assert result.returncode == 0, result.stdout + result.stderr
    records = [json.loads(p.read_text()) for p in (tmp_path / "work").rglob("task-args.json")]
    modules = {args[1] for args in records if args[0] == "-m"}
    assert modules == {
        "aspergillus_bioutility.steps.run_step",
        "aspergillus_bioutility.steps.aggregate_step",
        "aspergillus_bioutility.steps.triage_outliers",
        "aspergillus_bioutility.steps.figure_og",
        "aspergillus_bioutility.steps.figures_aggregate",
    }
    for args in records:
        if args[0] == "-m":
            assert args[args.index("--config") + 1] == str(custom)
        if "--driver-source" in args:
            assert args[args.index("--driver-source") + 1] == "s3"
    rf_reduce = next(
        args
        for args in records
        if "domain_rf" in args and "aspergillus_bioutility.steps.aggregate_step" in args
    )
    assert Path(rf_reduce[rf_reduce.index("--out") + 1]).name == "domain_vs_og_rf.csv"
    resolver = next((tmp_path / "work").rglob("resolver.py")).read_text()
    assert f'load_config("{custom}"' in resolver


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
