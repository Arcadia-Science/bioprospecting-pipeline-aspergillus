"""Smoke tests for the per-OG step-driver CLIs.

These tests cover the seam between `python -m aspergillus_bioutility.steps.<X>`
and the underlying `lib.process_orthogroup`. We don't reach into the libs
(they have their own tests) — instead we monkey-patch them to return a
canned result, then exercise:

  * argparse setup (every driver's `_build_parser`)
  * `--help` exits cleanly (catches malformed help strings)
  * the `--mode domain_only` short-circuit on whole-protein steps
  * the unified summary CSV is written under `cfg.local_results_dir`
  * `n_fail` is correctly counted from `result.get("error")`

The integration tests (`test_integration_*.py`) cover the happy path through
real libs; this file exists so a renamed flag or broken error-counting
shows up in seconds instead of after a 10-minute integration run.
"""

from __future__ import annotations
from pathlib import Path

import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.steps import (
    domain_properties as step_dp,
)
from aspergillus_bioutility.steps import (
    domain_rf as step_drf,
)
from aspergillus_bioutility.steps import (
    domain_scoping as step_dsc,
)
from aspergillus_bioutility.steps import (
    domain_splitting as step_ds,
)
from aspergillus_bioutility.steps import (
    msa_complexity as step_mc,
)
from aspergillus_bioutility.steps import (
    og_structural_alignment as step_oga,
)
from aspergillus_bioutility.steps import (
    patristic_distances as step_pd,
)
from aspergillus_bioutility.steps import (
    patristic_peripherality as step_pp,
)
from aspergillus_bioutility.steps import (
    properties_outliers as step_po,
)
from aspergillus_bioutility.steps import (
    structural_peripherality as step_sp,
)
from aspergillus_bioutility.steps import (
    tm_scores as step_tm,
)

ALL_STEPS = [
    ("domain_splitting", step_ds, {"full", "domain_only"}),
    ("domain_properties", step_dp, {"full", "domain_only"}),
    ("domain_rf", step_drf, {"full", "domain_only"}),
    ("domain_scoping", step_dsc, {"full", "domain_only"}),
    ("patristic_peripherality", step_pp, {"full", "domain_only"}),
    ("msa_complexity", step_mc, {"full", "domain_only"}),
    ("structural_peripherality", step_sp, {"full", "domain_only"}),
    ("og_structural_alignment", step_oga, {"full", "domain_only"}),
    ("tm_scores", step_tm, {"full"}),
    ("patristic_distances", step_pd, {"full"}),
    ("properties_outliers", step_po, {"full"}),
]


@pytest.fixture
def local_cfg_path(tmp_path):
    """A throwaway pipeline.yaml pointing local_results_dir at a tempdir.

    Avoids both real S3 calls and clobbering the developer's `data/` directory.
    """
    base_yaml = Path(__file__).parent.parent / "pipeline.yaml"
    base = yaml.safe_load(base_yaml.read_text())
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    return p


@pytest.fixture
def og_file(tmp_path):
    p = tmp_path / "ogs.txt"
    p.write_text("OG0000001\nOG0000002\n")
    return p


# ---------------------------------------------------------------------------
# argparse — every driver exposes the same core flags
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    "name,module,_modes", ALL_STEPS, ids=lambda x: x if isinstance(x, str) else ""
)
def test_help_exits_cleanly(name, module, _modes, capsys):
    """`--help` should exit zero on every driver. argparse raises SystemExit(0)."""
    # patristic_distances has subcommands; its top-level --help still works.
    with pytest.raises(SystemExit) as ei:
        module.main(["--help"])
    assert ei.value.code == 0
    out = capsys.readouterr().out
    assert "usage:" in out.lower()


@pytest.mark.parametrize(
    "name,module,modes", ALL_STEPS, ids=lambda x: x if isinstance(x, str) else ""
)
def test_modes_set_declared(name, module, modes):
    """Every driver exports a `MODES` set; orchestrator prunes the DAG by it."""
    assert hasattr(module, "MODES"), f"{name} is missing MODES"
    assert isinstance(module.MODES, set)
    assert module.MODES == modes


# ---------------------------------------------------------------------------
# Mode skip — whole-protein steps short-circuit on `--mode domain_only`
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("module", [step_tm, step_po], ids=["tm_scores", "properties_outliers"])
def test_whole_protein_driver_skips_in_domain_only_mode(
    module, local_cfg_path, og_file, monkeypatch
):
    base = yaml.safe_load(local_cfg_path.read_text())
    base["mode"] = "domain_only"
    local_cfg_path.write_text(yaml.safe_dump(base))

    # If we didn't short-circuit we'd hit the lib — which would try to talk to
    # S3. Replace `lib.process_orthogroup` with a sentinel that explodes if called.
    def boom(*_a, **_kw):
        raise AssertionError("lib should not be invoked when mode=domain_only")

    monkeypatch.setattr(module.lib, "process_orthogroup", boom)

    rc = module.main(["--orthogroups", str(og_file), "--config", str(local_cfg_path)])
    assert rc == 0


def test_patristic_driver_skips_in_domain_only_mode(local_cfg_path, og_file, monkeypatch):
    """The patristic driver has subcommands but the mode-skip is at top level."""
    base = yaml.safe_load(local_cfg_path.read_text())
    base["mode"] = "domain_only"
    local_cfg_path.write_text(yaml.safe_dump(base))

    def boom(*_a, **_kw):
        raise AssertionError("lib should not be invoked when mode=domain_only")

    monkeypatch.setattr(step_pd.lib, "process_orthogroup", boom)
    monkeypatch.setattr(step_pd.lib, "aggregate_discordance", boom)

    rc = step_pd.main(
        [
            "per-og",
            "--orthogroups",
            str(og_file),
            "--config",
            str(local_cfg_path),
        ]
    )
    assert rc == 0


# ---------------------------------------------------------------------------
# End-to-end driver dispatch with the lib mocked
# ---------------------------------------------------------------------------


def _mock_result(error: bool = False):
    if error:
        return {"orthogroup": "OG0000001", "error": "boom", "skipped": False, "paths_written": []}
    return {"orthogroup": "OG0000001", "skipped": False, "paths_written": [], "status": "ok"}


@pytest.mark.parametrize(
    "module,extra_args",
    [
        # domain_splitting is excluded here (it dispatches to cath_lib, not lib) — it
        # has its own success/failure tests below.
        (step_dp, []),
        (step_drf, ["--threads", "1"]),
        (step_dsc, ["--threads", "1"]),
        (step_pp, []),
        (step_mc, []),
        (step_sp, ["--threads", "1"]),
        (step_oga, []),
        (step_tm, ["--threads", "1"]),
        (step_po, []),
    ],
    ids=[
        "domain_properties",
        "domain_rf",
        "domain_scoping",
        "patristic_peripherality",
        "msa_complexity",
        "structural_peripherality",
        "og_structural_alignment",
        "tm_scores",
        "properties_outliers",
    ],
)
def test_driver_writes_summary_and_returns_zero_on_success(
    module, extra_args, local_cfg_path, og_file, monkeypatch
):
    monkeypatch.setattr(module.lib, "process_orthogroup", lambda *a, **k: _mock_result())
    # Also stub orthogroups.resolve so we don't hit S3 to validate the OG list.
    monkeypatch.setattr(
        module.orthogroups, "resolve_orthogroups", lambda *a, **k: ["OG0000001", "OG0000002"]
    )

    rc = module.main(["--orthogroups", str(og_file), "--config", str(local_cfg_path)] + extra_args)
    assert rc == 0

    # Verify the unified summary CSV was written under cfg.local_results_dir.
    cfg = load_config(local_cfg_path)
    summary_dir = cfg.local_results_dir / "summaries"
    csvs = list(summary_dir.glob("*.csv"))
    assert csvs, f"{module.__name__}: no summary CSV written"


def test_domain_splitting_driver_writes_summary_and_returns_zero(
    local_cfg_path, og_file, monkeypatch
):
    """The standalone domain_splitting CLI dispatches to the CATH splitter."""
    monkeypatch.setattr(
        step_ds.cath_lib, "process_orthogroup_cath", lambda *a, **k: _mock_result()
    )
    monkeypatch.setattr(
        step_ds.orthogroups, "resolve_orthogroups", lambda *a, **k: ["OG0000001", "OG0000002"]
    )
    rc = step_ds.main(["--orthogroups", str(og_file), "--config", str(local_cfg_path)])
    assert rc == 0
    cfg = load_config(local_cfg_path)
    csvs = list((cfg.local_results_dir / "summaries").glob("*.csv"))
    assert csvs, "domain_splitting: no summary CSV written"


def test_driver_returns_nonzero_when_any_og_fails(local_cfg_path, og_file, monkeypatch):
    """Smoke-test the unified `n_fail = sum(1 for r in results if r.get('error'))`
    idiom by injecting a failure on one OG."""
    calls = {"n": 0}

    def fake(*_a, **_kw):
        calls["n"] += 1
        return _mock_result(error=(calls["n"] == 1))

    monkeypatch.setattr(step_ds.cath_lib, "process_orthogroup_cath", fake)
    monkeypatch.setattr(
        step_ds.orthogroups, "resolve_orthogroups", lambda *a, **k: ["OG0000001", "OG0000002"]
    )
    rc = step_ds.main(["--orthogroups", str(og_file), "--config", str(local_cfg_path)])
    assert rc == 1


def test_patristic_aggregate_returns_zero_on_no_pairs(local_cfg_path, og_file, monkeypatch):
    """`patristic aggregate` used to return 1 when n_pairs=0 — that was wrong
    (empty aggregate is a legitimate outcome). Audit item: §2 step driver schema."""
    monkeypatch.setattr(
        step_pd.lib,
        "aggregate_discordance",
        lambda *a, **k: {"n_pairs": 0, "n_ogs_scored": 0, "paths_written": []},
    )
    monkeypatch.setattr(step_pd.orthogroups, "resolve_orthogroups", lambda *a, **k: ["OG0000001"])
    rc = step_pd.main(
        [
            "aggregate",
            "--orthogroups",
            str(og_file),
            "--config",
            str(local_cfg_path),
        ]
    )
    assert rc == 0
