"""Unit tests for the Nextflow per-OG dispatcher (``steps/run_step``) and the
shared fragment helpers (``lib/aggregate``).

No S3 / bioinformatics tools: each ``lib.*.process_orthogroup`` is monkeypatched
to a stub so we test the dispatch wiring (right handler, ``threads`` forwarding,
``domain_splitting`` method branching, full-only gating) and the fragment
serialization / concat logic in isolation.
"""

from __future__ import annotations
import csv
from pathlib import Path

import pytest
from aspergillus_bioutility.lib import aggregate as agg
from aspergillus_bioutility.steps import run_step

# Path to the shipped config so load_config() works offline (no S3 touched).
_CONFIG = Path(__file__).resolve().parents[1] / "pipeline.yaml"
_RUN_ID = "2026_07_test0000"


def _run(argv_extra, out_path):
    argv = [
        "--config",
        str(_CONFIG),
        "--run-id",
        _RUN_ID,
        "--out",
        str(out_path),
    ] + argv_extra
    return run_step.main(argv)


def _read_single_row(csv_path: Path) -> dict:
    with open(csv_path, newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) == 1, f"expected one fragment row, got {len(rows)}"
    return rows[0]


# ---------------------------------------------------------------------------
# Dispatch: the right lib function is called and its dict becomes the fragment.
# ---------------------------------------------------------------------------


def test_dispatch_writes_fragment(monkeypatch, tmp_path):
    from aspergillus_bioutility.lib import domain_properties as dp

    monkeypatch.setattr(
        dp,
        "process_orthogroup",
        lambda og, *, cfg: {"orthogroup": og, "n_domains": 3, "skipped": False},
    )
    out = tmp_path / "OG0000001.csv"
    rc = _run(["--step", "domain_properties", "--og", "OG0000001"], out)
    assert rc == 0
    row = _read_single_row(out)
    assert row["orthogroup"] == "OG0000001"
    assert row["n_domains"] == "3"


def test_list_values_are_semicolon_joined(monkeypatch, tmp_path):
    """Fragment lists round-trip as ';'-joined strings (the run_step CSV contract)."""
    from aspergillus_bioutility.lib import domain_properties as dp

    monkeypatch.setattr(
        dp,
        "process_orthogroup",
        lambda og, *, cfg: {"orthogroup": og, "paths_written": ["a", "b", "c"]},
    )
    out = tmp_path / "OG0000002.csv"
    _run(["--step", "domain_properties", "--og", "OG0000002"], out)
    assert _read_single_row(out)["paths_written"] == "a;b;c"


# ---------------------------------------------------------------------------
# threads is forwarded only to the steps whose RUN_STEP invocation passes it.
# ---------------------------------------------------------------------------


def test_threads_forwarded_to_domain_rf(monkeypatch, tmp_path):
    captured = {}
    from aspergillus_bioutility.lib import domain_rf as drf

    def fake(og, *, cfg, threads):
        captured["threads"] = threads
        return {"orthogroup": og}

    monkeypatch.setattr(drf, "process_orthogroup", fake)
    _run(["--step", "domain_rf", "--og", "OG0000003", "--threads", "4"], tmp_path / "OG0000003.csv")
    assert captured["threads"] == 4


def test_threads_not_forwarded_to_domain_properties(monkeypatch, tmp_path):
    """domain_properties does NOT take threads; run_step must not forward it either."""
    from aspergillus_bioutility.lib import domain_properties as dp

    def fake(og, *, cfg):  # no threads kwarg — would TypeError if run_step passed it
        return {"orthogroup": og}

    monkeypatch.setattr(dp, "process_orthogroup", fake)
    rc = _run(
        ["--step", "domain_properties", "--og", "OG0000004", "--threads", "4"],
        tmp_path / "OG0000004.csv",
    )
    assert rc == 0


# ---------------------------------------------------------------------------
# domain_splitting method branching (per_protein vs foldseek_cath).
# ---------------------------------------------------------------------------


def test_domain_splitting_per_protein_method(monkeypatch, tmp_path):
    captured = {}
    from aspergillus_bioutility.lib import domain_splitting as ds

    def fake(og, *, cfg, enable_subclustering):
        captured["enable_subclustering"] = enable_subclustering
        return {"orthogroup": og}

    monkeypatch.setattr(ds, "process_orthogroup", fake)
    _run(
        [
            "--step",
            "domain_splitting",
            "--og",
            "OG5",
            "--domain-method",
            "per_protein",
            "--enable-subclustering",
            "false",
        ],
        tmp_path / "OG5.csv",
    )
    assert captured["enable_subclustering"] is False


def test_domain_splitting_default_is_foldseek_cath_supersplit(monkeypatch, tmp_path):
    """The shipped default is foldseek_cath with supersplit ON — no flags passed."""
    captured = {}
    from aspergillus_bioutility.lib import cath_domain_splitting as cath

    def fake(og, *, cfg, supersplit):
        captured["supersplit"] = supersplit
        return {"orthogroup": og}

    monkeypatch.setattr(cath, "process_orthogroup_cath", fake)
    _run(["--step", "domain_splitting", "--og", "OG6"], tmp_path / "OG6.csv")
    assert captured["supersplit"] is True  # default method + default supersplit


def test_domain_splitting_foldseek_cath_supersplit_off(monkeypatch, tmp_path):
    captured = {}
    from aspergillus_bioutility.lib import cath_domain_splitting as cath

    def fake(og, *, cfg, supersplit):
        captured["supersplit"] = supersplit
        return {"orthogroup": og}

    monkeypatch.setattr(cath, "process_orthogroup_cath", fake)
    _run(
        [
            "--step",
            "domain_splitting",
            "--og",
            "OG6",
            "--domain-method",
            "foldseek_cath",
            "--supersplit",
            "false",
        ],
        tmp_path / "OG6.csv",
    )
    assert captured["supersplit"] is False


# ---------------------------------------------------------------------------
# Full-only gating: reject a whole-protein step in domain_only mode.
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("step", ["tm_scores", "patristic_distances", "properties_outliers"])
def test_full_only_step_rejected_in_domain_only(step, tmp_path):
    with pytest.raises(SystemExit):
        _run(["--step", step, "--og", "OG7", "--mode", "domain_only"], tmp_path / "OG7.csv")


# ---------------------------------------------------------------------------
# Shared aggregate helper: concat + partial-run .incomplete sentinel.
# ---------------------------------------------------------------------------


def _write_frag(path: Path, og: str, value: int):
    agg.write_fragment(path, {"orthogroup": og, "value": value})


def test_concatenate_fragments_all_present(tmp_path):
    frags = []
    for i, og in enumerate(["OG0000001", "OG0000002", "OG0000003"]):
        p = tmp_path / f"{og}.csv"
        _write_frag(p, og, i)
        frags.append(p)
    target = tmp_path / "summary.csv"
    agg.concatenate_fragments("demo", frags, target, ["OG0000001", "OG0000002", "OG0000003"])
    with open(target, newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert {r["orthogroup"] for r in rows} == {"OG0000001", "OG0000002", "OG0000003"}
    # No missing OGs -> no .incomplete sentinel.
    assert not target.with_suffix(target.suffix + ".incomplete").exists()


def test_concatenate_fragments_partial_writes_incomplete(tmp_path):
    p = tmp_path / "OG0000001.csv"
    _write_frag(p, "OG0000001", 0)
    target = tmp_path / "summary.csv"
    # Expected two OGs but only one fragment present.
    agg.concatenate_fragments("demo", [p], target, ["OG0000001", "OG0000002"])
    assert target.exists()  # partial summary still written
    sentinel = target.with_suffix(target.suffix + ".incomplete")
    assert sentinel.exists()
    assert sentinel.read_text().strip() == "OG0000002"


def test_concatenate_fragments_none_but_expected_raises(tmp_path):
    with pytest.raises(RuntimeError):
        agg.concatenate_fragments("demo", [], tmp_path / "summary.csv", ["OG0000001"])
