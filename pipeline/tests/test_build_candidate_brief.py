"""Tests for the brief builder's run resolution (scripts/build_candidate_brief.py).

The builder pulls most inputs from a run's S3 prefix keyed by `--run-id`, but read
the `outlier_summary.csv` — the source of the candidate's z-scores, driver
attributions and domain spans — from the local `data/figures/` tree
unconditionally. Naming a run whose table wasn't the one on disk therefore
produced a brief that MIXED runs, silently. These tests pin the fix.

Lives under `pipeline/tests/` (rather than an untested `scripts/` tree) so CI
picks it up; the module is imported by path like the other script consumers.
"""

from __future__ import annotations
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import build_candidate_brief as bcb  # noqa: E402

CSV = (
    "og,domain,accession,domain_start,domain_end\n"
    "OG0001778,domain1,ACC1,10,90\n"
    "OG0001778,domain2,ACC1,120,200\n"
)
OTHER_RUN_CSV = "og,domain,accession,domain_start,domain_end\nOG0001778,domain1,ACC1,999,1099\n"


@pytest.fixture(autouse=True)
def _clear_cache():
    bcb._summary_rows.cache_clear()
    yield
    bcb._summary_rows.cache_clear()


@pytest.fixture
def local_summary(tmp_path, monkeypatch):
    """Point the module's local-summary constants at a tmp copy."""

    def _write(run_id: str | None, csv_text: str = CSV):
        csv = tmp_path / "outlier_summary.csv"
        csv.write_text(csv_text)
        monkeypatch.setattr(bcb, "_LOCAL_SUMMARY_CSV", str(csv))
        meta = tmp_path / "outlier_summary.meta.json"
        if run_id is not None:
            meta.write_text(json.dumps({"run_id": run_id}))
        monkeypatch.setattr(bcb, "_LOCAL_SUMMARY_META", str(meta))
        return csv

    return _write


def test_local_table_used_when_its_run_id_matches(local_summary, monkeypatch):
    local_summary("2026_08_trial40")
    monkeypatch.setattr(
        bcb, "_s3_text", lambda uri: pytest.fail(f"must not read S3, asked for {uri}")
    )
    rows = bcb._summary_rows("2026_08_trial40")
    assert [r["domain"] for r in rows] == ["domain1", "domain2"]


def test_table_for_a_different_run_is_read_from_s3(local_summary, monkeypatch):
    """The mixing regression: July's table on disk, August's run requested. The
    spans must come from the requested run, not the local one."""
    local_summary("2026_07_cleanroom", OTHER_RUN_CSV)
    monkeypatch.setattr(bcb, "_s3_text", lambda uri: CSV)
    spans = bcb._spans_by_domain("OG0001778", "2026_08_trial40")
    assert spans[1]["ACC1"] == (10, 90)  # requested run, NOT the local (999, 1099)


def test_summary_row_selects_from_the_requested_run(local_summary, monkeypatch):
    local_summary("2026_07_cleanroom", OTHER_RUN_CSV)
    monkeypatch.setattr(bcb, "_s3_text", lambda uri: CSV)
    row = bcb._summary_row("OG0001778", "domain2", "ACC1", "2026_08_trial40")
    assert (row["domain_start"], row["domain_end"]) == ("120", "200")


def test_unreadable_run_table_fails_loudly_naming_both_sides(local_summary, monkeypatch):
    local_summary("2026_07_cleanroom", OTHER_RUN_CSV)
    monkeypatch.setattr(bcb, "_s3_text", lambda uri: None)
    with pytest.raises(SystemExit) as exc:
        bcb._summary_rows("2026_08_trial40")
    msg = str(exc.value)
    assert "2026_08_trial40" in msg and "2026_07_cleanroom" in msg


def test_missing_candidate_names_the_run(local_summary, monkeypatch):
    local_summary("2026_08_trial40")
    with pytest.raises(SystemExit, match="2026_08_trial40"):
        bcb._summary_row("OG0001778", "domain9", "ACC1", "2026_08_trial40")


def test_no_local_meta_falls_through_to_s3(local_summary, monkeypatch):
    """A CSV with no sidecar has an unknown run_id, so it cannot be trusted to be
    the requested run — fetch instead of guessing."""
    local_summary(None, OTHER_RUN_CSV)
    monkeypatch.setattr(bcb, "_s3_text", lambda uri: CSV)
    rows = bcb._summary_rows("2026_08_trial40")
    assert rows[0]["domain_start"] == "10"


# --------------------------------------------------------------------------- #
# run_id resolution order
# --------------------------------------------------------------------------- #
class _Args:
    def __init__(self, run_id=None):
        self.run_id = run_id


def test_explicit_run_id_wins(monkeypatch):
    monkeypatch.setenv("OUTLIER_RUN_ID", "from_env")
    assert bcb._resolve_run_id(_Args("from_flag")) == "from_flag"


def test_outlier_run_id_env_is_used_when_no_flag(monkeypatch):
    """The same variable that points the MCP at a run, so the tool you scope with
    and the tool you report with can't disagree."""
    monkeypatch.setenv("OUTLIER_RUN_ID", "2026_08_trial40")
    assert bcb._resolve_run_id(_Args()) == "2026_08_trial40"


def test_blank_env_is_ignored(monkeypatch, local_summary):
    monkeypatch.setenv("OUTLIER_RUN_ID", "   ")
    local_summary("2026_07_cleanroom")
    assert bcb._resolve_run_id(_Args()) == "2026_07_cleanroom"
