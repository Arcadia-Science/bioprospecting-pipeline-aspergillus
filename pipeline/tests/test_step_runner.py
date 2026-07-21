"""Tests for the shared per-OG step runner + the typed domain-split summary.

Locks the two behaviours the step-CLI consolidation depends on: (1) a per-OG
failure is isolated into an error row rather than aborting the batch, and (2) the
domain-split summary has an identical schema across the success / skip / exists
paths (previously the skip paths silently dropped columns → NaN drift).
"""

from __future__ import annotations
from dataclasses import asdict, fields
from pathlib import Path

import pandas as pd
from aspergillus_bioutility.lib.cath_domain_splitting import DomainSplitSummary, _skip_summary
from aspergillus_bioutility.steps import _runner


def _ok(og: str, *, cfg=None) -> dict:
    return {"orthogroup": og, "status": "ok", "skipped": False, "paths_written": []}


def _sometimes_fails(og: str, *, cfg=None) -> dict:
    if og == "OG_BAD":
        raise ValueError("boom")
    return _ok(og, cfg=cfg)


def test_run_per_og_isolates_a_failing_og(tmp_path: Path):
    out = tmp_path / "summary.csv"
    rc = _runner.run_per_og(_sometimes_fails, ["OG1", "OG_BAD", "OG2"], out, parallel=1, cfg=None)
    assert rc == 1  # any failure -> non-zero exit
    df = pd.read_csv(out)
    assert len(df) == 3  # the bad OG still produced a row
    assert df["error"].notna().sum() == 1
    assert set(df.loc[df["error"].notna(), "orthogroup"]) == {"OG_BAD"}


def test_run_per_og_all_ok_returns_zero(tmp_path: Path):
    out = tmp_path / "summary.csv"
    rc = _runner.run_per_og(_ok, ["OG1", "OG2"], out, parallel=1, cfg=None)
    assert rc == 0
    assert len(pd.read_csv(out)) == 2


def test_domain_split_summary_schema_is_consistent():
    """Success, skip, and skip-if-exists rows must share one column set."""
    expected = {f.name for f in fields(DomainSplitSummary)}
    success = asdict(DomainSplitSummary("OG1", status="ok", skipped=False, n_clusters=2))
    skip = _skip_summary("OG1", 3, "too_few_structured_members")
    assert set(success) == expected
    assert set(skip) == expected  # no dropped columns on the skip path
