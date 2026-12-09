"""Run pinning and exact copy identity at consumer boundaries; no pipeline imports."""

from __future__ import annotations
import subprocess
import sys
from pathlib import Path

import pytest
from asp_core import layout
from asp_core.context import DomainId, RunContext, latest_published_run, resolve_run


def test_exact_copy_does_not_resolve_to_domain_twelve_or_base():
    assert DomainId.parse("domain1_copy2").label == "domain1_copy2"
    assert DomainId.parse(1) == DomainId.parse("domain1")
    keys = {layout.domain_alignment_key("OG0012345", domain) for domain in (1, 12, "domain1_copy2")}
    assert len(keys) == 3
    assert "domain_tree_analysis/domain_alignments/OG0012345_domain1_copy2.aln" in keys
    assert layout.domain_scoping_key("OG0012345", "domain1_copy2", "divergent") == (
        "domain_scoping/OG0012345_domain1_copy2_divergent.csv"
    )


@pytest.mark.parametrize("value", ["domain0", "domain1_copy0", "prefix1", "domain1_extra2"])
def test_invalid_domain_is_not_guessed(value):
    with pytest.raises(ValueError, match="Invalid domain"):
        DomainId.parse(value)


def test_cache_identity_includes_entire_run_root(tmp_path):
    roots = ["s3://bucket/a/run1", "s3://bucket/b/run1", "s3://other/a/run1"]
    paths = [RunContext.from_value(root).cache_directory(tmp_path) for root in roots]
    assert len(set(paths)) == 3
    assert RunContext.from_value(roots[0] + "/").cache_directory(tmp_path) == paths[0]
    assert RunContext.from_value("run1").cache_directory(tmp_path) == (
        RunContext.from_value(layout.run_root("run1")).cache_directory(tmp_path)
    )


@pytest.mark.parametrize(
    "value", ["", "auto", "latest", "../run1", "s3://bucket", "s3://b/p/../r", "s3://b/p/r?x=1"]
)
def test_run_must_be_concrete(value):
    with pytest.raises(ValueError):
        RunContext.from_value(value)


def test_run_precedence_and_saved_context_conflict():
    def unexpected_discovery():
        pytest.fail("a pinned run must not discover a newer run")

    assert resolve_run(explicit="a", environment="b", discover=unexpected_discovery).run_id == "a"
    assert resolve_run(environment="b", discover=unexpected_discovery).run_id == "b"
    saved = RunContext.from_value("a").to_dict()
    assert resolve_run(recorded=saved, discover=unexpected_discovery).resolved_from == "recorded"
    with pytest.raises(ValueError, match="differs"):
        resolve_run(explicit="b", recorded=saved)
    with pytest.raises(ValueError, match="schema"):
        resolve_run(recorded={**saved, "schema_version": 999})
    with pytest.raises(ValueError, match="disagree"):
        resolve_run(explicit="a", recorded={**saved, "run_id": "b"})
    assert resolve_run(environment="  ", discover=lambda: "new").run_id == "new"
    with pytest.raises(ValueError, match="Could not resolve"):
        resolve_run(discover=lambda: None)


def test_recorded_run_id_survives_an_explicit_s3_root_with_a_suffix():
    root = "s3://bucket/a/run1/analysis"
    saved = RunContext.from_value(root, run_id="run1").to_dict()
    assert resolve_run(explicit=root, recorded=saved).run_id == "run1"


class _Missing(Exception):
    response = {"Error": {"Code": "NoSuchKey"}}


class _Client:
    def __init__(self, values):
        self.values = values

    def get_paginator(self, operation):
        assert operation == "list_objects_v2"
        return self

    def paginate(self, **kwargs):
        return [
            {"CommonPrefixes": [{"Prefix": f"{kwargs['Prefix']}{run}/"} for run in self.values]}
        ]

    def head_object(self, *, Bucket, Key):
        value = self.values[Key.split("/")[-3]]
        if isinstance(value, Exception):
            raise value
        return {"LastModified": value}


def test_discovery_skips_unpublished_and_breaks_timestamp_ties_deterministically():
    assert latest_published_run(_Client({"b": 10, "a": 10, "c": _Missing()})) == "b"
    assert latest_published_run(_Client({"unfinished": _Missing()})) is None


def test_discovery_never_chooses_from_incomplete_accessible_subset():
    with pytest.raises(PermissionError):
        latest_published_run(_Client({"accessible": 10, "restricted": PermissionError()}))


def test_contract_imports_without_site_packages():
    root = str(Path(__file__).resolve().parents[1])
    subprocess.run(
        [
            sys.executable,
            "-S",
            "-c",
            (
                f"import sys; sys.path.insert(0, {root!r}); "
                "from asp_core.context import RunContext, DomainId; "
                "from asp_core.properties import FEATURES; "
                "from asp_core.artifacts import ArtifactStore; "
                "assert len(FEATURES) == 21; "
                "assert RunContext.from_value('cohort-run').run_id == 'cohort-run'"
            ),
        ],
        check=True,
    )
