"""Offline report/MCP evidence preserves exact copies, selection and missing values."""

from __future__ import annotations
import json
import os
import subprocess
import sys

import pytest
from asp_core import handoff
from test_cohort import ROOT

pytest_plugins = ["test_cohort"]


def test_exact_copy_and_background_evidence(saved):
    p = handoff.candidate(saved, "s3://example/run1", "OG0000001", "domain1_copy2", "P1")
    assert p["domain_span"] == [3, 4]
    assert p["selected"] and not p["avoid"]
    assert p["n_background"] == 2
    assert p["properties"][0]["domain"]["background"]["n_values"] == 2
    assert p["properties"][1]["full"]["value"] is None
    assert p["provenance"]["fingerprint"] == "b" * 64
    assert "sequence" not in p and "sources" not in p["provenance"]
    # Avoid applies across copies in this run/OG.
    p2 = handoff.candidate(saved, "s3://example/run1", "OG0000001", "domain1_copy2", "P2")
    assert p2["avoid"]["domain"] == "domain1" and not p2["selected"]
    with pytest.raises(ValueError, match="absent"):
        handoff.candidate(saved, "s3://another/run1", "OG0000001", "domain1_copy2", "P1")
    with pytest.raises(ValueError, match="absent"):
        handoff.candidate(saved, "s3://example/run1", "OG0000001", "domain1_copy1", "P1")


def test_bounded_index_and_member_pages(saved):
    assert handoff.summary(saved, offset=1, limit=1)["contexts"][0]["domain"] == "domain1_copy2"
    result = handoff.members(saved, "s3://example/run1", "OG0000001", "domain1", offset=1, limit=1)
    assert result["n_members"] == 2
    assert result["members"][0]["accession"] == "P2"
    assert result["members"][0]["avoid"]
    with pytest.raises(ValueError, match="limit"):
        handoff.summary(saved, limit=101)


def test_offline_report_and_html_preserve_provenance(saved, tmp_path):
    saved["datasets"][0]["features"][0]["label"] = "<script>alert(1)</script>"
    packet = handoff.candidate(saved, "s3://example/run1", "OG0000001", "domain1", "P1")
    html = handoff.property_table(packet)
    assert "<script>" not in html and "&lt;script&gt;" in html
    assert "unavailable" in html and "a" * 64 in html
    path = tmp_path / "cohort.json"
    path.write_text(json.dumps(saved))
    out = tmp_path / "evidence.md"
    env = {**os.environ, "PYTHONPATH": str(ROOT / "asp-core")}
    subprocess.run(
        [sys.executable, "-S", "-m", "asp_core.handoff", str(path), "--out", str(out)],
        env=env,
        check=True,
    )
    report = out.read_text()
    assert report == handoff.markdown(saved)
    assert "domain1_copy2" in report and "Proteins marked to avoid" in report
    assert "unavailable" in report and "physchem_peripherality_z" in report
    assert "<script>" not in report


def test_comparison_source_check_detects_background_change(saved):
    source = {"uri": "s3://example/run1/domain_properties/scores.csv", "sha256": "a" * 64}
    saved["datasets"][0]["provenance"]["sources"] = {
        "OG0000001/run/domain_properties/scores.csv": source,
        "shared/structures/species/P2.pdb": {"uri": "s3://models/P2.pdb", "sha256": "b" * 64},
    }
    packet = handoff.candidate(saved, "s3://example/run1", "OG0000001", "domain1", "P1")
    assert packet["provenance"]["comparison_sources"] == [source]

    class Store:
        sha = source["sha256"]

        def get(self, uri):
            assert uri == source["uri"]  # No background-model downloads.
            return None, {"sha256": self.sha}

    store = Store()
    handoff.require_comparison_sources(packet, store)
    store.sha = "c" * 64
    with pytest.raises(ValueError, match="Comparison source differs"):
        handoff.require_comparison_sources(packet, store)
