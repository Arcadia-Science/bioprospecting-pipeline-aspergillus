from __future__ import annotations
import base64
import csv
import gzip
import io
import json
import shutil
from html.parser import HTMLParser

import pytest
from asp_core.artifacts import sha256
from PIL import Image

from pub.src import report
from pub.src.saved_render import render, stage_data
from pub.src.sources import cache_path, source_uris, write_json


class Document(HTMLParser):
    def __init__(self):
        super().__init__()
        self.downloads = {}
        self.ids = []
        self.links = []

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.append(attrs["id"])
        if tag == "a":
            self.links.append(attrs["href"])
            if "download" in attrs:
                self.downloads[attrs["download"]] = base64.b64decode(attrs["href"].split(",")[1])


@pytest.mark.parametrize("private_template", [False, True])
def test_offline_build_and_embedded_downloads_reconcile(
    cohort, tmp_path, monkeypatch, private_template
):
    config, paths = cohort
    root = tmp_path / "publication"
    write_json(root / "config/run.json", config)
    records = {}
    for name, uri in source_uris(config).items():
        record = {"uri": uri, "sha256": sha256(paths[name]), "bytes": paths[name].stat().st_size}
        dest = cache_path(root, record)
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(paths[name], dest)
        records[name] = record
    lock = {
        "schema_version": 1,
        "sources": records,
        "summary_inventory": [],
        "config_sha256": sha256(root / "config/run.json"),
        "captured_utc": "test snapshot",
    }
    write_json(root / "manifests/sources.json", lock)
    workflow = root / report.WORKFLOW_EXPORT
    workflow.parent.mkdir()
    Image.new("RGB", (2, 2)).save(workflow)
    png = base64.b64encode(workflow.read_bytes())
    if private_template:
        (root / "private").mkdir()
        (root / "private/report.html").write_text(
            report.default_template().replace(
                "<h1>",
                '<p>PRIVATE_DRAFT_SENTINEL</p><img alt="Workflow" '
                'src="data:image/png;base64,{{WORKFLOW_PNG}}"><h1>',
            )
        )
    monkeypatch.setattr(report, "arcadia_css", lambda: "/* test style */")
    monkeypatch.setattr(report, "checkout_revision", lambda _: "test-checkout")
    stats = report.build(root)
    output = (root / "private/index.html").read_bytes()
    assert (b"PRIVATE_DRAFT_SENTINEL" in output) is private_template
    assert b"data:image/png;base64," + png in output
    assert not (root / "index.html").exists()
    assert not (root / "manifests/build.json").exists()
    build_record = json.loads((root / "private/build.json").read_text())
    assert build_record["workflow_sha256"] == sha256(workflow)
    assert build_record["template_source"] == (
        "private/report.html" if private_template else "builtin"
    )
    doc = Document()
    doc.feed(output.decode())
    assert len(doc.ids) == len(set(doc.ids))
    assert all(link[1:] in doc.ids for link in doc.links if link.startswith("#"))
    assert json.loads(doc.downloads["audit.json"]) == stats
    assert json.loads(doc.downloads["sources.json"]) == lock
    ledger = list(
        csv.DictReader(io.StringIO(gzip.decompress(doc.downloads["og-ledger.csv.gz"]).decode()))
    )
    assert len(ledger) == stats["counts"]["noveltree_families"]
    assert sum(r["cohort"] == "gate_passed" for r in ledger) == stats["counts"]["gate_passed"]
    assert doc.downloads["og-ledger.csv.gz"] == (root / "exports/og-ledger.csv.gz").read_bytes()
    assert "{{" not in output.decode()
    report.build(root)
    assert (root / "private/index.html").read_bytes() == output

    def unexpected_analysis(*args, **kwargs):
        raise AssertionError("Saved rendering must not open analysis inputs")

    with monkeypatch.context() as saved:
        saved.setattr(report, "offline_inputs", unexpected_analysis)
        saved.setattr(report, "audit", unexpected_analysis)
        assert render(root) == stats
        assert (root / "private/index.html").read_bytes() == output
        with pytest.raises(ValueError, match="Unavailable figure stages: cohort"):
            render(root, ["cohort"])
        audit_file = root / "stats/audit.json"
        original = audit_file.read_bytes()
        audit_file.write_bytes(original + b"\n")
        with pytest.raises(ValueError, match=r"Saved publication input.*stats/audit.json"):
            render(root)
        audit_file.write_bytes(original)
        assert (root / "private/index.html").read_bytes() == output
        workflow_bytes = workflow.read_bytes()
        workflow.write_bytes(workflow_bytes + b"\n")
        with pytest.raises(ValueError, match=r"Saved publication input.*pipeline-overview.png"):
            render(root)
        workflow.write_bytes(workflow_bytes)
        if private_template:
            template = root / "private/report.html"
            template.write_text(template.read_text().replace("PRIVATE_DRAFT_SENTINEL", "EDITED"))
            render(root)
            assert b"EDITED" in (root / "private/index.html").read_bytes()
    # Configured figure inputs cannot be silently omitted when their lock/cache is absent.
    write_json(root / "config/noveltree.json", {"schema_version": 1, "sources": {}})
    with pytest.raises(FileNotFoundError):
        report.build(root)
    (root / "config/noveltree.json").unlink()
    write_json(root / "config/coverage.json", {"schema_version": 1, "kinds": {}})
    with pytest.raises(FileNotFoundError):
        report.build(root)


def test_missing_bundled_fonts_block_publication_build(monkeypatch, tmp_path):
    from pub.src import style

    monkeypatch.setattr(style, "ASSETS", tmp_path)
    with pytest.raises(FileNotFoundError):
        report.arcadia_css()


def test_external_text_is_escaped():
    rendered = report.html_table(["Heading"], [["<script>alert('x')</script>"]])
    assert "<script>" not in rendered
    assert "&lt;script&gt;" in rendered


def test_saved_stage_checks_stats_and_scientific_code_but_allows_figure_edits(tmp_path):
    root = tmp_path / "pub"
    stats = root / "stats/cohort.json"
    analysis = root / "src/cohort.py"
    figure = root / "src/cohort_report.py"
    shared = tmp_path / "asp-core/asp_core/cohort.py"
    svg = root / "figures/example.svg"
    write_json(stats, {"total": 8})
    analysis.parent.mkdir()
    analysis.write_text("total = 8\n")
    figure.write_text("title = 'Pairs'\n")
    shared.parent.mkdir(parents=True)
    shared.write_text("total = 8\n")
    svg.parent.mkdir()
    svg.write_text("<svg></svg>\n")
    write_json(
        root / "manifests/cohort_figures.json",
        {
            "stats_sha256": sha256(stats),
            "code": {analysis.name: sha256(analysis), figure.name: sha256(figure)},
            "shared_code": {"asp_core.cohort": sha256(shared)},
            "figure_files": {svg.name: {"sha256": sha256(svg)}},
        },
    )
    figure.write_text("title = 'All pairs'\n")
    assert stage_data(root, "cohort", "cohort", "cohort") == ({"total": 8}, [])
    svg.write_text("bad figure\n")
    with pytest.raises(ValueError, match=r"Saved publication input.*figures/example.svg"):
        stage_data(root, "cohort", "cohort", "cohort")
    assert stage_data(root, "cohort", "cohort", "cohort", redraw=True) == ({"total": 8}, [])
    shared.write_text("total = 9\n")
    with pytest.raises(ValueError, match=r"Saved publication input.*asp_core/cohort.py"):
        stage_data(root, "cohort", "cohort", "cohort", redraw=True)
    analysis.write_text("total = 9\n")
    with pytest.raises(ValueError, match=r"Saved publication input.*src/cohort.py"):
        stage_data(root, "cohort", "cohort", "cohort", redraw=True)


def test_saved_stage_checks_analysis_inside_report_module(tmp_path, monkeypatch):
    from pub.src import outlier_report
    from pub.src.analysis_provenance import analysis_fingerprints

    stats = tmp_path / "stats/outliers.json"
    write_json(stats, {"total": 8})
    write_json(
        tmp_path / "manifests/outlier_figures.json",
        {
            "stats_sha256": sha256(stats),
            "code": {},
            "analysis_functions": analysis_fingerprints("outliers"),
        },
    )

    def changed_analysis(root, base):
        return {"total": 9}

    monkeypatch.setattr(outlier_report, "analyze", changed_analysis)
    with pytest.raises(ValueError, match="analysis code changed for outliers"):
        stage_data(tmp_path, "outliers", "outlier", "outliers", redraw=True)
