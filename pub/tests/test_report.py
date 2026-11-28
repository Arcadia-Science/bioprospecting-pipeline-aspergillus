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

from pub.src import report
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
    if private_template:
        (root / "private").mkdir()
        (root / "private/report.html").write_text(
            report.default_template().replace("<h1>", "<p>PRIVATE_DRAFT_SENTINEL</p><h1>")
        )
    monkeypatch.setattr(report, "arcadia_css", lambda: "/* test style */")
    monkeypatch.setattr(report, "checkout_revision", lambda _: "test-checkout")
    stats = report.build(root)
    output = (root / "private/index.html").read_bytes()
    assert (b"PRIVATE_DRAFT_SENTINEL" in output) is private_template
    assert not (root / "index.html").exists()
    assert not (root / "manifests/build.json").exists()
    build_record = json.loads((root / "private/build.json").read_text())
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
    # Configured figure inputs cannot be silently omitted when their lock/cache is absent.
    write_json(root / "config/noveltree.json", {"schema_version": 1, "sources": {}})
    with pytest.raises(FileNotFoundError):
        report.build(root)
    (root / "config/noveltree.json").unlink()
    write_json(root / "config/coverage.json", {"schema_version": 1, "kinds": {}})
    with pytest.raises(FileNotFoundError):
        report.build(root)


def test_style_fallback_blocks_publication_build(monkeypatch):
    from aspergillus_bioutility.lib.figures import style

    monkeypatch.setattr(style, "build_style", lambda _: ({}, "default"))
    with pytest.raises(RuntimeError, match="fallback is not allowed"):
        report.arcadia_css()


def test_external_text_is_escaped():
    rendered = report.html_table(["Heading"], [["<script>alert('x')</script>"]])
    assert "<script>" not in rendered
    assert "&lt;script&gt;" in rendered
