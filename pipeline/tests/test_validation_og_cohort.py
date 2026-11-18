"""Real explorer datasets and an optional headless-browser cohort round trip."""

from __future__ import annotations
import html
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from asp_core import cohort

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from validation_og_explorer.static import render_saved, render_static  # noqa: E402

from . import test_validation_og_explorer as fixtures  # noqa: E402

BROWSER_CHECK = (
    "<script>"
    + (Path(__file__).parent / "fixtures/cohort_browser_check.js").read_text()
    + "</script>"
)


@pytest.fixture
def prepared_bundle(tmp_path):
    return fixtures.bundle.__wrapped__(tmp_path)


def test_saved_cohort_renders_without_recalculating_properties(
    prepared_bundle, tmp_path, monkeypatch
):
    from validation_og_explorer import static

    data = fixtures.build(prepared_bundle, tmp_path)
    ref = {k: data[k] for k in ("run", "og", "domain")}
    saved = cohort.create([data], [{**ref, "protein_id": data["records"][0]["protein_id"]}])
    monkeypatch.setattr(static, "prepare", lambda *a, **kw: pytest.fail("must not recompute"))
    source, output = tmp_path / "cohort.json", tmp_path / "explorer.html"
    source.write_text(json.dumps(saved))
    static.main(["--cohort", str(source), "--out", str(output)])
    text = output.read_text()
    assert 'src="/cohort.js"' not in text and "/* COHORT_CONTRACT */" not in text
    initial = re.search(
        r'<script id="initial-data" type="application/json">(.*?)</script>', text
    ).group(1)
    assert json.loads(initial) == saved
    assert "Open cohort JSON" in text
    bad = {**saved, "schema_version": 99}
    with pytest.raises(ValueError, match="schema"):
        render_saved(bad)


def test_browser_selection_export_import_and_snapshot(prepared_bundle, tmp_path):
    chrome = (
        os.environ.get("CHROME_BIN")
        or shutil.which("google-chrome")
        or (
            "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"
            if sys.platform == "darwin"
            else None
        )
    )
    if not chrome or not Path(chrome).is_file():
        pytest.skip("Chrome is needed for the offline browser integration test")
    datasets = [
        fixtures.build(prepared_bundle, tmp_path),
        fixtures.build(prepared_bundle, tmp_path, "domain1_copy2"),
    ]
    page = tmp_path / "cohort.html"
    page.write_text(render_static(datasets).replace("</body>", BROWSER_CHECK + "</body>"))
    command = [
        chrome,
        "--headless",
        "--disable-gpu",
        "--no-first-run",
        "--no-default-browser-check",
        "--disable-dev-shm-usage",
        f"--user-data-dir={tmp_path / 'chrome'}",
        "--dump-dom",
        "--virtual-time-budget=25000",
        "--window-size=1400,1100",
    ]
    if os.environ.get("CI"):
        command.append("--no-sandbox")
    result = subprocess.run([*command, page.as_uri()], capture_output=True, text=True, timeout=60)
    assert result.returncode == 0, result.stderr[-3000:]
    match = re.search(r'<pre id="cohort-test-result">(.*?)</pre>', result.stdout, re.S)
    assert match, result.stderr[-3000:]
    checks = json.loads(html.unescape(match.group(1)))
    assert checks.get("ok"), checks
