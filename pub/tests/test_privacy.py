"""Publication report content must not enter the repository's tracked files."""

import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def test_no_tracked_report_html_private_files_or_legacy_build_manifest():
    paths = (
        subprocess.check_output(["git", "ls-files", "-z", "--", "pub/"], cwd=ROOT)
        .decode()
        .split("\0")
    )
    forbidden = [
        path
        for path in paths
        if path.lower().endswith((".html", ".htm"))
        or path.startswith("pub/private/")
        or path == "pub/manifests/build.json"
    ]
    assert not forbidden, f"Publication report content must stay untracked: {forbidden}"


def test_report_paths_ignored_but_standalone_figures_allowed():
    private_paths = [
        "pub/private/index.html",
        "pub/private/report.html",
        "pub/private/build.json",
        "pub/index.html",
        "pub/templates/report.html",
        "pub/nested/report.html",
        "pub/manifests/build.json",
    ]
    checked = subprocess.run(
        ["git", "check-ignore", "--no-index", "--stdin"],
        input="\n".join(private_paths) + "\n",
        cwd=ROOT,
        text=True,
        capture_output=True,
        check=True,
    )
    assert set(checked.stdout.splitlines()) == set(private_paths)
    for suffix in ("svg", "pdf", "png"):
        checked = subprocess.run(
            ["git", "check-ignore", "--no-index", f"pub/figures/example.{suffix}"],
            cwd=ROOT,
            capture_output=True,
        )
        assert checked.returncode == 1, f"Standalone {suffix} figures should be trackable"
