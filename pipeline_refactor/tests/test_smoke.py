"""Smoke test against the real NovelTree S3 prefix.

Skipped automatically when AWS credentials aren't configured. Run with:

    pytest pipeline_refactor/tests/test_smoke.py -m s3
"""

from __future__ import annotations

import csv
import os

import pytest

from aspergillus_bioutility import orthogroups

pytestmark = pytest.mark.s3


def _have_aws_creds() -> bool:
    if os.environ.get("AWS_ACCESS_KEY_ID") and os.environ.get("AWS_SECRET_ACCESS_KEY"):
        return True
    return os.path.exists(os.path.expanduser("~/.aws/credentials"))


@pytest.fixture(autouse=True)
def _skip_without_aws(monkeypatch):
    """Strip moto-test creds and the cached s3fs instance from earlier tests."""
    import s3fs
    for var in (
        "AWS_ACCESS_KEY_ID",
        "AWS_SECRET_ACCESS_KEY",
        "AWS_DEFAULT_REGION",
        "AWS_ENDPOINT_URL",
        "AWS_ENDPOINT_URL_S3",
    ):
        monkeypatch.delenv(var, raising=False)
    # Earlier moto-flavoured tests may have cached an s3fs instance bound to
    # the local moto endpoint. Drop it so this test rebuilds against real S3.
    s3fs.S3FileSystem.clear_instance_cache()
    if not _have_aws_creds():
        pytest.skip("No real AWS credentials available")


def test_resolve_all_against_real_s3(tmp_path):
    out = tmp_path / "og_list.csv"
    rc = orthogroups.main(["--orthogroups", "all", "--refresh", "--out", str(out)])
    assert rc == 0
    rows = list(csv.reader(out.open()))
    assert rows[0] == ["orthogroup"]
    n = len(rows) - 1
    # NovelTree's existing notebook runs produced ~16,500 OGs. Sanity-check
    # the count is in roughly the right ballpark.
    assert 10_000 <= n <= 25_000, f"expected ~16,500 OGs, got {n}"
