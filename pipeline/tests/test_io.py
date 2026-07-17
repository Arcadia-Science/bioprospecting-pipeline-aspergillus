"""I/O helper tests.

S3 paths exercised via moto's mock_aws so no real AWS is involved.
"""

from __future__ import annotations

import boto3
import pytest
from aspergillus_bioutility import io as bio_io

BUCKET = "test-bucket"


@pytest.fixture
def mock_s3(moto_endpoint):
    """Create our test bucket on the per-test-reset moto server."""
    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket=BUCKET)
    return moto_endpoint


# ---------- local round-trip ----------


def test_local_round_trip(tmp_path):
    target = tmp_path / "subdir" / "hello.txt"
    with bio_io.open_for_write(target, mode="w") as f:
        f.write("hi")
    assert bio_io.exists(target)
    with bio_io.open_for_read(target) as f:
        assert f.read() == "hi"


def test_open_for_write_creates_parent_dirs(tmp_path):
    target = tmp_path / "a" / "b" / "c.txt"
    with bio_io.open_for_write(target, mode="w") as f:
        f.write("ok")
    assert target.exists()


# ---------- s3 round-trip ----------


def test_s3_round_trip(mock_s3):
    uri = f"s3://{BUCKET}/path/to/obj.txt"
    with bio_io.open_for_write(uri, mode="w") as f:
        f.write("hello s3")
    assert bio_io.exists(uri)
    with bio_io.open_for_read(uri) as f:
        assert f.read() == "hello s3"


def _list_partial_keys(uri: str) -> list[str]:
    """Return any partial-file siblings of `uri` left on S3. Partial names
    are PID + uuid suffixed (`{key}.{pid}.{uuid}.partial`), so glob-match
    rather than checking a fixed name. Returns [] when the parent prefix
    has no objects at all (clean state)."""
    import fsspec

    fs = fsspec.filesystem("s3")
    parent = uri.rsplit("/", 1)[0]
    name = uri.rsplit("/", 1)[1]
    try:
        entries = fs.ls(parent)
    except FileNotFoundError:
        return []
    return [k for k in entries if name in k and k.endswith(".partial")]


def test_s3_atomic_write_promotes_partial_on_success(mock_s3):
    uri = f"s3://{BUCKET}/atomic/ok.txt"
    with bio_io.open_for_write(uri, mode="w") as f:
        f.write("done")
    # Final key exists, no leftover .{pid}.{uuid}.partial siblings.
    assert bio_io.exists(uri)
    assert _list_partial_keys(uri) == []


def test_s3_atomic_write_cleans_up_partial_on_failure(mock_s3):
    """An exception inside the open_for_write block must not leave an orphan
    `.{pid}.{uuid}.partial` on S3 — PID/uuid-keyed partials would otherwise
    accumulate forever across retries."""
    uri = f"s3://{BUCKET}/atomic/fail.txt"
    with pytest.raises(RuntimeError):
        with bio_io.open_for_write(uri, mode="w") as f:
            f.write("half")
            raise RuntimeError("boom")
    # Final key was NOT created; the partial was cleaned up best-effort.
    assert not bio_io.exists(uri)
    assert _list_partial_keys(uri) == []


# ---------- localised() ----------


def test_localised_passthrough_for_local_paths(tmp_path):
    p = tmp_path / "x.txt"
    p.write_text("local data")
    with bio_io.localised(p) as local:
        assert local == p
        assert local.read_text() == "local data"


def test_localised_round_trip_for_s3(mock_s3):
    uri = f"s3://{BUCKET}/loc/file.bin"
    with bio_io.open_for_write(uri, mode="wb") as f:
        f.write(b"\x00\x01\x02")
    # Read-only localised
    with bio_io.localised(uri) as local:
        assert local.read_bytes() == b"\x00\x01\x02"
    # Read-write localised modifies & uploads
    with bio_io.localised(uri, write=True) as local:
        local.write_bytes(b"\x09\x09")
    with bio_io.open_for_read(uri, mode="rb") as f:
        assert f.read() == b"\x09\x09"


# ---------- listdir ----------


def test_listdir_local(tmp_path):
    (tmp_path / "a").touch()
    (tmp_path / "b").touch()
    (tmp_path / "subdir").mkdir()
    names = set(bio_io.listdir(tmp_path))
    assert names == {"a", "b", "subdir"}


def test_listdir_s3(mock_s3):
    for name in ("a.txt", "b.txt", "c.txt"):
        with bio_io.open_for_write(f"s3://{BUCKET}/ls/{name}", mode="w") as f:
            f.write("")
    names = set(bio_io.listdir(f"s3://{BUCKET}/ls"))
    assert names == {"a.txt", "b.txt", "c.txt"}


def test_listdir_missing_returns_empty(tmp_path):
    assert bio_io.listdir(tmp_path / "does-not-exist") == []
