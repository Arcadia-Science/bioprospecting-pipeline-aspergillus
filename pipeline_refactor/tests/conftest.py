"""Shared fixtures for S3-touching tests.

Moto's backend state is global to the process, so spinning up a new
ThreadedMotoServer per test doesn't isolate state. We use a session-scoped
server and reset its backends between tests via the `/moto-api/reset` endpoint.
"""

from __future__ import annotations
import urllib.request

import fsspec
import pytest
import s3fs
from aspergillus_bioutility import io as bio_io
from moto.server import ThreadedMotoServer


@pytest.fixture(autouse=True)
def _aws_creds(monkeypatch):
    """Moto needs *some* AWS creds in env to satisfy the credential chain."""
    monkeypatch.setenv("AWS_ACCESS_KEY_ID", "test")
    monkeypatch.setenv("AWS_SECRET_ACCESS_KEY", "test")
    monkeypatch.setenv("AWS_DEFAULT_REGION", "us-east-1")


@pytest.fixture(autouse=True)
def _clear_listdir_cache():
    """`io.listdir_cached` is a process-lifetime LRU cache; the moto-reset
    fixture wipes S3 state between tests, so the cache would otherwise hand
    back stale entries from a prior test's bucket layout."""
    bio_io.listdir_cached.cache_clear()
    yield
    bio_io.listdir_cached.cache_clear()


@pytest.fixture(scope="session")
def _moto_endpoint():
    """One moto server for the whole session — backends are reset per-test."""
    server = ThreadedMotoServer(port=0)
    server.start()
    host, port = server._server.server_address
    endpoint = f"http://{host}:{port}"
    yield endpoint
    server.stop()


@pytest.fixture
def moto_endpoint(_moto_endpoint, monkeypatch):
    """Per-test fixture: returns the endpoint URL and resets moto state.

    Tests that need a bucket should create one themselves via boto3 after
    receiving this fixture.
    """
    monkeypatch.setenv("AWS_ENDPOINT_URL", _moto_endpoint)
    monkeypatch.setenv("AWS_ENDPOINT_URL_S3", _moto_endpoint)
    # Wipe all moto backends (buckets, objects, queues, ...) for a clean test.
    req = urllib.request.Request(f"{_moto_endpoint}/moto-api/reset", method="POST")
    urllib.request.urlopen(req).read()
    # fsspec caches s3fs instances keyed by kwargs; clear so the next call
    # rebuilds against the (still same) endpoint with fresh boto3 state.
    s3fs.S3FileSystem.clear_instance_cache()
    fsspec.filesystem("s3").invalidate_cache()
    return _moto_endpoint
