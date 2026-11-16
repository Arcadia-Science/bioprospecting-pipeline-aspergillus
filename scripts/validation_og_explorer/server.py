"""Loopback-only application server; AWS credentials remain in the Python process."""

from __future__ import annotations
import argparse
import hashlib
import json
import logging
import re
import tempfile
import threading
import uuid
from concurrent.futures import ThreadPoolExecutor
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlsplit

import boto3
from botocore.config import Config
from brief_style import root_css
from download_og_bundle import DEFAULT_ROOT, create_bundle, s3_location
from plotly.offline import get_plotlyjs

from .data import Bundle, prepare

ASSETS = Path(__file__).parent / "assets"


def run_root(value):
    value = value.strip().rstrip("/")
    if value.startswith("s3://"):
        bucket, prefix = s3_location(value)
        if not prefix or any(p in {".", ".."} for p in prefix.split("/")):
            raise ValueError("Specify a complete S3 run prefix")
        return f"s3://{bucket}/{prefix}"
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", value) or value in {"auto", "latest"}:
        raise ValueError("Choose an explicit run ID or S3 run prefix")
    return f"{DEFAULT_ROOT}/{value}"


class Application:
    def __init__(
        self,
        cache,
        bundle=None,
        models_dir=None,
        default_run="",
        structures=True,
        style="arcadia_accessible",
    ):
        if style not in {"default", "arcadia", "arcadia_accessible"}:
            raise ValueError("Unknown report style")
        self.style = style
        self.theme_css = root_css(style)
        self.cache = Path(cache)
        self.cache.mkdir(parents=True, exist_ok=True)
        self.bundle = Path(bundle).resolve() if bundle else None
        self.models_dir = Path(models_dir).resolve() if models_dir else None
        self.default_run, self.structures = default_run, structures
        if self.bundle:
            self.default_run = json.loads((self.bundle / "manifest.json").read_text())["run_root"]
        self.executor = ThreadPoolExecutor(max_workers=1)
        self.lock = threading.Lock()
        self.jobs, self.requests = {}, {}

    def submit(self, request):
        if set(request) - {"run", "og", "domain"}:
            raise ValueError("Unknown request fields")
        run = run_root(request.get("run", self.default_run))
        og, domain = request.get("og", ""), request.get("domain")
        if not re.fullmatch(r"OG\d{7}", og):
            raise ValueError("Use an OG followed by seven digits")
        if domain is not None and not re.fullmatch(r"domain\d+(?:_copy\d+)?", domain):
            raise ValueError("Invalid domain identifier")
        if self.bundle and run != self.default_run:
            raise ValueError("This offline session is restricted to its bundle's run")
        key = (run, og, domain)
        with self.lock:
            previous = self.requests.get(key)
            if previous and self.jobs[previous]["status"] in {"queued", "running"}:
                return previous
            job = uuid.uuid4().hex
            self.requests[key] = job
            self.jobs[job] = {"status": "queued", "message": "Queued"}
        self.executor.submit(self.work, job, run, og, domain)
        return job

    def update(self, job, **fields):
        with self.lock:
            self.jobs[job].update(fields)

    def work(self, job, run, og, domain):
        try:
            self.update(job, status="running", message="Checking run inputs")
            root = self.bundle
            if root is None:
                key = hashlib.sha256((run + og + str(self.structures)).encode()).hexdigest()
                root = self.cache / "bundles" / key
                if not root.exists():
                    self.update(job, message="Downloading saved OG outputs and inputs from S3")
                    root.parent.mkdir(parents=True, exist_ok=True)
                    # A failed download never becomes the reusable bundle.
                    with tempfile.TemporaryDirectory(dir=root.parent) as temp:
                        staged = Path(temp) / "bundle"
                        client = boto3.client(
                            "s3",
                            config=Config(
                                connect_timeout=15, read_timeout=60, retries={"max_attempts": 3}
                            ),
                        )
                        create_bundle(client, run, og, staged, include_structures=self.structures)
                        staged.rename(root)
            b = Bundle(root, og)
            data = (
                prepare(
                    b,
                    domain,
                    self.cache / "properties",
                    self.models_dir,
                    lambda message: self.update(job, message=message),
                )
                if domain
                else b.catalog()
            )
            self.update(job, status="complete", message="Ready", result=data)
        except Exception as exc:
            logging.exception("Explorer preparation failed")
            self.update(job, status="error", message=str(exc))

    def page(self):
        config = dict(run=self.default_run, local=bool(self.bundle), style=self.style)
        return (
            (ASSETS / "index.html")
            .read_text()
            .replace("/* THEME_CSS */", self.theme_css)
            .replace("/* INITIAL_CONFIG */", json.dumps(config).replace("<", "\\u003c"))
        )


def handler(app):
    class Handler(BaseHTTPRequestHandler):
        def send(self, data, status=200, content_type="application/json"):
            if not isinstance(data, bytes):
                data = (
                    json.dumps(data, allow_nan=False)
                    if content_type == "application/json"
                    else data
                ).encode()
            self.send_response(status)
            self.send_header("Content-Type", content_type + "; charset=utf-8")
            self.send_header("Content-Length", str(len(data)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Content-Security-Policy", "frame-ancestors 'none'")
            self.end_headers()
            self.wfile.write(data)

        def allowed(self):
            host = self.headers.get("Host", "")
            allowed = {
                f"127.0.0.1:{self.server.server_port}",
                f"localhost:{self.server.server_port}",
            }
            origin = self.headers.get("Origin")
            return host in allowed and (not origin or origin == "http://" + host)

        def do_GET(self):
            if not self.allowed():
                return self.send({"error": "Local requests only"}, 403)
            path = urlsplit(self.path).path
            if path == "/":
                return self.send(app.page(), content_type="text/html")
            if path == "/app.js":
                return self.send((ASSETS / "app.js").read_text(), content_type="text/javascript")
            if path == "/plotly.js":
                return self.send(get_plotlyjs(), content_type="text/javascript")
            if re.fullmatch(r"/api/jobs/[a-f0-9]{32}", path):
                with app.lock:
                    result = dict(app.jobs.get(path.rsplit("/", 1)[1], {}))
                return self.send(result or {"error": "Unknown job"}, 200 if result else 404)
            return self.send({"error": "Not found"}, 404)

        def do_POST(self):
            if not self.allowed() or self.headers.get_content_type() != "application/json":
                return self.send({"error": "Same-origin JSON requests only"}, 403)
            if self.path != "/api/jobs":
                return self.send({"error": "Not found"}, 404)
            try:
                length = int(self.headers.get("Content-Length", "0"))
                if not 0 < length <= 8192:
                    raise ValueError("Invalid request length")
                request = json.loads(self.rfile.read(length))
                if not isinstance(request, dict) or any(
                    not isinstance(v, str) for v in request.values()
                ):
                    raise ValueError("Expected text run, OG and domain fields")
                self.send({"job": app.submit(request)}, 202)
            except (ValueError, TypeError) as exc:
                self.send({"error": str(exc)}, 400)

    return Handler


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group()
    source.add_argument(
        "--run-id", default="", help="Initial run ID or s3:// run prefix; editable in the app"
    )
    source.add_argument("--bundle", type=Path, help="Existing verified OG bundle; no AWS access")
    parser.add_argument(
        "--models-dir", type=Path, help="Optional local full models named ACCESSION.pdb"
    )
    parser.add_argument("--cache", type=Path, default=Path(".cache/validation-og-explorer"))
    parser.add_argument("--port", type=int, default=8765)
    parser.add_argument(
        "--style",
        choices=["default", "arcadia", "arcadia_accessible"],
        default="arcadia_accessible",
        help="Shared Arcadia report theme (fonts embedded when installed)",
    )
    parser.add_argument(
        "--no-structures",
        action="store_true",
        help="Skip S3 structure downloads; retain saved domain properties",
    )
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    app = Application(
        args.cache, args.bundle, args.models_dir, args.run_id, not args.no_structures, args.style
    )
    server = ThreadingHTTPServer(("127.0.0.1", args.port), handler(app))
    print(f"Validation OG explorer: http://127.0.0.1:{server.server_port}", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
        app.executor.shutdown(wait=True)
