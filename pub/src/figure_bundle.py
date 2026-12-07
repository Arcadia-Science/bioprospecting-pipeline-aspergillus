"""Create a deterministic figure-only archive; never traverse report or cache directories."""

from __future__ import annotations
import hashlib
import io
import json
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

from asp_core.artifacts import sha256

from .assembly import collect
from .workflow_figure import WORKFLOW_EXPORT, WORKFLOW_MANIFEST


def validate_image(name, data):
    if name.endswith(".png"):
        valid = data.startswith(b"\x89PNG\r\n\x1a\n")
    elif name.endswith(".pdf"):
        valid = data.startswith(b"%PDF-")
    elif name.endswith(".svg"):
        root = ET.fromstring(data)
        valid = root.tag.rsplit("}", 1)[-1] == "svg"
        for node in root.iter():
            if node.tag.rsplit("}", 1)[-1] in {"script", "foreignObject"}:
                raise ValueError("Active or HTML content cannot enter figure bundle")
            for key, value in node.attrib.items():
                if key.rsplit("}", 1)[-1] == "href" and not value.startswith(("#", "data:image/")):
                    raise ValueError("External SVG dependency cannot enter figure bundle")
    else:
        valid = False
    if not valid:
        raise ValueError(f"Invalid standalone image: {name}")


def export_figures(root):
    ledger = collect(root)
    figures = ledger["figures"]
    workflow_manifest = root / WORKFLOW_MANIFEST
    if workflow_manifest.exists() or (root / WORKFLOW_EXPORT).exists():
        name = Path(WORKFLOW_EXPORT).name
        workflow_record = json.loads(workflow_manifest.read_text())["figure_files"][name]
        figures = [{"label": "Figure 1", "files": {name: workflow_record}}, *figures]
    payloads = {}
    inventory = []
    for figure in figures:
        for name, record in figure["files"].items():
            path = root / "figures" / name
            if path.is_symlink() or not path.is_file():
                raise ValueError(f"Figure must be a regular local file: {name}")
            data = path.read_bytes()
            if len(data) != record["bytes"] or hashlib.sha256(data).hexdigest() != record["sha256"]:
                raise ValueError(f"Figure checksum differs from generating manifest: {name}")
            validate_image(name, data)
            payloads["figures/" + name] = data
            inventory.append(dict(file="figures/" + name, figure=figure["label"], **record))
    payloads["manifest.json"] = (
        json.dumps(
            dict(schema_version=1, report_config_sha256=ledger["config_sha256"], files=inventory),
            sort_keys=True,
            indent=2,
        )
        + "\n"
    ).encode()
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9) as archive:
        for name, data in sorted(payloads.items()):
            info = zipfile.ZipInfo(name, date_time=(1980, 1, 1, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data)
    out = root / "exports/publication-figures.zip"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(stream.getvalue())
    return dict(
        path=str(out), sha256=sha256(out), image_files=len(inventory), bytes=out.stat().st_size
    )
