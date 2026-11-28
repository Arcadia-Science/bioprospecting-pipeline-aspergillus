"""Create a deterministic figure-only archive; never traverse report or cache directories."""

from __future__ import annotations
import io
import json
import zipfile
from xml.etree import ElementTree as ET

from asp_core.artifacts import sha256

from .assembly import collect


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
    payloads = {}
    inventory = []
    for figure in ledger["figures"]:
        for name, record in figure["files"].items():
            path = root / "figures" / name
            data = path.read_bytes()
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
