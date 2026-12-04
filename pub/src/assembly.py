"""Bind local report numbers and figure references to verified publication outputs."""

from __future__ import annotations
import html
import json
import math
import re
from html.parser import HTMLParser

from asp_core.artifacts import sha256

from .sources import write_json

STAGES = (
    "noveltree",
    "coverage",
    "outlier",
    "case",
    "downstream",
    "cohort",
    "pair",
    "contextsummary",
    "fullcontext",
    "repeatedtaxa",
)
FORMATS = {
    "integer": ",d",
    "decimal1": ".1f",
    "decimal2": ".2f",
    "decimal3": ".3f",
    "percentage1": ".1%",
    "text": "",
}
FIGURE_SUFFIXES = ("svg", "pdf", "png")
FIGURE_DOWNLOADS = r"(?:<p>(?:<a download[^>]*>[^<]*</a> · )+</p>)?"


def pointer(document, path):
    if not path.startswith("/"):
        raise ValueError("Statistic pointers must start with /")
    for part in path[1:].split("/"):
        part = part.replace("~1", "/").replace("~0", "~")
        document = document[int(part)] if isinstance(document, list) else document[part]
    return document


def collect(root):
    config = json.loads((root / "config/report.json").read_text())
    if config["schema_version"] != 1:
        raise ValueError("Unsupported report configuration")
    claims, figures = {}, []
    for key, item in config["claims"].items():
        if not re.fullmatch(r"[a-z0-9_]+", key) or not re.fullmatch(
            r"[a-z]+\.json", item["source"]
        ):
            raise ValueError("Invalid claim identity or statistics source")
        path = root / "stats" / item["source"]
        data = json.loads(path.read_text())
        for location, expected in item.get("requires", {}).items():
            if pointer(data, location) != expected:
                raise ValueError(f"Claim context changed: {key}")
        value = pointer(data, item["pointer"])
        kind = item["format"]
        if kind not in FORMATS or isinstance(value, bool | list | dict) or value is None:
            raise ValueError(f"Invalid report statistic: {key}")
        if kind == "text":
            if not isinstance(value, str):
                raise ValueError("Text claim requires a string")
        elif not isinstance(value, int | float) or not math.isfinite(value):
            raise ValueError("Numeric claim requires a finite number")
        if kind == "integer":
            if int(value) != value:
                raise ValueError("Integer claim would lose precision")
            value = int(value)
        claims[key] = {
            **item,
            "value": value,
            "display": format(value, FORMATS[kind]),
            "source_sha256": sha256(path),
        }
    omitted = config.get("omitted_figures", [])
    if (
        not isinstance(omitted, list)
        or any(
            not isinstance(asset, str) or not re.fullmatch(r"[a-z0-9-]+", asset)
            for asset in omitted
        )
        or len(omitted) != len(set(omitted))
    ):
        raise ValueError("Invalid omitted figure inventory")
    seen = set(omitted)
    for item in config["figures"]:
        asset, stage, label = item["asset"], item["stage"], item["label"]
        if stage not in STAGES or not re.fullmatch(r"[a-z0-9-]+", asset):
            raise ValueError("Invalid figure identity")
        if asset in seen or any(f["label"] == label for f in figures):
            raise ValueError("Duplicate figure label or asset")
        seen.add(asset)
        manifest_path = root / "manifests" / f"{stage}_figures.json"
        manifest = json.loads(manifest_path.read_text())
        files = {}
        for suffix in FIGURE_SUFFIXES:
            name = f"{asset}.{suffix}"
            path = root / "figures" / name
            if path.is_symlink() or not path.is_file():
                raise ValueError(f"Figure must be a regular local file: {name}")
            expected = manifest["figure_files"][name]
            if path.stat().st_size != expected["bytes"] or sha256(path) != expected["sha256"]:
                raise ValueError(f"Figure checksum differs from generating manifest: {name}")
            files[name] = expected
        figures.append({**item, "manifest_sha256": sha256(manifest_path), "files": files})
    accounted = {f"{asset}.{suffix}" for asset in seen for suffix in FIGURE_SUFFIXES}
    recorded = {
        name
        for stage in STAGES
        for name in json.loads((root / "manifests" / f"{stage}_figures.json").read_text())[
            "figure_files"
        ]
    }
    if accounted != recorded:
        raise ValueError("Figure catalogue does not account for every generated figure")
    ledger = dict(
        schema_version=1,
        config_sha256=sha256(root / "config/report.json"),
        claims=claims,
        figures=figures,
    )
    if omitted:
        ledger["omitted_figures"] = omitted
    write_json(root / "stats/report.json", ledger)
    return ledger


def annotate_figures(panel, ledger):
    """Number existing embedded figures once, without duplicating image payloads."""
    omitted = ledger.get("omitted_figures", [])
    if omitted:
        names = "|".join(map(re.escape, omitted))
        pattern = (
            rf'<figure\b[^>]*><img\b[^>]*alt="(?P<asset>{names})"[^>]*>'
            r"<figcaption>[\s\S]*?</figcaption></figure>" + FIGURE_DOWNLOADS
        )
        removed = [match["asset"] for match in re.finditer(pattern, panel)]
        if sorted(removed) != sorted(omitted):
            raise ValueError("Expected one rendered figure for every omitted asset")
        panel = re.sub(pattern, "", panel)
    for f in ledger["figures"]:
        asset = f["asset"]
        pattern = rf'(<figure\b[^>]*>)(<img\b[^>]*alt="{re.escape(asset)}"[^>]*>)(<figcaption>)'

        def replace(match, f=f):
            opening = match[1].replace(
                "<figure",
                f'<figure tabindex="0" aria-label="{html.escape(f["label"])}" '
                f'id="figure-{f["asset"]}"',
                1,
            )
            return opening + match[2] + match[3] + f'<strong>{html.escape(f["label"])}.</strong> '

        panel, n = re.subn(pattern, replace, panel)
        if n != 1:
            raise ValueError(f"Expected one rendered figure for {asset}; got {n}")
    return panel


def place_figures(rendered, ledger):
    """Move figure blocks into the private paper's main and supplementary sections."""
    for is_main, location in ((True, "MAIN"), (False, "SUPPLEMENT")):
        token = location + "_FIGURE:"
        placements = re.findall(r"\{\{" + token + r"([a-z0-9-]+)\}\}", rendered)
        if not placements:
            continue
        expected = [f["asset"] for f in ledger["figures"] if f.get("main", False) == is_main]
        if sorted(placements) != sorted(expected):
            raise ValueError(f"{location} figure tokens must place every figure exactly once")
        for asset in placements:
            block = (
                rf'<figure\b[^>]*id="figure-{re.escape(asset)}"[^>]*>[\s\S]*?</figure>'
                + FIGURE_DOWNLOADS
            )
            found = re.findall(block, rendered)
            if len(found) != 1:
                raise ValueError(f"Expected one rendered figure for {asset}")
            rendered = rendered.replace(found[0], "", 1)
            rendered = rendered.replace("{{" + token + asset + "}}", found[0], 1)
    return rendered


def expand(template, ledger):
    for match in re.finditer(r"\{\{SUPPLEMENT_TABLE:([a-z0-9-]+)\}\}", template):
        table = match[1]
        block = rf'<section\b[^>]*\bid="{table}"[^>]*>[\s\S]*?</section>'
        sections = re.findall(block, template)
        if len(sections) != 1 or template.count(match[0]) != 1:
            raise ValueError(f"Expected one rendered table and one placement for {table}")
        template = template.replace(sections[0], "", 1).replace(match[0], sections[0], 1)

    def claim(match):
        key = match[1]
        if key not in ledger["claims"]:
            raise ValueError(f"Unknown report claim: {key}")
        c = ledger["claims"][key]
        title = html.escape(c["source"] + "#" + c["pointer"], quote=True)
        return f'<span data-claim="{key}" title="{title}">{html.escape(c["display"])}</span>'

    template = re.sub(r"\{\{STAT:([a-z0-9_]+)\}\}", claim, template)
    figures = {f["asset"]: f for f in ledger["figures"]}

    def figure(match):
        key = match[1]
        if key not in figures:
            raise ValueError(f"Unknown figure reference: {key}")
        return f'<a href="#figure-{key}">{html.escape(figures[key]["label"])}</a>'

    template = re.sub(r"\{\{FIG:([a-z0-9-]+)\}\}", figure, template)
    if "{{" in template or "}}" in template:
        raise ValueError("Unresolved report template token")
    return template


def figure_takehomes(rendered, ledger):
    """Move private lead sentences and optional caption paragraphs into figures.

    Paragraphs replace generated caption prose while preserving appended tables
    and disclosures. STAT tokens are expanded after the captions are placed.
    """
    pattern = r'<template data-figure-takehome="([a-z0-9-]+)">([\s\S]*?)</template>'
    matches = re.findall(pattern, rendered)
    if not matches and "data-figure-takehome" not in rendered:
        return rendered, 0
    assets = {f["asset"] for f in ledger["figures"]}
    if (
        len(matches) != len(assets)
        or {m[0] for m in matches} != assets
        or rendered.count("data-figure-takehome") != len(matches)
    ):
        raise ValueError("Private takeaways must cover every registered figure exactly once")
    rendered = re.sub(pattern, "", rendered)
    for asset, text in matches:
        heading, body_start, body = text.partition("<p>")
        heading = " ".join(heading.split())
        if not heading:
            raise ValueError("Figure takeaway cannot be empty")
        caption = (
            rf'(<figure\b[^>]*id="figure-{re.escape(asset)}"[^>]*>'
            r"<img\b[^>]*><figcaption><strong>[^<]+</strong> )"
        )
        content = '<strong class="figure-takehome">' + html.escape(heading) + "</strong> "
        if body_start:
            caption += r"[\s\S]*?(?=<(?:div|details)\b|</figcaption>)"
            content += f'<div class="figure-caption-body">{body_start}{body.strip()}</div>'
        rendered, count = re.subn(
            caption,
            lambda m, content=content: m[1] + content,
            rendered,
        )
        if count != 1:
            raise ValueError(f"Expected one numbered caption for {asset}")
    return rendered, len(matches)


def publication_figures(rendered, ledger):
    """Add copy-ready media blocks and named references to a private manuscript."""
    pattern = r'<template id="publication-figures">([\s\S]*?)</template>'
    definitions = re.findall(pattern, rendered)
    if not definitions:
        return rendered
    if len(definitions) != 1:
        raise ValueError("Expected one publication figure registry")
    figures = json.loads(definitions[0])
    if not {f["asset"] for f in ledger["figures"]}.issubset(figures):
        raise ValueError("Publication figure names must cover every registered figure")
    assets_by_id = {}
    for asset, figure in figures.items():
        name = figure["id"]
        if not re.fullmatch(r"[a-z0-9-]+", asset) or not re.fullmatch(r"[A-Z]+", name):
            raise ValueError(f"Invalid publication figure name or asset: {name}, {asset}")
        if name in assets_by_id or not figure["alt"].strip():
            raise ValueError(f"Duplicate publication figure name or missing alt text: {name}")
        assets_by_id[name] = asset
    rendered = re.sub(pattern, "", rendered)

    def reference(match):
        name = match[1]
        if name not in assets_by_id:
            raise ValueError(f"Unknown publication figure reference: {name}")
        return f'<a href="#figure-{assets_by_id[name]}">{match[0]}</a>'

    rendered = re.sub(r":ref\{#([^}]+)\}", reference, rendered)

    def text_content(markup):
        markup = re.sub(r"</?(?:i|em)>", "*", markup)
        return " ".join(html.unescape(re.sub(r"<[^>]+>", "", markup)).split())

    for asset, figure in figures.items():
        name = figure["id"]
        alt = figure["alt"]
        block = rf'(<figure\b[^>]*id="figure-{asset}"[^>]*>)([\s\S]*?)</figure>'
        caption = (
            r"(<figcaption\b[^>]*>)(?:<strong>[^<]*</strong> )?"
            r'<strong class="figure-takehome">([\s\S]*?)</strong>\s*'
            r'<div class="figure-caption-body">([\s\S]*?)</div>'
        )
        match = re.search(block, rendered)
        if not match:
            raise ValueError(f"Missing publication figure: {asset}")
        opening, body = match.groups()
        details = re.search(caption, body)
        if not details:
            raise ValueError(f"Missing publication caption: {asset}")
        caption_open, title, paragraphs = details.groups()
        media = "\n".join(
            [
                ":::media",
                ":type: image",
                f":id: {name}",
                ":width:",
                ":align:",
                f":alt: {alt}",
                ":src:",
                text_content(title),
                *(text_content(p) for p in re.findall(r"<p>([\s\S]*?)</p>", paragraphs)),
                ":::",
            ]
        )
        caption_start = (
            f'{caption_open}<pre class="publication-media">{html.escape(media)}</pre>'
            f'<div class="publication-print-caption"><strong>{name}</strong>'
            f'<strong class="figure-takehome">{title}</strong>'
            f'<div class="figure-caption-body">{paragraphs}</div></div>'
        )
        body = body[: details.start()] + caption_start + body[details.end() :]
        body, count = re.subn(
            r'(<img\b[^>]*?\balt=")[^"]*(")',
            lambda m, alt=alt: m[1] + html.escape(alt, quote=True) + m[2],
            body,
        )
        if count != 1:
            raise ValueError(f"Expected one figure image with alt text: {asset}")
        opening = re.sub(r'aria-label="[^"]*"', f'aria-label="{name}"', opening)
        rendered = (
            rendered[: match.start()] + opening + body + "</figure>" + rendered[match.end() :]
        )
    return rendered


class ReportAudit(HTMLParser):
    def __init__(self):
        super().__init__()
        self.ids, self.links, self.images, self.claims = [], [], [], []

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if "id" in a:
            self.ids.append(a["id"])
        if tag == "a" and a.get("href", "").startswith("#"):
            self.links.append(a["href"][1:])
        if tag == "img":
            self.images.append(a.get("src", ""))
        if "data-claim" in a:
            self.claims.append(a["data-claim"])


def audit_rendered(text, ledger):
    doc = ReportAudit()
    doc.feed(text)
    if len(doc.ids) != len(set(doc.ids)) or not set(doc.links).issubset(doc.ids):
        raise ValueError("Duplicate IDs or broken report anchors")
    if any(not src.startswith("data:image/") for src in doc.images):
        raise ValueError("Report figures must be embedded for offline reading")
    if any("figure-" + f["asset"] not in doc.ids for f in ledger["figures"]):
        raise ValueError("Missing registered figure in rendered report")
    return dict(
        claim_occurrences=len(doc.claims),
        distinct_claims=len(set(doc.claims)),
        embedded_images=len(doc.images),
        figures=len(ledger["figures"]),
    )


def catalogue_panel(root, ledger):
    from .report import download, html_table

    panel = '<section id="figure-index"><h2>Figure and statistic index</h2>'
    panel += "<p>The index uses the figure numbers from the figure-only export. "
    panel += "The statistic ledger records each template value and its source pointer.</p>"
    panel += (
        "<ul>"
        + "".join(
            f'<li><a href="#figure-{f["asset"]}">{html.escape(f["label"])}: '
            f'{html.escape(f["asset"])}</a></li>'
            for f in ledger["figures"]
        )
        + "</ul>"
    )
    panel += "<details><summary>Audited template values</summary>"
    panel += html_table(
        ["ID", "Value", "Source"],
        [[k, c["display"], c["source"] + "#" + c["pointer"]] for k, c in ledger["claims"].items()],
    )
    panel += (
        "</details><p>"
        + download(
            "report-statistics.json",
            (root / "stats/report.json").read_bytes(),
            "application/json",
            "Statistic and figure ledger (JSON)",
        )
        + "</p></section>"
    )
    return panel
