"""Package prepared OG datasets as one standalone, offline explorer."""

from __future__ import annotations
import argparse
import json
import re
from pathlib import Path

from asp_core.cohort import CONTRACT, create, validate
from brief_style import root_css
from plotly.offline import get_plotlyjs

from .data import Bundle, prepare
from .server import ASSETS


def script_text(value):
    return re.sub(r"</script", r"<\\/script", value, flags=re.IGNORECASE)


def render_static(datasets, style="arcadia_accessible"):
    if not datasets:
        raise ValueError("At least one OG/domain dataset is required")
    runs = {d["run"] for d in datasets}
    contexts = {(d["og"], d["domain"]) for d in datasets}
    if len(runs) != 1 or len(contexts) != len(datasets):
        raise ValueError("Use unique OG/domain datasets from one run")
    return render_saved(create(datasets), style)


def render_saved(initial, style="arcadia_accessible"):
    validate(initial)
    config = dict(run=initial["active"]["run"], offline=True, style=style)
    html = (ASSETS / "index.html").read_text()
    html = html.replace("/* THEME_CSS */", root_css(style))
    html = html.replace("/* COHORT_CONTRACT */", json.dumps(CONTRACT).replace("<", "\\u003c"))
    html = html.replace("/* INITIAL_CONFIG */", json.dumps(config).replace("<", "\\u003c"))
    html = html.replace(
        '<script id="initial-data" type="application/json">null</script>',
        '<script id="initial-data" type="application/json">'
        + json.dumps(initial, allow_nan=False).replace("<", "\\u003c")
        + "</script>",
    )
    for key, source, code in (
        ("plotly-code", "/plotly.js", get_plotlyjs()),
        ("cohort-code", "/cohort.js", (ASSETS / "cohort.js").read_text()),
        ("app-code", "/app.js", (ASSETS / "app.js").read_text()),
    ):
        html = html.replace(
            f'<script id="{key}" src="{source}"></script>',
            f'<script id="{key}">{script_text(code)}</script>',
        )
    return html


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--bundle", type=Path)
    source.add_argument("--cohort", type=Path, help="Saved cohort JSON; no AWS or recalculation")
    parser.add_argument("--ogs", nargs="+")
    parser.add_argument("--domain", help="Only this exact domain/copy; default: all saved domains")
    parser.add_argument("--models-dir", type=Path)
    parser.add_argument(
        "--cache", type=Path, default=Path(".cache/validation-og-explorer/properties")
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--style",
        choices=["default", "arcadia", "arcadia_accessible"],
        default="arcadia_accessible",
    )
    args = parser.parse_args(argv)
    if args.bundle and not args.ogs:
        parser.error("--bundle requires --ogs")
    datasets = []
    for og in dict.fromkeys((args.ogs or []) if args.bundle else []):
        bundle = Bundle(args.bundle, og)
        domains = [args.domain] if args.domain else [d["id"] for d in bundle.catalog()["domains"]]
        if not domains:
            raise ValueError(f"No saved domains for {og}")
        for domain in domains:
            print(f"Preparing {og} / {domain}", flush=True)
            data = prepare(
                bundle,
                domain,
                args.cache,
                args.models_dir,
                progress=lambda message: print(message, flush=True),
            )
            datasets.append(data)
            matched = sum(r["structure_status"].startswith("Matched") for r in data["records"])
            print(
                f"{og} / {domain}: {len(data['records'])} proteins, {matched} matched models",
                flush=True,
            )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.out.with_suffix(".html.tmp")
    html = (
        render_saved(json.loads(args.cohort.read_text()), args.style)
        if args.cohort
        else render_static(datasets, args.style)
    )
    temporary.write_text(html)
    temporary.replace(args.out)
    print(f"Wrote {args.out} ({args.out.stat().st_size / 1_000_000:.1f} MB)", flush=True)


if __name__ == "__main__":
    main()
