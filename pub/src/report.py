"""Offline report rendering with a strict Arcadia style preflight."""

from __future__ import annotations
import base64
import csv
import fcntl
import gzip
import hashlib
import html
import importlib.metadata
import inspect
import io
import json
import platform
import subprocess
from contextlib import contextmanager
from pathlib import Path

from asp_core.artifacts import sha256

from .audit import SELECTION_OPEN_ITEM, SPECIES_OPEN_ITEM, audit
from .plot_export import figure_filename
from .sources import offline_inputs, write_json
from .workflow_figure import WORKFLOW_EXPORT


@contextmanager
def write_lock(root):
    """Keep two publication commands from updating the same outputs concurrently."""
    private = root / "private"
    private.mkdir(parents=True, exist_ok=True)
    with (private / ".render.lock").open("a") as stream:
        try:
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as error:
            raise ValueError("Another publication build or render is running") from error
        yield


def arcadia_css() -> str:
    from .style import arcadia_style, font_css

    arcadia_style()
    css = (
        font_css()
        + """
:root { --paper: #FEF7F1; --ink: #43413F; --muted: #484B50; --line: #B9AFA7;
--teal-deep: #2B66A2; --teal-soft: #EDE0D6; --sans: 'Atkinson Hyperlegible Next';
--mono: 'Atkinson Hyperlegible Mono'; }
body { font-size: 18px; }
figure { overflow-x: auto; }
figure:focus-visible { outline: 2px solid #2B66A2; }
figure img { min-width: 1000px; background: white; }
#figure-pair-decoupling img {
  display: block; width: 100%; min-width: 0; max-width: 600px; height: auto; margin-inline: auto;
}
figcaption { font-size: 16px; }
@media print { figure img { min-width: 0; } }
"""
    )
    if css.count("@font-face") < 4:
        raise RuntimeError("Publication build requires embedded regular/italic Atkinson fonts")
    return css


def download(name: str, data: bytes, mime: str, label: str) -> str:
    encoded = base64.b64encode(data).decode("ascii")
    return (
        f'<a download="{html.escape(name, quote=True)}" '
        f'href="data:{mime};base64,{encoded}">{html.escape(label)}</a>'
    )


def figure_panel(root, asset, caption_html):
    formats = (("svg", "image/svg+xml"), ("pdf", "application/pdf"), ("png", "image/png"))
    paths = {suffix: root / "figures" / figure_filename(asset, suffix) for suffix, _ in formats}
    svg = paths["svg"].read_bytes()
    image = base64.b64encode(svg).decode("ascii")
    downloads = "".join(
        download(
            paths[suffix].name,
            svg if suffix == "svg" else paths[suffix].read_bytes(),
            mime,
            suffix.upper(),
        )
        + " · "
        for suffix, mime in formats
    )
    return (
        f'<figure><img alt="{html.escape(asset, quote=True)}" '
        f'src="data:image/svg+xml;base64,{image}">'
        f"<figcaption>{caption_html}</figcaption></figure><p>{downloads}</p>"
    )


def ledger_bytes(ledger):
    """Canonical compressed ledger, also used to bootstrap downstream fetching."""
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(ledger[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(ledger)
    return gzip.compress(stream.getvalue().encode(), mtime=0)


def html_table(headers: list[str], rows: list[list]) -> str:
    head = "".join(f'<th scope="col">{html.escape(h)}</th>' for h in headers)
    body = "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(v))}</td>" for v in row) + "</tr>" for row in rows
    )
    return (
        f'<div class="table-scroll"><table><thead><tr>{head}</tr></thead>'
        f"<tbody>{body}</tbody></table></div>"
    )


def checkout_revision(root: Path) -> str:
    return subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=root, text=True).strip()


def default_template() -> str:
    """Generic local audit layout; unpublished manuscript prose is never stored here."""
    return """<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Local publication audit</title><style>
{{ARCADIA_CSS}}
* { box-sizing: border-box; }
body { margin: 0; color: var(--ink); background: var(--paper);
       font-family: var(--sans); line-height: 1.6; }
main { max-width: 1120px; margin: auto; padding: 32px 20px; }
section { margin-top: 32px; }
a { color: var(--teal-deep); }
code { overflow-wrap: anywhere; }
.table-scroll { overflow-x: auto; }
table { width: 100%; border-collapse: collapse; }
th, td { padding: 12px; text-align: left; border-bottom: 1px solid var(--line); }
th { background: var(--teal-soft); }
</style></head><body><main>
<h1>Local publication audit</h1>
<p>Local report — not for publication.</p>
{{AUDIT_PANEL}}
<section id="sources"><h2>Pinned sources</h2>{{SOURCE_PANEL}}</section>
</main></body></html>
"""


def panels(config: dict, lock: dict, stats: dict, ledger_gz: bytes) -> tuple[str, str]:
    c = stats["counts"]
    stages = [
        [
            name.replace("_", " "),
            f'{s["observed_ogs"]:,} / {s["expected_ogs"]:,}',
            s["missing_ogs"],
            "; ".join(f"{k}: {v:,}" for k, v in s["status_counts"].items()),
            "; ".join(f"{k}: {v:,}" for k, v in s["skipped_counts"].items()),
        ]
        for name, s in stats["stages"].items()
    ]
    rows = [
        [label, f"{c[key]:,}"]
        for label, key in [
            ("Validated samplesheet species entries", "species_entries"),
            ("All NovelTree families", "noveltree_families"),
            ("Gene-tree core list", "gene_core"),
            ("Species-tree core list", "species_core"),
            ("Core-list overlap", "core_overlap"),
            ("Union of core lists", "core_union"),
            ("Outside core lists", "outside_core"),
            ("Oversized, not submitted", "excluded_oversized"),
            ("Submitted to bioprospecting", "submitted"),
            ("Passed domain gate", "gate_passed"),
            ("Excluded at domain gate", "gate_excluded"),
        ]
    ]
    reasons = [[key, f"{n:,}"] for key, n in stats["gate_exclusion_reasons"].items()]
    items = "".join(f"<li>{html.escape(x)}</li>" for x in stats["open_items"])
    audit_panel = '<section id="audit"><h2>Audited cohort and stage coverage</h2>'
    audit_panel += (
        '<p>The saved NovelTree tables contain '
        f'<strong>{c["noveltree_families"]:,} families</strong> '
        f'across {c["species_entries"]:,} species entries. The union of the two core-family lists '
        f'contains {c["core_union"]:,} families. Excluding {c["excluded_oversized"]:,} oversized '
        'families reproduces the submitted list of '
        f'<strong>{c["submitted"]:,} OGs</strong> exactly. '
        f'Of those, <strong>{c["gate_passed"]:,} passed</strong> the domain gate and '
        f'{c["gate_excluded"]:,} did not. These counts were independently reduced from the '
        'pinned lists and domain index and agree with the saved run validation.</p>'
    )
    audit_panel += html_table(["Population (OGs unless otherwise labeled)", "Count"], rows)
    audit_panel += (
        '<h3>Why families did not pass the domain gate</h3><p>The saved rule requires at least '
        f'{stats["thresholds"]["min_domain_members"]} distinct members '
        'in a comparable base domain. '
        'The ledger retains both the splitting-stage status and gate decision. “Below domain '
        'member threshold” describes the eligibility rule; it does not diagnose the cause of '
        'low coverage. Other labels below are preserved source status codes.</p>'
    )
    audit_panel += html_table(["Gate-exclusion reason", "OGs"], reasons)
    audit_panel += (
        "<h3>Downstream stage summaries</h3><p>Counts here describe OG-level summary records, "
        "<strong>not the number of proteins or domains successfully scored</strong>. Missing "
        "status means the source schema did not record it; a recorded skipped flag is shown "
        "separately because it may indicate cached/reused output rather than scientific exclusion. "
        "“Whole protein properties” is a separate stage from "
        "domain physicochemical peripherality.</p>"
    )
    audit_panel += html_table(
        ["Stage", "Observed / expected OGs", "Missing", "Recorded status", "Recorded skipped"],
        stages,
    )
    audit_panel += (
        "<h3>Downloads</h3><p>"
        + download(
            "og-ledger.csv.gz",
            ledger_gz,
            "application/gzip",
            "Full OG cohort/status ledger (CSV.gz)",
        )
        + " · "
        + download(
            "audit.json",
            (json.dumps(stats, indent=2, sort_keys=True) + "\n").encode(),
            "application/json",
            "Audited summary statistics (JSON)",
        )
        + "</p><h3>Open items before publication</h3><ul>"
        + items
        + "</ul></section>"
    )
    source_panel = "".join(
        f"<p><strong>{label}</strong><br><code>{html.escape(config[key])}</code></p>"
        for label, key in [
            ("NovelTree", "noveltree_root"),
            ("Bioprospecting", "bioprospecting_root"),
        ]
    )
    source_panel += (
        f'<p>Pipeline commit: <code>{stats["pipeline_commit"]}</code>. '
        f'Source snapshot: {html.escape(lock["captured_utc"])}. '
        'Source identities, sizes and SHA256 checksums are recorded in the downloadable lock. '
        'S3 access is required to retrieve the original files; '
        'the report and downloads work offline.</p>'
    )
    source_panel += download(
        "sources.json",
        (json.dumps(lock, indent=2, sort_keys=True) + "\n").encode(),
        "application/json",
        "Pinned source manifest (JSON)",
    )
    return audit_panel, source_panel


def build(root: Path) -> dict:
    config, lock, paths = offline_inputs(root)
    if any(name.endswith(".incomplete") for name in lock["summary_inventory"]):
        raise ValueError("Pinned run inventory contains incomplete summaries")
    stats, ledger = audit(config, paths)
    css = arcadia_css()  # fail before writing outputs if strict styling is unavailable
    overview_record, overview_panel = None, ""
    coverage_record, coverage_panel = None, ""
    outlier_record, outlier_panel = None, ""
    case_record, case_panel = None, ""
    cohort_record, cohort_panel = None, ""
    pair_record, pair_panel = None, ""
    fullcontext_record, fullcontext_panel = None, ""
    repeated_taxa_record, repeated_taxa_panel = None, ""
    if (root / "config/noveltree.json").exists():
        from .noveltree_report import build_overview

        overview_record, overview_panel = build_overview(root, paths)
        stats["open_items"] = [
            item
            for item in stats["open_items"]
            if item not in {SPECIES_OPEN_ITEM, SELECTION_OPEN_ITEM}
        ]
    if (root / "config/coverage.json").exists():
        from .coverage_report import build_coverage

        coverage_record, coverage_panel = build_coverage(root, paths)
        stats["open_items"] = [
            "Score availability is audited at protein/base-domain level; exact-copy "
            "outlier concordance and effect-size analysis follow in PR 4."
            if item.startswith("Per-protein and exact-domain score availability")
            else item
            for item in stats["open_items"]
        ]
    if (root / "config/outliers.json").exists():
        from .outlier_report import build_outliers

        outlier_record, outlier_panel = build_outliers(root, paths)
        stats["open_items"] = [
            item
            for item in stats["open_items"]
            if not item.startswith("Score availability is audited")
        ]
    if (root / "config/cases.json").exists():
        from .case_report import build_cases

        case_record, case_panel = build_cases(root)
    data = ledger_bytes(ledger)
    exports = root / "exports"
    exports.mkdir(parents=True, exist_ok=True)
    (exports / "og-ledger.csv.gz").write_bytes(data)
    write_json(root / "stats/audit.json", stats)
    if (root / "config/cohort.json").exists():
        from .cohort_report import build_cohort

        cohort_record, cohort_panel = build_cohort(root)
    if (root / "config/pairs.json").exists():
        from .pair_report import build_pairs

        pair_record, pair_panel = build_pairs(root)
    if (root / "config/fullcontext.json").exists():
        from .fullcontext_report import build_fullcontext

        fullcontext_record, fullcontext_panel = build_fullcontext(root)
    if (root / "config/repeated_taxa.json").exists():
        from .repeated_taxa_report import build_repeated_taxa

        _, repeated_taxa_record, repeated_taxa_panel = build_repeated_taxa(root)
    if (root / "config/report.json").exists():
        from .workflow_figure import build_workflow_figure

        build_workflow_figure(root)
    stages = {
        "noveltree_overview": (overview_record, overview_panel),
        "domain_coverage": (coverage_record, coverage_panel),
        "outlier_landscape": (outlier_record, outlier_panel),
        "worked_examples": (case_record, case_panel),
        "cohort_comparisons": (cohort_record, cohort_panel),
        "checked_pairs": (pair_record, pair_panel),
        "fullcontext": (fullcontext_record, fullcontext_panel),
        "repeated_taxa": (repeated_taxa_record, repeated_taxa_panel),
    }
    return assemble(root, config, lock, stats, data, stages, css)


def assemble(root, config, lock, stats, data, stages, css):
    audit_panel, source_panel = panels(config, lock, stats, data)
    combined_panel = "".join(panel for _, panel in stages.values()) + audit_panel
    assembly_record = None
    assembly_ledger = None
    if (root / "config/report.json").exists():
        from .assembly import annotate_figures, catalogue_panel, collect

        assembly_ledger = collect(root)
        combined_panel = annotate_figures(combined_panel, assembly_ledger)
        combined_panel += catalogue_panel(root, assembly_ledger)

    private = root / "private"
    template = private / "report.html"
    has_template = template.exists()
    template_text = template.read_text() if has_template else default_template()
    rendered = template_text
    workflow = root / WORKFLOW_EXPORT
    workflow_sha256 = None
    if workflow.is_file():
        workflow_bytes = workflow.read_bytes()
        workflow_sha256 = hashlib.sha256(workflow_bytes).hexdigest()
        png = base64.b64encode(workflow_bytes).decode("ascii")
        if has_template:
            rendered = rendered.replace("{{WORKFLOW_PNG}}", png)
        else:
            combined_panel = (
                '<figure id="figure-pipeline-architecture">'
                '<img alt="Workflow from proteomes to candidate review" '
                f'src="data:image/png;base64,{png}">'
                "<figcaption><strong>Figure 1.</strong> Evolution-guided bioprospecting from "
                "proteomes to candidate review.</figcaption></figure>" + combined_panel
            )
    elif "{{WORKFLOW_PNG}}" in rendered:
        raise ValueError("Run build to generate the workflow figure")
    if "{{CASE_ARCHITECTURE_CAPTION}}" in rendered:
        case_record, _ = stages["worked_examples"]
        rendered = rendered.replace(
            "{{CASE_ARCHITECTURE_CAPTION}}", html.escape(case_record["architecture_caption"])
        )
    for key, value in {
        "ARCADIA_CSS": css,
        "AUDIT_PANEL": combined_panel,
        "SOURCE_PANEL": source_panel,
    }.items():
        token = "{{" + key + "}}"
        if rendered.count(token) != 1:
            raise ValueError(f"Expected one template token {token}")
        rendered = rendered.replace(token, value)
    if assembly_ledger is not None:
        from .assembly import (
            audit_rendered,
            expand,
            figure_takehomes,
            place_figures,
            publication_figures,
        )

        rendered, takehome_count = figure_takehomes(rendered, assembly_ledger)
        rendered = place_figures(rendered, assembly_ledger)
        rendered = expand(rendered, assembly_ledger)
        rendered = publication_figures(rendered, assembly_ledger)
        assembly_record = {
            "ledger_sha256": sha256(root / "stats/report.json"),
            "figure_takehomes": takehome_count,
            **audit_rendered(rendered, assembly_ledger),
        }
    # Expand technical sections for printing, then restore the reader's state.
    rendered = rendered.replace(
        "</body>",
        """<script>
(() => {
  let saved = null;
  window.addEventListener('beforeprint', () => {
    if (saved !== null) return;
    saved = [...document.querySelectorAll('details')].map(d => [d, d.open]);
    saved.forEach(([d]) => { d.open = true; });
  });
  window.addEventListener('afterprint', () => {
    if (saved === null) return;
    saved.forEach(([d, open]) => { d.open = open; });
    saved = null;
  });
})();
</script></body>""",
    )
    private.mkdir(parents=True, exist_ok=True)
    (private / "index.html").write_text(rendered)
    revision = checkout_revision(root)
    from asp_core import artifacts, layout

    from . import style

    versions = {"python": platform.python_version()}
    for package in ("arcadia-pycolor", "fonttools", "matplotlib", "PyYAML"):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = "not installed"
    write_json(
        private / "build.json",
        {
            "schema_version": 1,
            "checkout_commit": revision,
            "note": (
                "Source hashes identify build code even when the checkout " "has uncommitted edits."
            ),
            "source_lock_sha256": sha256(root / "manifests/sources.json"),
            **{key: record for key, (record, _) in stages.items()},
            "report_assembly": assembly_record,
            "workflow_sha256": workflow_sha256,
            "build_sources": {
                str(p.relative_to(root)): sha256(p) for p in sorted(root.glob("src/*.py"))
            },
            "shared_sources": {
                module.__name__: sha256(Path(inspect.getfile(module)))
                for module in (artifacts, layout, style)
            },
            "environment": versions,
            "template_source": "private/report.html" if template.exists() else "builtin",
            "template_sha256": hashlib.sha256(template_text.encode()).hexdigest(),
            "report_sha256": sha256(private / "index.html"),
            "stats_sha256": sha256(root / "stats/audit.json"),
            "ledger_sha256": hashlib.sha256(data).hexdigest(),
            "style": "arcadia",
            "fonts": "embedded Atkinson Hyperlegible Next and Mono",
        },
    )
    return stats
