"""Domain-coverage statistics and figures embedded only in the local HTML report."""

from __future__ import annotations
import base64
import csv
import gzip
import html
import importlib.metadata
import inspect
import io
from pathlib import Path

from asp_core import artifacts, context
from asp_core.artifacts import sha256

from .coverage import MODALITIES, STATES, analyze_coverage
from .coverage_figures import FIGURES, LABELS, make_coverage_figures
from .coverage_sources import offline_coverage
from .plot_export import figure_provenance
from .sources import offline_noveltree, write_json


def build_coverage(root: Path, base: dict, audit: dict) -> tuple[dict, str]:
    lock, inputs = offline_coverage(root)
    _, _, novel = offline_noveltree(root)
    stats, ledger = analyze_coverage(base, novel, inputs)
    write_json(root / "stats/coverage.json", stats)
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(ledger[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(ledger)
    export = root / "exports/coverage-og-ledger.csv.gz"
    export.parent.mkdir(parents=True, exist_ok=True)
    export.write_bytes(gzip.compress(stream.getvalue().encode(), mtime=0))
    return render_coverage(root, stats, audit, plot_inputs=(ledger, lock))


def render_coverage(root, stats, audit, *, plot_inputs=None):
    from .overview_figure import CAPTION as OVERVIEW_CAPTION
    from .overview_figure import FIGURE as OVERVIEW
    from .overview_figure import make_overview

    export = root / "exports/coverage-og-ledger.csv.gz"
    if plot_inputs is not None:
        ledger, lock = plot_inputs
        files = make_coverage_figures(root / "figures", stats, ledger, audit)
        files += make_overview(root, stats)
        # The NovelTree build uses the same strict Arcadia environment and fonts.
        style = figure_provenance()
        manifest = {
            "schema_version": 1,
            "source_lock_sha256": sha256(root / "manifests/coverage_sources.json"),
            "objects_sha256": lock["objects_sha256"],
            "stats_sha256": sha256(root / "stats/coverage.json"),
            "ledger_sha256": sha256(export),
            "overview_inputs": {
                name: sha256(root / name)
                for name in (
                    "config/noveltree.json",
                    "stats/noveltree.json",
                    "exports/noveltree-family-sizes.csv.gz",
                )
            },
            "code": {
                name: sha256(root / "src" / name)
                for name in (
                    "coverage.py",
                    "coverage_sources.py",
                    "coverage_figures.py",
                    "coverage_report.py",
                    "noveltree_figures.py",
                    "overview_figure.py",
                    "style.py",
                    "plot_export.py",
                    "audit.py",
                    "sources.py",
                )
            },
            "shared_code": {
                m.__name__: sha256(Path(inspect.getfile(m))) for m in (artifacts, context)
            },
            "environment": {**style["environment"], "pandas": importlib.metadata.version("pandas")},
            "shared_style_sha256": style["shared_style_sha256"],
            "style_assets": style["style_assets"],
            "font_sha256": style["font_sha256"],
            "figure_files": {
                p.name: {"sha256": sha256(p), "bytes": p.stat().st_size} for p in files
            },
            "units": stats["definitions"],
        }
        write_json(root / "manifests/coverage_figures.json", manifest)
    from .report import download, html_table

    c = stats["counts"]
    panel = '<section id="coverage"><h2>From protein families to comparable domains</h2>'
    panel += (
        f'<p>Across {stats["submitted_ogs"]:,} submitted families, the manifests record '
        f'<strong>{c["domain_instances"]:,} domain instances on '
        f'{c["annotated_parent_memberships"]:,} protein memberships</strong>. '
        f'{c["ambiguous_instances"]:,} instances have ambiguous assignments. '
        'Protein memberships are counted within an OG; repeated domain copies are separate '
        'instances. These are computational CATH-based assignments, not validated functions.</p>'
        f'<p>Assignments use {stats["distinct_cath_assignment_labels"]:,} CATH labels, including '
        'composite labels for competing superfamilies. They contain '
        f'{stats["distinct_cath_superfamily_components"]:,} distinct superfamily codes. '
        f'{c["additional_copies_within_base_membership"]:,} instances are additional explicit '
        'copies within the same parent/base-domain membership.</p>'
        f'<p>The OG gate requires at least {stats["gate_minimum_members"]} distinct, '
        'unambiguously assigned proteins for '
        'at least one base domain. It opens downstream analysis for the OG; it does not '
        'guarantee a score for every domain or protein. The three score branches are parallel.</p>'
    )
    captions = [
        "A. All counts are families (OGs). NovelTree eligibility and the alignment-size limit "
        "precede the domain gate. Each right-hand branch counts families with at least one "
        "finite saved score; branches overlap and are not a sequential funnel.",
        "A, distinct unambiguously assigned proteins per OG/base domain; the dashed line marks "
        "the gate minimum. Residue coverage is the union of assigned intervals divided by "
        "Foldseek query length, in the same structure-chain coordinate frame; only annotated "
        "proteins with recorded lengths enter this panel. CATH bars count exact assignment "
        "labels; hyphenated labels represent competing superfamilies and are not split into "
        "multiple domain instances.",
        "A–C. Score availability uses protein/base-domain memberships; any scored copy "
        "suffices, so different modalities may represent different copies. Structural and "
        "evolutionary scores use saved rescaled z; physicochemical scores use their original "
        "z. Other unavailable states are detailed below. Family-size panels use original "
        "NovelTree membership counts. Species denominators are original submitted-cohort "
        "accession memberships, before member filtering; they are not all downloaded proteomes.",
    ]
    not_screened = stats["submitted_ogs"] - stats["gate_passed_ogs"]
    no_assignment = stats["histograms"]["base_domains_per_og"].get("0", 0)
    overview_caption = OVERVIEW_CAPTION.format(
        assigned_domains=stats["family_domains"]["assigned"],
        gate_minimum=stats["gate_minimum_members"],
        not_screened=not_screened,
        no_assignment=no_assignment,
        assigned_not_comparable=not_screened - no_assignment,
        ambiguous_only=stats["family_domains"]["assigned"]
        - stats["family_domains"]["with_unambiguous_members"],
    )
    for name, caption in zip((*FIGURES, OVERVIEW), (*captions, overview_caption), strict=True):
        svg = root / "figures" / f"{name}.svg"
        encoded = base64.b64encode(svg.read_bytes()).decode()
        panel += (
            f'<figure style="margin:24px 0"><img style="width:100%;height:auto" '
            f'alt="{name}" src="data:image/svg+xml;base64,{encoded}">'
            f"<figcaption>{html.escape(caption)}</figcaption></figure><p>"
        )
        for suffix, mime in [
            ("svg", "image/svg+xml"),
            ("pdf", "application/pdf"),
            ("png", "image/png"),
        ]:
            p = root / "figures" / f"{name}.{suffix}"
            panel += download(p.name, p.read_bytes(), mime, suffix.upper()) + " · "
        panel += "</p>"
    panel += "<h3>What “unavailable” means</h3>" + html_table(
        ["Protein/base-domain state", *[LABELS[m] for m in MODALITIES]],
        [
            [s.replace("_", " "), *[f'{stats["availability"][m][s]:,}' for m in MODALITIES]]
            for s in STATES
        ],
    )
    panel += (
        '<p><strong>Scored</strong> means a finite score, regardless of outlier status. '
        '<strong>Length filtered</strong> is explicitly recorded by the structural analysis; '
        'the other modalities do not provide an equivalent reason for every missing score. '
        '<strong>Reported unscored</strong> means a row exists but its score is not finite. '
        '<strong>Absent from score table</strong> means the file exists but has no row for that '
        'membership. <strong>No scoring group</strong> means the summary records no '
        'physicochemical outlier-model run for the OG. <strong>Score table missing</strong> '
        'is retained separately. Ambiguous-only memberships and gate-closed OGs were excluded '
        'upstream; none of these states mean tested and non-outlying.</p>'
        '<h3>Coverage limits</h3><p>Full input/structure counts are preserved for '
        f'{c["structure_counts_known_ogs"]:,} OGs: '
        f'{c["with_structure_in_count_known_ogs"]:,} with structures and '
        f'{c["without_structure_in_count_known_ogs"]:,} without, out of '
        f'{c["members_in_structure_count_known_ogs"]:,} recorded members. '
        'Early-stop summaries contain default zeros, and five reused-manifest summaries '
        'contain only annotated-member counts. These cannot establish full-cohort structure '
        'absence. Residue coverage is conditional on having an assigned domain and a saved '
        f'query length; {c.get("annotated_parents_missing_model_length", 0):,} annotated parent '
        'memberships lack a usable length. Unannotated proteins are not silently assigned '
        'zero coverage.</p>'
        f'<p>The saved complete-member subset contains {c["complete_parent_memberships"]:,} '
        'protein memberships with a length-compatible domain of every base type and a sliced '
        'structure. This is a separate subset, not a requirement for all domain scores. '
        'We verify saved completeness membership and its reported count, without redefining '
        'it as a whole-protein length filter. Detailed outlier findings follow '
        'in the next stage.</p>'
    )
    panel += "<p>" + download(
        export.name, export.read_bytes(), "application/gzip", "OG coverage ledger (CSV.gz)"
    )
    for name, directory, label in [
        ("coverage.json", "stats", "Coverage statistics"),
        ("coverage_figures.json", "manifests", "Figure provenance"),
        ("coverage_sources.json", "manifests", "Source snapshot"),
    ]:
        p = root / directory / name
        panel += " · " + download(name, p.read_bytes(), "application/json", label)
    panel += "</p></section>"
    return {"figure_manifest_sha256": sha256(root / "manifests/coverage_figures.json")}, panel
