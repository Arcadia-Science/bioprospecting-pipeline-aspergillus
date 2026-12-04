from __future__ import annotations
import html
import json
import zipfile

import pytest
from asp_core.artifacts import sha256

from pub.src import assembly, figure_bundle
from pub.src.sources import write_json


@pytest.fixture
def assembled(tmp_path):
    root = tmp_path
    write_json(root / "stats/audit.json", {"n": 1234, "group": "OG1", "text": "<draft>"})
    (root / "figures").mkdir()
    images = {
        "plot.svg": b'<svg xmlns="http://www.w3.org/2000/svg"><path id="a"/></svg>',
        "plot.pdf": b"%PDF-1.4\n",
        "plot.png": b"\x89PNG\r\n\x1a\n",
    }
    records = {}
    for name, payload in images.items():
        path = root / "figures" / name
        path.write_bytes(payload)
        records[name] = {"sha256": sha256(path), "bytes": len(payload)}
    for stage in assembly.STAGES:
        write_json(
            root / "manifests" / f"{stage}_figures.json",
            {"figure_files": records if stage == "noveltree" else {}},
        )
    write_json(
        root / "config/report.json",
        {
            "schema_version": 1,
            "claims": {
                "count": {
                    "source": "audit.json",
                    "pointer": "/n",
                    "format": "integer",
                    "requires": {"/group": "OG1"},
                },
                "escaped": {"source": "audit.json", "pointer": "/text", "format": "text"},
            },
            "figures": [{"asset": "plot", "stage": "noveltree", "label": "Figure 1"}],
        },
    )
    return root


def test_report_numbers_anchors_and_context(assembled):
    ledger = assembly.collect(assembled)
    assert ledger["claims"]["count"]["display"] == "1,234"
    panel = (
        '<figure><img alt="plot" src="data:image/svg+xml;base64,abc">'
        "<figcaption>Caption</figcaption></figure>"
    )
    panel = assembly.annotate_figures(panel, ledger)
    text = assembly.expand("{{STAT:count}} {{STAT:escaped}} {{FIG:plot}}" + panel, ledger)
    assert "&lt;draft&gt;" in text
    assert assembly.audit_rendered(text, ledger) == {
        "claim_occurrences": 2,
        "distinct_claims": 2,
        "embedded_images": 1,
        "figures": 1,
    }
    for bad in ("{{STAT:unknown}}", "{{FIG:missing}}", "{{TYPO}}"):
        with pytest.raises(ValueError):
            assembly.expand(bad, ledger)
    for bad in (
        text + '<a href="#missing">x</a>',
        text + '<div id="figure-plot"></div>',
        text + '<img src="https://example.org/image.png">',
    ):
        with pytest.raises(ValueError):
            assembly.audit_rendered(bad, ledger)
    write_json(assembled / "stats/audit.json", {"n": 1234, "group": "OG2"})
    with pytest.raises(ValueError, match="context changed"):
        assembly.collect(assembled)


def test_main_figure_placement_is_optional_but_complete_when_requested(assembled):
    ledger = assembly.collect(assembled)
    ledger["figures"][0]["main"] = True
    figure = '<figure id="figure-plot"><figcaption>Caption</figcaption></figure>'
    downloads = '<p><a download="plot.svg" href="data:x">SVG</a> · </p>'
    panel = '<section id="audit">' + figure + downloads + "</section>"
    assert assembly.place_figures(panel, ledger) == panel
    moved = assembly.place_figures("{{MAIN_FIGURE:plot}}" + panel, ledger)
    assert moved == figure + downloads + '<section id="audit"></section>'
    for tokens in ("{{MAIN_FIGURE:unknown}}", "{{MAIN_FIGURE:plot}}" * 2):
        with pytest.raises(ValueError, match="exactly once"):
            assembly.place_figures(tokens + panel, ledger)
    ledger["figures"].append({"asset": "second", "main": True})
    with pytest.raises(ValueError, match="exactly once"):
        assembly.place_figures("{{MAIN_FIGURE:plot}}" + panel, ledger)


def test_supplementary_figures_move_with_downloads(assembled):
    ledger = assembly.collect(assembled)
    plot = '<figure id="figure-plot"><figcaption>Caption</figcaption></figure>'
    downloads = '<p><a download="plot.svg" href="data:x">SVG</a> · </p>'
    supplement = '<section id="supplement">{{SUPPLEMENT_FIGURE:plot}}</section>'
    audit = '<details id="audit">' + plot + downloads + "</details>"
    assert assembly.place_figures(supplement + audit, ledger) == (
        '<section id="supplement">' + plot + downloads + '</section><details id="audit"></details>'
    )
    with pytest.raises(ValueError, match="exactly once"):
        assembly.place_figures(supplement * 2 + audit, ledger)


@pytest.mark.parametrize("value", [True, None, 1.5, float("inf"), "1234"])
def test_invalid_integer_claim_fails(assembled, value):
    path = assembled / "stats/audit.json"
    data = json.loads(path.read_text())
    data["n"] = value
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        assembly.collect(assembled)


def test_stale_or_unregistered_figure_fails(assembled):
    path = assembled / "figures/plot.svg"
    path.write_bytes(path.read_bytes() + b"\n")
    with pytest.raises(ValueError, match="checksum"):
        assembly.collect(assembled)


def test_incomplete_catalogue_fails(assembled):
    write_json(assembled / "manifests/case_figures.json", {"figure_files": {"extra.svg": {}}})
    with pytest.raises(ValueError, match="every generated figure"):
        assembly.collect(assembled)


def test_omitted_assets_are_accounted_for_but_excluded_from_report_and_bundle(assembled):
    path = assembled / "manifests/case_figures.json"
    files = {f"audit-only.{suffix}": {} for suffix in assembly.FIGURE_SUFFIXES}
    write_json(path, {"figure_files": files})
    path = assembled / "config/report.json"
    config = json.loads(path.read_text())
    config["omitted_figures"] = ["audit-only"]
    write_json(path, config)

    plot = (
        '<figure><img alt="plot" src="data:image/svg+xml;base64,abc">'
        "<figcaption>Retained</figcaption></figure>"
    )
    omitted = (
        '<figure><img alt="audit-only" src="data:image/svg+xml;base64,abc">'
        "<figcaption>Omitted</figcaption></figure>"
        '<p><a download="audit-only.svg" href="data:x">SVG</a> · </p>'
    )
    table = '<p><a download="audit.csv" href="data:x">Audit data</a></p>'
    ledger = assembly.collect(assembled)
    panel = assembly.annotate_figures(plot + omitted + table, ledger)
    assert "audit-only" not in panel
    assert table in panel
    assert "figure-plot" in panel
    with pytest.raises(ValueError, match="omitted asset"):
        assembly.annotate_figures(plot + omitted * 2, ledger)

    result = figure_bundle.export_figures(assembled)
    assert result["image_files"] == 3
    with zipfile.ZipFile(result["path"]) as archive:
        assert not any("audit-only" in name for name in archive.namelist())

    config["omitted_figures"].append("plot")
    write_json(path, config)
    with pytest.raises(ValueError, match="Duplicate figure"):
        assembly.collect(assembled)


def test_figure_bundle_is_deterministic_and_excludes_private_material(assembled):
    (assembled / "private").mkdir()
    (assembled / "private/index.html").write_text("PRIVATE_MANUSCRIPT_SENTINEL")
    (assembled / "figures/unregistered.html").write_text("PRIVATE_MANUSCRIPT_SENTINEL")
    first = figure_bundle.export_figures(assembled)
    second = figure_bundle.export_figures(assembled)
    assert first == second
    with zipfile.ZipFile(first["path"]) as archive:
        assert set(archive.namelist()) == {
            "figures/plot.svg",
            "figures/plot.png",
            "figures/plot.pdf",
            "manifest.json",
        }
        assert all(
            b"PRIVATE_MANUSCRIPT_SENTINEL" not in archive.read(n) for n in archive.namelist()
        )
        assert len(json.loads(archive.read("manifest.json"))["files"]) == 3


@pytest.mark.parametrize(
    "name,payload",
    [
        ("bad.png", b"<html>private</html>"),
        ("bad.pdf", b"<html>private</html>"),
        ("bad.svg", b"<html>private</html>"),
        ("bad.svg", b"<svg><foreignObject>private</foreignObject></svg>"),
        ("bad.svg", b'<svg><image href="../private/index.html"/></svg>'),
    ],
)
def test_bundle_rejects_nonfigure_content(name, payload):
    with pytest.raises(ValueError):
        figure_bundle.validate_image(name, payload)


def test_symlink_is_not_an_approved_figure(assembled):
    path = assembled / "figures/plot.svg"
    actual = assembled / "elsewhere.svg"
    path.rename(actual)
    path.symlink_to(actual)
    with pytest.raises(ValueError, match="regular local file"):
        assembly.collect(assembled)


def test_private_takeaway_precedes_caption_and_binds_statistics(assembled):
    ledger = assembly.collect(assembled)
    caption = assembly.annotate_figures(
        '<figure><img alt="plot" src="data:image/svg+xml;base64,abc">'
        "<figcaption>Technical detail.</figcaption></figure>",
        ledger,
    )
    definition = (
        '<template data-figure-takehome="plot">Private takeaway: {{STAT:count}} & units.</template>'
    )
    rendered, n = assembly.figure_takehomes(definition + caption, ledger)
    rendered = assembly.expand(rendered, ledger)
    assert n == 1 and "<template" not in rendered
    assert '<strong class="figure-takehome">Private takeaway:' in rendered
    assert rendered.index("Private takeaway") < rendered.index("Technical detail")
    assert "1,234" in rendered and "&amp; units" in rendered
    assert "Private takeaway" not in (assembled / "stats/report.json").read_text()
    for bad in (
        definition + definition,
        definition.replace('"plot"', '"unknown"'),
        '<template data-figure-takehome="plot"> </template>',
    ):
        with pytest.raises(ValueError):
            assembly.figure_takehomes(bad + caption, ledger)
    assert assembly.figure_takehomes(caption, ledger) == (caption, 0)


def test_private_caption_paragraphs_keep_generated_disclosures(assembled):
    ledger = assembly.collect(assembled)
    figure = assembly.annotate_figures(
        '<figure><img alt="plot" src="data:image/svg+xml;base64,abc">'
        "<figcaption>Generated caption. <details><summary>Supporting data</summary>"
        "<p>Data for the figure.</p></details></figcaption></figure>",
        ledger,
    )
    definition = (
        '<template data-figure-takehome="plot">Private takeaway.\n'
        "<p>Shared methods.</p>\n"
        "<p>(A) Count of {{STAT:count}}.</p>\n"
        "<p>(B) Comparison.</p></template>"
    )
    rendered, count = assembly.figure_takehomes(definition + figure, ledger)
    rendered = assembly.expand(rendered, ledger)
    assert count == 1
    assert "Generated caption." not in rendered
    assert "<p>(A) Count of <span" in rendered
    assert "1,234</span>.</p>" in rendered
    assert "<p>(B) Comparison.</p></div><details>" in rendered
    assert "<summary>Supporting data</summary><p>Data for the figure.</p>" in rendered


def test_publication_figures_provide_copyable_panels_and_linked_references(assembled):
    ledger = assembly.collect(assembled)
    figure = (
        '<figure id="figure-plot" aria-label="Figure 1">'
        '<img alt="plot" src="data:image/svg+xml;base64,abc">'
        "<figcaption><strong>Figure 1.</strong> "
        '<strong class="figure-takehome">Takeaway.</strong> '
        '<div class="figure-caption-body"><p>Common context for both panels.</p>'
        "<p>(A) Count of {{STAT:count}}.</p>\n"
        "<p>(B) Results for <i>Aspergillus</i>.</p></div>"
        "<details><summary>Supporting data</summary></details></figcaption></figure>"
    )
    figure = assembly.expand(figure, ledger)
    assert assembly.publication_figures(figure, ledger) == figure
    definitions = (
        '<template id="publication-figures">'
        '{"plot": {"id": "COVERAGE", "alt": "A & B"}}'
        "</template>"
    )
    rendered = assembly.publication_figures(definitions + "<p>:ref{#COVERAGE}</p>" + figure, ledger)
    assert "<template" not in rendered
    assert 'href="#figure-plot">:ref{#COVERAGE}</a>' in rendered
    assert 'aria-label="COVERAGE"' in rendered
    assert 'alt="A &amp; B"' in rendered
    assert "<summary>Supporting data</summary>" in rendered
    media_start = '<figcaption><pre class="publication-media">'
    assert html.unescape(rendered.split(media_start)[1].split("</pre>")[0]).splitlines() == [
        ":::media",
        ":type: image",
        ":id: COVERAGE",
        ":width:",
        ":align:",
        ":alt: A & B",
        ":src:",
        "Takeaway.",
        "Common context for both panels.",
        "(A) Count of 1,234.",
        "(B) Results for *Aspergillus*.",
        ":::",
    ]
    assembly.audit_rendered(rendered, ledger)
    with pytest.raises(ValueError, match="Unknown publication figure reference"):
        assembly.publication_figures(definitions + ":ref{#MISSING}" + figure, ledger)


def test_supplementary_table_moves_from_audit_to_its_template_position():
    ledger = {"claims": {}, "figures": []}
    table = '<section id="table-species-identities"><h3>Table S1</h3><table></table></section>'
    audit = f'<details id="audit">{table}<p>Other audit records</p></details>'
    token = "{{SUPPLEMENT_TABLE:table-species-identities}}"
    supplement = '<section id="supplement"><h2>Supplementary tables</h2>'
    later_table = '<section id="table-score-sensitivity"><h3>Table S2</h3></section>'
    rendered = assembly.expand(supplement + token + later_table + "</section>" + audit, ledger)
    assert rendered == (
        supplement + table + later_table + "</section>"
        '<details id="audit"><p>Other audit records</p></details>'
    )
    assert assembly.expand(audit, ledger) == audit
    with pytest.raises(ValueError, match="Expected one rendered table"):
        assembly.expand(token + token + audit, ledger)
    with pytest.raises(ValueError, match="Expected one rendered table"):
        assembly.expand(token + later_table, ledger)
