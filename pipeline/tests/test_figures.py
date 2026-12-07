"""Tests for the local figure gallery generator.

Covers `generate_gallery`, which produces an HTML page with the expected
structure:
  - aggregate <figure> tags at the top
  - an embedded JSON data block for per-OG navigation
  - relative image paths (local-only; no S3, no presigned URLs)
"""

from __future__ import annotations
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # headless backend for tests

import pytest
import yaml
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import figures as fig_lib

# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------


@pytest.fixture
def cfg_local(tmp_path):
    """A config pointed at local tmp dirs. Figures are local-only, so no S3
    bucket / moto is needed."""
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    cfg_path = tmp_path / "pipeline.yaml"
    cfg_path.write_text(yaml.safe_dump(base))
    return load_config(cfg_path)


# ---------------------------------------------------------------------------
# generate_gallery
# ---------------------------------------------------------------------------


@pytest.fixture
def empty_triage(monkeypatch):
    """Layout-only gallery tests must not resolve a live S3 run."""
    monkeypatch.setattr(fig_lib.paths, "fetch_triage_table", lambda *a, **k: None)


@pytest.mark.usefixtures("empty_triage")
def test_generate_gallery_produces_well_formed_html(tmp_path, cfg_local):
    """Local figure paths become relative <img src> paths; the JSON data block
    carries the per-OG figure lists."""
    fig_dir = tmp_path / "data" / "figures"
    (fig_dir / "per_og" / "OG0000001").mkdir(parents=True)
    (fig_dir / "per_og" / "OG0000002").mkdir(parents=True)
    agg = fig_dir / "aggregate" / "01_pipeline_status.png"
    agg.parent.mkdir(parents=True)
    figs = {
        agg: None,
        fig_dir / "per_og" / "OG0000001" / "OG0000001_pca.png": None,
        fig_dir / "per_og" / "OG0000001" / "OG0000001_arch.png": None,
        fig_dir / "per_og" / "OG0000002" / "OG0000002_pca.png": None,
    }
    for f in figs:
        f.write_bytes(b"")

    out = fig_dir / "index.html"
    fig_lib.generate_gallery(
        cfg=cfg_local,
        aggregate_uris=[str(agg)],
        per_og_uris={
            "OG0000001": [
                str(fig_dir / "per_og" / "OG0000001" / "OG0000001_pca.png"),
                str(fig_dir / "per_og" / "OG0000001" / "OG0000001_arch.png"),
            ],
            "OG0000002": [str(fig_dir / "per_og" / "OG0000002" / "OG0000002_pca.png")],
        },
        output_path=out,
        effective_mode="domain_only",
    )
    assert out.exists()
    html = out.read_text()
    # Title + run metadata
    assert "Aspergillus bio-utility" in html
    assert "mode=domain_only" in html
    # Aggregate figure rendered server-side with a relative path (no signing).
    assert 'src="aggregate/01_pipeline_status.png"' in html
    assert "Signature=" not in html
    # JS dependencies + JSON data block embedded
    assert 'id="gallery-data"' in html
    assert "datatables.net" in html.lower()
    # Per-OG figures rendered client-side via JS — assert they're in the JSON
    # blob the JS will read on page load.
    import json
    import re

    m = re.search(
        r'<script id="gallery-data" type="application/json">(.*?)</script>', html, re.DOTALL
    )
    assert m, "embedded JSON data block missing"
    data = json.loads(m.group(1).replace("<\\/", "</"))
    assert set(data["per_og_figures"]) == {"OG0000001", "OG0000002"}
    assert len(data["per_og_figures"]["OG0000001"]) == 2
    assert len(data["aggregate_figures"]) == 1
    per_og_url = data["per_og_figures"]["OG0000001"][0]["url"]
    assert "per_og/OG0000001/OG0000001_pca.png" in per_og_url
    # Browser-side lazy loading still on.
    assert 'loading="lazy"' in html


def test_gallery_keeps_precision_for_sorting_equal_display_values(tmp_path, cfg_local, monkeypatch):
    """Execute the generated table setup/renderers, without network or a browser."""
    import json
    import shutil
    import subprocess

    import pandas as pd

    node = shutil.which("node")
    if node is None:
        pytest.skip("Node is needed to execute the gallery's JavaScript regression")
    csv = tmp_path / "triage.csv"
    pd.DataFrame(
        {
            "orthogroup": ["OG1"] * 3,
            "domain": ["domain1"] * 3,
            "accession": ["low", "high", "missing"],
            "max_effect_pct": [0.9998, 0.9999, None],
            "max_z_rescaled": [12.341, 12.344, None],
        }
    ).to_csv(csv, index=False)
    rows = fig_lib._load_triage_rows(csv)
    monkeypatch.setattr(fig_lib, "_assemble_triage_rows", lambda *a, **k: (rows, {}))
    out = tmp_path / "gallery.html"
    fig_lib.generate_gallery(cfg=cfg_local, aggregate_uris=[], per_og_uris={}, output_path=out)
    html = out.read_text()
    # Parse the whole generated script too, including detail-panel renderers.
    script = tmp_path / "gallery.js"
    script.write_text(html.split("<script>")[-1].split("</script>")[0])
    subprocess.run([node, "--check", str(script)], capture_output=True, text=True, check=True)
    layout = html[html.index("const COL =") : html.index("// Physchem driver features")]
    formatting = html[html.index("function fmtZ(") : html.index("// ---------- DataTable init")]
    comparison = html[
        html.index("function scoreComparison(") : html.index("function findTriageRow(")
    ]
    setup = html[html.index("let dt = null;") : html.index("    // Candidate filter chips")]
    # jQuery/DOM stubs capture the actual generated DataTables options. The
    # unrelated sparkline and click handlers do not participate in sorting.
    harness = """
let captured;
const document = {getElementById: () => null};
const $ = () => ({ready: fn => fn(), on() {return this;},
    DataTable(options) {captured = options; return {};}});
const sparkline = () => '';
const driverSparkline = () => '';
"""
    assertion = """
const results = [COL.EFFECT_PCT, COL.MAX_Z_RESCALED].map(col => {
    const renderer = captured.columnDefs.find(d => d.render && d.targets.includes(col)).render;
    const values = captured.data.map(row => renderer(row[col], 'sort'));
    const displayed = captured.data.map(row => renderer(row[col], 'display'));
    const order = captured.data.slice().sort((a, b) =>
        (renderer(b[col], 'sort') ?? -Infinity) - (renderer(a[col], 'sort') ?? -Infinity)
    ).map(row => row[COL.ACCESSION]);
    return {values, displayed, order};
});
const sample = {structural_z: 8.25, structural_z_rescaled: 2.5, structural_effect: 0.04,
    is_structural_outlier: true, is_structural_outlier_rescaled: false,
    patristic_z: 2, patristic_z_rescaled: 3.5,
    is_patristic_outlier: false, is_patristic_outlier_rescaled: true,
    physchem_z: 0, physchem_z_rescaled: 0, physchem_effect: 0};
console.log(JSON.stringify({results, comparisons: ['z', 'z_rescaled'].map(score_basis =>
    scoreComparison({...sample, score_basis})),
    missing: scoreComparison({structural_z: null, is_structural_outlier: true,
        is_structural_outlier_rescaled: true})}));
"""
    program = (
        harness
        + "const DATA = "
        + json.dumps({"triage": rows})
        + ";\n"
        + layout
        + formatting
        + comparison
        + setup
        + "});\n"
        + assertion
    )
    result = subprocess.run([node, "-e", program], capture_output=True, text=True, check=True)
    output = json.loads(result.stdout)
    effect, rescaled = output["results"]
    assert effect["values"] == [0.9998, 0.9999, None]
    assert rescaled["values"] == [12.341, 12.344, None]
    for column in (effect, rescaled):
        assert column["displayed"][0] == column["displayed"][1]
        assert column["displayed"][2] == "—"
        assert column["order"] == ["high", "low", "missing"]
    import re

    for basis, panel in zip(("Original", "Rescaled"), output["comparisons"], strict=True):
        assert f"{basis} z (active)</th>" in panel
        assert panel.count("(active)") == 1
        # The two scores keep their own values even when the active scale changes.
        body = panel.split("<tbody>")[1].split("</tbody>")[0]
        values = re.findall(r"<td[^>]*>(.*?)</td>", body)
        assert values == ["2.00", "3.50", "—", "0.00", "0.00", "0.0e+0", "8.25", "2.50", "0.040"]
        flagged = re.findall(r'<td class="[^"]*score-flagged[^"]*"[^>]*>(.*?)</td>', body)
        assert flagged == ["3.50", "8.25"]
    assert "score-flagged" not in output["missing"]
    assert "html.push(scoreComparison(r))" in html


def test_mirror_figure_to_s3_round_trips(tmp_path, moto_endpoint):
    """An already-rendered local PNG is copied byte-for-byte to its S3 URI, and
    the local file is left in place (mirror, not move)."""
    import boto3
    from aspergillus_bioutility import io as bio_io

    local = tmp_path / "fig.png"
    payload = b"\x89PNG\r\n\x1a\n" + b"fake-png-bytes"
    local.write_bytes(payload)

    boto3.client("s3", endpoint_url=moto_endpoint).create_bucket(Bucket="figbucket")
    uri = "s3://figbucket/figures/aggregate/01.png"
    fig_lib.mirror_figure_to_s3(local, uri)

    with bio_io.open_for_read(uri, mode="rb") as fh:
        assert fh.read() == payload
    assert local.read_bytes() == payload  # source untouched


def test_phys_attr_share_normalises_positive_mass():
    """Only positive (toward-outlier) attribution counts, normalised to shares."""
    share = fig_lib.phys_attr_share({"a": 3.0, "b": 1.0, "c": -2.0, "d": 0.0})
    assert share == {"a": 0.75, "b": 0.25}  # c/d dropped (non-positive)
    assert fig_lib.phys_attr_share({"a": -1.0, "b": -2.0}) == {}  # no positive mass
    assert fig_lib.phys_attr_share({}) == {}


def test_reconcile_run_id_prefers_gallery_meta(tmp_path):
    """A standalone figures render must follow the run_id recorded by the last
    render (i.e. the data on disk), not load_config()'s sticky pipeline.lock
    run_id — otherwise it reads a different run's S3 driver tables and the
    physchem-driver squares come up empty. No moto needed (no S3 access)."""
    import json

    from aspergillus_bioutility import paths

    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    cfg_path = tmp_path / "pipeline.yaml"
    cfg_path.write_text(yaml.safe_dump(base))
    cfg = load_config(cfg_path)

    # No meta sidecar yet -> silent no-op.
    same, note = fig_lib.reconcile_run_id_with_gallery_meta(cfg)
    assert same.run_id == cfg.run_id and note is None

    # Meta recording a DIFFERENT run_id -> reconcile cfg to it, prefix re-resolved.
    meta_path = paths.figure_gallery_local(cfg=cfg).parent / "outlier_summary.meta.json"
    meta_path.parent.mkdir(parents=True, exist_ok=True)
    other = "otherrun123"
    assert other not in cfg.run_id
    meta_path.write_text(json.dumps({"run_id": other}))
    got, note = fig_lib.reconcile_run_id_with_gallery_meta(cfg)
    assert got.run_id == other
    assert other in got.s3_prefix
    assert note and other in note

    # Meta matching the config run_id -> no-op, no warning noise.
    meta_path.write_text(json.dumps({"run_id": cfg.run_id}))
    same2, note2 = fig_lib.reconcile_run_id_with_gallery_meta(cfg)
    assert same2.run_id == cfg.run_id and note2 is None


def test_write_outlier_summary_csv_carries_both_driver_signals(tmp_path, cfg_local):
    """The MCP-facing CSV must carry BOTH the univariate z (`{f}_z`/`{f}_dir`) and
    the iForest attribution (`{f}_attr` raw + `{f}_attr_share` 0..1) per feature."""
    import csv as _csv
    import json
    from dataclasses import replace
    from hashlib import sha256

    rows = [
        {
            "og": "OG0001778",
            "domain": "domain1",
            "accession": "P12345",
            "gene": "g",
            "protein_name": "pn",
            "organism": "org",
            "domain_start": 10,
            "domain_end": 80,
            "patristic_z": 1.0,
            "physchem_z": 4.2,
            "structural_z": 0.5,
            "patristic_q": 0.5,
            "physchem_q": 0.001,
            "structural_q": 0.5,
            "is_patristic_outlier": False,
            "is_physchem_outlier": True,
            "is_structural_outlier": False,
            "is_patristic_outlier_fdr": False,
            "is_physchem_outlier_fdr": True,
            "is_structural_outlier_fdr": False,
            "n_mod": 1,
            "n_mod_fdr": 1,
            "max_z": 4.2,
            "min_q": 0.001,
            "phys_drivers": {"charge_at_pH_7": 4.1, "aromaticity": 0.4},
            "phys_drivers_attr": {"charge_at_pH_7": 0.9, "aromaticity": 0.1},
        }
    ]
    out = tmp_path / "outlier_summary.csv"
    cfg = replace(cfg_local, s3_bucket="external-results", s3_prefix="project/my-run")
    fig_lib.write_outlier_summary_csv(rows, {}, out, cfg=cfg, effective_mode="domain_only")
    meta = json.loads(out.with_suffix(".meta.json").read_text())
    assert meta["run_root"] == "s3://external-results/project/my-run"
    assert meta["csv_sha256"] == sha256(out.read_bytes()).hexdigest()
    r = next(_csv.DictReader(out.open()))
    for col in (
        "charge_at_pH_7_z",
        "charge_at_pH_7_dir",
        "charge_at_pH_7_attr",
        "charge_at_pH_7_attr_share",
    ):
        assert col in r, col
    assert float(r["charge_at_pH_7_attr"]) == 0.9
    # share = 0.9 / (0.9 + 0.1) = 0.9
    assert float(r["charge_at_pH_7_attr_share"]) == pytest.approx(0.9)
    assert float(r["aromaticity_attr_share"]) == pytest.approx(0.1)


@pytest.mark.usefixtures("empty_triage")
def test_gallery_embeds_split_driver_viz(tmp_path, cfg_local):
    """The gallery ships the diagonally-split driver cell (JS + CSS) and a legend
    that explains BOTH signals — the marginal z and the iForest attribution."""
    out = tmp_path / "data" / "figures" / "index.html"
    fig_lib.generate_gallery(
        cfg=cfg_local,
        aggregate_uris=[],
        per_og_uris={},
        output_path=out,
        effective_mode="domain_only",
    )
    html = out.read_text()
    assert ".drv-cell" in html  # split-cell CSS
    assert "tri-tr" in html and "tri-bl" in html  # both triangles
    assert "attrTriFill" in html and "attrShares" in html  # attribution JS
    assert "phys_drivers_attr" in html  # reads the attribution vector
    assert "IsolationForest attribution" in html  # legend explains the 2nd signal
    assert "greyscale" in html  # attribution triangle shown as greyscale magnitude
    # Driver constants come from asp-core via a JSON block, not JS literals.
    assert 'id="gallery-constants"' in html
    assert "CONST.features" in html and "CONST.zThreshold" in html
    assert "const PHYS_DRIVER_Z_THRESHOLD = 2.0;" not in html  # no transcribed literal


@pytest.mark.usefixtures("empty_triage")
def test_gallery_embeds_cross_domain_context(tmp_path, cfg_local):
    """The detail panel ships the cross-domain (sibling) context block + legend."""
    out = tmp_path / "data" / "figures" / "index.html"
    fig_lib.generate_gallery(
        cfg=cfg_local,
        aggregate_uris=[],
        per_og_uris={},
        output_path=out,
        effective_mode="domain_only",
    )
    html = out.read_text()
    assert "cross-domain context" in html
    assert "protein_domain_signature" in html
    assert "sibling_flagged" in html
    assert "patristic, physicochemical, structural" in html  # glyph legend


@pytest.mark.usefixtures("empty_triage")
def test_generate_gallery_handles_no_figures(tmp_path, cfg_local):
    """An empty pipeline run shouldn't make the gallery generator crash."""
    out = tmp_path / "data" / "figures" / "index.html"
    fig_lib.generate_gallery(
        cfg=cfg_local,
        aggregate_uris=[],
        per_og_uris={},
        output_path=out,
    )
    html = out.read_text()
    # No aggregate figures + no per-OG figures still produces a valid page
    # with the empty JSON blob. The triage section is removed by JS at runtime
    # if the triage table is empty.
    assert "Per-OG figures (0 orthogroup" in html
    import json
    import re

    m = re.search(
        r'<script id="gallery-data" type="application/json">(.*?)</script>', html, re.DOTALL
    )
    data = json.loads(m.group(1).replace("<\\/", "</"))
    assert data["aggregate_figures"] == []
    assert data["per_og_figures"] == {}


@pytest.mark.parametrize("structural_copy", ["domain1_copy1", "domain1_copy2"])
@pytest.mark.parametrize("sort_by", ["z", "z_rescaled"])
def test_score_winner_drivers_and_spans_survive_export(
    tmp_path, cfg_local, monkeypatch, structural_copy, sort_by
):
    """Different source copies must not become one fictional biochemical domain."""
    from io import StringIO

    import pandas as pd
    from aspergillus_bioutility.lib import triage

    source = pd.DataFrame(
        {
            "orthogroup": ["OG1", "OG1"],
            "domain": ["domain1", "domain1"],
            "parent_protein": ["P12345", "P12345"],
            "protein_id": ["P12345|domain1_copy1|cath|10-19", "P12345|domain1_copy2|cath|100-109"],
            "physchem_peripherality_z": [8.0, -1.0],
            "iso_score": [0.9, 0.1],
        }
    )
    monkeypatch.setattr(triage, "_read_csv_uri", lambda _: source)
    loaded = triage._load_modality_per_domain(
        cfg_local,
        modality="physchem",
        candidate_ogs=["OG1"],
        path_resolver=lambda *a, **kw: "source",
        z_col="physchem_peripherality_z",
        flag_col="is_physchem_outlier",
        accession_col="parent_protein",
    )
    structural = pd.DataFrame(
        {
            "orthogroup": ["OG1"],
            "domain": [structural_copy],
            "accession": ["P12345"],
            "structural_z": [4.0],
            "structural_z_rescaled": [3.5],
            "structural_raw": [0.7],
        }
    )
    cross = triage.cross_modality(loaded, pd.DataFrame(), structural, sort_by=sort_by)
    csv = tmp_path / "cross.csv"
    cross.to_csv(csv, index=False)
    drivers = (
        "protein_id\tcharge_at_pH_7_z\n"
        + source.protein_id[0]
        + "\t7\n"
        + source.protein_id[1]
        + "\t-3\n"
    )
    manifest = (
        "accession\tdomain_label\tstart\tend\n"
        "P12345\tdomain1_copy1\t10\t19\nP12345\tdomain1_copy2\t100\t109\n"
    )
    monkeypatch.setattr(
        fig_lib.bio_io,
        "open_for_read",
        lambda uri, **kw: StringIO(manifest if "manifests" in str(uri) else drivers),
    )
    rows, _ = fig_lib._assemble_triage_rows(
        cfg_local, triage_csv_path=csv, human_orthologs_tsv=tmp_path / "missing.tsv"
    )
    row = rows[0]
    assert row["physchem_z"] == 8
    assert row["physchem_source_protein_id"] == source.protein_id[0]
    assert row["physchem_source_domain"] == "domain1_copy1"
    assert row["phys_drivers"]["charge_at_pH_7"] == 7
    assert (row["physchem_domain_start"], row["physchem_domain_end"]) == (10, 19)
    expected = (10, 19) if structural_copy == "domain1_copy1" else (None, None)
    assert (row["domain_start"], row["domain_end"]) == expected
    exported = tmp_path / "summary.csv"
    fig_lib.write_outlier_summary_csv(rows, {}, exported, cfg=cfg_local)
    saved = pd.read_csv(exported).iloc[0]
    assert saved.physchem_source_protein_id == source.protein_id[0]
    assert saved.charge_at_pH_7_z == 7
    assert saved.physchem_domain_start == 10


def test_legacy_copy_enrichment_requires_unambiguous_source(cfg_local, monkeypatch):
    from io import StringIO

    rows = [
        {
            "og": "OG1",
            "domain": "domain1",
            "accession": "P12345",
            "physchem_z": 8.0,
            "patristic_z": 1.0,
            "patristic_source_domain": "domain1",
        }
    ]
    drivers = (
        "protein_id\tcharge_at_pH_7_z\nP12345|domain1|cath|10-19\t7\n"
        "P12345|domain1_copy2|cath|100-109\t-3\n"
    )
    manifest = (
        "accession\tdomain_label\tstart\tend\nP12345\tdomain1\t10\t19\n"
        "P12345\tdomain1_copy2\t100\t109\n"
    )
    monkeypatch.setattr(
        fig_lib.bio_io,
        "open_for_read",
        lambda uri, **kw: StringIO(manifest if "manifests" in str(uri) else drivers),
    )
    assert fig_lib._load_phys_drivers(rows, cfg_local) == {}
    spans = fig_lib._load_domain_spans(rows, cfg_local)[("OG1", "domain1", "P12345")]
    assert spans["domain_start"] is None
    assert spans["physchem_domain_start"] is None
    assert spans["patristic_domain_start"] is None


@pytest.mark.parametrize("labeled", [True, False])
def test_tm_plots_use_copy_evidence_and_reject_ambiguous_legacy(cfg_local, monkeypatch, labeled):
    import pandas as pd
    from aspergillus_bioutility.lib.figures import plots

    families = pd.DataFrame({"domain": ["domain1", "domain1_copy2"]})

    def read(uri):
        if uri == plots.paths.structural_peripherality("OG1", cfg=cfg_local):
            return families
        for label, tm in (("domain1", 0.9), ("domain1_copy2", 0.2)):
            if uri == plots.paths.domain_tm_pairs("OG1", label, cfg=cfg_local):
                if not labeled and "copy" in label:
                    return None
                row = {"acc_a": "P1", "acc_b": "P2", "tm_avg": tm, "column_identity": 0.8}
                if labeled:
                    row["domain"] = label
                return pd.DataFrame([row])
        return None

    monkeypatch.setattr(plots, "_tmseq_outlier_accessions", lambda *a: (set(), set()))
    saved = []

    def save(og, name):
        y = plots.plt.gcf().axes[0].collections[0].get_offsets()[0, 1]
        saved.append((name, y))

    sty = {
        k: "#333333"
        for k in ("tm_kept", "tm_length", "outlier_z", "outlier_secondary", "outlier_both")
    }
    count = plots.tm_vs_seq_divergence(
        "OG1", cfg_local, sty, pd.DataFrame([{"orthogroup": "OG1", "n_clusters": 1}]), read, save
    )
    assert count == (2 if labeled else 0)
    assert saved == (
        [("domain1_tm_vs_seq.png", 0.9), ("domain1_copy2_tm_vs_seq.png", 0.2)] if labeled else []
    )


def test_rescaled_selection_survives_gallery_export_and_plot_lookup(
    tmp_path, cfg_local, monkeypatch
):
    import pandas as pd
    from asp_core.selection import is_probability_field
    from aspergillus_bioutility.steps import figure_og

    frame = pd.DataFrame(
        {
            "orthogroup": ["OG1"] * 2,
            "domain": ["domain1"] * 2,
            "accession": ["original", "rescaled"],
            "score_basis": ["z_rescaled"] * 2,
            "sort_by": ["z_rescaled"] * 2,
            "structural_z": [100, 1],
            "is_structural_outlier": [True, False],
            "structural_z_rescaled": [1, 5],
            "is_structural_outlier_rescaled": [False, True],
            "structural_q": [0, 1],
            "is_structural_outlier_fdr": [True, False],
            "structural_effect": [0.01, 0.1],
            "structural_effect_pct": [0.2, 0.9],
            "structural_degenerate_scale": [True, False],
        }
    )
    source = tmp_path / "cross.csv"
    frame.to_csv(source, index=False)
    rows = fig_lib._load_triage_rows(source)
    assert [r["accession"] for r in rows] == ["rescaled", "original"]
    assert rows[0]["signature"] == "structural_only"
    assert rows[1]["signature"] == "none"
    dest = tmp_path / "outlier_summary.csv"
    fig_lib.write_outlier_summary_csv(rows, {}, dest, cfg=cfg_local)
    exported = pd.read_csv(dest).set_index("accession")
    assert not any(is_probability_field(c) for c in exported.columns)
    assert exported.loc["original", "structural_z"] == 100
    assert exported.loc["original", "structural_effect"] == 0.01
    assert exported.loc["original", "structural_degenerate_scale"]
    assert exported.loc["rescaled", "selected_structural_z"] == 5
    monkeypatch.setattr(figure_og, "_read_driver_csv", lambda uri: frame)
    selected = figure_og._load_selection(cfg_local, "local")
    assert selected[("OG1", "domain1", "original", "structural")] == (1, False, "domain1")
    assert selected[("OG1", "domain1", "rescaled", "structural")] == (5, True, "domain1")
    assert selected[("OG1", "domain1", "rescaled", "physchem")] == (None, False, "domain1")


def test_companion_plots_follow_selected_copy_flags(cfg_local):
    from aspergillus_bioutility.lib.figures import plots

    selected = {
        ("OG1", "domain1", "A", "structural"): (5, True, "domain1_copy2"),
        ("OG1", "domain1", "A", "patristic"): (1, False, "domain1"),
        ("OG1", "domain1", "B", "structural"): (None, False, "domain1"),
    }

    def no_source_read(uri):
        raise AssertionError("selected flags must override upstream flags")

    assert plots._arch_outlier_proteins("OG1", cfg_local, no_source_read, selected) == {"A"}
    assert plots._arch_domain_outlier_flags("OG1", cfg_local, no_source_read, selected) == {
        ("A", "domain1_copy2"): (False, False, True)
    }
    assert plots._tmseq_outlier_accessions(
        "OG1", "domain1", cfg_local, no_source_read, selected
    ) == (set(), set())
    assert plots._tmseq_outlier_accessions(
        "OG1", "domain1_copy2", cfg_local, no_source_read, selected
    ) == ({"A"}, set())
