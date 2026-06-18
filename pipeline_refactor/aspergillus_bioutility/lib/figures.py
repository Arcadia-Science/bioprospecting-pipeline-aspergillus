"""S3-aware figure writers + browsable gallery generator.

`make figures` runs the figures notebook, which renders matplotlib figures for
every OG. By default these are streamed to S3 (no local PNG clutter) and a
single static HTML gallery is dropped locally; opening the gallery in a
browser loads each image via a 7-day presigned URL.

Three responsibilities live here so the notebook stays thin:

  * `upload_pyplot_figure(uri)` — render the current matplotlib figure to a
    BytesIO buffer and upload via `bio_io.open_for_write` (atomic on S3 via
    the `.partial` rename).
  * `presigned_url(s3_uri, ttl)` — sign one URL for the in-browser fetches.
  * `generate_gallery(...)` — build the static HTML index page. Pure function
    over the URI lists, easy to unit-test.

The notebook decides where to dispatch by reading `FIGURES_DEST`:

  * `FIGURES_DEST=s3` (default)   — upload to `paths.figure_*` and link
    presigned URLs in the gallery.
  * `FIGURES_DEST=local`          — write under `data/figures/` and link
    relative paths.

The gallery file path is `paths.figure_gallery_local(cfg)` in both modes —
so `open data/figures/index.html` is the entry point regardless.
"""

from __future__ import annotations
import functools
import html
import io
import json
import logging
from datetime import UTC, datetime, timedelta
from pathlib import Path

import boto3
import matplotlib.pyplot as plt
import pandas as pd

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config

logger = logging.getLogger(__name__)

#: Max S3-presigned-URL lifetime when signing with an IAM user / long-lived
#: credentials. STS-based creds cap shorter (12h) but that's also fine.
PRESIGNED_TTL_SECONDS = 7 * 24 * 60 * 60


def upload_pyplot_figure(uri: str, *, dpi: int = 110) -> None:
    """Render the current `plt.gcf()` to PNG and upload to `uri`.

    Atomic on S3 (writes to `<key>.partial` then renames; see
    `bio_io.open_for_write`). On a local URI, ensures parent dirs exist.
    """
    buf = io.BytesIO()
    plt.savefig(buf, format="png", dpi=dpi, bbox_inches="tight")
    buf.seek(0)
    with bio_io.open_for_write(uri, mode="wb") as fh:
        fh.write(buf.read())


@functools.lru_cache(maxsize=1)
def _s3_client():
    """Reuse a single boto3 S3 client across all presigned-URL signings — a
    gallery on a 16k-OG corpus signs ~2000+ URLs in a tight loop, so paying
    the client-construction + credential-resolution cost once is meaningful."""
    return boto3.client("s3")


def presigned_url(s3_uri: str, *, ttl: int = PRESIGNED_TTL_SECONDS) -> str:
    """Generate a GetObject presigned URL for an `s3://bucket/key` URI."""
    if not s3_uri.startswith("s3://"):
        raise ValueError(f"not an S3 URI: {s3_uri}")
    bucket, key = s3_uri[len("s3://") :].split("/", 1)
    return _s3_client().generate_presigned_url(
        "get_object",
        Params={"Bucket": bucket, "Key": key},
        ExpiresIn=ttl,
    )


def _gallery_img_src(uri: str, *, output_dir: Path) -> tuple[str, str]:
    """Return `(url, label)` for an `<img>` tag.

    Local URIs become a relative path from the gallery HTML's directory;
    S3 URIs are presigned.
    """
    if uri.startswith("s3://"):
        url = presigned_url(uri)
        label = uri.rsplit("/", 1)[-1]
    else:
        # Resolve to absolute first so relative-input URIs (e.g. cwd-relative
        # `data/figures/...`) round-trip cleanly through `relative_to` /
        # `as_uri`. `Path.relative_to` and `.as_uri` both require absolute input.
        p = Path(uri).resolve()
        try:
            url = p.relative_to(output_dir.resolve()).as_posix()
        except ValueError:
            # Different roots — fall back to absolute file:// URI.
            url = p.as_uri()
        label = p.stem
    return url, label


def _safe_float(v) -> float | None:
    """Convert pandas/numpy scalar to JSON-safe float (None for NaN)."""
    if v is None:
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    if pd.isna(f):
        return None
    return f


#: Default location of the human → Aspergillus ortholog TSV produced by the
#: AFDB ortholog-search step. The path is repo-root relative; pass an explicit
#: `human_orthologs_tsv` to `generate_gallery` to override.
_DEFAULT_HUMAN_ORTHOLOG_TSV = Path(
    "data/protein_structures/alphafold/afdb_check_output/"
    "human_ortholog_search/human_to_aspergillus_full.tsv"
)


def _load_human_orthologs(tsv_path: Path | None) -> dict[str, list[dict]]:
    """Read the human → Aspergillus ortholog TSV and return {og: [hits, ...]}.

    The TSV's `top_orthogroup` column carries an alignment-method suffix
    (e.g. `OG0001778_famsa` or `..._witch`); we strip everything from the
    first `_` to recover the canonical OG ID. Multiple human proteins can map
    to the same OG (paralog families) → each OG keeps a list sorted by
    `top_pident` descending. Missing fields fall back to empty strings / None.
    """
    if tsv_path is None or not tsv_path.exists():
        return {}
    try:
        df = pd.read_csv(tsv_path, sep="\t")
    except Exception as exc:  # noqa: BLE001
        logger.warning("human ortholog TSV unreadable at %s (%s); skipping",
                       tsv_path, type(exc).__name__, exc_info=True)
        return {}
    out: dict[str, list[dict]] = {}
    for _, r in df.iterrows():
        raw_og = r.get("top_orthogroup")
        if not isinstance(raw_og, str) or not raw_og.startswith("OG"):
            continue
        # Strip `_famsa`, `_witch`, ...
        og = raw_og.split("_", 1)[0]
        gene_field = str(r.get("Gene Names", "")) if pd.notna(r.get("Gene Names")) else ""
        # UniProt `Gene Names` is space-separated; the FIRST symbol is the
        # primary name. Keep the rest in `all_genes` for the detail panel.
        primary_gene = gene_field.split()[0] if gene_field else ""
        out.setdefault(og, []).append({
            "human_acc": str(r.get("human", "")) if pd.notna(r.get("human")) else "",
            "gene": primary_gene,
            "all_genes": gene_field,
            "protein_name": (str(r.get("Protein names", "")) if pd.notna(r.get("Protein names")) else ""),
            "pident": _safe_float(r.get("top_pident")),
            "qcov": _safe_float(r.get("top_qcov")),
            "tcov": _safe_float(r.get("top_tcov")),
            "confidence": (str(r.get("confidence", "")) if pd.notna(r.get("confidence")) else ""),
        })
    for hits in out.values():
        hits.sort(key=lambda h: -(h["pident"] or 0))
    return out


def _load_triage_rows(triage_csv_path: Path | None) -> list[dict]:
    """Read `cross_modality.csv` and return a list of JSON-ready dicts.

    Returns an empty list if the file is missing — the gallery still renders,
    just without the searchable candidate table.
    """
    if triage_csv_path is None or not triage_csv_path.exists():
        return []
    try:
        df = pd.read_csv(triage_csv_path)
    except Exception as exc:  # noqa: BLE001
        logger.warning("triage CSV unreadable at %s (%s); table will be empty",
                       triage_csv_path, type(exc).__name__, exc_info=True)
        return []
    rows: list[dict] = []
    for _, r in df.iterrows():
        rows.append({
            "og": str(r.get("orthogroup", "")) or "",
            "domain": str(r.get("domain", "")) or "",
            "accession": str(r.get("accession", "")) or "",
            "gene": (str(r.get("gene_primary", "")) or "") if pd.notna(r.get("gene_primary")) else "",
            "protein_name": (str(r.get("protein_name", "")) or "") if pd.notna(r.get("protein_name")) else "",
            "organism": (str(r.get("organism", "")) or "") if pd.notna(r.get("organism")) else "",
            "physchem_z": _safe_float(r.get("physchem_z")),
            "patristic_z": _safe_float(r.get("patristic_z")),
            "structural_z": _safe_float(r.get("structural_z")),
            "is_physchem_outlier": bool(r.get("is_physchem_outlier", False)),
            "is_patristic_outlier": bool(r.get("is_patristic_outlier", False)),
            "is_structural_outlier": bool(r.get("is_structural_outlier", False)),
            "n_mod": int(r.get("n_modalities_flagging", 0) or 0),
            "max_z": _safe_float(r.get("max_z")),
        })
    return rows


def _resolve_fig(uri: str, *, output_dir: Path) -> dict:
    """Turn an S3 or local URI into a `{url, label, og, domain, fig_kind}` dict."""
    url, label = _gallery_img_src(uri, output_dir=output_dir)
    fig_kind = ""
    og = ""
    domain = ""
    # Filename convention: `<OG>_<rest>.png`. Most per-OG figures follow this.
    stem = label
    if "_" in stem:
        og_candidate = stem.split("_", 1)[0]
        if og_candidate.startswith("OG"):
            og = og_candidate
            tail = stem.split("_", 1)[1]
            # `domain<N>_<rest>` → extract domain<N>; otherwise it's an OG-wide figure
            if tail.startswith("domain"):
                # e.g. "domain1_tree" or "domain2_tm_vs_seq"
                first_underscore = tail.find("_")
                if first_underscore > 0:
                    domain = tail[:first_underscore]
                    fig_kind = tail[first_underscore + 1:]
                else:
                    domain = tail
            else:
                fig_kind = tail
    return {
        "url": url,
        "label": label,
        "og": og,
        "domain": domain,
        "fig_kind": fig_kind,
    }


# Embedded HTML template. The `{...}` placeholders are interpolated via
# str.format AT THE END of generate_gallery, so JS/CSS curly braces are
# escaped as `{{ }}` throughout.
_GALLERY_TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{title}</title>
<link rel="stylesheet" href="https://cdn.datatables.net/1.13.7/css/jquery.dataTables.min.css">
<style>
:root {{
    --bg: #ffffff;
    --fg: #1a1a1a;
    --muted: #6b7280;
    --border: #e5e7eb;
    --accent: #2563eb;
    --accent-dark: #1e40af;
    --warn-bg: #fef3c7;
    --warn-border: #f59e0b;
    --hi-2: #fde68a;
    --hi-3: #fecaca;
    --row-hover: #f9fafb;
}}
* {{ box-sizing: border-box; }}
body {{
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", system-ui, sans-serif;
    color: var(--fg);
    background: var(--bg);
    margin: 0;
    padding: 0;
    line-height: 1.5;
    font-size: 14px;
}}
header {{
    position: sticky;
    top: 0;
    background: var(--bg);
    border-bottom: 1px solid var(--border);
    padding: 14px 24px;
    z-index: 20;
    box-shadow: 0 1px 3px rgba(0,0,0,0.04);
}}
header h1 {{ margin: 0 0 4px 0; font-size: 18px; font-weight: 600; }}
header .meta {{ color: var(--muted); font-size: 12px; }}
header .meta code {{ background: #f3f4f6; padding: 1px 5px; border-radius: 3px; font-size: 11px; }}
.filter-bar {{ margin-top: 10px; display: flex; gap: 6px; flex-wrap: wrap; align-items: center; }}
.filter-bar > strong {{ font-size: 12px; color: var(--muted); margin-right: 4px; }}
.chip {{
    border: 1px solid var(--border);
    background: #f9fafb;
    padding: 4px 12px;
    border-radius: 16px;
    font-size: 12px;
    cursor: pointer;
    user-select: none;
    transition: background 120ms, color 120ms;
    font-family: inherit;
}}
.chip:hover {{ background: #f3f4f6; }}
.chip.active {{ background: var(--accent); color: #fff; border-color: var(--accent); }}
.chip.active:hover {{ background: var(--accent-dark); }}
main {{ padding: 20px 24px 60px; max-width: 1600px; margin: 0 auto; }}
section {{ margin-bottom: 28px; }}
section h2 {{ font-size: 15px; font-weight: 600; margin: 0 0 10px 0; color: #374151; }}
section .hint {{ font-size: 12px; color: var(--muted); margin: -4px 0 12px 0; }}
.aggregate-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(320px, 1fr)); gap: 10px; }}
.aggregate-grid figure, .og-grid figure {{ margin: 0; cursor: pointer; }}
.aggregate-grid img, .og-grid img {{
    width: 100%; height: auto; display: block;
    border: 1px solid var(--border); border-radius: 4px;
    transition: border-color 120ms;
}}
.aggregate-grid figure:hover img, .og-grid figure:hover img {{ border-color: var(--accent); }}
.aggregate-grid figcaption, .og-grid figcaption {{
    color: var(--muted); font-size: 11px; padding: 4px 2px;
    word-break: break-word; font-family: ui-monospace, monospace;
}}
table.dataTable {{ width: 100% !important; font-size: 13px; border-collapse: collapse; }}
table.dataTable thead th {{ font-weight: 600; background: #f9fafb; }}
table.dataTable tbody tr {{ cursor: pointer; }}
table.dataTable tbody tr:hover td {{ background: var(--row-hover); }}
table.dataTable tbody td.num {{ text-align: right; font-variant-numeric: tabular-nums; font-family: ui-monospace, monospace; }}
table.dataTable tbody td.acc {{ font-family: ui-monospace, monospace; font-size: 12px; }}
a.og-link {{ color: var(--accent); text-decoration: none; font-family: ui-monospace, monospace; }}
a.og-link:hover {{ text-decoration: underline; }}
a.og-link::after {{ content: " ↓"; font-size: 10px; opacity: 0.5; }}
.outlier-row td {{ background: var(--hi-2) !important; }}
.three-mod-row td {{ background: var(--hi-3) !important; font-weight: 500; }}
.sparkline {{ display: inline-flex; gap: 2px; align-items: center; vertical-align: middle; }}
.spark-cell {{ width: 13px; height: 13px; border-radius: 2px; display: inline-block; }}
/* Significant-modality outlier: black outline. `outline` (not `border`) so the
 * cell's pixel size doesn't change — keeps the row vertical rhythm consistent
 * and makes "above threshold" visually obvious vs. "near-significant". */
.spark-cell.outlier {{ outline: 2px solid #000; outline-offset: 0; }}
.spark-cell.nan {{ background: #e5e7eb; }}
.note {{
    background: var(--warn-bg); border: 1px solid var(--warn-border);
    padding: 10px 14px; border-radius: 4px; margin: 0 0 16px 0; font-size: 13px;
}}
details.og-section {{
    border: 1px solid var(--border); border-radius: 4px;
    padding: 8px 12px; margin: 4px 0; background: #fff;
}}
details.og-section[open] {{ background: #fafafa; }}
details.og-section summary {{
    cursor: pointer; padding: 4px 0; font-weight: 500; user-select: none;
    font-family: ui-monospace, monospace; font-size: 13px;
}}
details.og-section summary::-webkit-details-marker {{ display: none; }}
details.og-section summary::before {{ content: "▸ "; color: var(--muted); }}
details.og-section[open] summary::before {{ content: "▾ "; }}
.og-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(380px, 1fr)); gap: 8px; margin-top: 10px; }}
.lightbox {{
    display: none; position: fixed; top: 0; left: 0;
    width: 100vw; height: 100vh; background: rgba(0,0,0,0.88);
    z-index: 100; padding: 24px; align-items: center; justify-content: center;
}}
.lightbox.open {{ display: flex; }}
.lightbox img {{ max-width: 100%; max-height: 100%; }}
.lightbox .close, .detail-panel .close {{
    position: absolute; cursor: pointer; user-select: none;
    color: #fff; font-size: 36px; line-height: 1; font-weight: 200;
    background: rgba(0,0,0,0.4); border-radius: 50%;
    width: 40px; height: 40px; display: flex; align-items: center; justify-content: center;
}}
.lightbox .close {{ top: 12px; right: 16px; }}
.detail-panel {{
    position: fixed; top: 80px; right: 16px;
    width: 460px; max-height: calc(100vh - 100px); overflow-y: auto;
    background: #fff; border: 1px solid var(--border); border-radius: 8px;
    box-shadow: 0 8px 30px rgba(0,0,0,0.18); padding: 16px;
    z-index: 50; display: none;
}}
.detail-panel.open {{ display: block; }}
.detail-panel .close {{
    position: relative; top: 0; right: 0; float: right;
    color: var(--muted); font-size: 20px; background: transparent;
    width: 24px; height: 24px;
}}
.detail-panel h3 {{ margin: 0 0 4px 0; font-size: 14px; font-weight: 600; font-family: ui-monospace, monospace; }}
.detail-panel .panel-meta {{ font-size: 11px; color: var(--muted); margin: 0 0 12px 0; font-family: ui-monospace, monospace; }}
.detail-panel .panel-meta strong {{ color: var(--fg); font-weight: 600; }}
.detail-panel .z-summary {{ display: flex; gap: 12px; margin: 8px 0 12px 0; padding: 8px 10px; background: #f9fafb; border-radius: 4px; font-size: 12px; }}
.detail-panel .z-summary .z-item {{ display: flex; align-items: center; gap: 6px; }}
.detail-panel .z-summary .spark-cell {{ width: 16px; height: 16px; }}
.detail-panel .caption {{ font-size: 11px; color: var(--muted); margin: 8px 0 2px 0; font-family: ui-monospace, monospace; }}
.detail-panel img {{ width: 100%; height: auto; border: 1px solid var(--border); border-radius: 4px; cursor: pointer; }}
.empty-state {{ text-align: center; color: var(--muted); padding: 40px; font-style: italic; }}
.dataTables_filter input {{ padding: 4px 8px; border: 1px solid var(--border); border-radius: 4px; font-size: 13px; min-width: 280px; }}
.dataTables_paginate .paginate_button {{ padding: 4px 8px !important; margin: 0 2px !important; }}
.dataTables_info, .dataTables_length {{ font-size: 12px; color: var(--muted); }}
</style>
</head>
<body>

<header>
    <h1>{title}</h1>
    <p class="meta">{meta}</p>
    <div class="filter-bar">
        <strong>Candidate filter:</strong>
        <button class="chip active" data-filter="all">All</button>
        <button class="chip" data-filter="3">3-of-3 flagged</button>
        <button class="chip" data-filter="2">2-of-3 flagged</button>
        <button class="chip" data-filter="1">1-of-3 flagged</button>
        <button class="chip" data-filter="0">0 flagged</button>
    </div>
</header>

<main>
{expiry_note}
{summary_section}
{triage_section}
{per_og_section}
</main>

<div id="detail-panel" class="detail-panel">
    <span class="close" onclick="closeDetail()">×</span>
    <div id="detail-content"></div>
</div>

<div id="lightbox" class="lightbox" onclick="if(event.target===this)closeLightbox()">
    <span class="close" onclick="closeLightbox()">×</span>
    <img id="lightbox-img">
</div>

<script id="gallery-data" type="application/json">{json_data}</script>

<script src="https://code.jquery.com/jquery-3.7.1.min.js"></script>
<script src="https://cdn.datatables.net/1.13.7/js/jquery.dataTables.min.js"></script>

<script>
const DATA = JSON.parse(document.getElementById('gallery-data').textContent);

// ---------- z-score sparkline (matches coolwarm: blue<0, red>0) ----------
const Z_VMAX = 5;  // visual scaling reference; >|5| saturates
function zColor(z) {{
    if (z === null || z === undefined || isNaN(z)) return null;
    const intensity = Math.min(1, Math.abs(z) / Z_VMAX);
    const alpha = 0.25 + 0.75 * intensity;
    if (z >= 0) return `rgba(214, 39, 40, ${{alpha}})`;  // red for positive (peripheral)
    return `rgba(31, 119, 180, ${{alpha}})`;             // blue for negative (central)
}}
function zCell(z, isOutlier) {{
    if (z === null || z === undefined || isNaN(z)) {{
        return '<span class="spark-cell nan" title="n/a"></span>';
    }}
    // `outlier` class adds a black outline to make above-threshold cells pop
    // visually (vs. cells that are near-significant but didn't quite clear T).
    const cls = isOutlier ? "spark-cell outlier" : "spark-cell";
    const tip = `z=${{z.toFixed(2)}}` + (isOutlier ? " (outlier)" : "");
    return `<span class="${{cls}}" style="background:${{zColor(z)}}" title="${{tip}}"></span>`;
}}
function sparkline(row) {{
    // Same modality order as the multi-modality tree: patristic (closest to
    // tree) → physchem (middle) → structural (closest to label). Keeping the
    // two views aligned means a row's sparkline reads left-to-right the same
    // way as a tip's dot triplet.
    return `<span class="sparkline">` +
        zCell(row.patristic_z, row.is_patristic_outlier) +
        zCell(row.physchem_z,  row.is_physchem_outlier) +
        zCell(row.structural_z, row.is_structural_outlier) +
        `</span>`;
}}
function fmtZ(z) {{
    if (z === null || z === undefined || isNaN(z)) return '—';
    return z.toFixed(2);
}}

// ---------- DataTable init ----------
let dt = null;
$(document).ready(function() {{
    if (DATA.triage.length === 0) {{
        $('#triage-section').remove();
    }} else {{
        // Per-OG human ortholog summary for the table cells. Detail panel
        // shows the full list; the table just shows the top-hit gene with a
        // "+N" badge when paralogs exist, and a truncated protein name.
        function humanCells(og) {{
            const hits = DATA.human_orthologs && DATA.human_orthologs[og];
            if (!hits || hits.length === 0) return ["", ""];
            const top = hits[0];
            const moreCount = hits.length - 1;
            const geneCell = (top.gene || "") + (moreCount > 0 ? ` +${{moreCount}}` : "");
            let prot = top.protein_name || "";
            if (prot.length > 60) prot = prot.slice(0, 57) + "...";
            return [geneCell, prot];
        }}
        const tableData = DATA.triage.map(r => {{
            const [hGene, hProt] = humanCells(r.og);
            return [
                r.og, r.domain, r.accession,
                r.gene, r.protein_name, r.organism,
                hGene, hProt,
                fmtZ(r.patristic_z), fmtZ(r.physchem_z), fmtZ(r.structural_z),
                r.n_mod, fmtZ(r.max_z), sparkline(r),
                // Hidden field for filtering — searchable index of the modalities flagged.
                (r.is_physchem_outlier ? 'physchem ' : '') +
                (r.is_patristic_outlier ? 'patristic ' : '') +
                (r.is_structural_outlier ? 'structural ' : '')
            ];
        }});
        dt = $('#triage-table').DataTable({{
            data: tableData,
            pageLength: 25,
            lengthMenu: [10, 25, 50, 100, 250],
            order: [[11, 'desc'], [12, 'desc']],
            columnDefs: [
                // Make the OG cell a link that scrolls to + opens that OG's
                // per-OG section. Raw string is preserved for sort/search;
                // only the rendered display is wrapped.
                {{ targets: [0], render: function(data, type) {{
                    if (type === 'display') {{
                        return `<a class="og-link" href="#og-${{data}}" onclick="return openOgSection(event, '${{data}}')">${{data}}</a>`;
                    }}
                    return data;
                }} }},
                {{ targets: [2], className: 'acc' }},
                // Searchable text columns: OG / domain / accession / gene /
                // protein name / organism / human gene / human protein /
                // hidden modality-flags index. Numeric + sparkline columns
                // are sortable but NOT searchable — otherwise typing e.g. "3"
                // matched every z-score row, drowning out name hits.
                {{ targets: [8, 9, 10, 11, 12], className: 'num', searchable: false }},
                {{ targets: [13], orderable: false, searchable: false }},
                {{ targets: [14], visible: false, searchable: true }},
            ],
            createdRow: function(row, data) {{
                const nMod = data[11];
                if (nMod === 3) $(row).addClass('three-mod-row');
                else if (nMod === 2) $(row).addClass('outlier-row');
            }},
            language: {{
                search: "Search:",
                searchPlaceholder: "OG, accession, gene, protein name, organism, human gene...",
            }},
        }});
        $('#triage-table tbody').on('click', 'tr', function() {{
            const data = dt.row(this).data();
            if (data) openDetail(data[0], data[1], data[2]);
        }});
    }}
    // Candidate filter chips
    $('.chip').on('click', function() {{
        $('.chip').removeClass('active');
        $(this).addClass('active');
        if (!dt) return;
        const f = $(this).data('filter');
        // Column 11 = n_mod (was 9 before human-ortholog columns were inserted).
        if (f === 'all') dt.column(11).search('').draw();
        else dt.column(11).search('^' + f + '$', true, false).draw();
    }});
    renderPerOgSections();
}});

// ---------- Detail panel ----------
function findTriageRow(og, domain, accession) {{
    return DATA.triage.find(r =>
        r.og === og && r.domain === domain && r.accession === accession
    );
}}
function openDetail(og, domain, accession) {{
    const r = findTriageRow(og, domain, accession);
    const figs = DATA.per_og_figures[og] || [];
    // Prefer figures relevant to this domain when known.
    const focal = domain ? figs.filter(f => !f.domain || f.domain === domain) : figs;
    const others = domain ? figs.filter(f => f.domain && f.domain !== domain) : [];
    const html = [];
    // Wrap the OG label in the same scroll-to-section link the table uses,
    // so clicking it from the panel jumps down to that OG's full thumbnail grid.
    html.push(`<h3><a class="og-link" href="#og-${{og}}" onclick="return openOgSection(event, '${{og}}')">${{og}}</a> · ${{domain}}</h3>`);
    if (r) {{
        const parts = [];
        if (r.gene) parts.push(`<strong>${{r.gene}}</strong>`);
        if (r.protein_name) parts.push(r.protein_name);
        if (r.organism) parts.push(`<em>${{r.organism}}</em>`);
        html.push(`<p class="panel-meta">${{accession}}${{parts.length ? ' · ' + parts.join(' · ') : ''}}</p>`);
        // Z summary with sparkline
        html.push('<div class="z-summary">');
        html.push(`<div class="z-item">${{zCell(r.patristic_z, r.is_patristic_outlier)}}<span>patristic ${{fmtZ(r.patristic_z)}}</span></div>`);
        html.push(`<div class="z-item">${{zCell(r.physchem_z, r.is_physchem_outlier)}}<span>physchem ${{fmtZ(r.physchem_z)}}</span></div>`);
        html.push(`<div class="z-item">${{zCell(r.structural_z, r.is_structural_outlier)}}<span>structural ${{fmtZ(r.structural_z)}}</span></div>`);
        html.push('</div>');
        html.push(`<p style="font-size:12px;color:var(--muted);margin:0 0 8px 0"><strong>${{r.n_mod}}</strong>/3 modalities flagged</p>`);
    }}
    // Human ortholog section (when available for this OG). Lists every hit
    // with gene / protein name / % identity. Sorted top → bottom by pident
    // server-side; here we just render.
    const orthologs = (DATA.human_orthologs && DATA.human_orthologs[og]) || [];
    if (orthologs.length > 0) {{
        html.push(`<div style="margin:12px 0 8px 0;padding:8px 10px;background:#f0f4ff;border-radius:4px">`);
        html.push(`<div style="font-size:12px;color:var(--muted);margin-bottom:4px">Human ortholog${{orthologs.length > 1 ? 's' : ''}} (${{orthologs.length}}):</div>`);
        for (const h of orthologs) {{
            const pid = (h.pident !== null && h.pident !== undefined) ? `${{h.pident.toFixed(1)}}%` : '—';
            html.push('<div style="font-size:12px;margin:2px 0;line-height:1.4">');
            html.push(`<strong style="font-family:ui-monospace,monospace">${{h.gene || '(no gene)'}}</strong>`);
            html.push(` <span style="color:var(--muted);font-family:ui-monospace,monospace">${{h.human_acc}}</span>`);
            html.push(` · <span style="color:var(--muted)">${{pid}} identity</span>`);
            if (h.protein_name) html.push(`<br><span style="color:#444">${{h.protein_name}}</span>`);
            html.push('</div>');
        }}
        html.push('</div>');
    }}
    if (!r) {{
        // Triage row missing for this (og, domain, accession) — still show
        // the accession so the caller knows what was clicked.
        html.push(`<p class="panel-meta">${{accession}}</p>`);
    }}
    if (focal.length === 0 && others.length === 0) {{
        html.push('<p class="empty-state">No figures available for this OG.</p>');
    }} else {{
        for (const f of focal) {{
            html.push(`<div class="caption">${{f.label}}</div>`);
            html.push(`<img src="${{f.url}}" loading="lazy" onclick="openLightbox('${{f.url}}')">`);
        }}
        if (others.length > 0) {{
            html.push(`<details style="margin-top:12px"><summary style="font-size:12px;color:var(--muted);cursor:pointer">Other ${{others.length}} OG figure(s)</summary>`);
            for (const f of others) {{
                html.push(`<div class="caption">${{f.label}}</div>`);
                html.push(`<img src="${{f.url}}" loading="lazy" onclick="openLightbox('${{f.url}}')">`);
            }}
            html.push('</details>');
        }}
    }}
    document.getElementById('detail-content').innerHTML = html.join('');
    document.getElementById('detail-panel').classList.add('open');
}}
function closeDetail() {{
    document.getElementById('detail-panel').classList.remove('open');
}}

// ---------- OG link → scroll to + open the per-OG section ----------
// Called by the OG-column link in each triage row. Returning false from the
// inline handler stops the table-row click (which opens the detail panel) AND
// prevents the browser from honouring the href, so we control the scroll.
function openOgSection(evt, og) {{
    if (evt) {{
        evt.stopPropagation();
        evt.preventDefault();
    }}
    const el = document.getElementById('og-' + og);
    if (!el) return false;
    el.open = true;  // expand the <details>
    // Wait one frame so the details element actually renders before scrolling,
    // otherwise the scroll target sits in the wrong place.
    requestAnimationFrame(() => {{
        el.scrollIntoView({{behavior: 'smooth', block: 'start'}});
    }});
    return false;
}}

// ---------- Lightbox ----------
function openLightbox(url) {{
    document.getElementById('lightbox-img').src = url;
    document.getElementById('lightbox').classList.add('open');
}}
function closeLightbox() {{
    document.getElementById('lightbox').classList.remove('open');
    document.getElementById('lightbox-img').src = '';
}}
document.addEventListener('keydown', e => {{
    if (e.key === 'Escape') {{ closeLightbox(); closeDetail(); }}
}});

// ---------- Per-OG sections (collapsed by default) ----------
function renderPerOgSections() {{
    const container = document.getElementById('og-sections');
    if (!container) return;
    const ogs = Object.keys(DATA.per_og_figures).sort();
    if (ogs.length === 0) {{
        container.innerHTML = '<p class="empty-state">No per-OG figures yet.</p>';
        return;
    }}
    const html = [];
    for (const og of ogs) {{
        const figs = DATA.per_og_figures[og];
        html.push(`<details class="og-section" id="og-${{og}}">`);
        html.push(`<summary>${{og}} — ${{figs.length}} figure(s)</summary>`);
        html.push('<div class="og-grid">');
        for (const f of figs) {{
            html.push(`<figure onclick="openLightbox('${{f.url}}')"><img src="${{f.url}}" loading="lazy"><figcaption>${{f.label}}</figcaption></figure>`);
        }}
        html.push('</div></details>');
    }}
    container.innerHTML = html.join('');
}}
</script>
</body>
</html>
"""


def generate_gallery(
    *,
    cfg: Config,
    aggregate_uris: list[str],
    per_og_uris: dict[str, list[str]],
    output_path: Path,
    title: str = "Aspergillus bio-utility — figure index",
    effective_mode: str = "",
    extra_metadata: dict | None = None,
    triage_csv_path: Path | None = None,
    human_orthologs_tsv: Path | None = None,
) -> Path:
    """Write a self-contained interactive HTML gallery.

    Three sections:
      1. **Aggregate plots** — CSS-grid of summary figures (corpus-wide stats).
      2. **Cross-modality candidate table** (when `cross_modality.csv` is
         present) — DataTables.js-powered sortable / filterable / searchable
         table. Per-row sparkline of (physchem_z, patristic_z, structural_z)
         using the coolwarm convention; rows colour-coded by
         `n_modalities_flagging` (3-of-3 red, 2-of-3 amber). Click a row to
         open the detail panel with that OG's figures.
      3. **Per-OG sections** — every OG's full figure list in collapsible
         `<details>` blocks with a CSS-grid thumbnail layout.

    All images use `loading="lazy"`; a 2000-OG corpus is handled by the
    DataTables paginator + lazy loading. The detail panel + lightbox use
    vanilla JS — only dependency is DataTables.js from CDN.

    `triage_csv_path` defaults to `paths.triage_cross_modality_local(cfg)`
    when not passed. Pass `None` explicitly to suppress the table.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    extra_metadata = extra_metadata or {}

    # Resolve image URIs once, attaching og/domain/fig_kind tags so the JS
    # detail panel can filter to the focal domain.
    aggregate_figs = [_resolve_fig(u, output_dir=output_path.parent) for u in aggregate_uris]
    per_og_figs: dict[str, list[dict]] = {
        og: [_resolve_fig(u, output_dir=output_path.parent) for u in uris]
        for og, uris in per_og_uris.items()
    }

    # Load the triage table — default to cfg.triage_cross_modality_local, allow opt-out.
    if triage_csv_path is None:
        candidate = paths.triage_cross_modality_local(cfg=cfg)
        if candidate.exists():
            triage_csv_path = candidate
    triage_rows = _load_triage_rows(triage_csv_path)

    # Load human-ortholog annotation (optional). Default to the repo-root-relative
    # path produced by the AFDB ortholog search; pass `human_orthologs_tsv=None`
    # explicitly to suppress, or pass a custom Path to override.
    if human_orthologs_tsv is None:
        if _DEFAULT_HUMAN_ORTHOLOG_TSV.exists():
            human_orthologs_tsv = _DEFAULT_HUMAN_ORTHOLOG_TSV
    human_orthologs = _load_human_orthologs(human_orthologs_tsv)

    # Header metadata strip
    meta_parts = [
        f"<code>run_id={html.escape(cfg.run_id)}</code>",
        f"<code>mode={html.escape(effective_mode)}</code>" if effective_mode else "",
        f"<code>config_hash={html.escape(cfg.fingerprint())}</code>",
        *(f"<code>{html.escape(k)}={html.escape(str(v))}</code>"
          for k, v in extra_metadata.items()),
        f"generated {datetime.now(UTC):%Y-%m-%d %H:%M UTC}",
        f"{len(triage_rows)} triage row(s) · {len(per_og_figs)} OG(s) · "
        f"{sum(len(v) for v in per_og_figs.values())} per-OG figures",
        (f"{len(human_orthologs)} OG(s) with human ortholog annotation"
         if human_orthologs else ""),
    ]
    meta = " · ".join(m for m in meta_parts if m)

    using_s3 = (
        any(uri.startswith("s3://") for uri in aggregate_uris)
        or any(any(u.startswith("s3://") for u in v) for v in per_og_uris.values())
    )
    # Compute the actual expiry timestamp (now + TTL). Caveat: each `<img>`
    # URL was signed individually inside `_resolve_fig` and signatures
    # generated marginally later within this same `generate_gallery` call will
    # expire a few seconds later. The displayed time is the earliest expiry
    # (matches the FIRST URL signed); the latest expiry is at most ~seconds
    # after that for any plausible figure count.
    expiry_dt = datetime.now(UTC) + timedelta(seconds=PRESIGNED_TTL_SECONDS)
    expiry_str = expiry_dt.strftime("%Y-%m-%d %H:%M UTC")
    expiry_note = (
        f'<p class="note">Image URLs are presigned and expire <strong>{expiry_str}</strong> '
        f"(in {PRESIGNED_TTL_SECONDS // 86400} days). "
        "Re-run <code>make figures</code> to refresh.</p>"
        if using_s3 else ""
    )

    # Aggregate (summary) section
    if aggregate_figs:
        summary_items = "\n".join(
            f'<figure onclick="openLightbox(\'{html.escape(f["url"])}\')">'
            f'<img src="{html.escape(f["url"])}" loading="lazy">'
            f'<figcaption>{html.escape(f["label"])}</figcaption></figure>'
            for f in aggregate_figs
        )
        summary_section = (
            f'<section><h2>Summary plots ({len(aggregate_figs)})</h2>'
            f'<div class="aggregate-grid">{summary_items}</div></section>'
        )
    else:
        summary_section = ""

    # Triage table section (always emit container; JS removes if empty)
    triage_section = (
        '<section id="triage-section">'
        f'<h2>Cross-modality candidate table ({len(triage_rows)} rows)</h2>'
        '<p class="hint">Click any row to open the detail panel with that protein\'s OG figures. '
        'Sort by column header; the search box top-right matches across '
        'OG / accession / gene / protein name / organism / domain '
        '(z-score numeric columns are excluded so a literal "3" doesn\'t match every row). '
        'Filter chips in the header limit to n-of-3 flagged.</p>'
        '<table id="triage-table" class="display compact"><thead><tr>'
        '<th>OG</th><th>domain</th><th>accession</th>'
        '<th>gene</th><th>protein name</th><th>organism</th>'
        '<th>human gene</th><th>human protein</th>'
        '<th>patristic</th><th>physchem</th><th>structural</th>'
        '<th>n_mod</th><th>max z</th><th>modalities</th>'
        '<th class="hidden-col">flags</th>'
        '</tr></thead><tbody></tbody></table></section>'
    )

    per_og_section = (
        f'<section><h2>Per-OG figures ({len(per_og_figs)} orthogroup(s))</h2>'
        '<p class="hint">Click a thumbnail for full-size. Sections start '
        'collapsed so the page scrolls quickly even on 1000+ OG corpora.</p>'
        '<div id="og-sections"></div></section>'
    )

    # Embed data as JSON
    data = {
        "metadata": {
            "run_id": cfg.run_id,
            "mode": effective_mode,
            "config_hash": cfg.fingerprint(),
            **{k: str(v) for k, v in extra_metadata.items()},
        },
        "aggregate_figures": aggregate_figs,
        "triage": triage_rows,
        "per_og_figures": per_og_figs,
        "human_orthologs": human_orthologs,
    }
    # Escape `</script` inside the JSON so embedded HTML strings can't break out.
    json_data = json.dumps(data, ensure_ascii=False).replace("</", "<\\/")

    html_out = _GALLERY_TEMPLATE.format(
        title=html.escape(title),
        meta=meta,  # already HTML-escaped above
        expiry_note=expiry_note,
        summary_section=summary_section,
        triage_section=triage_section,
        per_og_section=per_og_section,
        json_data=json_data,
    )
    output_path.write_text(html_out, encoding="utf-8")

    n_per_og_total = sum(len(v) for v in per_og_figs.values())
    logger.info(
        "wrote gallery: %s (%d summary, %d per-OG across %d OG(s), %d triage rows)",
        output_path, len(aggregate_figs), n_per_og_total, len(per_og_figs), len(triage_rows),
    )
    return output_path
