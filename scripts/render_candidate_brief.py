#!/usr/bin/env python3
"""Render a self-contained candidate-validation BRIEF — the shareable one-page
dossier for a scoped outlier, in the same visual language as the divergence
figure (``render_divergence_figure.py``), which it reuses for design tokens and
the residue-panel metric toggle.

Where ``render_divergence_figure.py`` is the deep residue-level view ("where it
breaks the alignment"), this is the executive wrapper around it: a verdict, the
signal at a glance, an evidence table, the divergent-conserved residue panel
(with the live Grantham / charge-aware toggle), a literature-concordance pass
with stance labels, a first-experiment protocol, caveats, and a forward-looking
applied-use-cases flag.

Structure and styling are FIXED here so every candidate renders identically;
the per-candidate content is a single ``brief.json`` (schema in BRIEF_SCHEMA
below). Deterministic blocks (residue panel, drivers, provenance) can be
auto-filled from the same ``analyze_domain_divergence`` / ``get_domain_detail``
JSONs the figure consumes — pass them with --divergence / --detail.

Examples
--------
    python scripts/render_candidate_brief.py brief.json \
        --divergence div.json --detail detail.json --out hppd_brief.html

    # initial residue-panel metric (page still toggles live)
    python scripts/render_candidate_brief.py brief.json --metric driver --out b.html

brief.json schema (all keys optional except `title`):
    {
      "eyebrow":   "candidate validation brief · functional novelty",
      "title":     "<the verdict headline>",
      "thesis":    "<one-line lede>",
      "provenance":[ "A0A5N6UAI6 · Aspergillus tamarii", "OG0000554 · domain2", ... ],
      "stats":     [ {"value": "physchem_only", "label": "signature"},
                     {"value": "6.63", "label": "pI driver z", "ok": true} ],
      "evidence":  [ {"check": "Signature", "result": "physchem q=0.0006 ..."}, ... ],
      "mechanism": "<prose paragraph shown above the residue panel>",
      "literature":[ {"stance": "NOVEL/GAP", "summary": "...",
                      "cite": "Author (year). Title. Journal", "url": "..."} ],
      "protocol":  [ "Express ...", "Assay ...", "Decisive: N364D ..." ],
      "caveats":   [ "...", "..." ],
      "applied":   [ {"domain": "Human therapeutics", "note": "..."}, ... ],
      "footer":    "<frame / provenance note>"
    }
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path

# Reuse the figure's design system + metric/toggle machinery (same scripts/ dir).
import render_divergence_figure as fig
import render_structure_viewer as sv
import brief_style

esc = fig.esc

# Stance pill styling — semantic, separate from the amber/teal accent.
_STANCE = {
    "CONFIRMED": ("confirmed", "CONFIRMED"),
    "SUPPORTED": ("supported", "SUPPORTED"),
    "NOVEL/GAP": ("novel", "NOVEL / GAP"),
    "NOVEL": ("novel", "NOVEL / GAP"),
    "GAP": ("novel", "NOVEL / GAP"),
    "CONTRADICTED": ("contra", "CONTRADICTED"),
    "UNCLEAR": ("unclear", "UNCLEAR"),
}


# --- shared design system: the figure's tokens + components, plus brief CSS ---
# Literal braces (NOT .format'd) so no doubling is needed.
CSS = """
  %%ROOT%%
  *{box-sizing:border-box}
  body{margin:0;background:var(--paper);color:var(--ink);font-family:var(--sans);line-height:1.55;-webkit-font-smoothing:antialiased}
  .wrap{max-width:820px;margin:0 auto;padding:48px 24px 64px}
  .eyebrow{font-family:var(--mono);font-size:11px;letter-spacing:.14em;text-transform:uppercase;color:var(--teal);margin:0 0 14px;font-weight:600}
  h1{font-family:var(--serif);font-weight:600;font-size:30px;line-height:1.18;margin:0 0 14px;text-wrap:balance;letter-spacing:-.01em}
  .lede{font-size:17px;color:var(--ink-soft);margin:0 0 22px;max-width:64ch}
  .provenance{display:flex;flex-wrap:wrap;gap:8px 10px;font-family:var(--mono);font-size:12px;padding:14px 0 0;border-top:1px solid var(--line)}
  .tag{background:var(--card);border:1px solid var(--line);border-radius:5px;padding:4px 9px;color:var(--ink-soft);white-space:nowrap}
  .tag b{color:var(--ink);font-weight:600} .tag.ok b{color:var(--teal)}
  .sec-label{font-family:var(--mono);font-size:11px;letter-spacing:.12em;text-transform:uppercase;color:var(--ink-faint);margin:44px 0 8px;font-weight:600}
  .sec-sub{font-size:14px;color:var(--ink-soft);margin:0 0 20px;max-width:64ch}
  .panel{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:24px 26px}
  .stat-strip{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:10px}
  .stat{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px;display:flex;flex-direction:column;gap:5px;min-width:0}
  .stat .v{font-family:var(--serif);font-size:19px;font-weight:600;color:var(--ink);line-height:1.2;overflow-wrap:anywhere}
  .stat .v.ok{color:var(--teal-deep)}
  .stat .l{font-family:var(--mono);font-size:10px;letter-spacing:.07em;text-transform:uppercase;color:var(--ink-faint);line-height:1.3}
  table.ev{width:100%;border-collapse:collapse;font-size:14px}
  table.ev td{border-top:1px solid var(--line);padding:11px 8px;vertical-align:top}
  table.ev tr:first-child td{border-top:none}
  table.ev td.k{font-family:var(--mono);font-size:12px;color:var(--ink-faint);white-space:nowrap;width:1%;padding-right:18px;text-transform:uppercase;letter-spacing:.05em}
  table.ev td.v{color:var(--ink-soft)}
  table.ev td.v b{color:var(--ink);font-weight:600}
  .aln-scroll{overflow-x:auto;padding-bottom:6px;margin-top:6px}
  .aln{display:inline-block;min-width:100%}
  .aln-row{display:flex;align-items:flex-end;gap:5px}
  .aln-row.cells{align-items:stretch}
  .rowlab{flex:0 0 96px;font-family:var(--mono);font-size:12px;text-align:right;padding-right:8px;align-self:center;white-space:nowrap}
  .rowlab.cons{color:var(--teal-deep);font-weight:600}
  .rowlab.tam{color:var(--amber);font-style:italic;font-weight:600}
  .rowlab.consv{color:var(--ink-faint)}
  .col{flex:0 0 40px;display:flex;flex-direction:column;align-items:center}
  .cpct{font-family:var(--mono);font-size:9.5px;color:var(--ink-faint);margin-bottom:4px;font-variant-numeric:tabular-nums}
  .tile{width:40px;height:40px;border-radius:6px;display:flex;align-items:center;justify-content:center;font-family:var(--mono);font-weight:700;font-size:18px;border:1px solid var(--line)}
  .tile.cons{background:#eef6f4;color:var(--teal-deep)}
  .tile.tam{transition:background .16s ease,color .16s ease}
  .tile.tam.diff.key{outline:2px solid var(--amber);outline-offset:1px}
  .colnum{font-family:var(--mono);font-size:10.5px;color:var(--ink-faint);margin-top:6px;font-variant-numeric:tabular-nums}
  .col.key .colnum{color:var(--amber);font-weight:600}
  .aln-legend{display:flex;flex-wrap:wrap;gap:16px;font-size:12px;color:var(--ink-soft);margin-top:18px}
  .lg{display:inline-flex;align-items:center;gap:7px}
  .sw{width:14px;height:14px;border-radius:3px;border:1px solid var(--line)}
  .sw.cons{background:#eef6f4}
  .gradbar{width:210px;height:14px;border-radius:3px;border:1px solid var(--line);background:linear-gradient(90deg,#fbf1e0,#8f3d0a)}
  .gradends{display:flex;justify-content:space-between;width:210px;font-family:var(--mono);font-size:10.5px;color:var(--ink-faint);margin-top:3px}
  .metric-toggle{display:inline-flex;align-items:center;gap:8px;margin:0 0 16px;font-family:var(--mono)}
  .mt-label{color:var(--ink-faint);text-transform:uppercase;letter-spacing:.11em;font-size:10.5px}
  .mbtn{font-family:var(--mono);font-size:12px;padding:5px 12px;border:1px solid var(--line);background:var(--card);color:var(--ink-soft);border-radius:6px;cursor:pointer}
  .mbtn[aria-pressed="true"]{background:var(--amber-soft);border-color:var(--amber);color:#9a5c14;font-weight:600}
  .mbtn:focus-visible{outline:2px solid var(--teal);outline-offset:2px}
  @media (prefers-reduced-motion:reduce){.tile.tam{transition:none}}
  .reflist{list-style:none;padding:0;margin:0;display:flex;flex-direction:column;gap:12px}
  .ref{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px}
  .ref-top{display:flex;align-items:baseline;gap:10px;flex-wrap:wrap;margin-bottom:6px}
  .ref-sum{font-size:14px;color:var(--ink)}
  .ref-cite{font-size:12.5px;color:var(--ink-faint);margin-top:5px;line-height:1.5}
  .ref-cite a{color:var(--teal);text-decoration:none;font-family:var(--mono);font-size:12px}
  .ref-cite a:hover{text-decoration:underline}
  .stance{font-family:var(--mono);font-size:10.5px;letter-spacing:.06em;font-weight:600;padding:3px 8px;border-radius:4px;white-space:nowrap}
  .stance.confirmed{background:var(--good-soft);color:var(--good)}
  .stance.supported{background:var(--teal-soft);color:var(--teal-deep)}
  .stance.novel{background:var(--gap-soft);color:var(--gap)}
  .stance.contra{background:var(--neg-soft);color:var(--neg)}
  .stance.unclear{background:#e7ebee;color:var(--slate)}
  ol.protocol{margin:0;padding:0;list-style:none;counter-reset:step;display:flex;flex-direction:column;gap:12px}
  ol.protocol li{counter-increment:step;position:relative;padding:14px 16px 14px 52px;background:var(--card);border:1px solid var(--line);border-radius:10px;font-size:14px;color:var(--ink-soft)}
  ol.protocol li::before{content:counter(step);position:absolute;left:14px;top:13px;width:26px;height:26px;border-radius:50%;background:var(--teal);color:#fff;font-family:var(--mono);font-size:13px;font-weight:600;display:flex;align-items:center;justify-content:center}
  ol.protocol li b{color:var(--ink)}
  ul.caveats{margin:0;padding:0;list-style:none;display:flex;flex-direction:column;gap:6px}
  ul.caveats li{position:relative;padding-left:18px;font-size:12px;line-height:1.45;color:var(--ink-faint)}
  ul.caveats li::before{content:"!";position:absolute;left:0;top:0;font-family:var(--mono);font-weight:700;color:var(--gap)}
  .applied-banner{font-family:var(--mono);font-size:11px;letter-spacing:.04em;color:var(--applied-text);background:var(--gap-soft);border:1px solid #e7d3a8;border-radius:6px;padding:8px 12px;margin:0 0 16px;display:inline-block}
  .applied-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px}
  .applied-card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:16px 18px}
  .applied-card .d{font-family:var(--mono);font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--teal-deep);font-weight:600;margin:0 0 7px}
  .applied-card .n{font-size:13.5px;color:var(--ink-soft);margin:0}
  .foot{margin-top:40px;padding-top:18px;border-top:1px solid var(--line);font-size:12.5px;color:var(--ink-faint);line-height:1.6}
  .foot b{color:var(--ink-soft)} .foot .em{color:var(--ink-soft);font-style:italic}
  @media (max-width:560px){h1{font-size:25px}.rowlab{flex-basis:64px;font-size:11px}}
"""


def _hero(brief: dict, prov: list[str]) -> str:
    eyebrow = esc(brief.get("eyebrow", "candidate validation brief"))
    title = esc(brief.get("title", "Candidate brief"))
    thesis = esc(brief.get("thesis", ""))
    tags = "".join(f"<span class='tag'>{esc(p)}</span>" for p in prov)
    lede = f'<p class="lede">{thesis}</p>' if thesis else ""
    provdiv = f'<div class="provenance">{tags}</div>' if tags else ""
    return (f'<p class="eyebrow">{eyebrow}</p>\n<h1>{title}</h1>\n{lede}\n{provdiv}')


def _stats(stats: list[dict]) -> str:
    if not stats:
        return ""
    cells = "".join(
        f'<div class="stat"><span class="v{" ok" if s.get("ok") else ""}">'
        f'{esc(s.get("value", ""))}</span><span class="l">{esc(s.get("label", ""))}</span></div>'
        for s in stats)
    return ('<p class="sec-label">Signal at a glance</p>'
            f'<div class="stat-strip">{cells}</div>')


def _evidence(rows: list[dict]) -> str:
    if not rows:
        return ""
    body = "".join(
        f'<tr><td class="k">{esc(r.get("check", ""))}</td>'
        f'<td class="v">{r.get("result", "")}</td></tr>' for r in rows)
    return ('<p class="sec-label">Evidence</p>'
            f'<div class="panel"><table class="ev"><tbody>{body}</tbody></table></div>')


def _figure_block(div: dict, detail: dict | None, highlight: float, initial: str,
                  aln_path, slice_members, slice_pad, struct_cons, struct_div,
                  style="default"):
    """Embed the FULL divergence figure's analytical sections — single source of
    truth. Renders the standalone figure via ``render_divergence_figure.build``
    (the exact domain track, conservation+structural-RMSF alignment block, real
    sequence slice, and near-invariant focus cards), then splices out its body:
    from "1 · The domain" up to (but excluding) the figure's charge-mechanism
    panel and footnote — those belong to the figure alone, and the charge panel
    is metric-specific, whereas the brief carries its own mechanism prose.

    Returns ``(figure_css, sections_html)`` so the brief can reuse the figure's
    CSS verbatim (every figure class, the metric toggle, the struct-RMSF row)."""
    fig.COLOR_METRIC = initial
    full = fig.build(div, detail, highlight, aln_path=aln_path,
                     slice_members=slice_members, slice_pad=slice_pad,
                     references=None, struct_cons=struct_cons, struct_div=struct_div,
                     style=style)
    css = full.split("<style>", 1)[1].split("</style>", 1)[0]
    body = full.split('<div class="wrap">', 1)[1]
    body = body[:body.rfind("</div>")]
    start = body.find('<p class="sec-label">1 · ')
    end = body.find('<p class="sec-label">Net side-chain charge change')
    if end == -1:
        end = body.find('<p class="foot">')
    block = body[start:end] if start != -1 else body
    return css, block.strip()


def _mechanism(text: str) -> str:
    return (f'<p class="sec-sub" style="margin-top:20px">{text}</p>') if text else ""


def _literature(refs: list[dict]) -> str:
    if not refs:
        return ""
    items = []
    for r in refs:
        cls, label = _STANCE.get((r.get("stance") or "").upper(), ("unclear", "UNCLEAR"))
        cite = esc(r.get("cite", ""))
        if r.get("url"):
            cite += (f' · <a href="{esc(r["url"])}" target="_blank" rel="noopener">'
                     f'{esc(r.get("url_label", "link"))}</a>')
        items.append(
            f'<li class="ref"><div class="ref-top"><span class="stance {cls}">{label}</span>'
            f'<span class="ref-sum">{esc(r.get("summary", ""))}</span></div>'
            f'<div class="ref-cite">{cite}</div></li>')
    return ('<p class="sec-label">Literature concordance</p>'
            '<p class="sec-sub">What is already known, labelled by how well it corroborates the specific signal.</p>'
            f'<ul class="reflist">{"".join(items)}</ul>')


def _protocol(steps: list[str]) -> str:
    if not steps:
        return ""
    li = "".join(f"<li>{s}</li>" for s in steps)
    return ('<p class="sec-label">First experiment</p>'
            f'<ol class="protocol">{li}</ol>')


def _caveats(items: list[str]) -> str:
    if not items:
        return ""
    li = "".join(f"<li>{c}</li>" for c in items)
    return ('<p class="sec-label">Caveats</p>'
            f'<ul class="caveats">{li}</ul>')


def _applied(items: list[dict]) -> str:
    if not items:
        return ""
    cards = "".join(
        f'<div class="applied-card"><p class="d">{esc(a.get("domain", ""))}</p>'
        f'<p class="n">{esc(a.get("note", ""))}</p></div>' for a in items)
    return ('<p class="sec-label">Applied angles</p>'
            '<p class="applied-banner">speculative · opportunity-framing for triage, not a finding</p>'
            f'<div class="applied-grid">{cards}</div>')


def _derive_provenance(brief: dict, div: dict | None, detail: dict | None) -> list[str]:
    if brief.get("provenance"):
        return brief["provenance"]
    prov = []
    d = detail or {}
    if d.get("accession"):
        prov.append(f"{d['accession']} · {d.get('organism', '')}".strip(" ·"))
    if d.get("og"):
        span = d.get("domain_span") or {}
        seg = f" · chain {span.get('start')}–{span.get('end')}" if span else ""
        prov.append(f"{d['og']} · {d.get('domain', '')}{seg}")
    if (div or {}).get("n_background"):
        prov.append(f"vs {div['n_background']} homologs")
    sig = d.get("signature")
    if sig:
        prov.append(f"signature {sig.split(':')[0].strip() if ':' in sig else sig}")
    sc = d.get("structure_confidence") or {}
    if sc.get("mean_plddt") is not None:
        prov.append(f"model pLDDT {sc['mean_plddt']}")
    return prov


def _structure_block(div, struct_div, detail, highlight, pdb_text, lib_js, style="default"):
    """Embed the interactive 3D viewer (render_structure_viewer) — single source
    of truth. Renders the standalone viewer page and splices out its CSS, the
    viewer body (the #viewer canvas + controls + legend + residue lists), and the
    inlined-library + init <script>s. Returns (css, body_html, scripts_html)."""
    d = detail or {}
    span = d.get("domain_span") or {}
    span = [span.get("start"), span.get("end")] if isinstance(span, dict) else span
    seq_hl = sv._seq_highlights(div, highlight) if div else []
    struct_hl = sv._struct_highlights(struct_div) if struct_div else []
    full = sv.build(pdb_text, lib_js, span=span, seq_hl=seq_hl, struct_hl=struct_hl,
                    detail=d, style=style)
    css = full.split("<style>", 1)[1].split("</style>", 1)[0]
    body = '<div id="viewer">' + full.split('<div id="viewer">', 1)[1].split('<p class="foot">', 1)[0]
    scripts = "<script>" + full.split("<script>", 1)[1]
    section = (
        '<p class="sec-label">Structure — the outlier domain in context</p>'
        '<p class="sec-sub">The full protein in cartoon; the outlier domain teal, and the '
        'same divergent residues as above rendered in 3D — sequence near-invariant breaks in '
        'red, structurally-divergent positions in amber, and positions that are both in violet. '
        'Click any residue card to toggle it, to isolate the ones you care about.</p>'
        + body)
    return css, section, scripts


def build(brief: dict, div: dict | None, detail: dict | None,
          highlight: float, initial: str, *, aln_path=None, slice_members=None,
          slice_pad=8, struct_cons=None, struct_div=None,
          pdb_text=None, lib_js=None, style="default") -> str:
    fig.COLOR_METRIC = initial
    prov = _derive_provenance(brief, div, detail)
    fig_css, fig_block = "", ""
    if div:
        fig_css, fig_block = _figure_block(div, detail, highlight, initial, aln_path,
                                           slice_members, slice_pad, struct_cons, struct_div,
                                           style=style)
    # Interactive 3D viewer, embedded below the sequence/structure-vs-consensus block.
    sv_css, sv_section, sv_scripts = "", "", ""
    if pdb_text and lib_js:
        sv_css, sv_section, sv_scripts = _structure_block(
            div, struct_div, detail, highlight, pdb_text, lib_js, style=style)
    sections = [
        _hero(brief, prov),
        _stats(brief.get("stats", [])),
        _evidence(brief.get("evidence", [])),
        fig_block,    # the figure's own 1 · / 2 · / slice / 3 · sections, verbatim
        sv_section,   # the interactive 3D structure viewer, in context
        _mechanism(brief.get("mechanism", "")),
        _literature(brief.get("literature", [])),
        _applied(brief.get("applied", [])),
        # First experiment then caveats are kept at the END: the reader sees the
        # evidence, mechanism, literature, and opportunity first; the protocol is
        # the call to action and the (brief) caveats are the closing fine print.
        _protocol(brief.get("protocol", [])),
        _caveats(brief.get("caveats", [])),
    ]
    foot = brief.get("footer")
    if foot:
        sections.append(f'<p class="foot">{foot}</p>')
    body = "\n\n  ".join(s for s in sections if s)
    title = esc(brief.get("title", "Candidate brief"))
    # Figure CSS + viewer CSS first (their classes + the metric toggle), then the
    # brief's own additions (stats strip, evidence table, stance pills, protocol, …).
    css = CSS.replace("%%ROOT%%", brief_style.root_css(style))
    style_css = "\n".join(s for s in (fig_css, sv_css, css) if s)
    # `<!doctype>` + charset FIRST so the browser reads the page as UTF-8 — without
    # it, file:// opens default to Latin-1 and multibyte chars (— Å α Δ × ≥ →) mojibake
    # into "â€”" / "Ã…". The file is written UTF-8 (see main), this just declares it.
    return ('<!doctype html>\n<meta charset="utf-8">\n'
            f"<title>{title}</title>\n<style>{style_css}</style>\n\n"
            f'<div class="wrap">\n  {body}\n</div>\n' + fig._toggle_script() + sv_scripts)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("brief_json", help="brief content model (schema in module docstring)")
    ap.add_argument("--divergence", help="analyze_domain_divergence JSON (residue panel)")
    ap.add_argument("--detail", help="get_domain_detail JSON (auto provenance/drivers)")
    ap.add_argument("--out", default="candidate_brief.html")
    ap.add_argument("--highlight-threshold", type=float, default=0.95,
                    help="conservation cutoff to outline a residue column (default 0.95)")
    ap.add_argument("--metric", choices=list(fig.METRIC_NAMES), default="grantham",
                    help="initial residue-panel colour metric; the page still toggles live")
    ap.add_argument("--alignment", help="per-domain .aln — enables the real sequence slice")
    ap.add_argument("--slice-members", help="comma-separated accessions for the slice "
                    "(first = the outlier/target)")
    ap.add_argument("--slice-pad", type=int, default=8)
    ap.add_argument("--struct-conservation", help="domain_scoping *_struct_conservation.csv "
                    "— adds the per-column structural-RMSF row")
    ap.add_argument("--struct-divergent", help="structural-divergence CSV/JSON for this protein")
    ap.add_argument("--pdb", help="protein PDB (full-protein or sliced domain) — embeds the "
                    "interactive 3D viewer below the figure block")
    ap.add_argument("--lib", default="scripts/assets/3Dmol-min.js",
                    help="path to inlined 3Dmol-min.js for the viewer")
    ap.add_argument("--style", default="default", choices=("default", "arcadia"),
                    help="visual style: `default` (legacy) or `arcadia` (Arcadia brand "
                         "palette + embedded Atkinson fonts).")
    args = ap.parse_args()

    def _load(path):
        if not path:
            return None
        text = Path(path).read_text()
        if path.endswith(".csv"):
            import csv as _csv
            import io as _io
            return list(_csv.DictReader(_io.StringIO(text)))
        return json.loads(text)

    brief = json.loads(Path(args.brief_json).read_text())
    div = json.loads(Path(args.divergence).read_text()) if args.divergence else None
    detail = json.loads(Path(args.detail).read_text()) if args.detail else None
    members = [m.strip() for m in args.slice_members.split(",")] if args.slice_members else None
    pdb_text = Path(args.pdb).read_text() if args.pdb else None
    lib_js = None
    if args.pdb:
        if not Path(args.lib).exists():
            raise SystemExit(f"--pdb given but 3Dmol lib not found at {args.lib} "
                             "(curl -sL https://3dmol.org/build/3Dmol-min.js -o scripts/assets/3Dmol-min.js)")
        lib_js = Path(args.lib).read_text()

    html = build(brief, div, detail, args.highlight_threshold, args.metric,
                 aln_path=args.alignment, slice_members=members, slice_pad=args.slice_pad,
                 struct_cons=_load(args.struct_conservation),
                 struct_div=_load(args.struct_divergent),
                 pdb_text=pdb_text, lib_js=lib_js, style=args.style)
    Path(args.out).write_text(html, encoding="utf-8")
    print(f"wrote {args.out}  ({'residue panel + ' if div else ''}"
          f"{len(brief.get('applied', []))} applied angle(s))")
    print("Open it, or publish via the Artifact flow for a shareable link.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
