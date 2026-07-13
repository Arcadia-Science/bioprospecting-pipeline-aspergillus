#!/usr/bin/env python3
"""Render a self-contained candidate-validation BRIEF — the shareable one-page
dossier for a scoped outlier, in the same visual language as the divergence
figure (``render_divergence_figure.py``), which it reuses for design tokens and
the residue-panel metric toggle.

Where ``render_divergence_figure.py`` is the deep residue-level view ("where it
breaks the alignment"), this is the executive wrapper around it: a verdict, an
evidence table, the divergent-conserved residue panel (with the live Grantham /
charge-aware toggle), a literature-concordance pass with stance labels, a
first-experiment protocol, caveats, and a forward-looking applied-use-cases flag.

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

import brief_style

# Reuse the figure's design system + metric/toggle machinery (same scripts/ dir).
import render_divergence_figure as fig
import render_structure_viewer as sv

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
  .sec-label{font-family:var(--mono);font-size:13px;letter-spacing:.12em;text-transform:uppercase;color:var(--ink-faint);margin:44px 0 8px;font-weight:600}
  /* max-width:none explicitly overrides the embedded figure/viewer CSS (which
     caps .sec-sub at 64ch) so section descriptions span the full column. */
  .sec-sub{font-size:14px;color:var(--ink-soft);margin:0 0 20px;max-width:none}
  /* physicochemical driver panel — two columns side by side. LEFT: every
     property as a coloured box (red=high, blue=low, hollow=within ±2 z) + a
     horizontal label + its z. RIGHT: the summary of properties that crossed the
     ±2 bar, each label coloured red/blue with an ↑/↓. */
  .pz-wrap{display:flex;gap:34px;flex-wrap:wrap;align-items:flex-start;margin:8px 0 12px;padding-left:18px}
  .pz-left{display:flex;flex-direction:column;gap:4px;min-width:238px}
  .pz-item{display:flex;align-items:center;gap:9px;font-size:12px;line-height:1.25}
  .pz-box{width:15px;height:15px;border-radius:3px;outline:1.5px solid var(--line);outline-offset:-1px;flex:none}
  .pz-lbl{flex:1;font-family:var(--mono);font-size:11px;color:var(--ink-soft)}
  .pz-zval{flex:0 0 44px;text-align:right;font-family:var(--mono);font-size:11px;color:var(--ink-faint);font-variant-numeric:tabular-nums}
  .pz-right{flex:1 1 250px;min-width:250px}
  .pz-cap{font-family:var(--mono);font-size:10px;letter-spacing:.08em;text-transform:uppercase;color:var(--ink-faint);margin:0 0 9px}
  ul.pz-summary{margin:0;padding-left:18px;font-size:13px;line-height:1.55}
  ul.pz-summary li{margin:3px 0}
  .pz-none{font-size:12.5px;color:var(--ink-soft);margin:0;max-width:42ch}
  /* focal protein's GO terms, grouped by aspect, under the outlier summary */
  .go-head{margin-top:16px}
  .go-body{padding-left:12px}
  .go-asp{font-family:var(--mono);font-size:10px;letter-spacing:.05em;color:var(--ink-soft);margin:8px 0 2px;font-weight:600}
  ul.go-list{margin:0 0 4px;padding-left:18px;font-size:13px;line-height:1.55}
  ul.go-list li{margin:3px 0}
  .panel{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:24px 26px}
  table.ev{width:100%;border-collapse:collapse;font-size:14px}
  table.ev td,table.ev th{border-top:1px solid var(--line);padding:11px 8px;vertical-align:top}
  table.ev tr:first-child td,table.ev tr:first-child th{border-top:none}
  table.ev td.k,table.ev th.k{font-family:var(--mono);font-size:12px;color:var(--ink-faint);white-space:nowrap;width:1%;padding-right:18px;text-transform:uppercase;letter-spacing:.05em;text-align:left;font-weight:normal}
  table.ev td.v{color:var(--ink-soft)}
  table.ev td.v b{color:var(--ink);font-weight:600}
  .aln-scroll{overflow-x:auto;padding-bottom:6px;margin-top:6px}
  .aln{display:inline-block;min-width:100%}
  .aln-row{display:flex;align-items:flex-end;gap:5px}
  .aln-row.cells{align-items:stretch}
  .rowlab{flex:0 0 112px;min-width:0;font-family:var(--mono);font-size:12px;text-align:right;padding-right:8px;align-self:center;white-space:nowrap}
  .rowlab.cons{color:var(--teal-deep);font-weight:600}
  .rowlab.tam{color:var(--figvar-ink,var(--figvar));font-style:italic;font-weight:600}
  .rowlab.consv{color:var(--ink-faint)}
  .col{flex:0 0 40px;display:flex;flex-direction:column;align-items:center}
  .cpct{font-family:var(--mono);font-size:9.5px;color:var(--ink-faint);margin-bottom:4px;font-variant-numeric:tabular-nums}
  .tile{width:40px;height:40px;border-radius:6px;display:flex;align-items:center;justify-content:center;font-family:var(--mono);font-weight:700;font-size:18px;border:1px solid var(--line)}
  .tile.cons{background:var(--cons-bg);color:var(--teal-deep)}
  .tile.tam{transition:background .16s ease,color .16s ease}
  .tile.tam.diff.key{outline:2px solid var(--figvar);outline-offset:1px}
  .colnum{font-family:var(--mono);font-size:10.5px;color:var(--ink-faint);margin-top:6px;font-variant-numeric:tabular-nums}
  .col.key .colnum{color:var(--figvar-ink,var(--figvar));font-weight:600}
  .aln-legend{display:flex;flex-wrap:wrap;gap:16px;font-size:12px;color:var(--ink-soft);margin-top:18px}
  .lg{display:inline-flex;align-items:center;gap:7px}
  .sw{width:14px;height:14px;border-radius:3px;border:1px solid var(--line)}
  .sw.cons{background:var(--cons-bg)}
  .gradbar{width:210px;height:14px;border-radius:3px;border:1px solid var(--line);background:linear-gradient(90deg,%%RAMP_LO%%,%%RAMP_HI%%)}
  .gradends{display:flex;justify-content:space-between;width:210px;font-family:var(--mono);font-size:10.5px;color:var(--ink-faint);margin-top:3px}
  .metric-toggle{display:inline-flex;align-items:center;gap:8px;margin:0 0 16px;font-family:var(--mono)}
  .mt-label{color:var(--ink-faint);text-transform:uppercase;letter-spacing:.11em;font-size:10.5px}
  .mbtn{font-family:var(--mono);font-size:12px;padding:5px 12px;border:1px solid var(--line);background:var(--card);color:var(--ink-soft);border-radius:6px;cursor:pointer}
  .mbtn[aria-pressed="true"]{background:var(--amber-soft);border-color:var(--amber);color:var(--amber-text);font-weight:600}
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


#: A per-property z-score box is filled (red high / blue low) once |z| crosses
#: this bar; below it the box is hollow. Matches the gallery's driver panel
#: (`figures._PHYS_DRIVER_Z_THRESHOLD`) and `domain_properties.DRIVER_Z_THRESHOLD`.
_PHYS_DRIVER_Z_THRESHOLD = 2.0
_PHYS_Z_VMAX = 5.0  # |z| ≥ this saturates the box colour


def _pz_box_style(z) -> str:
    """CSS `background`/`outline-color` for one property's z-score box:
    red for high (z>0), blue for low (z<0), hollow (grey outline) within ±thr or n/a.
    Colour scale mirrors the gallery's `zColor`/`driverCell` (tab10 red/blue)."""
    if z is None or abs(z) < _PHYS_DRIVER_Z_THRESHOLD:
        return "background:transparent;outline-color:var(--line)"
    a = 0.25 + 0.75 * min(1.0, abs(z) / _PHYS_Z_VMAX)
    rgb = "214,39,40" if z >= 0 else "31,119,180"  # red high, blue low
    return f"background:rgba({rgb},{a:.2f});outline-color:transparent"


def _go_block(go_terms: dict | None) -> str:
    """GO terms grouped by aspect (Molecular function / Biological process /
    Cellular component), each a sub-header + bulleted list — the natural top level
    of the GO hierarchy. Empty → ''."""
    if not go_terms:
        return ""
    aspects = {"F": "Molecular function", "P": "Biological process", "C": "Cellular component"}
    blocks = []
    for asp in ("F", "P", "C"):
        terms = go_terms.get(asp) or []
        if not terms:
            continue
        lis = "".join(f"<li>{esc(x)}</li>" for x in terms)
        blocks.append(f'<p class="go-asp">{aspects[asp]}</p><ul class="go-list">{lis}</ul>')
    if not blocks:
        return ""
    return ('<p class="pz-cap go-head">Known gene ontology</p>'
            '<div class="go-body">' + "".join(blocks) + '</div>')


def _phys_drivers(drivers: dict | None, go_terms: dict | None = None,
                  pal: dict | None = None) -> str:
    """Two side-by-side columns. LEFT: every physchem property as a coloured box
    (red high / blue low / hollow within ±2 z) with a horizontal name + its z.
    RIGHT: a summary of the properties that crossed ±2 z, each label coloured
    red/blue with an ↑/↓, then the focal protein's GO terms (grouped by aspect).
    `drivers` is `detail["phys_drivers"]` — an ordered {prop: {label, tip, z}} map.
    Empty → no section. The ↑/↓ summary label colours come from the palette's
    `phys_hi_text`/`phys_lo_text` (present only in the accessible style, which
    darkens the low/blue tone to clear 4.5:1 as text); default/arcadia fall back
    to the original tab10 red/blue."""
    pal = pal or {}
    hi_clr = pal.get("phys_hi_text", "#d62728")
    lo_clr = pal.get("phys_lo_text", "#1f77b4")
    if not drivers:
        return ""
    items = [(v.get("label", ""), v.get("tip", ""), v.get("z")) for v in drivers.values()]
    if not any(z is not None for _, _, z in items):
        return ""
    left = "".join(
        f'<div class="pz-item">'
        f'<span class="pz-zval">{"n/a" if z is None else format(z, "+.2f")}</span>'
        f'<span class="pz-box" style="{_pz_box_style(z)}"></span>'
        f'<span class="pz-lbl">{esc(tip)}</span></div>'
        for label, tip, z in items)
    hits = []
    for label, tip, z in items:
        if z is None or abs(z) < _PHYS_DRIVER_Z_THRESHOLD:
            continue
        hi = z >= 0
        clr, arrow = (hi_clr, "↑") if hi else (lo_clr, "↓")
        hits.append(f'<li><b style="color:{clr}">{esc(label)}</b> {esc(tip)}: '
                    f'z={z:.2f} {arrow}</li>')
    summary = (f'<ul class="pz-summary">{"".join(hits)}</ul>' if hits else
               '<p class="pz-none">No individual property crosses the ±2 z bar — '
               'the physicochemical signal is distributed rather than driven by one property.</p>')
    return ('<p class="sec-label">Physicochemical drivers</p>'
            '<div class="pz-wrap">'
            f'<div class="pz-left">{left}</div>'
            f'<div class="pz-right"><p class="pz-cap">What made it an outlier</p>{summary}'
            f'{_go_block(go_terms)}</div>'
            '</div>')


def _evidence(rows: list[dict], accessible: bool = False) -> str:
    if not rows:
        return ""
    # In accessible mode the row label is a <th scope="row"> so screen readers
    # announce it as the header for its value cell (WCAG 1.3.1); otherwise it stays
    # a plain <td class="k"> (byte-identical to before). Same `.k` class either way.
    kcell = '<th class="k" scope="row">{}</th>' if accessible else '<td class="k">{}</td>'
    body = "".join(
        f'<tr>{kcell.format(esc(r.get("check", "")))}'
        f'<td class="v">{r.get("result", "")}</td></tr>' for r in rows)
    return ('<p class="sec-label">Evidence</p>'
            f'<div class="panel"><table class="ev"><tbody>{body}</tbody></table></div>')


def _figure_block(div: dict, detail: dict | None, highlight: float, initial: str,
                  aln_path, slice_members, slice_pad, struct_cons, struct_div,
                  style="default", func_sites=None, func_ref=None, protein_arch=None,
                  slice_species=None, slice_groups=None):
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
                     style=style, func_sites=func_sites, func_ref=func_ref,
                     protein_arch=protein_arch, slice_species=slice_species,
                     slice_groups=slice_groups)
    css = full.split("<style>", 1)[1].split("</style>", 1)[0]
    body = full.split('<div class="wrap">', 1)[1]
    body = body[:body.rfind("</div>")]
    # The full-protein schematic now lives INSIDE the "1 ·" panel, so starting at
    # the "1 ·" sec-label captures it along with the rest of the figure body.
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
    return ('<p class="sec-label">6 · Literature concordance</p>'
            '<p class="sec-sub">What is already known, labelled by how well it corroborates the specific signal.</p>'
            f'<ul class="reflist">{"".join(items)}</ul>')


def _protocol(steps: list[str]) -> str:
    if not steps:
        return ""
    li = "".join(f"<li>{s}</li>" for s in steps)
    return ('<p class="sec-label">7 · First experiment</p>'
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
    return ('<p class="sec-label">Applied potential</p>'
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
        key = sig.split(':')[0].strip() if ':' in sig else sig
        prov.append(f"signature {fig.signature_label(key)}")
    sc = d.get("structure_confidence") or {}
    if sc.get("mean_plddt") is not None:
        prov.append(f"model pLDDT {sc['mean_plddt']}")
    return prov


def _structure_block(div, struct_div, detail, highlight, pdb_text, lib_js, style="default",
                     func_sites=None, func_ref=None):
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
                    detail=d, style=style, func_sites=func_sites, func_ref=func_ref)
    css = full.split("<style>", 1)[1].split("</style>", 1)[0]
    # Split on the OPENING of the viewer div only (no trailing `>`) so the marker
    # still matches when accessible mode adds role/aria-label attributes to it.
    body = '<div id="viewer"' + full.split('<div id="viewer"', 1)[1].split('<p class="foot">', 1)[0]
    scripts = "<script>" + full.split("<script>", 1)[1]
    seq_c, struct_c, both_c = (("pink", "blue", "a pink-blue blend")
                               if brief_style.is_arcadia(style) else ("red", "amber", "violet"))
    section = (
        '<p class="sec-label">4 · Structure — the outlier domain in context</p>'
        '<p class="sec-sub">The full protein in cartoon; the outlier domain tinted (the same '
        'colour it carries in the orthogroup alignment below), and the '
        f'same divergent residues as above rendered in 3D — sequence near-invariant breaks in '
        f'{seq_c}, structurally-divergent positions in {struct_c}, and positions that are both in {both_c}. '
        'Click any residue card to toggle it, to isolate the ones you care about.</p>'
        + body)
    return css, section, scripts


def build(brief: dict, div: dict | None, detail: dict | None,
          highlight: float, initial: str, *, aln_path=None, slice_members=None,
          slice_pad=8, struct_cons=None, struct_div=None,
          pdb_text=None, lib_js=None, style="default", og_align_full=None,
          func_sites_track=None, func_sites_viewer=None, func_ref=None,
          protein_arch=None, go_terms=None, slice_species=None,
          slice_groups=None) -> str:
    fig.COLOR_METRIC = initial
    _pal = brief_style.palette(style)
    _acc = brief_style.is_accessible(style)  # gate the a11y-only markup enhancements
    prov = _derive_provenance(brief, div, detail)
    fig_css, fig_block = "", ""
    if div:
        # Pass the FULL site set (all chain) — they're plotted on the full-protein
        # architecture bar, not the domain-only track.
        fig_css, fig_block = _figure_block(div, detail, highlight, initial, aln_path,
                                           slice_members, slice_pad, struct_cons, struct_div,
                                           style=style, func_sites=func_sites_viewer,
                                           func_ref=func_ref, protein_arch=protein_arch,
                                           slice_species=slice_species, slice_groups=slice_groups)
    # Interactive 3D viewer, embedded below the sequence/structure-vs-consensus block.
    sv_css, sv_section, sv_scripts = "", "", ""
    if pdb_text and lib_js:
        sv_css, sv_section, sv_scripts = _structure_block(
            div, struct_div, detail, highlight, pdb_text, lib_js, style=style,
            func_sites=func_sites_viewer, func_ref=func_ref)
    # Second viewer: the full-protein structural alignment across the OG (a
    # standalone render_og_alignment_viewer page spliced in, below the single
    # protein). Present only when build_candidate_brief found the alignment artifact.
    oga_css, oga_section, oga_scripts = "", "", ""
    if og_align_full:
        oga_css, oga_section, oga_scripts = _og_alignment_block(og_align_full)
    # Numbering continues the embedded figure's own 1·/2·/3· sections, so the whole
    # page reads as one run: figure = 1·2·3·, structure = 4·, alignment = 5·,
    # literature = 6·, first experiment = 7·. Applied angles sits directly under
    # Evidence (un-numbered — it's speculative framing, not part of the case),
    # mechanism is un-numbered prose bridging the structure sections to literature.
    sections = [
        _hero(brief, prov),
        _evidence(brief.get("evidence", []), accessible=_acc),
        # Auto-derived from the run (like the figure/viewers), not authored in
        # brief.json: the per-property physchem z-scores + what made it an outlier.
        _phys_drivers((detail or {}).get("phys_drivers"), go_terms, _pal),
        _applied(brief.get("applied", [])),  # un-numbered, directly under evidence
        fig_block,    # 1 · / 2 · / slice / 3 · — the figure's own sections, verbatim
        sv_section,   # 4 · the interactive 3D structure viewer, in context
        oga_section,  # 5 · the OG-wide structural alignment viewer
        _mechanism(brief.get("mechanism", "")),  # un-numbered prose
        _literature(brief.get("literature", [])),  # 6 ·
        # First experiment (7 ·) then caveats are kept at the END: the reader sees
        # the evidence, mechanism, literature, and opportunity first; the protocol
        # is the call to action and the (brief) caveats are the closing fine print.
        _protocol(brief.get("protocol", [])),  # 7 ·
        _caveats(brief.get("caveats", [])),
    ]
    foot = brief.get("footer")
    if foot:
        sections.append(f'<p class="foot">{foot}</p>')
    body = "\n\n  ".join(s for s in sections if s)
    title = esc(brief.get("title", "Candidate brief"))
    # Figure CSS + viewer CSS first (their classes + the metric toggle), then the
    # brief's own additions (evidence table, stance pills, protocol, …).
    css = (CSS.replace("%%ROOT%%", brief_style.root_css(style))
              .replace("%%RAMP_LO%%", _pal["ramp_lo"]).replace("%%RAMP_HI%%", _pal["ramp_hi"]))
    style_css = "\n".join(s for s in (fig_css, sv_css, oga_css, css) if s)
    # `<!doctype>` + charset FIRST so the browser reads the page as UTF-8 — without
    # it, file:// opens default to Latin-1 and multibyte chars (— Å α Δ × ≥ →) mojibake
    # into "â€”" / "Ã…". The file is written UTF-8 (see main), this just declares it.
    # In accessible mode declare the document language (WCAG 3.1.1).
    head = ('<!doctype html>\n<html lang="en">\n<meta charset="utf-8">\n'
            if _acc else '<!doctype html>\n<meta charset="utf-8">\n')
    html = (head + f"<title>{title}</title>\n<style>{style_css}</style>\n\n"
            f'<div class="wrap">\n  {body}\n</div>\n'
            + fig._toggle_script() + sv_scripts + oga_scripts)
    # Promote the <p class="sec-label"> section labels to real <h2> headings so the
    # page has a screen-reader outline (WCAG 1.3.1/2.4.6). Done LAST, after the
    # figure/viewer bodies are spliced in (their splice markers still match <p>),
    # and only in accessible mode so default/arcadia output is unchanged.
    if _acc:
        html = brief_style.promote_headings(html)
    return html


def _og_alignment_block(full: str) -> tuple[str, str, str]:
    """Splice a standalone render_og_alignment_viewer page into (css, section, scripts)
    for embedding as the brief's second viewer (mirrors `_structure_block`)."""
    css = full.split("<style>", 1)[1].split("</style>", 1)[0]
    body = '<div id="ogviewer">' + full.split('<div id="ogviewer">', 1)[1].split('<p class="hint">', 1)[0]
    scripts = "<script>" + full.split("<script>", 1)[1]
    # Only mention the PyMOL download when the viewer actually rendered the link
    # (a bundle is offered only in the whole-protein frame; the domain-fit frame
    # differs from the S3 bundle, so no link — don't promise a missing download).
    has_dl = "class='dl'" in full or 'class="dl"' in full
    dl_sentence = (" Use the download link below to open the full superposed set in PyMOL."
                   if has_dl else "")
    section = (
        '<p class="sec-label">5 · Structural alignment — target vs. broader orthogroup</p>'
        '<p class="sec-sub">Every structured member superposed on a common frame; each annotated '
        'domain coloured to match the architecture plots. The focal protein is opaque with its '
        'divergent residues highlighted — toggle comparators on/off to compare domain '
        'arrangements.' + dl_sentence + '</p>'
        + body)
    return css, section, scripts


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
    ap.add_argument("--style", default="default", choices=("default", "arcadia", "arcadia_accessible"),
                    help="visual style: `default` (legacy), `arcadia` (Arcadia brand "
                         "palette + embedded Atkinson fonts), or `arcadia_accessible` "
                         "(arcadia re-tuned to WCAG 2.1 AA).")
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
