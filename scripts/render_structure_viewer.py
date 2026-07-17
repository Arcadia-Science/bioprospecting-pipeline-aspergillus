#!/usr/bin/env python3
"""Render a self-contained INTERACTIVE 3D structure viewer for a scoped outlier.

A WebGL viewer (3Dmol.js, inlined) showing the protein in cartoon, the outlier
**domain region** tinted, and the promising residues **highlighted on the backbone**
(coloured cartoon, no sticks): the sequence near-invariant breaks (from
analyze_domain_divergence) and, in a second colour, the structurally-divergent
positions (from analyze_structural_divergence). The library and the PDB coordinates are inlined,
so the page is fully self-contained (no external requests — works under the
Artifact CSP) and pairs with the divergence figure / candidate brief.

Works with either structure:
  * a FULL-protein PDB  → the domain span is tinted, the rest stays grey;
  * a domain-only sliced PDB → the whole model is the domain.
Residue numbers must be the protein's own chain numbering (the `chain_residue`
the MCP tools report).

Example
-------
    python scripts/render_structure_viewer.py \
        --pdb A0A3A2ZC54_domain1.pdb --lib 3Dmol-min.js \
        --domain-span 50 471 \
        --divergence div.json --structure struct.json --detail detail.json \
        --highlight-threshold 0.95 --out viewer.html
"""

from __future__ import annotations
import argparse
import html
import json
from pathlib import Path

import brief_style

# Design tokens shared with the divergence figure / brief.
CSS = """
  %%ROOT%%
  *{box-sizing:border-box}
  body{margin:0;background:var(--paper);color:var(--ink);font-family:var(--sans);line-height:1.55;-webkit-font-smoothing:antialiased}
  .wrap{max-width:820px;margin:0 auto;padding:48px 24px 64px}
  .eyebrow{font-family:var(--mono);font-size:11px;letter-spacing:.14em;text-transform:uppercase;color:var(--teal);margin:0 0 14px;font-weight:600}
  h1{font-family:var(--serif);font-weight:600;font-size:30px;line-height:1.18;margin:0 0 14px;text-wrap:balance;letter-spacing:-.01em}
  .lede{font-size:16px;color:var(--ink-soft);margin:0 0 22px;max-width:64ch}
  .provenance{display:flex;flex-wrap:wrap;gap:8px 10px;font-family:var(--mono);font-size:12px;padding:14px 0 22px;border-top:1px solid var(--line)}
  .tag{background:var(--card);border:1px solid var(--line);border-radius:5px;padding:4px 9px;color:var(--ink-soft);white-space:nowrap}
  .tag b{color:var(--ink);font-weight:600} .tag.ok b{color:var(--teal)}
  #viewer{position:relative;width:100%;height:520px;border:1px solid var(--line);border-radius:12px;background:#fff;overflow:hidden}
  /* in-window interaction hint, top-left overlay (pointer-events off so it never
     blocks a drag); sits over the 3Dmol canvas rather than as a caption below */
  .viewer-wrap{position:relative}
  .viewer-hint{position:absolute;top:10px;left:12px;z-index:5;pointer-events:none;font-family:var(--mono);font-size:11px;color:var(--ink-soft);background:rgba(255,255,255,.82);border:1px solid var(--line);border-radius:6px;padding:3px 8px}
  .controls{display:flex;gap:8px;margin:14px 0 0}
  .btn{font-family:var(--mono);font-size:12px;padding:6px 13px;border:1px solid var(--line);background:var(--card);color:var(--ink-soft);border-radius:6px;cursor:pointer}
  .btn:hover{border-color:var(--teal);color:var(--teal-deep)}
  .btn[aria-pressed="true"]{background:var(--teal-soft);border-color:var(--teal);color:var(--teal-deep);font-weight:600}
  .btn:focus-visible{outline:2px solid var(--teal);outline-offset:2px}
  .legend{display:flex;flex-wrap:wrap;gap:18px;font-size:13px;color:var(--ink-soft);margin:16px 0 0}
  /* the colour key boxed in a grey dashed line with a white fill (mirrors section 3's
     amino-acid legend) so it reads as one self-contained key on the page background */
  .key-box{display:inline-flex;flex-wrap:wrap;align-items:center;gap:8px 14px;background:var(--card);border:1px dashed rgba(120,122,128,.5);border-radius:8px;padding:6px 12px}
  .legend.func-legend{margin-top:12px;align-items:center}  /* functional-site colours + their show/hide toggle on their own row */
  .lg{display:inline-flex;align-items:center;gap:8px}
  .dot{width:14px;height:14px;border-radius:3px;border:1px solid var(--line)}
  .uni{color:var(--teal);text-decoration:none} .uni:hover{text-decoration:underline}
  .hint{font-size:12.5px;color:var(--ink-faint);margin:12px 0 0}
  .sec-label{font-family:var(--mono);font-size:13px;letter-spacing:.12em;text-transform:uppercase;color:var(--ink-faint);margin:34px 0 10px;font-weight:600}
  .reslist{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:10px;list-style:none;padding:0;margin:0}
  .res{position:relative;background:var(--card);border:1px solid var(--line);border-radius:8px;padding:10px 13px 10px 30px;font-size:13px;cursor:pointer;user-select:none;transition:opacity .12s,border-color .12s}
  .res:hover{border-color:var(--teal)}
  .res:focus-visible{outline:2px solid var(--teal);outline-offset:2px}
  .res::before{content:"";position:absolute;left:11px;top:13px;width:11px;height:11px;border-radius:3px;border:1px solid var(--line)}
  .res.seq::before{background:var(--mark_seq)} .res.struct::before{background:var(--mark_struct)} .res.both::before{background:var(--mark_both)}
  .res.off{opacity:.42;border-style:dashed}
  .res.off::before{background:transparent !important}
  .res .m{font-family:var(--mono);font-weight:600}
  /* Card LABEL text uses the darker `*_text` tone when the palette provides it
     (accessible style, >=4.5:1); default/arcadia fall back to the vivid mark hue
     that the ::before dot always keeps. */
  .res.seq .m{color:var(--mark_seq_text,var(--mark_seq))} .res.struct .m{color:var(--mark_struct_text,var(--mark_struct))} .res.both .m{color:var(--mark_both_text,var(--mark_both))}
  .res .d{color:var(--ink-faint);font-size:12px;margin-top:3px}
  /* functional-site cards: the ::before dot takes the site colour (from --fc set
     inline per kind); the label stays ink so amber/etc. never fails text contrast */
  .res.func::before,.res.dom::before{background:var(--fc)}
  .res.func .m,.res.dom .m{color:var(--ink)}
  .foot{margin-top:34px;padding-top:18px;border-top:1px solid var(--line);font-size:12.5px;color:var(--ink-faint);line-height:1.6}
  .foot b{color:var(--ink-soft)}
"""


#: 3D / chip colour per residue class (sequence break, structural, or both).
COLORS = {"seq": "#c33149", "struct": "#cc7a1f", "both": "#7b3fa0"}


def _paler(hexcol: str, amt: float) -> str:
    """Blend a #rrggbb colour `amt` fraction toward white (0 = unchanged, 1 = white).
    Used to render the focal domain as a very pale tint so the coloured divergent /
    functional residues drawn on top of it stand out."""
    h = (hexcol or "").lstrip("#")
    if len(h) != 6:
        return hexcol
    try:
        r, g, b = (int(h[i : i + 2], 16) for i in (0, 2, 4))
    except ValueError:
        return hexcol
    r, g, b = (round(c + (255 - c) * amt) for c in (r, g, b))
    return f"#{r:02x}{g:02x}{b:02x}"


def esc(x) -> str:
    return html.escape(str(x))


def _seq_highlights(div, highlight):
    """Near-invariant sequence breaks: (chain_residue, label, detail)."""
    out = []
    for p in (div or {}).get("positions", []):
        if p.get("kind") != "substitution" or p.get("chain_residue") is None:
            continue
        if (p.get("conservation") or 0) < highlight:
            continue
        cr = int(p["chain_residue"])
        mut = f"{p.get('consensus_aa', '')}{cr}{p.get('target_aa', '')}"
        det = (
            f"col {p.get('alignment_col')} · {round((p.get('conservation') or 0) * 100)}% conserved"
        )
        out.append((cr, mut, det))
    return out


def _struct_highlights(struct):
    """Structurally-divergent positions: (chain_residue, label, detail)."""
    rows = struct.get("positions", struct) if isinstance(struct, dict) else (struct or [])
    out = []
    for p in rows:
        cr = p.get("chain_residue")
        if cr is None:
            continue
        cr = int(cr)
        dev = p.get("target_deviation")
        pl = p.get("target_plddt")
        det = (
            (f"Cα {float(dev):.1f} Å off-centroid" f"{f' · pLDDT {pl}' if pl is not None else ''}")
            if dev is not None
            else "structurally divergent"
        )
        out.append((cr, f"chain {cr}", det))
    return out


def build(
    pdb_text: str,
    lib_js: str,
    *,
    span,
    seq_hl,
    struct_hl,
    detail,
    style="default",
    func_sites=None,
    func_ref=None,
) -> str:
    pal = brief_style.palette(style)
    # residue-class marker colours (also used for the CSS chips via --neg/--amber/--violet).
    colors = {"seq": pal["mark_seq"], "struct": pal["mark_struct"], "both": pal["mark_both"]}
    # Functional sites are coloured by KIND (active=red, binding=amber, disulfide=
    # green), distinct from the divergence marks; disulfide pairs are linked by a
    # bond cylinder in the 3D scene.
    func_cfg = [
        {
            "resi": int(f["resi"]),
            "label": f.get("label", ""),
            "kind": f.get("kind", "site"),
            "color": brief_style.func_site_color(f.get("kind", "site")),
            "partner": (int(f["partner"]) if f.get("partner") is not None else None),
        }
        for f in (func_sites or [])
    ]
    func_kinds_present = [
        k
        for k in ("active", "binding", "disulfide", "site")
        if any(f["kind"] == k for f in func_cfg)
    ]
    d = detail or {}
    acc = d.get("accession", "")
    organism = d.get("organism", "")
    protein = (d.get("protein_name", "") or "").split("(")[0].strip() or "protein"
    og, dom = d.get("og", ""), d.get("domain", "")
    # Tint the outlier domain the SAME colour it carries in the OG-alignment viewer
    # (section 5), keyed by its domain number — so the focal domain doesn't read as
    # teal here but orange there. Falls back to the generic domain tint if unlabelled.
    focal_color = brief_style.domain_color(dom, style) if dom else pal["cartoon_domain"]
    # the WHOLE protein renders pale off-white by default (`rest_pale`); the outlier
    # domain is coloured its full-saturation identity colour (`focal_color`) ONLY when
    # its own toggle card is on — painted under the residue/functional colours.
    rest_pale = _paler(pal["cartoon_rest"], 0.5)
    plddt = (d.get("structure_confidence") or {}).get("mean_plddt")
    s0, s1 = (span or [None, None])[0], (span or [None, None])[1]

    # A residue can be BOTH a near-invariant break and structurally divergent;
    # such overlaps get their own colour (violet) and a single deduped toggle.
    seq_set = {r for r, _, _ in seq_hl}
    struct_set = {r for r, _, _ in struct_hl}
    both_set = seq_set & struct_set

    # Sequence section carries every seq break (tagging overlaps as "both");
    # the structural section carries only struct-ONLY residues, so each residue
    # appears exactly once and drives exactly one toggle.
    seq_items = [
        (
            r,
            "both" if r in both_set else "seq",
            m,
            det + (" · also structurally divergent" if r in both_set else ""),
        )
        for r, m, det in seq_hl
    ]
    struct_items = [(r, "struct", m, det) for r, m, det in struct_hl if r not in seq_set]
    # All highlighted residues are shown on the cartoon/backbone only (no
    # sticks): the colour marks the position; sticks added side-chain clutter
    # without adding information for either the sequence or structural class.
    residues_cfg = [{"resi": r, "color": colors[k]} for r, k, _, _ in seq_items + struct_items]

    chips = [
        f"<span class='tag'><b>{esc(acc)}</b>{' · ' + esc(organism) if organism else ''}</span>"
    ]
    if og:
        chips.append(
            f"<span class='tag'>{esc(og)} · {esc(dom)}"
            + (f" · domain chain <b>{s0}–{s1}</b>" if s0 else "")
            + "</span>"
        )
    if plddt is not None:
        chips.append(f"<span class='tag ok'>model pLDDT <b>{plddt:.1f}</b></span>")

    def _reslist(items):
        return "".join(
            f'<li class="res {k}" data-resi="{r}" role="button" tabindex="0" aria-pressed="true">'
            f'<span class="m">{esc(m)}</span><div class="d">{esc(det)}</div></li>'
            for r, k, m, det in items
        )

    def _capped_reslist(items, show=9):
        """First `show` cards in the grid; any overflow tucked behind a <details>
        dropdown (mirrors the figure's 'show N more' for long lists). The hidden
        cards stay in the DOM, so their 3D toggles/`show all`/`hide all` keep working."""
        head = f'<ul class="reslist">{_reslist(items[:show])}</ul>'
        if len(items) <= show:
            return head
        return (
            head + '<details class="more-res" style="margin-top:10px">'
            '<summary style="cursor:pointer;font-family:var(--mono);font-size:12px;'
            f'color:var(--teal)">Show {len(items) - show} more</summary>'
            f'<ul class="reslist" style="margin-top:10px">{_reslist(items[show:])}</ul>'
            "</details>"
        )

    seq_html = (
        (
            f'<p class="sec-label sub">Sequence near-invariant breaks ({len(seq_items)})'
            " — toggle to show/hide</p>"
            f"{_capped_reslist(seq_items)}"
        )
        if seq_items
        else ""
    )
    struct_html = (
        (
            f'<p class="sec-label sub">Structurally divergent ({len(struct_items)})'
            " — toggle to show/hide</p>"
            f"{_capped_reslist(struct_items)}"
        )
        if struct_items
        else ""
    )
    has_residues = bool(residues_cfg)
    toggle_ctrls = (
        (
            '<button type="button" id="allon" class="btn">show all</button>'
            '<button type="button" id="alloff" class="btn">hide all</button>'
        )
        if has_residues
        else ""
    )
    # the drag/zoom hint now lives as an in-window overlay (.viewer-hint); no caption
    hint = ""

    title = f"{esc(organism) or esc(acc)} {esc(protein)} — outlier domain in 3D"
    has_full = s0 is not None and s1 is not None
    # Colour words track the palette so the prose matches the marks: default keeps
    # its red/amber/violet wording (byte-identical); arcadia says purple/blue/blend.
    seq_c, struct_c, both_c = (
        ("pink", "blue", "a pink-blue blend")
        if brief_style.is_arcadia(style)
        else ("red", "amber", "violet")
    )
    lede = (
        "The protein in cartoon; the outlier domain tinted (the same colour it carries in "
        f"the orthogroup alignment), and the promising residues highlighted on the backbone — "
        f"sequence near-invariant breaks in {seq_c}, "
        f"structurally-divergent positions in {struct_c}, and positions that are both in "
        f"{both_c}. Drag to rotate; click a residue to isolate it."
        if (seq_hl or struct_hl)
        else "The protein in cartoon; the outlier domain tinted (its orthogroup-alignment colour). "
        "Drag to rotate."
    )

    cfg = {
        "span": [s0, s1] if has_full else None,
        "residues": residues_cfg,
        "func_sites": func_cfg,
    }
    # Functional sites → one toggleable CARD per KIND present (active / binding /
    # disulfide), in the SAME card format as the residue lists; each card toggles all
    # sites of that kind in the 3D scene (disulfide pairs keep their bond cylinder).
    _kl = {
        "active": "active site",
        "binding": "binding site",
        "disulfide": "disulfide bond",
        "site": "site",
    }
    func_ref_txt = (
        f' <a class="uni" href="https://www.uniprot.org/uniprotkb/{esc(func_ref)}/entry" '
        f'target="_blank" rel="noopener">{esc(func_ref)}</a>'
        if func_ref
        else ""
    )
    func_by_kind = {}
    for f in func_cfg:
        func_by_kind.setdefault(f["kind"], []).append(f)
    func_items = []  # (kind, label, detail, dot-colour) per KIND present
    for k in func_kinds_present:
        resis = sorted({s["resi"] for s in func_by_kind[k]})
        n = len(resis)
        det = f"{n} residue{'' if n == 1 else 's'} · chain " + ", ".join(str(r) for r in resis)
        func_items.append((k, _kl[k], det, brief_style.func_site_color(k)))

    def _funclist(items):
        return "".join(
            f'<li class="res func" data-func="{k}" style="--fc:{col}" role="button" '
            f'tabindex="0" aria-pressed="true"><span class="m">{esc(label)}</span>'
            f'<div class="d">{esc(det)}</div></li>'
            for k, label, det, col in items
        )

    _fref = f" · from{func_ref_txt}" if func_ref_txt else ""
    func_html = (
        (
            f'<p class="sec-label sub">Functional sites ({len(func_items)}{_fref})'
            " — toggle to show/hide</p>" + f'<ul class="reslist">{_funclist(func_items)}</ul>'
        )
        if func_items
        else ""
    )
    # single toggle CARD for the outlier domain: OFF by default (protein starts
    # uniformly pale), pressing it paints the domain its full-saturation identity
    # colour UNDER the residue/functional colours.
    dom_html = ""
    if has_full:
        _dspan = f"residues {s0}–{s1}" if (s0 and s1) else "the outlier domain"
        dom_html = (
            '<p class="sec-label sub">Outlier domain — toggle to show/hide</p>'
            f'<ul class="reslist"><li class="res dom" data-dom="1" '
            f'style="--fc:{focal_color}" role="button" tabindex="0" aria-pressed="true">'
            f'<span class="m">outlier domain</span>'
            f'<div class="d">{esc(_dspan)}</div></li></ul>'
        )
    # Plain-string template with %%TOKEN%% markers (NOT an f-string / .format) so
    # the brace-heavy inlined library, CSS, and JS need no escaping.
    template = """<!doctype html>
<meta charset="utf-8">
<title>%%TITLE%%</title>
<style>%%CSS%%</style>

<div class="wrap">
  <p class="eyebrow">interactive structure · outlier domain</p>
  <h1>%%TITLE%%</h1>
  <p class="lede">%%LEDE%%</p>
  <div class="provenance">
    %%CHIPS%%
  </div>

  <div class="viewer-wrap">
    <div id="viewer"%%VIEWER_ARIA%%></div>
    <div class="viewer-hint" aria-hidden="true">Drag to rotate, scroll to zoom</div>
  </div>
  <div class="controls">
    <button type="button" id="spin" class="btn" aria-pressed="false">spin</button>
    <button type="button" id="reset" class="btn">reset view</button>
    <button type="button" id="domainonly" class="btn" aria-pressed="false">domain only</button>
    <button type="button" id="darkdomain" class="btn" aria-pressed="false">dark mode</button>
    %%TOGGLE_CTRLS%%
  </div>
  %%HINT%%
  %%DOM_HTML%%
  %%FUNC_HTML%%
  %%SEQ_HTML%%
  %%STRUCT_HTML%%

  <p class="foot"><b>Frame:</b> residue numbers are the protein's own chain numbering
  (%%OG%% %%DOM%%). %%SEQ_C_CAP%% = sequence-divergent at a near-invariant column; %%STRUCT_C%% = backbone
  diverges from the family centroid; %%BOTH_C%% = both at once. Structure is an AlphaFold
  model; discount highlights in low-pLDDT regions. Self-contained (3Dmol.js + coordinates
  inlined).</p>
</div>

<script>%%LIB%%</script>
<script>
(function() {
  var PDB = %%PDB_JSON%%;
  var CFG = %%CFG_JSON%%;
  function init() {
    if (typeof $3Dmol === "undefined") { setTimeout(init, 60); return; }
    var viewer = $3Dmol.createViewer("viewer", {backgroundColor: "white"});
    var model = viewer.addModel(PDB, "pdb");
    function caOf(resi) {  // the CA atom of a residue (for drawing disulfide bonds)
      var a = model.selectedAtoms({resi: resi, atom: "CA"});
      return (a && a.length) ? a[0] : null;
    }
    // Per-residue visibility — all on initially, toggled by the cards/buttons.
    var shown = {};
    CFG.residues.forEach(function(r) { shown[r.resi] = true; });
    // functional sites — visibility per KIND (active/binding/disulfide), each toggled
    // by its own card; all on initially.
    var funcShown = {};
    if (CFG.func_sites) CFG.func_sites.forEach(function(f) { funcShown[f.kind] = true; });
    var domShown = true;  // colour the outlier domain (full-sat) — toggled by its card; on by default
    var darkDom = false;  // recolour the outlier domain dark grey — toggled by #darkdomain
    function paint(domainOnly) {
      // Outlier domain: pale off-white by default; its full-saturation identity colour
      // when its toggle card is on; near-black in dark mode. Painted BEFORE the residue
      // and functional colours, which are added on top.
      var domCol = darkDom ? "#33373d" : (domShown ? "%%CARTOON_DOMAIN%%" : "%%CARTOON_REST%%");
      viewer.setStyle({}, {});
      viewer.removeAllShapes();  // clear disulfide cylinders before repainting
      if (domainOnly && CFG.span) {
        viewer.setStyle({resi: CFG.span[0] + "-" + CFG.span[1]}, {cartoon: {color: domCol}});
      } else {
        viewer.setStyle({}, {cartoon: {color: "%%CARTOON_REST%%"}});
        if (CFG.span) viewer.setStyle({resi: CFG.span[0] + "-" + CFG.span[1]}, {cartoon: {color: domCol}});
      }
      CFG.residues.forEach(function(r) {
        if (!shown[r.resi]) return;
        // Backbone-only highlight (no sticks) for every residue class.
        viewer.addStyle({resi: r.resi}, {cartoon: {color: r.color}});
      });
      // Functional sites, coloured by KIND (active=red, binding=amber, disulfide=
      // green) on the BACKBONE only (cartoon, no sticks). Disulfide-bonded
      // cysteines are joined by a dashed bond cylinder.
      if (CFG.func_sites) {
        CFG.func_sites.forEach(function(f) {
          if (!funcShown[f.kind]) return;
          viewer.addStyle({resi: f.resi}, {cartoon: {color: f.color}});
        });
        var drawn = {};
        CFG.func_sites.forEach(function(f) {
          if (f.kind !== "disulfide" || !f.partner || !funcShown[f.kind]) return;
          var lo = Math.min(f.resi, f.partner), hi = Math.max(f.resi, f.partner);
          if (drawn[lo + "-" + hi]) return; drawn[lo + "-" + hi] = 1;
          var a = caOf(f.resi), b = caOf(f.partner);
          if (a && b) viewer.addCylinder({start: {x: a.x, y: a.y, z: a.z},
            end: {x: b.x, y: b.y, z: b.z}, radius: 0.15, dashed: true,
            fromCap: 2, toCap: 2, color: f.color});
        });
      }
      viewer.render();
    }
    paint(false);
    viewer.zoomTo();
    viewer.render();
    var spinning = false, donly = false;
    document.getElementById("spin").onclick = function() {
      spinning = !spinning; this.setAttribute("aria-pressed", spinning);
      viewer.spin(spinning ? "y" : false);
    };
    document.getElementById("reset").onclick = function() { viewer.zoomTo(); viewer.render(); };
    document.getElementById("domainonly").onclick = function() {
      donly = !donly; this.setAttribute("aria-pressed", donly);
      paint(donly); viewer.zoomTo(CFG.span ? {resi: CFG.span[0] + "-" + CFG.span[1]} : {}); viewer.render();
    };
    document.getElementById("darkdomain").onclick = function() {
      darkDom = !darkDom; this.setAttribute("aria-pressed", darkDom); paint(donly);
    };
    // Card toggles: click (or Enter/Space) a card to show/hide it in the scene. A card
    // is a residue (data-resi → shown[resi]), a functional-site KIND (data-func →
    // funcShown[kind]), or the outlier domain (data-dom → domShown); all drive paint().
    var cards = document.querySelectorAll(".res");
    function setCard(el, on) { el.setAttribute("aria-pressed", on); el.classList.toggle("off", !on); }
    function cardOn(el) {
      if (el.hasAttribute("data-resi")) return !!shown[+el.getAttribute("data-resi")];
      if (el.hasAttribute("data-func")) return !!funcShown[el.getAttribute("data-func")];
      return domShown;  // data-dom
    }
    function syncCards() {
      Array.prototype.forEach.call(cards, function(el) { setCard(el, cardOn(el)); });
    }
    Array.prototype.forEach.call(cards, function(el) {
      function toggle() {
        if (el.hasAttribute("data-resi")) {
          var ri = +el.getAttribute("data-resi"); shown[ri] = !shown[ri];
        } else if (el.hasAttribute("data-func")) {
          var k = el.getAttribute("data-func"); funcShown[k] = !funcShown[k];
        } else {
          domShown = !domShown;  // data-dom
        }
        setCard(el, cardOn(el)); paint(donly);
      }
      el.addEventListener("click", toggle);
      el.addEventListener("keydown", function(e) {
        if (e.key === "Enter" || e.key === " ") { e.preventDefault(); toggle(); }
      });
    });
    function setAll(on) {
      CFG.residues.forEach(function(r) { shown[r.resi] = on; });
      Object.keys(funcShown).forEach(function(k) { funcShown[k] = on; });
      domShown = on;
      syncCards(); paint(donly);
    }
    var allon = document.getElementById("allon"), alloff = document.getElementById("alloff");
    if (allon) allon.onclick = function() { setAll(true); };
    if (alloff) alloff.onclick = function() { setAll(false); };
  }
  init();
})();
</script>
"""
    _css = CSS.replace("%%ROOT%%", brief_style.root_css(style, embed_fonts=False))
    # The WebGL canvas has no intrinsic text alternative; in accessible mode give it
    # a role + label pointing at the residue lists below, which carry the same data
    # as text (WCAG 1.1.1). Omitted for default/arcadia (output unchanged).
    viewer_aria = (
        f' role="img" aria-label="Interactive 3D cartoon model of the {esc(protein)}; '
        f"the outlier domain is tinted and its divergent residues are colour-marked. "
        f'The same residues are listed as text below."'
        if brief_style.is_accessible(style)
        else ""
    )
    return (
        template.replace("%%CSS%%", _css)
        .replace("%%VIEWER_ARIA%%", viewer_aria)
        .replace("%%CARTOON_DOMAIN%%", focal_color)
        .replace("%%CARTOON_REST%%", rest_pale)
        .replace("%%TITLE%%", title)
        .replace("%%LEDE%%", lede)
        .replace("%%CHIPS%%", "\n    ".join(chips))
        .replace("%%TOGGLE_CTRLS%%", toggle_ctrls)
        .replace("%%DOM_HTML%%", dom_html)
        .replace("%%FUNC_HTML%%", func_html)
        .replace("%%HINT%%", hint)
        .replace("%%SEQ_HTML%%", seq_html)
        .replace("%%STRUCT_HTML%%", struct_html)
        .replace("%%OG%%", esc(og))
        .replace("%%DOM%%", esc(dom))
        .replace("%%SEQ_C_CAP%%", seq_c.capitalize())
        .replace("%%STRUCT_C%%", struct_c)
        .replace("%%BOTH_C%%", both_c)
        .replace("%%PDB_JSON%%", json.dumps(pdb_text))
        .replace("%%CFG_JSON%%", json.dumps(cfg))
        .replace("%%LIB%%", lib_js)
    )


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--pdb", required=True, help="PDB file (full-protein or sliced domain)")
    ap.add_argument(
        "--lib",
        default="scripts/assets/3Dmol-min.js",
        help="path to an inlined 3Dmol-min.js (download once from 3dmol.org/build/)",
    )
    ap.add_argument(
        "--domain-span",
        type=int,
        nargs=2,
        metavar=("START", "END"),
        help="chain residue range of the outlier domain (tinted teal)",
    )
    ap.add_argument("--divergence", help="analyze_domain_divergence JSON (red residues)")
    ap.add_argument("--structure", help="analyze_structural_divergence JSON (amber residues)")
    ap.add_argument("--detail", help="get_domain_detail JSON (title / provenance)")
    ap.add_argument(
        "--highlight-threshold",
        type=float,
        default=0.95,
        help="conservation cutoff for a near-invariant break to be drawn red",
    )
    ap.add_argument("--out", default="structure_viewer.html")
    ap.add_argument(
        "--style",
        default="default",
        choices=("default", "arcadia", "arcadia_accessible"),
        help="visual style: `default` (legacy), `arcadia` (Arcadia brand palette), "
        "or `arcadia_accessible` (arcadia re-tuned to WCAG 2.1 AA).",
    )
    args = ap.parse_args()

    lib_path = Path(args.lib)
    if not lib_path.exists():
        raise SystemExit(
            f"3Dmol library not found at {lib_path}. Download it once with:\n"
            "  curl -sL https://3dmol.org/build/3Dmol-min.js -o scripts/assets/3Dmol-min.js"
        )
    pdb_text = Path(args.pdb).read_text()
    lib_js = lib_path.read_text()
    div = json.loads(Path(args.divergence).read_text()) if args.divergence else None
    struct = json.loads(Path(args.structure).read_text()) if args.structure else None
    detail = json.loads(Path(args.detail).read_text()) if args.detail else None

    seq_hl = _seq_highlights(div, args.highlight_threshold) if div else []
    struct_hl = _struct_highlights(struct) if struct else []
    html_out = build(
        pdb_text,
        lib_js,
        span=args.domain_span,
        seq_hl=seq_hl,
        struct_hl=struct_hl,
        detail=detail,
        style=args.style,
    )
    html_out = brief_style.finalize_standalone(html_out, args.style)
    Path(args.out).write_text(html_out, encoding="utf-8")
    print(
        f"wrote {args.out}  ({len(seq_hl)} red + {len(struct_hl)} amber residues; "
        f"{len(html_out)//1024} KB self-contained)"
    )
    print("Publish via the Artifact flow for a shareable interactive viewer.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
