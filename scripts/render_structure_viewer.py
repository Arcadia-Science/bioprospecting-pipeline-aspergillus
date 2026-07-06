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
  .controls{display:flex;gap:8px;margin:14px 0 0}
  .btn{font-family:var(--mono);font-size:12px;padding:6px 13px;border:1px solid var(--line);background:var(--card);color:var(--ink-soft);border-radius:6px;cursor:pointer}
  .btn:hover{border-color:var(--teal);color:var(--teal-deep)}
  .btn[aria-pressed="true"]{background:var(--teal-soft);border-color:var(--teal);color:var(--teal-deep);font-weight:600}
  .btn:focus-visible{outline:2px solid var(--teal);outline-offset:2px}
  .legend{display:flex;flex-wrap:wrap;gap:18px;font-size:13px;color:var(--ink-soft);margin:16px 0 0}
  .lg{display:inline-flex;align-items:center;gap:8px}
  .dot{width:14px;height:14px;border-radius:3px;border:1px solid var(--line)}
  .hint{font-size:12.5px;color:var(--ink-faint);margin:12px 0 0}
  .sec-label{font-family:var(--mono);font-size:11px;letter-spacing:.12em;text-transform:uppercase;color:var(--ink-faint);margin:34px 0 10px;font-weight:600}
  .reslist{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));gap:10px;list-style:none;padding:0;margin:0}
  .res{position:relative;background:var(--card);border:1px solid var(--line);border-radius:8px;padding:10px 13px 10px 30px;font-size:13px;cursor:pointer;user-select:none;transition:opacity .12s,border-color .12s}
  .res:hover{border-color:var(--teal)}
  .res:focus-visible{outline:2px solid var(--teal);outline-offset:2px}
  .res::before{content:"";position:absolute;left:11px;top:13px;width:11px;height:11px;border-radius:3px;border:1px solid var(--line)}
  .res.seq::before{background:var(--neg)} .res.struct::before{background:var(--amber)} .res.both::before{background:var(--violet)}
  .res.off{opacity:.42;border-style:dashed}
  .res.off::before{background:transparent !important}
  .res .m{font-family:var(--mono);font-weight:600}
  .res.seq .m{color:var(--neg)} .res.struct .m{color:var(--amber)} .res.both .m{color:var(--violet)}
  .res .d{color:var(--ink-faint);font-size:12px;margin-top:3px}
  .foot{margin-top:34px;padding-top:18px;border-top:1px solid var(--line);font-size:12.5px;color:var(--ink-faint);line-height:1.6}
  .foot b{color:var(--ink-soft)}
"""


#: 3D / chip colour per residue class (sequence break, structural, or both).
COLORS = {"seq": "#c33149", "struct": "#cc7a1f", "both": "#7b3fa0"}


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
        det = f"col {p.get('alignment_col')} · {round((p.get('conservation') or 0) * 100)}% conserved"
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
        det = (f"Cα {float(dev):.1f} Å off-centroid"
               f"{f' · pLDDT {pl}' if pl is not None else ''}") if dev is not None else "structurally divergent"
        out.append((cr, f"chain {cr}", det))
    return out


def build(pdb_text: str, lib_js: str, *, span, seq_hl, struct_hl, detail, style="default") -> str:
    pal = brief_style.palette(style)
    # residue-class marker colours (also used for the CSS chips via --neg/--amber/--violet).
    colors = {"seq": pal["mark_seq"], "struct": pal["mark_struct"], "both": pal["mark_both"]}
    d = detail or {}
    acc = d.get("accession", "")
    organism = d.get("organism", "")
    protein = (d.get("protein_name", "") or "").split("(")[0].strip() or "protein"
    og, dom = d.get("og", ""), d.get("domain", "")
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
    seq_items = [(r, "both" if r in both_set else "seq", m,
                  det + (" · also structurally divergent" if r in both_set else ""))
                 for r, m, det in seq_hl]
    struct_items = [(r, "struct", m, det) for r, m, det in struct_hl if r not in seq_set]
    # All highlighted residues are shown on the cartoon/backbone only (no
    # sticks): the colour marks the position; sticks added side-chain clutter
    # without adding information for either the sequence or structural class.
    residues_cfg = [{"resi": r, "color": colors[k]} for r, k, _, _ in seq_items + struct_items]

    chips = [f"<span class='tag'><b>{esc(acc)}</b>{' · ' + esc(organism) if organism else ''}</span>"]
    if og:
        chips.append(f"<span class='tag'>{esc(og)} · {esc(dom)}"
                     + (f" · domain chain <b>{s0}–{s1}</b>" if s0 else "") + "</span>")
    if plddt is not None:
        chips.append(f"<span class='tag ok'>model pLDDT <b>{plddt:.1f}</b></span>")

    def _reslist(items):
        return "".join(
            f'<li class="res {k}" data-resi="{r}" role="button" tabindex="0" aria-pressed="true">'
            f'<span class="m">{esc(m)}</span><div class="d">{esc(det)}</div></li>'
            for r, k, m, det in items)
    seq_html = (f'<p class="sec-label">Sequence near-invariant breaks ({len(seq_items)})</p>'
                f'<ul class="reslist">{_reslist(seq_items)}</ul>') if seq_items else ""
    struct_html = (f'<p class="sec-label">Structurally divergent ({len(struct_items)})</p>'
                   f'<ul class="reslist">{_reslist(struct_items)}</ul>') if struct_items else ""
    has_residues = bool(residues_cfg)
    both_legend = ('<span class="lg"><span class="dot" style="background:#7b3fa0"></span> '
                   'sequence + structural</span>') if both_set else ""
    toggle_ctrls = ('<button type="button" id="allon" class="btn">show all</button>'
                    '<button type="button" id="alloff" class="btn">hide all</button>') if has_residues else ""
    hint = ('<p class="hint">Drag to rotate, scroll to zoom · '
            'click any residue below to toggle it in the structure.</p>') if has_residues else ""

    title = f"{esc(organism) or esc(acc)} {esc(protein)} — outlier domain in 3D"
    has_full = s0 is not None and s1 is not None
    lede = ("The protein in cartoon; the outlier domain tinted teal, and the promising "
            "residues highlighted on the backbone — sequence near-invariant breaks in red, "
            "structurally-divergent positions in amber, and positions that are both in "
            "violet. Drag to rotate; click a residue to isolate it."
            if (seq_hl or struct_hl) else
            "The protein in cartoon; the outlier domain tinted teal. Drag to rotate.")

    cfg = {
        "span": [s0, s1] if has_full else None,
        "residues": residues_cfg,
    }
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

  <div id="viewer"></div>
  <div class="controls">
    <button type="button" id="spin" class="btn" aria-pressed="false">spin</button>
    <button type="button" id="reset" class="btn">reset view</button>
    <button type="button" id="domainonly" class="btn" aria-pressed="false">domain only</button>
    %%TOGGLE_CTRLS%%
  </div>
  %%HINT%%
  <div class="legend">
    <span class="lg"><span class="dot" style="background:%%CARTOON_REST%%"></span> protein</span>
    <span class="lg"><span class="dot" style="background:%%CARTOON_DOMAIN%%"></span> outlier domain</span>
    <span class="lg"><span class="dot" style="background:#c33149"></span> sequence near-invariant break</span>
    <span class="lg"><span class="dot" style="background:#cc7a1f"></span> structurally divergent</span>
    %%BOTH_LEGEND%%
  </div>

  %%SEQ_HTML%%
  %%STRUCT_HTML%%

  <p class="foot"><b>Frame:</b> residue numbers are the protein's own chain numbering
  (%%OG%% %%DOM%%). Red = sequence-divergent at a near-invariant column; amber = backbone
  diverges from the family centroid; violet = both at once. Structure is an AlphaFold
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
    viewer.addModel(PDB, "pdb");
    // Per-residue visibility — all on initially, toggled by the cards/buttons.
    var shown = {};
    CFG.residues.forEach(function(r) { shown[r.resi] = true; });
    function paint(domainOnly) {
      viewer.setStyle({}, {});
      if (domainOnly && CFG.span) {
        viewer.setStyle({resi: CFG.span[0] + "-" + CFG.span[1]}, {cartoon: {color: "%%CARTOON_DOMAIN%%"}});
      } else {
        viewer.setStyle({}, {cartoon: {color: "%%CARTOON_REST%%"}});
        if (CFG.span) viewer.setStyle({resi: CFG.span[0] + "-" + CFG.span[1]}, {cartoon: {color: "%%CARTOON_DOMAIN%%"}});
      }
      CFG.residues.forEach(function(r) {
        if (!shown[r.resi]) return;
        // Backbone-only highlight (no sticks) for every residue class.
        viewer.addStyle({resi: r.resi}, {cartoon: {color: r.color}});
      });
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
    // Residue toggles: click (or Enter/Space) a card to show/hide that residue.
    var cards = document.querySelectorAll(".res[data-resi]");
    function setCard(el, on) { el.setAttribute("aria-pressed", on); el.classList.toggle("off", !on); }
    function syncCards() {
      Array.prototype.forEach.call(cards, function(el) {
        setCard(el, !!shown[+el.getAttribute("data-resi")]);
      });
    }
    Array.prototype.forEach.call(cards, function(el) {
      function toggle() {
        var ri = +el.getAttribute("data-resi");
        shown[ri] = !shown[ri]; setCard(el, shown[ri]); paint(donly);
      }
      el.addEventListener("click", toggle);
      el.addEventListener("keydown", function(e) {
        if (e.key === "Enter" || e.key === " ") { e.preventDefault(); toggle(); }
      });
    });
    function setAll(on) {
      CFG.residues.forEach(function(r) { shown[r.resi] = on; });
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
    return (template
            .replace("%%CSS%%", _css)
            .replace("%%CARTOON_DOMAIN%%", pal["cartoon_domain"])
            .replace("%%CARTOON_REST%%", pal["cartoon_rest"])
            .replace("%%TITLE%%", title)
            .replace("%%LEDE%%", lede)
            .replace("%%CHIPS%%", "\n    ".join(chips))
            .replace("%%TOGGLE_CTRLS%%", toggle_ctrls)
            .replace("%%HINT%%", hint)
            .replace("%%BOTH_LEGEND%%", both_legend)
            .replace("%%SEQ_HTML%%", seq_html)
            .replace("%%STRUCT_HTML%%", struct_html)
            .replace("%%OG%%", esc(og))
            .replace("%%DOM%%", esc(dom))
            .replace("%%PDB_JSON%%", json.dumps(pdb_text))
            .replace("%%CFG_JSON%%", json.dumps(cfg))
            .replace("%%LIB%%", lib_js))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--pdb", required=True, help="PDB file (full-protein or sliced domain)")
    ap.add_argument("--lib", default="scripts/assets/3Dmol-min.js",
                    help="path to an inlined 3Dmol-min.js (download once from 3dmol.org/build/)")
    ap.add_argument("--domain-span", type=int, nargs=2, metavar=("START", "END"),
                    help="chain residue range of the outlier domain (tinted teal)")
    ap.add_argument("--divergence", help="analyze_domain_divergence JSON (red residues)")
    ap.add_argument("--structure", help="analyze_structural_divergence JSON (amber residues)")
    ap.add_argument("--detail", help="get_domain_detail JSON (title / provenance)")
    ap.add_argument("--highlight-threshold", type=float, default=0.95,
                    help="conservation cutoff for a near-invariant break to be drawn red")
    ap.add_argument("--out", default="structure_viewer.html")
    ap.add_argument("--style", default="default", choices=("default", "arcadia"),
                    help="visual style: `default` (legacy) or `arcadia` (Arcadia brand palette).")
    args = ap.parse_args()

    lib_path = Path(args.lib)
    if not lib_path.exists():
        raise SystemExit(
            f"3Dmol library not found at {lib_path}. Download it once with:\n"
            "  curl -sL https://3dmol.org/build/3Dmol-min.js -o scripts/assets/3Dmol-min.js")
    pdb_text = Path(args.pdb).read_text()
    lib_js = lib_path.read_text()
    div = json.loads(Path(args.divergence).read_text()) if args.divergence else None
    struct = json.loads(Path(args.structure).read_text()) if args.structure else None
    detail = json.loads(Path(args.detail).read_text()) if args.detail else None

    seq_hl = _seq_highlights(div, args.highlight_threshold) if div else []
    struct_hl = _struct_highlights(struct) if struct else []
    html_out = build(pdb_text, lib_js, span=args.domain_span,
                     seq_hl=seq_hl, struct_hl=struct_hl, detail=detail, style=args.style)
    Path(args.out).write_text(html_out, encoding="utf-8")
    print(f"wrote {args.out}  ({len(seq_hl)} red + {len(struct_hl)} amber residues; "
          f"{len(html_out)//1024} KB self-contained)")
    print("Publish via the Artifact flow for a shareable interactive viewer.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
