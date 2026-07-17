#!/usr/bin/env python3
"""Render a self-contained INTERACTIVE 3D viewer of a per-OG full-protein
structural alignment.

All members are pre-superposed (in a common frame — see
`lib/og_structural_alignment.py`) and loaded as separate 3Dmol models. Every
annotated domain is coloured by the SAME palette the 2D architecture plots use
(`brief_style.domain_colors`), so the domain arrangement of each protein is
visible. The focal protein is opaque with its divergent residues highlighted;
comparators are translucent and can be shown/hidden individually via checkboxes.

Inputs are pre-superposed PDB text per member, so the JS just `addModel`s each —
no matrix maths client-side. Pairs with the candidate brief (embedded as a
second viewer) and the divergence figure.
"""

from __future__ import annotations
import argparse
import html
import json
from pathlib import Path

import brief_style

esc = lambda x: html.escape(str(x))  # noqa: E731


def build(
    members: list[dict],
    *,
    lib_js: str,
    focal_accession: str,
    reference_accession: str = "",
    style: str = "default",
    bundle_url: str | None = None,
    og: str = "",
    domain: str = "",
    focal_domain: str = "",
) -> str:
    """`members`: list of dicts, each
        {accession, pdb_text (PRE-superposed), tm_to_reference, mean_plddt,
         domains: [{label, start, end}], highlights: [{resi, cls}]}
    `focal_accession` marks the opaque, residue-highlighted model; the rest are
    translucent comparators with per-model show/hide checkboxes.
    `focal_domain` (base label, e.g. `domain1`): when set, the members were
    superposed ON this domain, so a "show non-focal domains" toggle lets the reader
    collapse each chain to just its focal domain for a clean focal-only overlay."""
    pal = brief_style.palette(style)
    all_labels = [d["label"] for m in members for d in m.get("domains", [])]
    dcolors = brief_style.domain_colors(all_labels, style)  # base label -> hex
    mark = {"seq": pal["mark_seq"], "struct": pal["mark_struct"], "both": pal["mark_both"]}

    # focal first, then comparators by descending TM to the reference
    def _order(m):
        return (0 if m["accession"] == focal_accession else 1, -m.get("tm_to_reference", 0))

    members = sorted(members, key=_order)

    pdbs, cfg_models = [], []
    for m in members:
        pdbs.append(m["pdb_text"])
        is_focal = m["accession"] == focal_accession
        cfg_models.append(
            {
                "accession": m["accession"],
                "is_focal": is_focal,
                "is_reference": m["accession"] == reference_accession,
                "tm": round(float(m.get("tm_to_reference", 0)), 3),
                "domains": [
                    {
                        "start": int(d["start"]),
                        "end": int(d["end"]),
                        "label": brief_style.base_domain(d["label"]),
                        "color": dcolors.get(brief_style.base_domain(d["label"]), pal["ink-faint"]),
                    }
                    for d in m.get("domains", [])
                ],
                "highlights": [
                    {"resi": int(h["resi"]), "cls": h["cls"]}
                    for h in (m.get("highlights", []) if is_focal else [])
                ],
            }
        )
    cfg = {
        "models": cfg_models,
        "mark": mark,
        "focal_domain": focal_domain,
        "comparator_color": pal["ink-faint"],
        "focal_base": pal["slate"],
    }

    # per-model checkboxes (all shown by default). The focal protein is listed too
    # so it can be toggled on/off, but marked `data-focal` so "show/hide all"
    # (which acts on comparators) leaves it alone. Focal is model 0 → listed first,
    # and its TM to the reference is surfaced here like every other member's.
    boxes = []
    for i, m in enumerate(cfg_models):
        if m["is_focal"]:
            boxes.append(
                f"<label class='cbx focal-cbx'><input type='checkbox' data-model='{i}' "
                f"data-focal checked> {esc(m['accession'])} "
                f"<span class='tm'>TM {m['tm']} · focal</span></label>"
            )
        else:
            tag = " · ref" if m["is_reference"] else ""
            boxes.append(
                f"<label class='cbx'><input type='checkbox' data-model='{i}' checked> "
                f"{esc(m['accession'])} <span class='tm'>TM {m['tm']}{tag}</span></label>"
            )
    checkboxes = "\n    ".join(boxes)

    # domain-colour legend (matches the 2D architecture plots); tag the one the
    # report is focused on with "(focal)" so it's clear which domain is the subject.
    _foc = brief_style.base_domain(focal_domain) if focal_domain else ""
    legend = "\n    ".join(
        f"<span class='lg'><span class='dot' style='background:{c}'></span>{esc(b)}"
        + (
            "<span style='margin-left:5px;font-weight:600;color:var(--ink)'>(focal)</span>"
            if b == _foc
            else ""
        )
        + "</span>"
        for b, c in dcolors.items()
    )
    dl = (
        (
            f"<a class='dl' href='{esc(bundle_url)}' download='{esc(og)}_superposed.tar.gz'>"
            f"↓ all {len(members)} superposed structures (PyMOL)</a>"
        )
        if bundle_url
        else ""
    )

    if focal_domain:
        title = f"{esc(og)} {esc(focal_domain)} — structural alignment (fit on {esc(focal_domain)})"
        lede = (
            f"All {len(members)} members that carry <b>{esc(focal_domain)}</b>, superposed "
            f"<b>on that domain</b> so its copies co-align regardless of the rest of the chain. "
            f"Focal <b>{esc(focal_accession)}</b> is opaque with its divergent residues "
            f"highlighted; comparators are translucent. Toggle any protein on/off — the "
            f"focal is listed first, tagged “focal”; “show/hide all” acts on the comparators. "
            f"Spin, reset, or hit “domain only” to collapse every chain to just {esc(focal_domain)}."
        )
    else:
        title = f"{esc(og)} {esc(domain)} — full-protein structural alignment"
        lede = (
            f"All {len(members)} structured members superposed on a common frame. "
            f"Focal <b>{esc(focal_accession)}</b> is opaque with its divergent residues "
            "highlighted; comparators are translucent. Toggle any protein on/off — the "
            "focal is listed first, tagged “focal”; “show/hide all” acts on the comparators. "
            "Spin or reset the view. Every annotated domain is coloured to match the architecture plots."
        )
    # Toolbar mirroring the single-protein viewer (section 4). IDs are prefixed `og-`
    # because the brief embeds BOTH viewers on one page — bare `spin`/`reset`/`domainonly`
    # would collide with section 4's buttons. "domain only" only applies when members were
    # fit on a focal domain. show/hide all act on the COMPARATOR proteins, not residues.
    domain_only_btn = (
        '<button type="button" id="og-domainonly" class="btn" aria-pressed="false">'
        "domain only</button>"
        if focal_domain
        else ""
    )
    controls = (
        '<button type="button" id="og-spin" class="btn" aria-pressed="false">spin</button>'
        '<button type="button" id="og-reset" class="btn">reset view</button>'
        + domain_only_btn
        + '<button type="button" id="og-darkdomain" class="btn" aria-pressed="false">'
        "dark mode</button>"
        '<button type="button" id="og-show-all" class="btn">show all</button>'
        '<button type="button" id="og-hide-all" class="btn">hide all</button>'
    )

    css = brief_style.root_css(style, embed_fonts=False) + _CSS
    return (
        _TEMPLATE.replace("%%CSS%%", css)
        .replace("%%TITLE%%", title)
        .replace("%%LEDE%%", lede)
        .replace("%%CONTROLS%%", controls)
        .replace("%%CHECKBOXES%%", checkboxes)
        .replace("%%LEGEND%%", legend)
        .replace("%%DOWNLOAD%%", dl)
        .replace("%%CFG_JSON%%", json.dumps(cfg))
        .replace("%%PDBS_JSON%%", json.dumps(pdbs))
        .replace("%%LIB%%", lib_js)
    )


_CSS = """
  body{margin:0;background:var(--paper);color:var(--ink);font-family:var(--sans);line-height:1.55}
  .wrap{max-width:820px;margin:0 auto;padding:24px}
  h1{font-family:var(--serif);font-weight:600;font-size:22px;margin:0 0 8px}
  .lede{font-size:14px;color:var(--ink-soft);margin:0 0 16px;max-width:64ch}
  #ogviewer{position:relative;width:100%;height:560px;border:1px solid var(--line);border-radius:12px;background:#fff;overflow:hidden}
  /* in-window interaction hint, top-left overlay (pointer-events off so it never
     blocks a drag); sits over the 3Dmol canvas rather than as a caption below */
  .viewer-wrap{position:relative}
  .viewer-hint{position:absolute;top:10px;left:12px;z-index:5;pointer-events:none;font-family:var(--mono);font-size:11px;color:var(--ink-soft);background:rgba(255,255,255,.82);border:1px solid var(--line);border-radius:6px;padding:3px 8px}
  .row{display:flex;flex-wrap:wrap;gap:14px;align-items:baseline;margin:14px 0 0}
  .legend,.comparators{display:flex;flex-wrap:wrap;gap:12px;font-size:12px;color:var(--ink-soft)}
  /* the domain-colour key boxed in a grey dashed line with a white fill (mirrors
     section 3's amino-acid legend) so it reads as one self-contained key */
  .key-box{display:inline-flex;flex-wrap:wrap;align-items:center;gap:8px 14px;background:var(--card);border:1px dashed rgba(120,122,128,.5);border-radius:8px;padding:6px 12px}
  .lg{display:inline-flex;align-items:center;gap:6px}
  .dot{width:13px;height:13px;border-radius:3px;border:1px solid var(--line)}
  .cbx{display:inline-flex;align-items:center;gap:6px;font-family:var(--mono);font-size:11.5px;cursor:pointer;color:var(--ink-soft)}
  .cbx .tm{color:var(--ink-faint)}
  .cbx.focal-cbx{font-weight:600;color:var(--ink)}
  .cbx.focal-cbx .tm{color:var(--figvar-ink,var(--figvar))}
  .controls{display:flex;flex-wrap:wrap;gap:8px;margin:14px 0 0}
  .btn{font-family:var(--mono);font-size:12px;padding:6px 13px;border:1px solid var(--line);background:var(--card);color:var(--ink-soft);border-radius:6px;cursor:pointer}
  .btn:hover{border-color:var(--teal);color:var(--teal-deep)}
  .btn[aria-pressed="true"]{background:var(--teal-soft);border-color:var(--teal);color:var(--teal-deep);font-weight:600}
  .btn:focus-visible{outline:2px solid var(--teal);outline-offset:2px}
  .sec-label{font-family:var(--mono);font-size:13px;letter-spacing:.11em;text-transform:uppercase;color:var(--ink-faint);margin:16px 0 6px;font-weight:600}
  .dl{font-family:var(--mono);font-size:12px;color:var(--teal);text-decoration:none;margin-left:auto}
  .dl:hover{text-decoration:underline}
  .hint{font-size:12px;color:var(--ink-faint);margin:10px 0 0}
"""

_TEMPLATE = """<!doctype html>
<meta charset="utf-8">
<title>%%TITLE%%</title>
<style>%%CSS%%</style>
<div class="wrap">
  <h1>%%TITLE%%</h1>
  <p class="lede">%%LEDE%%</p>
  <div class="viewer-wrap">
    <div id="ogviewer"></div>
    <div class="viewer-hint" aria-hidden="true">Drag to rotate, scroll to zoom</div>
  </div>
  <div class="controls">%%CONTROLS%%</div>
  <div class="row"><p class="sec-label" style="margin:0">domains</p>%%DOWNLOAD%%</div>
  <div class="legend">
    <span class="key-box">%%LEGEND%%</span>
  </div>
  <p class="sec-label sub">Proteins — toggle to show/hide (focal first)</p>
  <div class="comparators">
    %%CHECKBOXES%%
  </div>
</div>
<script>%%LIB%%</script>
<script>
(function(){
  const CFG = %%CFG_JSON%%, PDBS = %%PDBS_JSON%%;
  const el = document.getElementById("ogviewer");
  const V = $3Dmol.createViewer(el, {backgroundColor: "white"});
  PDBS.forEach(function(p){ V.addModel(p, "pdb"); });
  const shown = CFG.models.map(function(){ return true; });
  let showNonFocal = true;  // toggled by the "show non-focal domains" checkbox (focal-domain mode)
  let darkDom = false;      // toggled by #og-darkdomain — recolour the focal protein dark

  function paint(){
    V.setStyle({}, {});  // clear everything
    const domainMode = !!CFG.focal_domain;
    CFG.models.forEach(function(m, i){
      if (!shown[i]) return;
      const opacity = m.is_focal ? 1.0 : 0.45;
      // dark focal domain: recolour ONLY the focal protein's focal domain near-black
      // so its divergent-residue highlights stand out; the rest of that chain (and
      // all comparators) keep their normal colours.
      const focalDark = darkDom && m.is_focal;
      const domCol = function(d){
        return (focalDark && d.label === CFG.focal_domain) ? "#33373d" : d.color;
      };
      const base = m.is_focal ? CFG.focal_base : CFG.comparator_color;
      const focalRanges = m.domains.filter(function(d){ return d.label === CFG.focal_domain; });
      if (domainMode && !showNonFocal){
        // collapse each chain to just its focal domain (clean focal-only overlay)
        focalRanges.forEach(function(d){
          V.setStyle({model: i, resi: d.start + "-" + d.end},
                     {cartoon: {color: domCol(d), opacity: opacity}});
        });
      } else {
        V.setStyle({model: i}, {cartoon: {color: base, opacity: opacity}});    // full chain
        m.domains.forEach(function(d){                                          // colour each domain
          V.setStyle({model: i, resi: d.start + "-" + d.end},
                     {cartoon: {color: domCol(d), opacity: opacity}});
        });
      }
      if (m.is_focal){
        m.highlights.forEach(function(h){                                       // focal divergent residues
          V.addStyle({model: i, resi: h.resi}, {cartoon: {color: CFG.mark[h.cls] || CFG.mark.seq}});
        });
      }
    });
    V.render();
  }

  document.querySelectorAll(".cbx input[data-model]").forEach(function(cb){
    cb.addEventListener("change", function(){
      shown[parseInt(cb.getAttribute("data-model"), 10)] = cb.checked;
      paint();
    });
  });

  // Toolbar (ids prefixed og- so they don't clash with the section-4 viewer's buttons).
  const spinBtn = document.getElementById("og-spin");
  let spinning = false;
  if (spinBtn) spinBtn.addEventListener("click", function(){
    spinning = !spinning; spinBtn.setAttribute("aria-pressed", spinning);
    V.spin(spinning ? "y" : false);
  });
  const resetBtn = document.getElementById("og-reset");
  if (resetBtn) resetBtn.addEventListener("click", function(){ V.zoomTo(); V.render(); });
  const doBtn = document.getElementById("og-domainonly");
  if (doBtn) doBtn.addEventListener("click", function(){
    const now = doBtn.getAttribute("aria-pressed") !== "true";
    doBtn.setAttribute("aria-pressed", now);
    showNonFocal = !now;   // "domain only" pressed => hide non-focal domains
    paint();
  });
  const darkBtn = document.getElementById("og-darkdomain");
  if (darkBtn) darkBtn.addEventListener("click", function(){
    darkDom = !darkDom; darkBtn.setAttribute("aria-pressed", darkDom); paint();
  });
  // show/hide all act on the COMPARATOR proteins (their checkboxes), never the focal
  // protein or the residue highlights.
  function setAllComparators(on){
    document.querySelectorAll(".cbx input[data-model]:not([data-focal])").forEach(function(cb){
      cb.checked = on;
      shown[parseInt(cb.getAttribute("data-model"), 10)] = on;
    });
    paint();
  }
  const sa = document.getElementById("og-show-all"), ha = document.getElementById("og-hide-all");
  if (sa) sa.addEventListener("click", function(){ setAllComparators(true); });
  if (ha) ha.addEventListener("click", function(){ setAllComparators(false); });

  paint();
  V.zoomTo();
  V.render();
})();
</script>
"""


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("alignment_json", help="Artifact A (paths.og_structural_alignment) JSON")
    ap.add_argument(
        "--superposed-dir",
        required=True,
        help="dir of pre-superposed {accession}.pdb (from the bundle)",
    )
    ap.add_argument("--focal", required=True, help="focal accession")
    ap.add_argument(
        "--focal-domain",
        default="",
        help="base domain the members were fit on (enables the "
        "'show non-focal domains' toggle; e.g. domain1)",
    )
    ap.add_argument("--lib", default="scripts/assets/3Dmol-min.js")
    ap.add_argument(
        "--style", default="default", choices=("default", "arcadia", "arcadia_accessible")
    )
    ap.add_argument("--bundle-url", default=None)
    ap.add_argument("--out", default="og_alignment_viewer.html")
    args = ap.parse_args()

    rec = json.loads(Path(args.alignment_json).read_text())
    sup = Path(args.superposed_dir)
    members = []
    for m in rec["members"]:
        pdb = sup / f"{m['accession']}.pdb"
        if not pdb.exists():
            continue
        members.append({**m, "pdb_text": pdb.read_text(), "highlights": m.get("highlights", [])})
    html_out = build(
        members,
        lib_js=Path(args.lib).read_text(),
        focal_accession=args.focal,
        reference_accession=rec.get("reference_accession", ""),
        style=args.style,
        bundle_url=args.bundle_url,
        og=rec.get("orthogroup", ""),
        focal_domain=args.focal_domain,
    )
    html_out = brief_style.finalize_standalone(html_out, args.style)
    Path(args.out).write_text(html_out, encoding="utf-8")
    print(f"wrote {args.out} ({len(members)} models)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
