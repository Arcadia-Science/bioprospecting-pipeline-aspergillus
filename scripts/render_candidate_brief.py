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
      "evidence":  [ {"check": "Signature", "result": "physchem z=4.1, effect=0.03 ..."}, ... ],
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
import sys
from pathlib import Path

import brief_style

# Reuse the figure's design system + metric/toggle machinery (same scripts/ dir).
import render_divergence_figure as fig
import render_structure_viewer as sv
from asp_core import literature as lit
from asp_core.colors import Z_NEG_HEX, Z_POS_HEX, attr_fill_rgba, z_fill_rgba
from asp_core.thresholds import DRIVER_ATTR_SHARE_THRESHOLD, DRIVER_Z_THRESHOLD

esc = fig.esc


# --- brief-only post-processing: drift guard -------------------------------
# The brief embeds the figure / 3D-viewer / OG-alignment-viewer verbatim, then
# retints and relabels their spliced HTML/CSS by matching EXACT literal strings
# (see `_figure_block` / `_structure_block` / `_og_alignment_block`). If one of
# those shared renderers changes its wording or CSS, the matching `.replace()`
# here silently no-ops and the brief-only tweak just vanishes — no error. Each
# entry below is the OUTPUT of one such tweak; :func:`_verify_brief` checks they
# are all present in the finished page and WARNS (stderr) on any that are missing,
# turning silent drift into a loud, actionable signal. Keep in sync with the tweaks.
_FIG_MARKERS = [
    ("figure sections renumbered 2–5", "2 · Variable sites along the domain"),
    ("section-2 tick legend key", "Key:"),
    ("conservation bars greyed", ".cbar i{display:block;width:20px;background:var(--ink-faint)"),
    ("role chips greyed", ".role.charge{background:var(--line)"),
    (
        "zoom-track lifted (funnel/track grey unified)",
        ".track{position:relative;z-index:1;height:34px",
    ),
]
_VIEWER_MARKERS = [
    # the one brief-only transform left in _structure_block: the viewer's residue /
    # functional-site sub-headers are demoted from sec-label to the sec-sub caption.
    ("viewer sub-headers demoted", 'class="sec-sub" style="margin-top:22px"'),
]
_OGA_MARKERS = [
    ("OG protein cards", ".comparators{display:grid"),
    ("OG card off-state", ".cbx:has(input:not(:checked))"),
]


def _verify_brief(html: str, *, has_fig: bool, has_viewer: bool, has_oga: bool) -> None:
    """Warn on stderr if any brief-only post-process silently failed to apply
    (its output marker is absent → the embedded renderer's wording/CSS drifted)."""
    checks = (
        (_FIG_MARKERS if has_fig else [])
        + (_VIEWER_MARKERS if has_viewer else [])
        + (_OGA_MARKERS if has_oga else [])
    )
    missing = [name for name, marker in checks if marker not in html]
    if missing:
        print(
            "[render_candidate_brief] WARNING: brief-only post-process(es) did not apply "
            "— the embedded figure/viewer output likely drifted, so these edits were "
            "silently skipped: "
            + "; ".join(missing)
            + ". Re-check the matching literal in _figure_block/_structure_block/"
            "_og_alignment_block against the current renderer output.",
            file=sys.stderr,
        )


# Concordance pill styling. Two axes now: the pill is WHETHER a paper agrees, the
# dots beside it are HOW SPECIFICALLY it matches this finding. The retired v1
# `stance` vocabulary is not accepted — see `asp_core.literature.legacy_entry_error`.
#: Reader-facing gloss per verdict, shown on hover and in the section key. The
#: asp-core descriptions are developer-facing ("needs `family` in matched_on"), so
#: presentation wording lives here — but the SET is taken from
#: `asp_core.literature.CONCORDANCE`, and `_verdict_gloss` falls back to the
#: asp-core text if a new verdict ever lands without a gloss.
_VERDICT_GLOSS = {
    "SUPPORTS": "This paper independently backs the claim.",
    "CONTRADICTS": "This paper reports something incompatible with the claim.",
    "ORTHOGONAL": "Relevant to the system, but it says nothing about this claim.",
    "INSUFFICIENT": "It bears on the claim, but the evidence is too weak to call.",
}

#: What the scope tag means to a reader.
_SCOPE_GLOSS = {
    "family": "The verdict is about the protein family in general, often established "
    "in another organism. It does not corroborate this specific finding.",
    "finding": "The verdict is about this finding: this protein, this region, this taxon.",
}


def _verdict_gloss(verdict: str) -> str:
    return _VERDICT_GLOSS.get(verdict) or lit.CONCORDANCE.get(verdict, verdict)


def _lit_key() -> str:
    """The section key: what the dots, the pills and the scope tag mean.

    Three plain lines rather than a boxed table. Columns kept misaligning because
    the mark cells differ wildly in width (five dots versus four pills), so the
    marks sit inline at the start of each sentence and every line shares one left
    edge. No card either: this reads as explanatory prose, like the brief's other
    lead-ins.

    Visible text, not tooltips alone, so the meaning survives print, PDF and
    assistive tech. Built from the asp-core vocabularies so it cannot drift from
    what the validator enforces. Example marks are dimmed (`.eg`) and show all five
    dots filled, so a reader never mistakes the key for a live grade."""
    ladder = " · ".join(f"{g} {lit.specificity_label(g)}" for g in sorted(lit.SPECIFICITY_LEVELS))
    pills = "".join(
        f'<span class="stance {_CONCORDANCE_PILL[v][0]} eg" title="{esc(_verdict_gloss(v))}">'
        f"{_CONCORDANCE_PILL[v][1]}</span>"
        for v in lit.CONCORDANCE
        if v in _CONCORDANCE_PILL
    )
    return (
        '<p class="lit-key"><span class="spec eg">●●●●●</span> '
        f"<b>Specificity</b>, how precisely a paper matches this finding: {esc(ladder)}.</p>"
        f'<p class="lit-key">{pills} '
        "<b>Concordance</b>, whether it agrees with the claim named beneath it. "
        "Hover any label for its definition.</p>"
        '<p class="lit-key"><span class="scope-tag eg" '
        f'title="{esc(_SCOPE_GLOSS["family"])}">protein family</span> '
        f"<b>Scope</b>, {esc(_SCOPE_GLOSS['family'][0].lower() + _SCOPE_GLOSS['family'][1:])}</p>"
    )


_CONCORDANCE_PILL = {
    "SUPPORTS": ("supported", "SUPPORTS"),
    "CONTRADICTS": ("contra", "CONTRADICTS"),
    "ORTHOGONAL": ("orthogonal", "ORTHOGONAL"),
    "INSUFFICIENT": ("unclear", "INSUFFICIENT"),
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
  /* hero provenance rendered as one text line (not chips): mono identifiers in
     ink-soft, joined by a faint pipe; keeps the thin rule that delimits the hero. */
  .prov-line{font-family:var(--mono);font-size:12px;line-height:1.7;color:var(--ink-soft);margin:14px 0 0;padding:14px 0;border-top:1px solid var(--line);border-bottom:1px solid var(--line);text-align:center}
  .prov-line .prov-sep{color:var(--ink-faint)}
  .sec-label{font-family:var(--mono);font-size:13px;letter-spacing:.12em;text-transform:uppercase;color:var(--ink-faint);margin:44px 0 8px;font-weight:600}
  /* "Summary" banner: a top-level grouping heading (semantically <h2> after
     promotion, but styled like the h1 — big serif, sentence case) introducing the
     Evidence / Applied / Literature sub-sections beneath it. Two-class selector so
     it overrides the small mono .sec-label look without !important. */
  .sec-label.summary-head{font-family:var(--serif);font-size:24px;font-weight:600;letter-spacing:-.01em;text-transform:none;color:var(--ink);margin:34px 0 4px}
  /* tighten the gap between a banner (Summary / Domain details) and its first
     sub-header — the sub-header's default 44px top margin would otherwise leave a
     big void right under the banner. */
  .summary-head + .sec-label{margin-top:14px}
  /* max-width:none explicitly overrides the embedded figure/viewer CSS (which
     caps .sec-sub at 64ch) so section descriptions span the full column. */
  .sec-sub{font-size:14px;color:var(--ink-soft);margin:0 0 20px;max-width:none}
  /* physicochemical driver panel — two columns side by side. LEFT: every
     property as a coloured box (red=high, blue=low, hollow=within ±2 z) + a
     horizontal label + its z. RIGHT: the summary of properties that crossed the
     ±2 bar, each label coloured red/blue with an ↑/↓. */
  /* white card box around the physchem-driver content (the header sits outside,
     above it) — matches the evidence .panel look. */
  .pz-wrap{display:flex;gap:34px;flex-wrap:wrap;align-items:flex-start;margin:10px 0 14px;background:var(--card);border:1px solid var(--line);border-radius:12px;padding:22px 24px}
  /* LEFT block, far-left to right: greyscale legend (IF magnitude), red/blue legend
     (z direction), a column of split boxes, then a column of property names. The
     box and name columns are row-aligned by a shared fixed row height. */
  .pz-left{display:flex;gap:13px;align-items:stretch;min-width:280px}
  /* two vertical legends flank the boxes: greyscale (left, IF contribution) and
     red/blue (right, z direction). Caps wrap and centre for the longer labels. */
  .pz-legend{display:flex;flex-direction:column;align-items:center;gap:5px;flex:none;padding:2px 0}
  .pz-gradbar{width:12px;flex:1;min-height:64px;border-radius:3px;outline:1px solid var(--line);outline-offset:-1px;background:linear-gradient(to bottom,rgb(214,39,40) 0%,rgba(214,39,40,.10) 47%,rgba(31,119,180,.10) 53%,rgb(31,119,180) 100%)}
  .pz-gradbar-grey{width:12px;flex:1;min-height:64px;border-radius:3px;outline:1px solid var(--line);outline-offset:-1px;background:linear-gradient(to bottom,rgb(70,70,70) 0%,rgba(70,70,70,.08) 100%)}
  .pz-leg-cap{font-family:var(--mono);font-size:8.5px;letter-spacing:.05em;text-transform:uppercase;color:var(--ink-faint);text-align:center;max-width:56px;line-height:1.25}
  .pz-boxcol{display:flex;flex-direction:column;gap:5px;flex:none}
  .pz-namecol{display:flex;flex-direction:column;gap:5px;flex:1;min-width:120px}
  .pz-brow{height:16px;display:flex;align-items:center}
  .pz-nrow{height:16px;display:flex;align-items:center;font-family:var(--mono);font-size:11px;color:var(--ink-soft);white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
  .pz-box{width:15px;height:15px;border-radius:3px;outline:1.5px solid var(--line);outline-offset:-1px;flex:none}
  /* diagonally-split box: TOP-RIGHT triangle = univariate z, BOTTOM-LEFT = the
     IsolationForest attribution share (mirrors the gallery's split-square). */
  /* wrapper carries the hover tooltip (the box itself has overflow:hidden, which
     would clip a ::after). An instant styled tooltip, not the slow native title. */
  .pz-box-wrap{position:relative;display:inline-flex;flex:none;cursor:help}
  .pz-box-wrap:focus-visible{outline:2px solid var(--ink-faint);outline-offset:2px;border-radius:3px}
  .pz-box-wrap::after{content:attr(data-tip);position:absolute;left:50%;transform:translateX(-50%);top:calc(100% + 6px);z-index:60;width:max-content;background:var(--ink);color:#fff;font-family:var(--mono);font-size:10px;line-height:1.4;padding:5px 8px;border-radius:6px;box-shadow:0 6px 18px rgba(0,0,0,.22);opacity:0;visibility:hidden;transition:opacity .12s;pointer-events:none;white-space:nowrap}
  .pz-box-wrap:hover::after,.pz-box-wrap:focus-visible::after{opacity:1;visibility:visible}
  .pz-box-split{position:relative;width:15px;height:15px;border-radius:3px;outline:1.5px solid var(--line);outline-offset:-1px;flex:none;overflow:hidden}
  .pz-box-split .tri{position:absolute;inset:0}
  .pz-box-split .tri-tr{clip-path:polygon(0 0,100% 0,100% 100%)}
  .pz-box-split .tri-bl{clip-path:polygon(0 0,100% 100%,0 100%)}
  .pz-box-split .diag{position:absolute;inset:0;opacity:.5;background:linear-gradient(to top right,transparent calc(50% - .5px),var(--line) calc(50% - .5px),var(--line) calc(50% + .5px),transparent calc(50% + .5px))}
  /* threshold markers (mirror the gallery): white dot + dark ring, centred in each
     triangle, shown when that signal crosses the driver threshold. */
  .pz-box-split .drv-dot{position:absolute;width:3.5px;height:3.5px;border-radius:50%;background:#fff;box-shadow:0 0 0 .5px rgba(0,0,0,.6)}
  .pz-box-split .dot-tr{top:3px;right:3px}
  .pz-box-split .dot-bl{bottom:3px;left:3px}
  /* each row is [split box] [name]; the box's top-right carries the red/blue z
     direction, its bottom-left the greyscale attribution magnitude, and the exact
     z + IF values are on the box's hover tooltip. */
  .pz-right{flex:1 1 250px;min-width:250px}
  .pz-cap{font-family:var(--mono);font-size:10px;letter-spacing:.08em;text-transform:uppercase;color:var(--ink-faint);margin:0 0 9px}
  ul.pz-summary{margin:0;padding-left:0;list-style:none;font-size:13px;line-height:1.55}
  /* the ↑/↓ direction arrow IS the bullet: a hanging marker at the left, coloured
     to match the driver, with the text hung to its right */
  ul.pz-summary li{position:relative;margin:3px 0;padding-left:20px}
  .pz-arrow{position:absolute;left:0;top:0;font-weight:700;font-variant-numeric:tabular-nums}
  /* hover/focus tooltip: the one-line scientific gloss of what the property means */
  li.pz-hit{position:relative;cursor:help}
  li.pz-hit:focus-visible{outline:2px solid var(--ink-faint);outline-offset:2px;border-radius:2px}
  li.pz-hit::after{content:attr(data-desc);position:absolute;left:0;top:calc(100% + 5px);z-index:40;width:max-content;max-width:280px;background:var(--ink);color:#fff;font-size:11.5px;font-weight:400;line-height:1.45;padding:7px 10px;border-radius:7px;box-shadow:0 6px 18px rgba(0,0,0,.22);opacity:0;visibility:hidden;transition:opacity .12s;pointer-events:none}
  li.pz-hit:hover::after,li.pz-hit:focus-visible::after{opacity:1;visibility:visible}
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
  .rowlab.tam{color:var(--figvar-ink,var(--figvar));font-weight:600}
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
  /* All stance chips share ONE dark scheme (no colour-coded scale); a leading
     symbol distinguishes the category, and the text label is still present, so the
     meaning never rests on colour or the symbol alone (WCAG 1.4.1). Symbols:
     + supported, ++ confirmed, − contradicted, ? unclear, ○ novel/gap. */
  .stance{font-family:var(--mono);font-size:10.5px;letter-spacing:.06em;font-weight:600;padding:3px 8px;border-radius:4px;white-space:nowrap;background:var(--ink-soft);color:#fff}
  .stance::before{margin-right:5px;font-weight:700}
  .stance.supported::before{content:"+"}
  .stance.confirmed::before{content:"++"}
  .stance.contra::before{content:"\\2212"}
  .stance.unclear::before{content:"?"}
  .stance.orthogonal::before{content:"="}
  /* Specificity dots: shape + a text label in `title`/aria, never colour alone
     (WCAG 1.4.1), matching the pills' rule above. Monospace so the five slots
     stay aligned down the list and the grade is scannable. */
  .spec{font-family:var(--mono);font-size:12px;letter-spacing:.12em;color:var(--ink);white-space:nowrap;cursor:help}
  .spec .off{color:var(--line)}
  /* Section key: explanatory prose, not a card. Marks sit inline so every line
     shares one left edge, and `.eg` dims them so an example is never read as a
     live grade. */
  .lit-key{margin:0 0 6px;font-size:12px;color:var(--ink-soft);line-height:1.7}
  .lit-key .eg{opacity:.5}
  .lit-key .stance{cursor:help;margin-right:3px}
  .lit-key .scope-tag{margin-left:0;margin-right:3px}
  .lit-key .spec{margin-right:4px}
  .lit-novelty{font-size:13px;color:var(--ink-soft);margin:0 0 10px;padding:8px 11px;background:var(--card);border:1px dashed var(--line);border-radius:8px}
  .scope-tag{font-family:var(--mono);font-size:9.5px;letter-spacing:.06em;text-transform:uppercase;padding:2px 6px;border:1px solid var(--line);border-radius:4px;color:var(--ink-soft);margin-left:5px;white-space:nowrap}
  .ref-ev{font-size:12px;color:var(--ink-soft);font-style:italic;margin-top:3px}
  .ref-claim{font-size:11.5px;color:var(--ink-soft);font-family:var(--mono);margin-top:2px}
  ol.protocol{margin:0;padding:0;list-style:none;counter-reset:step;display:flex;flex-direction:column;gap:12px}
  ol.protocol li{counter-increment:step;position:relative;padding:14px 16px 14px 38px;background:var(--card);border:1px solid var(--line);border-radius:10px;font-size:14px;color:var(--ink-soft)}
  /* step number as plain text in the ink colour (no coloured circle behind it) */
  ol.protocol li::before{content:counter(step) ".";position:absolute;left:15px;top:14px;font-family:var(--mono);font-size:14px;font-weight:700;color:var(--ink)}
  ol.protocol li b{color:var(--ink)}
  /* caveats in their own white card, with body-sized text (matching the other
     sections) rather than the old small/faint fine-print. */
  ul.caveats{margin:10px 0 14px;padding:22px 24px;list-style:none;display:flex;flex-direction:column;gap:8px;background:var(--card);border:1px solid var(--line);border-radius:12px}
  ul.caveats li{position:relative;padding-left:20px;font-size:14px;line-height:1.55;color:var(--ink-soft)}
  ul.caveats li::before{content:"!";position:absolute;left:0;top:1px;font-family:var(--mono);font-weight:700;color:var(--gap)}
  .applied-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:12px}
  .applied-card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:16px 18px}
  .applied-card .d{font-family:var(--mono);font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--teal-deep);font-weight:600;margin:0 0 7px}
  .applied-card .n{font-size:13.5px;color:var(--ink-soft);margin:0}
  .foot{margin-top:40px;padding-top:18px;border-top:1px solid var(--line);font-size:12.5px;color:var(--ink-faint);line-height:1.6}
  .foot b{color:var(--ink-soft)} .foot .em{color:var(--ink-soft);font-style:italic}
  @media (max-width:560px){h1{font-size:25px}.rowlab{flex-basis:64px;font-size:11px}}
  /* jump-to nav + collapsible sections (built client-side by the TOC script).
     Inline card by default; floats into the left margin as a sticky sidebar on
     wide screens. The active section (scroll-spy) gets a teal left-accent. */
  .toc{margin:22px 0 6px}
  .toc-lbl{font-family:var(--mono);font-size:10px;letter-spacing:.14em;text-transform:uppercase;color:var(--ink-faint);margin:0 0 9px;font-weight:600}
  /* one column per banner group (Summary | Domain details) sitting side by side;
     each group's sub-sections are a plain vertical list. The groups wrap to stack
     when the container is narrow (e.g. the fixed sidebar). */
  /* flex gap does the spacing: column-gap between side-by-side groups (no vertical
     offset, so the two headers align at the top); row-gap only applies when the
     groups wrap/stack (narrow sidebar). Headers therefore need no top margin. */
  .toc-groups{display:flex;flex-wrap:wrap;gap:16px 44px}
  .toc-grp{flex:1 1 220px;min-width:0}
  .toc ul{list-style:none;margin:1px 0 0;padding:0}
  .toc a{display:block;border-radius:6px;color:var(--ink-soft);text-decoration:none;border-left:2px solid transparent;line-height:1.35;transition:background .12s,color .12s,border-color .12s}
  .toc a:hover{color:var(--ink)}
  .toc a.active{color:var(--ink);font-weight:600;border-left-color:var(--teal)}
  .toc-grp-h{font-family:var(--serif);font-size:14.5px;font-weight:600;color:var(--ink);padding:4px 10px}
  .toc-grp li a{font-size:12.5px;padding:3px 10px 3px 18px}
  @media (max-width:1299px){
    .toc{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:16px 22px}
    .toc a:hover,.toc a.active{background:var(--paper)}
  }
  @media (min-width:1300px){
    .toc{position:fixed;top:52px;left:max(16px,calc(50% - 632px));width:202px;max-height:calc(100vh - 90px);overflow-y:auto;margin:0}
    .toc a:hover,.toc a.active{background:var(--card)}
  }
  /* the heading text becomes a full-width toggle button; caret shows state */
  .sec-toggle{background:none;border:none;padding:0;margin:0;font:inherit;color:inherit;letter-spacing:inherit;text-transform:inherit;cursor:pointer;text-align:left;width:100%;display:inline-flex;align-items:baseline;justify-content:space-between;gap:12px}
  /* caret is a fixed size (matching the old banner arrows) rather than relative to
     the small sub-heading text. Only sub-headings are collapsible now. */
  .sec-toggle::after{content:"\\25be";font-size:20px;line-height:1;color:var(--ink-faint);flex:none;align-self:center}
  .sec-toggle[aria-expanded="false"]::after{content:"\\25b8"}
  .sec-toggle:focus-visible{outline:2px solid var(--teal);outline-offset:3px}
"""


# Client-side chrome: a "Jump to" nav (table of contents) + collapsible sections.
# Runs LAST (after the embedded viewer init scripts) and is purely additive — it
# reads the flat `.sec-label` headings inside `.wrap`, wraps each heading's text in
# a toggle <button> (keeping the <h2>/<h3> heading role for the outline), and hides
# a section's following siblings up to the next heading of the same-or-higher level
# (so a `.summary-head` banner collapses its whole group; a `.sec-label` sub collapses
# just itself). Sections start expanded. Jump links expand a collapsed target first.
_TOC_JS = """
<script>
(function(){
  function ready(fn){ if(document.readyState!=="loading") fn(); else document.addEventListener("DOMContentLoaded",fn); }
  ready(function(){
    var wrap=document.querySelector(".wrap"); if(!wrap) return;
    var heads=[].slice.call(wrap.children).filter(function(el){ return el.classList && el.classList.contains("sec-label"); });
    if(!heads.length) return;
    function lvl(h){ return h.classList.contains("summary-head")?1:2; }
    function slug(t){ return (t||"").toLowerCase().replace(/[^a-z0-9]+/g,"-").replace(/(^-|-$)/g,"").slice(0,48); }
    heads.forEach(function(h,i){ if(!h.id){ var s=slug(h.textContent); h.id="s"+i+(s?"-"+s:""); } });
    heads.forEach(function(h){
      if(lvl(h)===1) return;  // banners (Summary / Domain details) are NOT collapsible — no toggle/arrow
      var b=document.createElement("button"); b.type="button"; b.className="sec-toggle"; b.setAttribute("aria-expanded","true");
      var sp=document.createElement("span"); while(h.firstChild) sp.appendChild(h.firstChild); b.appendChild(sp);
      h.appendChild(b);
      b.addEventListener("click", function(){ toggle(h); });
    });
    function range(h){ var L=lvl(h),out=[],n=h.nextElementSibling; while(n){ if(n.classList && n.classList.contains("sec-label") && lvl(n)<=L) break; out.push(n); n=n.nextElementSibling; } return out; }
    function setC(h,c){
      var b=h.querySelector(".sec-toggle"); if(b) b.setAttribute("aria-expanded", c?"false":"true");
      range(h).forEach(function(el){
        el.style.display = c?"none":"";
        if(!c && el.classList && el.classList.contains("sec-label")){ var bb=el.querySelector(".sec-toggle"); if(bb) bb.setAttribute("aria-expanded","true"); }
      });
      if(!c){ try{ window.dispatchEvent(new Event("resize")); }catch(e){} }
    }
    function toggle(h){ var b=h.querySelector(".sec-toggle"); setC(h, !!(b && b.getAttribute("aria-expanded")==="true")); }
    var nav=document.createElement("nav"); nav.className="toc"; nav.setAttribute("aria-label","Section navigation");
    function txt(h){ return (h.textContent||"").trim(); }
    // group by banner: each level-1 heading opens a column with its level-2 items
    var parts=['<p class="toc-lbl">Jump to</p><div class="toc-groups">'], open=false;
    heads.forEach(function(h){
      if(lvl(h)===1){
        if(open) parts.push("</ul></div>");
        parts.push('<div class="toc-grp"><a class="toc-grp-h" href="#'+h.id+'">'+txt(h)+'</a><ul>');
        open=true;
      } else {
        parts.push('<li><a href="#'+h.id+'">'+txt(h)+'</a></li>');
      }
    });
    if(open) parts.push("</ul></div>");
    parts.push("</div>");
    nav.innerHTML=parts.join("");
    var hero=wrap.querySelector(".prov-line")||wrap.querySelector(".lede")||wrap.querySelector("h1");
    if(hero && hero.parentNode) hero.parentNode.insertBefore(nav, hero.nextSibling); else wrap.insertBefore(nav, wrap.firstChild);
    nav.addEventListener("click", function(e){
      var a=e.target.closest("a"); if(!a) return; e.preventDefault();
      var t=document.getElementById(a.getAttribute("href").slice(1)); if(!t) return;
      var p=t.previousElementSibling;
      while(p){ if(p.classList && p.classList.contains("summary-head")){ var pb=p.querySelector(".sec-toggle"); if(pb && pb.getAttribute("aria-expanded")==="false") setC(p,false); break; } p=p.previousElementSibling; }
      var tb=t.querySelector(".sec-toggle"); if(tb && tb.getAttribute("aria-expanded")==="false") setC(t,false);
      t.scrollIntoView({behavior:"smooth",block:"start"});
    });
    // scroll-spy: mark the TOC link of the section currently at the top of the view
    var links={}; heads.forEach(function(h){ links[h.id]=nav.querySelector('a[href="#'+h.id+'"]'); });
    function spy(){
      var best=null; heads.forEach(function(h){ if(h.getBoundingClientRect().top<=130) best=h; });
      heads.forEach(function(h){ var a=links[h.id]; if(a) a.classList.toggle("active", !!best && h.id===best.id); });
    }
    var tick=false;
    window.addEventListener("scroll", function(){ if(!tick){ tick=true; requestAnimationFrame(function(){ spy(); tick=false; }); } }, {passive:true});
    spy();
  });
})();
</script>
"""


def _hero(brief: dict, prov: list[str]) -> str:
    eyebrow = esc(brief.get("eyebrow", "candidate validation brief"))
    title = esc(brief.get("title", "Candidate brief"))
    thesis = esc(brief.get("thesis", ""))
    # Provenance as a single text line (identifiers joined by a faint pipe), not
    # boxed chips — the items already use `·` internally, so `|` separates them.
    sep = ' <span class="prov-sep">|</span> '
    line = sep.join(esc(p) for p in prov)
    lede = f'<p class="lede">{thesis}</p>' if thesis else ""
    provdiv = f'<p class="prov-line">{line}</p>' if line else ""
    return f'<p class="eyebrow">{eyebrow}</p>\n<h1>{title}</h1>\n{lede}\n{provdiv}'


def _pz_split_box(z, share) -> str:
    """One diagonally-split box, mirroring the gallery glyph. TOP-RIGHT = the marginal
    z (red higher, blue lower, opacity ramping with |z|) carries DIRECTION. BOTTOM-LEFT
    = the iForest attribution share as a GREYSCALE intensity (darker = larger share),
    carrying MAGNITUDE only (no direction). A small dot marks a triangle whose signal
    crosses the driver threshold (|z| >= 2 top-right, share >= 15% bottom-left).
    Fills + thresholds come from asp_core.colors so this matches the gallery exactly.
    Transparent only where the signal is absent; hover the box for exact values."""
    z_bg, z_dot = "transparent", ""
    if z is not None:
        z_bg = z_fill_rgba(z)
        if abs(z) >= DRIVER_Z_THRESHOLD:
            z_dot = '<span class="drv-dot dot-tr"></span>'
    a_bg, a_dot = "transparent", ""
    if share is not None and share > 0:
        a_bg = attr_fill_rgba(share)
        if share >= DRIVER_ATTR_SHARE_THRESHOLD:
            a_dot = '<span class="drv-dot dot-bl"></span>'
    zt = "z n/a" if z is None else f"z {z:+.2f}"
    it = "IF n/a" if share is None else f"IF {share * 100:.0f}% attribution"
    tip = f"{it} · {zt}"
    # Wrap the box so the hover tooltip lives on an OUTER element: .pz-box-split has
    # overflow:hidden (to clip the triangles), which would clip a ::after tooltip.
    return (
        f'<span class="pz-box-wrap" data-tip="{tip}" tabindex="0" aria-label="{tip}">'
        '<span class="pz-box-split">'
        f'<span class="tri tri-tr" style="background:{z_bg}"></span>'
        f'<span class="tri tri-bl" style="background:{a_bg}"></span>'
        f'<span class="diag"></span>{z_dot}{a_dot}</span>'
        "</span>"
    )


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
    return (
        '<p class="pz-cap go-head">Known gene ontology</p>'
        '<div class="go-body">' + "".join(blocks) + "</div>"
    )


def _phys_drivers(
    drivers: dict | None, go_terms: dict | None = None, pal: dict | None = None
) -> str:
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
    hi_clr = pal.get("phys_hi_text", Z_POS_HEX)
    lo_clr = pal.get("phys_lo_text", Z_NEG_HEX)
    na_clr = pal.get("ink_soft", "#556")  # no marginal z: neutral, never purple
    if not drivers:
        return ""
    items = [
        (v.get("label", ""), v.get("tip", ""), v.get("z"), v.get("attr_share"), v.get("desc", ""))
        for v in drivers.values()
    ]
    if not any(z is not None for _, _, z, _, _ in items):
        return ""
    have_attr = any(s is not None for _, _, _, s, _ in items)

    # Each row is just [split box] [property name]; the exact z and IF values are on
    # the box's hover tooltip. The box is flanked by two vertical legends: a GREYSCALE
    # key on the left (bottom-left triangle = IF contribution magnitude) and a red/blue
    # key on the right (top-right triangle = z direction relative to the orthogroup),
    # mirroring which corner each triangle occupies.
    box_col = "".join(
        f'<div class="pz-brow">{_pz_split_box(z, share)}</div>'
        for _label, _tip, z, share, _desc in items
    )
    name_col = "".join(f'<div class="pz-nrow">{esc(tip)}</div>' for _l, tip, _z, _s, _d in items)
    grey_legend = (
        '<div class="pz-legend">'
        '<span class="pz-leg-cap">100% of IF signal</span>'
        '<span class="pz-gradbar-grey" aria-hidden="true"></span>'
        '<span class="pz-leg-cap">0% of IF signal</span></div>'
    )
    rb_legend = (
        '<div class="pz-legend">'
        '<span class="pz-leg-cap">High for OG</span>'
        '<span class="pz-gradbar" aria-hidden="true"></span>'
        '<span class="pz-leg-cap">Low for OG</span></div>'
    )

    # "What made this domain an outlier" — rank by the iForest attribution when we
    # have it (the true driver signal), else by |z|. Each hit reports BOTH numbers
    # and flags multivariate-only drivers (strong attribution, not marginally extreme).
    def _is_hit(z, share):
        return (share is not None and share >= DRIVER_ATTR_SHARE_THRESHOLD) or (
            z is not None and abs(z) >= DRIVER_Z_THRESHOLD
        )

    ranked = sorted(
        (it for it in items if _is_hit(it[2], it[3])),
        key=lambda it: (-(it[3] or 0.0), -abs(it[2] or 0.0)),
    )
    hits = []
    for label, tip, z, share, desc in ranked:
        marginal = z is not None and abs(z) >= DRIVER_Z_THRESHOLD
        if z is None:
            clr, arrow = na_clr, "·"
        else:
            clr, arrow = (hi_clr, "↑") if z >= 0 else (lo_clr, "↓")
        zstr = "z n/a" if z is None else f"z={z:.2f}"
        ifstr = "" if share is None else f" · IF {share * 100:.0f}% of signal"
        mv = "" if marginal else " (multivariate-only)"
        tip_attr = f' class="pz-hit" tabindex="0" data-desc="{esc(desc)}"' if desc else ""
        hits.append(
            f'<li{tip_attr}><span class="pz-arrow" style="color:{clr}">{arrow}</span>'
            f'<b style="color:{clr}">{esc(label)}</b> {esc(tip)}: {zstr}{ifstr}{mv}</li>'
        )
    summary = (
        f'<ul class="pz-summary">{"".join(hits)}</ul>'
        if hits
        else '<p class="pz-none">No individual property crosses the ±2 z bar or the '
        "15% attribution bar — the physicochemical signal is distributed rather than "
        "driven by one property.</p>"
    )
    if have_attr:
        legend = (
            "Each box carries two signals. The <b>top-right triangle</b> is the univariate "
            "z-score (how unusual the property is on its own, red higher, blue lower, opacity "
            "ramping with |z|). The <b>bottom-left triangle</b> is the IsolationForest attribution "
            "(share of positive isolation-path-length attribution, not an additive anomaly-score "
            "contribution or a biochemical causal effect), shown as "
            "a greyscale intensity, darker = larger share. A dot marks a triangle that crosses the "
            "driver threshold (|z| &ge; 2, or 15% attribution). Hover any box for the exact values; "
            "the list at right ranks properties by that attribution."
        )
    else:
        legend = (
            "Each box shows how far the domain deviates from its orthogroup along one "
            "physicochemical axis (red higher, blue lower). Specific properties that "
            "contribute to this domain's outlier status are listed to the right."
        )
    return (
        '<p class="sec-label sub">1 · Physicochemical drivers</p>'
        f'<p class="sec-sub">{legend} Below the list are any known gene ontology terms '
        "related to this protein.</p>"
        '<div class="pz-wrap">'
        f'<div class="pz-left">{grey_legend}{rb_legend}'
        f'<div class="pz-boxcol">{box_col}</div>'
        f'<div class="pz-namecol">{name_col}</div></div>'
        f'<div class="pz-right"><p class="pz-cap">What made this domain an outlier</p>{summary}'
        f"{_go_block(go_terms)}</div>"
        "</div>"
    )


def _summary_head() -> str:
    """The 'Summary' banner — a big serif grouping heading (semantically <h2>) that
    introduces the Evidence / Applied potential / Literature sub-sections beneath it."""
    return '<p class="sec-label summary-head">Summary</p>'


def _domain_details_head() -> str:
    """The 'Domain details' banner — same big-serif <h2> style as `_summary_head`;
    groups the numbered analytical sub-sections (1 · Physicochemical drivers …
    9 · Caveats) that follow. Sentence case, matching the 'Summary' banner."""
    return '<p class="sec-label summary-head">Domain details</p>'


def _evidence(rows: list[dict], accessible: bool = False) -> str:
    if not rows:
        return ""
    # In accessible mode the row label is a <th scope="row"> so screen readers
    # announce it as the header for its value cell (WCAG 1.3.1); otherwise it stays
    # a plain <td class="k"> (byte-identical to before). Same `.k` class either way.
    kcell = '<th class="k" scope="row">{}</th>' if accessible else '<td class="k">{}</td>'
    body = "".join(
        f'<tr>{kcell.format(esc(r.get("check", "")))}'
        f'<td class="v">{r.get("result", "")}</td></tr>'
        for r in rows
    )
    return (
        '<p class="sec-label sub">Evidence</p>'
        f'<div class="panel"><table class="ev"><tbody>{body}</tbody></table></div>'
    )


def _figure_block(
    div: dict,
    detail: dict | None,
    highlight: float,
    initial: str,
    aln_path,
    slice_members,
    slice_pad,
    struct_cons,
    struct_div,
    style="default",
    func_sites=None,
    func_ref=None,
    protein_arch=None,
    slice_species=None,
    slice_groups=None,
):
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
    full = fig.build(
        div,
        detail,
        highlight,
        aln_path=aln_path,
        slice_members=slice_members,
        slice_pad=slice_pad,
        references=None,
        struct_cons=struct_cons,
        struct_div=struct_div,
        style=style,
        func_sites=func_sites,
        func_ref=func_ref,
        protein_arch=protein_arch,
        slice_species=slice_species,
        slice_groups=slice_groups,
    )
    css = full.split("<style>", 1)[1].split("</style>", 1)[0]
    body = full.split('<div class="wrap">', 1)[1]
    body = body[: body.rfind("</div>")]
    # The full-protein schematic now lives INSIDE the "1 ·" panel, so starting at
    # the "1 ·" sec-label captures it along with the rest of the figure body.
    start = body.find('<p class="sec-label">1 · ')
    end = body.find('<p class="sec-label">Net side-chain charge change')
    if end == -1:
        end = body.find('<p class="foot">')
    block = body[start:end] if start != -1 else body
    # Brief-only re-labelling: the figure's own "1·/2·/3·" sections slot into the
    # report's "Domain details" numbered list as <h3> sub-sections (2–5; physchem
    # drivers is 1, added by the brief). Full-length alignment gets its number 4.
    # The standalone figure/gallery call fig.build directly and are unaffected.
    # These mirror the figure's exact sec-labels — keep in sync if the figure's
    # wording changes.
    for old, new in (
        (
            '<p class="sec-label">1 · Variable sites along the domain</p>',
            '<p class="sec-label sub">2 · Variable sites along the domain</p>',
        ),
        (
            '<p class="sec-label">2 · Genus consensus vs. target</p>',
            '<p class="sec-label sub">3 · Genus consensus vs. target</p>',
        ),
        (
            '<p class="sec-label sub">Full length alignment</p>',
            '<p class="sec-label sub">4 · Full length alignment</p>',
        ),
        (
            '<p class="sec-label">3 · Near-invariant positions along the domain</p>',
            '<p class="sec-label sub">5 · Near-invariant positions along the domain</p>',
        ),
    ):
        block = block.replace(old, new)
    # Defensive: any remaining figure section label (e.g. the conditional
    # "Structural divergence") also becomes an <h3> sub under Domain details.
    block = block.replace('<p class="sec-label">', '<p class="sec-label sub">')
    # Section-2 grey cleanup (brief-only): the zoom funnel triangle and the
    # zoomed-domain track background are given the SAME grey as the full-protein
    # architecture bar (var(--line)) instead of the slightly-darker #d6dbd3, and the
    # focal-domain zoom outline becomes a SOLID line (the inline border-color still
    # tints it to the focal domain). Standalone figure/gallery keep the original look.
    line_hex = brief_style.palette(style)["line"]
    css = (
        css.replace("background:#d6dbd3", "background:var(--line)")
        .replace("border:2px dotted #c9cfc6", "border:2px solid #c9cfc6")
        # Funnel triangle extends DOWN to just above the zoom track (was a short
        # 20px stub high above it); it overflows its row so the track isn't pushed
        # down. z-index:1 on the track lifts it — and its flags/ticks/labels — above
        # the triangle so nothing hides behind it.
        .replace(
            ".zoom-svg{display:block;width:100%;height:20px}",
            ".zoom-svg{display:block;width:100%;height:100px;overflow:visible}",
        )
        .replace(
            ".track{position:relative;height:34px", ".track{position:relative;z-index:1;height:34px"
        )
    )
    block = block.replace('fill="#d6dbd3"', f'fill="{line_hex}"')
    # Add a small VISUAL key to the section-2 description (brief-only): little
    # vertical-line swatches in the real tick colours instead of naming them in
    # prose. var(--tick) (grey) = variable residue, var(--figvar) (the near-invariant
    # accent) = near-invariant site; both resolve per style so the swatches always
    # match the ticks (figvar is dark pink in accessible, pink in arcadia, amber in
    # default).
    _sw = (
        '<span style="display:inline-block;width:3px;height:0.95em;border-radius:1px;'
        'vertical-align:-0.12em;margin:0 5px 0 8px;background:{c}"></span>'
    )
    key = (
        " Key: "
        + _sw.format(c="var(--tick)")
        + " variable residue,"
        + _sw.format(c="var(--figvar)")
        + " near-invariant site."
    )
    block = block.replace("are labelled.", "are labelled." + key, 1)
    # When a domain has many variable sites, the near-invariant flag labels crowd and
    # overlap; raise the hovered one to the front (its opaque card bg then covers the
    # rest) so it can be read. Brief-only.
    css += "\n.flag:hover{z-index:20}"
    # Section-3 conservation bars: neutral grey instead of teal (green reserved for
    # domain colours). Brief-only; .cbar is figure-only so this is a clean swap.
    css = css.replace(
        ".cbar i{display:block;width:20px;background:var(--teal)",
        ".cbar i{display:block;width:20px;background:var(--ink-faint)",
    )
    # Section-4 (full-length alignment): drop the ↑ ruler marks for near-invariant
    # columns — they're already shown as bold coloured letters — and reword the
    # caption. The word "Bold" is coloured with the same near-invariant tone the
    # slice's .kcol letters use (var(--figvar-text)) so it demonstrates the cue.
    block = block.replace(
        "↑ marks all ", '<b style="color:var(--figvar-text)">Bold</b> letters mark the '
    ).replace("↑", "")
    # Use a HOLLOW diamond in the "coloured ◆ at the site" phrase (filled ◆ is
    # already overloaded for the functional-site rows/legend); brief-only.
    block = block.replace("coloured ◆ at the site", "coloured ◇ at the site")
    # Section-5 role chips (e.g. "SIDE-CHAIN SWAP", "+1 charge"): the new rule is a
    # neutral light-grey chip with standard ink text, instead of the per-category
    # red/amber fills. Both role classes (charge, arom) collapse to the same look.
    css = css.replace(
        ".role.charge{background:var(--neg-soft);color:var(--neg)}",
        ".role.charge{background:var(--line);color:var(--ink)}",
    ).replace(
        ".role.arom{background:var(--amber-soft);color:var(--amber-text)}",
        ".role.arom{background:var(--line);color:var(--ink)}",
    )
    # Section-4 (full-length alignment), brief-only: drop the "← outlier" tag on the
    # focal top row (the focal row is already obvious as the first/opaque one), and
    # hide the dashed bracket around the MIDDLE similarity band (transparent border
    # keeps every band's sequences aligned at the same x).
    block = block.replace(" ← outlier", "")
    css += ".sgroup.sg-mid .sgroup-box{border-color:transparent}"
    return css, block.strip()


def _mechanism(text: str) -> str:
    return (f'<p class="sec-sub" style="margin-top:20px">{text}</p>') if text else ""


def _literature(refs: list[dict], *, searched: list[dict] | None = None) -> str:
    """Literature concordance: novelty line, then one row per paper as
    `dots + pill + summary`, most specific first.

    Rejects v1 `stance` entries outright (they record no `matched_on`, so they
    cannot be graded) and refuses to render a hand-tuned grade — the whole point of
    deriving specificity is that the number cannot drift from the evidence."""
    if not refs:
        return ""
    problems = []
    for i, r in enumerate(refs):
        problems += [f"literature[{i}]: {m}" for m in lit.validate_brief_reference(r)]
    if problems:
        raise SystemExit("Literature entries are invalid:\n  " + "\n  ".join(problems))

    items = []
    for r in sorted(refs, key=lit.sort_key):
        grade = int(r["specificity"])
        dots = lit.specificity_dots(grade)
        filled, empty = dots.count("\u25cf"), dots.count("\u25cb")
        label = lit.specificity_label(grade)
        verdict = r.get("concordance")
        pill = ""
        if verdict:
            cls, text = _CONCORDANCE_PILL.get(verdict, ("unclear", esc(verdict)))
            gloss = _verdict_gloss(verdict)
            pill = (
                f'<span class="stance {cls}" title="{esc(gloss)}" '
                f'aria-label="{esc(text)}: {esc(gloss)}">{text}</span>'
            )
            # A family-scope verdict is about the protein family in general, often
            # established in another organism. Tag it so it cannot be read as
            # corroborating THIS finding — the reason the two scopes exist.
            if r.get("claim_scope") == "family":
                sgloss = _SCOPE_GLOSS["family"]
                pill += (
                    f'<span class="scope-tag" title="{esc(sgloss)}" '
                    f'aria-label="protein family scope: {esc(sgloss)}">protein family</span>'
                )
        cite = esc(r.get("cite", ""))
        if r.get("url"):
            cite += (
                f' · <a href="{esc(r["url"])}" target="_blank" rel="noopener">'
                f'{esc(r.get("url_label", "link"))}</a>'
            )
        ev = ""
        if r.get("evidence"):
            src = r.get("evidence_source")
            tag = f" ({esc(src.replace('_', ' '))})" if src else ""
            ev = f'<div class="ref-ev">“{esc(r["evidence"])}”{tag}</div>'
        claim = (
            f'<div class="ref-claim">highlights: {esc(r["claim_assessed"])}</div>'
            if r.get("claim_assessed")
            else ""
        )
        items.append(
            f'<li class="ref"><div class="ref-top">'
            f'<span class="spec" title="specificity {grade}/5: {esc(label)}" '
            f'aria-label="specificity {grade} of 5, {esc(label)}">'
            f'{"\u25cf" * filled}<span class="off">{"\u25cb" * empty}</span></span>'
            f'{pill}<span class="ref-sum">{esc(r.get("summary", ""))}</span></div>'
            f'{ev}{claim}<div class="ref-cite">{cite}</div></li>'
        )
    novelty = f'<p class="lit-novelty">{esc(lit.novelty_statement(refs, searched=searched))}</p>'
    return (
        '<p class="sec-label sub">Literature concordance</p>'
        + _lit_key()
        + novelty
        + f'<ul class="reflist">{"".join(items)}</ul>'
    )


def _protocol(steps: list[str]) -> str:
    if not steps:
        return ""
    li = "".join(f"<li>{s}</li>" for s in steps)
    return '<p class="sec-label sub">8 · First experiment</p>' f'<ol class="protocol">{li}</ol>'


def _caveats(items: list[str]) -> str:
    if not items:
        return ""
    li = "".join(f"<li>{c}</li>" for c in items)
    return '<p class="sec-label sub">9 · Caveats</p>' f'<ul class="caveats">{li}</ul>'


def _applied(items: list[dict]) -> str:
    if not items:
        return ""
    cards = "".join(
        f'<div class="applied-card"><p class="d">{esc(a.get("domain", ""))}</p>'
        f'<p class="n">{esc(a.get("note", ""))}</p></div>'
        for a in items
    )
    return (
        '<p class="sec-label sub">Applied potential</p>' f'<div class="applied-grid">{cards}</div>'
    )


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
    # The signature and model-pLDDT chips are intentionally NOT added here: the
    # signature is stated in the Evidence section, and pLDDT belongs to the
    # structure sections / provenance footer rather than a top identity chip.
    return prov


def _structure_block(
    div,
    struct_div,
    detail,
    highlight,
    pdb_text,
    lib_js,
    style="default",
    func_sites=None,
    func_ref=None,
    mechanism="",
):
    """Embed the interactive 3D viewer (render_structure_viewer) — single source
    of truth. Renders the standalone viewer page and splices out its CSS, the
    viewer body (the #viewer canvas + controls + legend + residue lists), and the
    inlined-library + init <script>s. Returns (css, body_html, scripts_html).

    ``mechanism`` (the brief's mechanism prose) leads this section as its own
    paragraph, above the viewer's how-to caption — moved up here from its old
    standalone slot; empty string keeps just the caption."""
    d = detail or {}
    span = d.get("domain_span") or {}
    span = [span.get("start"), span.get("end")] if isinstance(span, dict) else span
    seq_hl = sv._seq_highlights(div, highlight) if div else []
    struct_hl = sv._struct_highlights(struct_div) if struct_div else []
    full = sv.build(
        pdb_text,
        lib_js,
        span=span,
        seq_hl=seq_hl,
        struct_hl=struct_hl,
        detail=d,
        style=style,
        func_sites=func_sites,
        func_ref=func_ref,
    )
    css = full.split("<style>", 1)[1].split("</style>", 1)[0]
    # Splice from the viewer WRAPPER (which holds the #viewer canvas + the in-window
    # hint overlay) so its opening tag is kept and the closing </div> stays balanced;
    # the #viewer marker itself still carries any accessible role/aria-label attrs.
    body = (
        '<div class="viewer-wrap"'
        + full.split('<div class="viewer-wrap"', 1)[1].split('<p class="foot">', 1)[0]
    )
    # The viewer's residue-list labels ("Sequence near-invariant breaks (N)",
    # "Structurally divergent (N)") should read as plain text inside this section,
    # not as their own headings — demote them from sec-label to the sec-sub caption
    # style (brief-only; the standalone viewer keeps them as labels).
    body = body.replace('class="sec-label sub"', 'class="sec-sub" style="margin-top:22px"')
    # (Functional sites are now their own toggleable cards in the viewer — same card
    # format as the residue lists — so the old single #funcbtn chip is gone.)
    scripts = "<script>" + full.split("<script>", 1)[1]
    seq_c, struct_c, both_c = (
        ("pink", "blue", "purple") if brief_style.is_arcadia(style) else ("red", "amber", "violet")
    )
    mech_p = f'<p class="sec-sub">{mechanism.strip()}</p>' if mechanism.strip() else ""

    # Colour the colour-words to the actual mark tones they name (using the readable
    # *_text variants that the residue-card labels use, so they match and stay AA).
    def _cw(word, tok):
        return f'<b style="color:var(--{tok}_text,var(--{tok}))">{word}</b>'

    seq_w, struct_w, both_w = (
        _cw(seq_c, "mark_seq"),
        _cw(struct_c, "mark_struct"),
        _cw(both_c, "mark_both"),
    )
    section = (
        '<p class="sec-label sub">6 · Structure — the outlier domain in context</p>'
        + mech_p
        + '<p class="sec-sub">The full protein in cartoon; the outlier domain tinted (the same '
        "colour it carries in the orthogroup alignment below), and the "
        f"same divergent residues as above rendered in 3D — sequence near-invariant breaks in "
        f"{seq_w}, structurally-divergent positions in {struct_w}, and positions that are both in {both_w}. "
        "Click any residue card to toggle it, to isolate the ones you care about.</p>" + body
    )
    return css, section, scripts


def _validation_cohort(detail):
    from asp_core.handoff import property_table

    packet = (detail or {}).get("validation_cohort")
    return property_table(packet) if packet else ""


def build(
    brief: dict,
    div: dict | None,
    detail: dict | None,
    highlight: float,
    initial: str,
    *,
    aln_path=None,
    slice_members=None,
    slice_pad=8,
    struct_cons=None,
    struct_div=None,
    pdb_text=None,
    lib_js=None,
    style="default",
    og_align_full=None,
    func_sites_track=None,
    func_sites_viewer=None,
    func_ref=None,
    protein_arch=None,
    go_terms=None,
    slice_species=None,
    slice_groups=None,
) -> str:
    from asp_core.handoff import require_report_evidence

    require_report_evidence(brief, detail)
    fig.COLOR_METRIC = initial
    _pal = brief_style.palette(style)
    _acc = brief_style.is_accessible(style)  # gate the a11y-only markup enhancements
    prov = _derive_provenance(brief, div, detail)
    fig_css, fig_block = "", ""
    if div:
        # Pass the FULL site set (all chain) — they're plotted on the full-protein
        # architecture bar, not the domain-only track.
        fig_css, fig_block = _figure_block(
            div,
            detail,
            highlight,
            initial,
            aln_path,
            slice_members,
            slice_pad,
            struct_cons,
            struct_div,
            style=style,
            func_sites=func_sites_viewer,
            func_ref=func_ref,
            protein_arch=protein_arch,
            slice_species=slice_species,
            slice_groups=slice_groups,
        )
    # The mechanism prose leads section 6 (the 3D structure viewer) when that viewer
    # is present — moved up from its old standalone slot between the structure/
    # alignment sections and the protocol; otherwise it stays standalone.
    _mech_text = brief.get("mechanism", "")
    mech_html = _mechanism(_mech_text)
    # Interactive 3D viewer, embedded below the sequence/structure-vs-consensus block.
    sv_css, sv_section, sv_scripts = "", "", ""
    if pdb_text and lib_js:
        sv_css, sv_section, sv_scripts = _structure_block(
            div,
            struct_div,
            detail,
            highlight,
            pdb_text,
            lib_js,
            style=style,
            func_sites=func_sites_viewer,
            func_ref=func_ref,
            mechanism=_mech_text,
        )
        mech_html = ""  # folded into §6
    # Second viewer: the full-protein structural alignment across the OG (a
    # standalone render_og_alignment_viewer page spliced in, below the single
    # protein). Present only when build_candidate_brief found the alignment artifact.
    oga_css, oga_section, oga_scripts = "", "", ""
    if og_align_full:
        oga_css, oga_section, oga_scripts = _og_alignment_block(og_align_full)
    # Layout: two big <h2> banners group the report. "Summary" holds the three
    # top-of-report un-numbered sub-sections (Evidence, Applied potential,
    # Literature — each an <h3> under it in accessible mode). "Domain details"
    # holds the numbered analytical walkthrough as <h3> items 1–9:
    #   1 physchem drivers · 2–5 the figure (Variable / Genus / Full-length /
    #   Near-invariant, renumbered from the figure's own 1·2·3· in _figure_block) ·
    #   6 structure · 7 structural alignment · 8 first experiment · 9 caveats.
    # mechanism is un-numbered prose bridging structure/alignment to the protocol.
    sections = [
        _hero(brief, prov),
        _summary_head(),  # "Summary" banner — parent of the next three
        _evidence(brief.get("evidence", []), accessible=_acc),  # under Summary
        _applied(brief.get("applied", [])),  # under Summary
        _literature(brief.get("literature", [])),  # under Summary (un-numbered)
        _validation_cohort(detail),
        _domain_details_head(),  # "Domain details" banner — parent of items 1–9 below
        # Auto-derived from the run (like the figure/viewers), not authored in
        # brief.json: the per-property physchem z-scores + what made it an outlier.
        _phys_drivers((detail or {}).get("phys_drivers"), go_terms, _pal),  # 1 ·
        # (Cross-domain context now lives inline on the section-2 architecture domain
        # labels as per-modality glyphs, so there is no standalone block here.)
        fig_block,  # 2 · / 3 · / 4 · / 5 · — the figure's sections, renumbered
        sv_section,  # 6 · the interactive 3D structure viewer, in context
        oga_section,  # 7 · the OG-wide structural alignment viewer (leads with mechanism)
        mech_html,  # mechanism prose — empty when folded into §7 above
        _protocol(brief.get("protocol", [])),  # 8 ·
        _caveats(brief.get("caveats", [])),  # 9 ·
    ]
    foot = brief.get("footer")
    if foot:
        sections.append(f'<p class="foot">{foot}</p>')
    body = "\n\n  ".join(s for s in sections if s)
    title = esc(brief.get("title", "Candidate brief"))
    # Figure CSS + viewer CSS first (their classes + the metric toggle), then the
    # brief's own additions (evidence table, stance pills, protocol, …).
    css = (
        CSS.replace("%%ROOT%%", brief_style.root_css(style))
        .replace("%%RAMP_LO%%", _pal["ramp_lo"])
        .replace("%%RAMP_HI%%", _pal["ramp_hi"])
    )
    style_css = "\n".join(s for s in (fig_css, sv_css, oga_css, css) if s)
    # `<!doctype>` + charset FIRST so the browser reads the page as UTF-8 — without
    # it, file:// opens default to Latin-1 and multibyte chars (— Å α Δ × ≥ →) mojibake
    # into "â€”" / "Ã…". The file is written UTF-8 (see main), this just declares it.
    # In accessible mode declare the document language (WCAG 3.1.1).
    head = (
        '<!doctype html>\n<html lang="en">\n<meta charset="utf-8">\n'
        if _acc
        else '<!doctype html>\n<meta charset="utf-8">\n'
    )
    html = (
        head + f"<title>{title}</title>\n<style>{style_css}</style>\n\n"
        f'<div class="wrap">\n  {body}\n</div>\n'
        + fig._toggle_script()
        + sv_scripts
        + oga_scripts
        + _TOC_JS
    )
    # Green (seaweed teal) is reserved for domain colours: rewrite any green TEXT
    # (CSS or inline, in the brief's own styles AND the spliced figure/viewer CSS)
    # to the ink text colour. Brief-only — the standalone figure/viewer keep their
    # teal text. Applies to every style. Fills/borders/rings stay green.
    html = brief_style.blacken_green_text(html)
    # Promote the <p class="sec-label"> section labels to real <h2> headings so the
    # page has a screen-reader outline (WCAG 1.3.1/2.4.6). Done LAST, after the
    # figure/viewer bodies are spliced in (their splice markers still match <p>),
    # and only in accessible mode so default/arcadia output is unchanged.
    if _acc:
        html = brief_style.promote_headings(html)
    # Drift guard: warn (stderr) if any brief-only retint/relabel of the embedded
    # figure/viewer output silently failed to apply (its marker is missing).
    _verify_brief(
        html, has_fig=bool(fig_block), has_viewer=bool(sv_section), has_oga=bool(oga_section)
    )
    return html


def _og_alignment_block(full: str) -> tuple[str, str, str]:
    """Splice a standalone render_og_alignment_viewer page into (css, section, scripts)
    for embedding as the brief's second viewer (mirrors `_structure_block`)."""
    css = full.split("<style>", 1)[1].split("</style>", 1)[0]
    # Splice from the viewer WRAPPER (holds the #ogviewer canvas + in-window hint) up
    # to the page's own <script>, then drop the trailing page-.wrap </div> so nesting
    # stays balanced inside the brief.
    body = (
        '<div class="viewer-wrap"'
        + full.split('<div class="viewer-wrap"', 1)[1].split("<script>", 1)[0]
    )
    body = body[: body.rfind("</div>")]
    # Give the WebGL canvas a text alternative (WCAG 1.1.1), like the section-6 viewer;
    # the proteins it shows are listed as text toggles just below it.
    body = body.replace(
        '<div id="ogviewer">',
        '<div id="ogviewer" role="img" aria-label="Interactive 3D superposition of '
        "orthogroup members on a common frame; the focal protein is opaque with its "
        'divergent residues highlighted. The proteins are listed as toggles below.">',
    )
    # The OG viewer's "proteins — toggle to show/hide" label reads as plain text
    # inside this section, not its own heading (brief-only; standalone viewer keeps
    # it as a label). Same treatment as the 3D viewer's residue-list captions.
    body = body.replace('class="sec-label sub"', 'class="sec-sub" style="margin-top:22px"')
    # Drop the "domains" header above the domain1/2/3 legend (the legend swatches are
    # self-explanatory); remove the now-empty row wrapper if no download link remains.
    body = body.replace('<p class="sec-label" style="margin:0">domains</p>', "")
    body = body.replace('<div class="row"></div>', "")
    # Restyle the protein show/hide toggles to match the 3D viewer's residue cards
    # (section 6): a grid of bordered white cards that fade + go dashed when a
    # protein is toggled off, instead of inline checkboxes. The native checkbox is
    # kept (visible + keyboard-focusable) as the on/off indicator. Brief-only.
    css = css.replace(
        ".legend,.comparators{display:flex;flex-wrap:wrap;gap:12px;font-size:12px;color:var(--ink-soft)}",
        ".legend{display:flex;flex-wrap:wrap;gap:12px;font-size:12px;color:var(--ink-soft)}"
        ".comparators{display:grid;grid-template-columns:repeat(auto-fit,minmax(240px,1fr));"
        "gap:10px;font-size:12px;color:var(--ink-soft);margin-top:6px}",
    )
    css = css.replace(
        ".cbx{display:inline-flex;align-items:center;gap:6px;font-family:var(--mono);font-size:11.5px;cursor:pointer;color:var(--ink-soft)}",
        ".cbx{display:flex;align-items:center;gap:8px;font-family:var(--mono);font-size:12px;"
        "cursor:pointer;color:var(--ink-soft);background:var(--card);border:1px solid var(--line);"
        "border-radius:8px;padding:9px 12px;transition:opacity .12s,border-color .12s}"
        ".cbx:hover{border-color:var(--teal)}"
        # The card itself shows on/off (faded + dashed when hidden), so the checkbox
        # is redundant: hide it visually but keep it in the tab order + toggling, and
        # move its focus ring onto the card.
        ".cbx input{position:absolute;width:1px;height:1px;opacity:0;margin:0;pointer-events:none}"
        ".cbx:has(input:focus-visible){outline:2px solid var(--teal);outline-offset:2px}"
        ".cbx:has(input:not(:checked)){opacity:.42;border-style:dashed}",
    )
    scripts = "<script>" + full.split("<script>", 1)[1]
    # Only mention the PyMOL download when the viewer actually rendered the link
    # (a bundle is offered only in the whole-protein frame; the domain-fit frame
    # differs from the S3 bundle, so no link — don't promise a missing download).
    has_dl = "class='dl'" in full or 'class="dl"' in full
    dl_sentence = (
        " Use the download link below to open the full superposed set in PyMOL." if has_dl else ""
    )
    section = (
        '<p class="sec-label sub">7 · Structural alignment — target vs. broader orthogroup</p>'
        '<p class="sec-sub">A subset of orthogroup members superposed on a common frame. '
        "The focal protein is opaque with its divergent residues highlighted — toggle other "
        "orthogroup proteins on/off to compare protein structures." + dl_sentence + "</p>" + body
    )
    return css, section, scripts


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("brief_json", help="brief content model (schema in module docstring)")
    ap.add_argument("--divergence", help="analyze_domain_divergence JSON (residue panel)")
    ap.add_argument("--detail", help="get_domain_detail JSON (auto provenance/drivers)")
    ap.add_argument("--out", default="candidate_brief.html")
    ap.add_argument(
        "--highlight-threshold",
        type=float,
        default=0.95,
        help="conservation cutoff to outline a residue column (default 0.95)",
    )
    ap.add_argument(
        "--metric",
        choices=list(fig.METRIC_NAMES),
        default="grantham",
        help="initial residue-panel colour metric; the page still toggles live",
    )
    ap.add_argument("--alignment", help="per-domain .aln — enables the real sequence slice")
    ap.add_argument(
        "--slice-members",
        help="comma-separated accessions for the slice " "(first = the outlier/target)",
    )
    ap.add_argument("--slice-pad", type=int, default=8)
    ap.add_argument(
        "--struct-conservation",
        help="domain_scoping *_struct_conservation.csv "
        "— adds the per-column structural-RMSF row",
    )
    ap.add_argument("--struct-divergent", help="structural-divergence CSV/JSON for this protein")
    ap.add_argument(
        "--pdb",
        help="protein PDB (full-protein or sliced domain) — embeds the "
        "interactive 3D viewer below the figure block",
    )
    ap.add_argument(
        "--lib",
        default="scripts/assets/3Dmol-min.js",
        help="path to inlined 3Dmol-min.js for the viewer",
    )
    ap.add_argument(
        "--style",
        default="arcadia_accessible",
        choices=("default", "arcadia", "arcadia_accessible"),
        help="visual style: `arcadia_accessible` (arcadia re-tuned to WCAG 2.1 "
        "AA, the default), `arcadia` (Arcadia brand palette + embedded Atkinson "
        "fonts), or `default` (legacy).",
    )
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
            raise SystemExit(
                f"--pdb given but 3Dmol lib not found at {args.lib} "
                "(curl -sL https://3dmol.org/build/3Dmol-min.js -o scripts/assets/3Dmol-min.js)"
            )
        lib_js = Path(args.lib).read_text()

    html = build(
        brief,
        div,
        detail,
        args.highlight_threshold,
        args.metric,
        aln_path=args.alignment,
        slice_members=members,
        slice_pad=args.slice_pad,
        struct_cons=_load(args.struct_conservation),
        struct_div=_load(args.struct_divergent),
        pdb_text=pdb_text,
        lib_js=lib_js,
        style=args.style,
    )
    Path(args.out).write_text(html, encoding="utf-8")
    print(
        f"wrote {args.out}  ({'residue panel + ' if div else ''}"
        f"{len(brief.get('applied', []))} applied angle(s))"
    )
    print("Open it, or publish via the Artifact flow for a shareable link.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
