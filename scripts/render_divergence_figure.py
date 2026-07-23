#!/usr/bin/env python3
"""Render a self-contained 'where it breaks the alignment' HTML figure for a
divergent-domain candidate -- the reusable generator behind the HPPD figure.

Input is a JSON in the shape ``analyze_domain_divergence`` emits: either saved
straight from the MCP tool, or produced by ``verify_divergence.py --emit-json``.
Optionally enrich with a ``get_domain_detail`` JSON (``--detail``) for organism,
protein name, physicochemical drivers, and model pLDDT.

The figure is data-driven, so any candidate regenerates without hand-derivation:
  * a domain track with a tick at every divergent column (ticks placed by
    chain_residue within domain_span), near-invariant ones labelled;
  * a genus-consensus-vs-target alignment block over those columns, conservation
    bars sized to the real fraction, near-invariant columns outlined;
  * an auto side-chain charge panel -- net Delta charge summed from the
    substitutions, which is what drives an isoelectric-point shift.

Examples
--------
    python scripts/render_divergence_figure.py computed.json \
        --detail domain_detail.json --out hppd.html

    # straight from a saved MCP response, custom highlight cutoff
    python scripts/render_divergence_figure.py mcp_out.json \
        --out fig.html --highlight-threshold 0.97
"""

from __future__ import annotations
import argparse
import html
import json
from pathlib import Path

import brief_style

# Residue divergence-ramp endpoints (pale -> saturated). Overwritten per-style by
# build(); metric_style() + the .gradbar legend read these so the tile shading and
# the legend swatch stay in sync with the active style.
RAMP_LO, RAMP_HI = "#fbf1e0", "#8f3d0a"

GAP_CHARS = "-."

# Side-chain properties for the auto mechanism panel. Charge at ~pH 7; His is
# left at 0 (only ~10% protonated) and flagged in the caption rather than summed.
CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1, "H": 0}
AROMATIC = set("FWYH")
HYDROXYL = set("STY")
AA3 = {
    "A": "Ala",
    "R": "Arg",
    "N": "Asn",
    "D": "Asp",
    "C": "Cys",
    "E": "Glu",
    "Q": "Gln",
    "G": "Gly",
    "H": "His",
    "I": "Ile",
    "L": "Leu",
    "K": "Lys",
    "M": "Met",
    "F": "Phe",
    "P": "Pro",
    "S": "Ser",
    "T": "Thr",
    "W": "Trp",
    "Y": "Tyr",
    "V": "Val",
}

# Grantham (1974) side-chain descriptors: composition, polarity, volume. The
# pairwise Grantham distance is the standard "how physicochemically different
# are these two residues" metric -- we grade the focal tile's colour by it, so
# a conservative swap reads pale and a radical change reads deep. Tuple order:
# (composition, polarity, volume).
_GRANTHAM = {
    "S": (1.42, 9.2, 32.0),
    "R": (0.65, 10.5, 124.0),
    "L": (0.0, 4.9, 111.0),
    "P": (0.39, 8.0, 32.5),
    "T": (0.71, 8.6, 61.0),
    "A": (0.0, 8.1, 31.0),
    "V": (0.0, 5.9, 84.0),
    "G": (0.74, 9.0, 3.0),
    "I": (0.0, 5.2, 111.0),
    "F": (0.0, 5.2, 132.0),
    "Y": (0.20, 6.2, 136.0),
    "C": (2.75, 5.5, 55.0),
    "H": (0.58, 10.4, 96.0),
    "Q": (0.89, 10.5, 85.0),
    "N": (1.33, 11.6, 56.0),
    "K": (0.33, 11.3, 119.0),
    "D": (1.38, 13.0, 54.0),
    "E": (0.92, 12.3, 83.0),
    "M": (0.0, 5.7, 105.0),
    "W": (0.13, 5.4, 170.0),
}
_G_ALPHA, _G_BETA, _G_GAMMA = 1.833, 0.1018, 0.000399
_G_SCALE = 50.723  # puts the raw distance on Grantham's reported 0..215 scale


def grantham(a: str | None, b: str | None) -> float | None:
    """Raw Grantham (1974) physicochemical distance between two residues.
    Returns None for a gap/indel or any non-standard symbol."""
    pa, pb = _GRANTHAM.get(a or ""), _GRANTHAM.get(b or "")
    if pa is None or pb is None:
        return None
    dc, dp, dv = pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]
    return (_G_ALPHA * dc * dc + _G_BETA * dp * dp + _G_GAMMA * dv * dv) ** 0.5


def grantham_scaled(a: str | None, b: str | None) -> float | None:
    """Grantham distance on the conventional 0..215 scale (Cys<->Trp = max)."""
    d = grantham(a, b)
    return None if d is None else d * _G_SCALE


# Most divergent pair (Cys<->Trp) anchors the colour ramp's full intensity.
_G_MAX = grantham("C", "W")


def _lerp_hex(c0: str, c1: str, t: float) -> str:
    a = [int(c0[i : i + 2], 16) for i in (1, 3, 5)]
    b = [int(c1[i : i + 2], 16) for i in (1, 3, 5)]
    return "#" + "".join(f"{round(a[k] + (b[k] - a[k]) * t):02x}" for k in range(3))


# --- charge/driver-aware metric -----------------------------------------
# Grantham weights composition/polarity/volume but barely registers a change
# in *formal charge* (Asp->Asn scores ~23/215 despite losing a carboxylate).
# When the candidate's story is electrostatic, grade instead on a distance
# built from the SAME property families the physchem axis flags: side-chain
# charge, Kyte-Doolittle hydropathy, aromaticity, and volume -- each
# standardized across the 20 residues so no single scale dominates by units.
_KD = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "E": -3.5,
    "Q": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}
_CHG = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}
_AROM = set("FWY")


def _driver_vectors() -> dict[str, list[float]]:
    import statistics as _st

    aas = list(_GRANTHAM)
    cols = {
        "charge": [_CHG.get(a, 0.0) for a in aas],
        "hydropathy": [_KD[a] for a in aas],
        "aromaticity": [1.0 if a in _AROM else 0.0 for a in aas],
        "volume": [_GRANTHAM[a][2] for a in aas],
    }
    z = {
        name: [(v - _st.fmean(vals)) / (_st.pstdev(vals) or 1.0) for v in vals]
        for name, vals in cols.items()
    }
    return {a: [z[name][i] for name in cols] for i, a in enumerate(aas)}


_DRIVER = _driver_vectors()


def driver_distance(a: str | None, b: str | None) -> float | None:
    """Euclidean distance over standardized [charge, hydropathy, aromaticity,
    volume]. None for a gap/indel. Charge-sensitive, unlike Grantham."""
    va, vb = _DRIVER.get(a or ""), _DRIVER.get(b or "")
    if va is None or vb is None:
        return None
    return sum((x - y) ** 2 for x, y in zip(va, vb, strict=False)) ** 0.5


_DRIVER_MAX = max(driver_distance(a, b) for a in _DRIVER for b in _DRIVER)

#: Display name per metric. Both are always embedded in the page; COLOR_METRIC
#: only sets which one is shown FIRST (the page toggles between them live).
METRIC_NAMES = {"grantham": "Grantham distance", "driver": "charge/property divergence"}
METRICS = tuple(METRIC_NAMES)
COLOR_METRIC = "grantham"  # initial selection, set from --metric in main()

# Never surface the raw modality-signature keys (physchem_only, all_three, …) in a
# rendered brief. The three modalities are always named in plain text:
# physicochemical properties, domain structural characteristics, sequence tree.
_MODALITY_WORDS = {
    "physchem": "physicochemical",
    "structural": "structural",
    "patristic": "sequence-tree",
    "tree": "sequence-tree",
}


def signature_label(sig: str | None) -> str:
    """Human-readable modality signature (e.g. 'all_three' -> 'all three modalities',
    'physchem_only' -> 'physicochemical only')."""
    if not sig:
        return sig or ""
    s = str(sig).strip()
    if s == "all_three":
        return "all three modalities"
    if s.endswith("_only"):
        base = s[: -len("_only")]
        return f"{_MODALITY_WORDS.get(base, base)} only"
    if "+" in s:
        return " + ".join(_MODALITY_WORDS.get(p, p) for p in s.split("+"))
    return _MODALITY_WORDS.get(s, s.replace("_", " "))


def metric_fraction(cons: str | None, tgt: str | None, metric: str) -> float | None:
    """0..1 divergence of the focal residue from consensus under `metric`."""
    if metric == "driver":
        d = driver_distance(cons, tgt)
        return None if d is None else min(1.0, d / _DRIVER_MAX)
    d = grantham(cons, tgt)
    return None if d is None else min(1.0, d / _G_MAX)


def metric_label(cons: str | None, tgt: str | None, metric: str) -> str:
    """Short score string (e.g. 'Grantham 23/215'); '' for a gap/indel."""
    f = metric_fraction(cons, tgt, metric)
    if f is None:
        return ""
    return (
        f"Grantham {grantham_scaled(cons, tgt):.0f}/215"
        if metric == "grantham"
        else f"charge/property divergence {f * 100:.0f}/100"
    )


def metric_style(cons: str | None, tgt: str | None, metric: str) -> str:
    """Inline tile style graded by `metric`, within the figure's amber identity
    (pale cream -> burnt amber). Gaps get a neutral hatch (no distance defined)."""
    f = metric_fraction(cons, tgt, metric)
    if f is None:  # indel / gap
        return (
            "background:repeating-linear-gradient(45deg,#efe7da 0 3px,#fff 3px 6px);"
            "color:var(--ink-faint);border-color:var(--line)"
        )
    f = f**0.75  # gamma < 1 keeps mid-range swaps visible
    return (
        f"background:{_lerp_hex(RAMP_LO, RAMP_HI, f)};"
        f"color:{'#fff' if f >= 0.5 else '#6b3d12'};border-color:var(--amber)"
    )


def role_of(cons: str | None, tgt: str | None) -> tuple[str, str]:
    """(css-class, short label) describing what the substitution changes."""
    if not cons or not tgt:
        return ("arom", "indel")
    d = CHARGE.get(tgt, 0) - CHARGE.get(cons, 0)
    if d > 0:
        return ("charge", f"+{d} charge")
    if d < 0:
        return ("charge", f"{d} charge")
    if tgt in HYDROXYL and cons not in HYDROXYL:
        return ("arom", "adds -OH")
    if tgt in AROMATIC and cons not in AROMATIC:
        return ("arom", "adds aromatic")
    if cons in AROMATIC and tgt not in AROMATIC:
        return ("arom", "loses aromatic")
    return ("arom", "side-chain swap")


def esc(x) -> str:
    return html.escape(str(x))


def parse_fasta(text: str) -> dict[str, str]:
    out, sid, buf = {}, None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if sid is not None:
                out[sid] = "".join(buf)
            sid = line[1:].strip().split()[0]
            buf = []
        elif sid is not None:
            buf.append(line.strip())
    if sid is not None:
        out[sid] = "".join(buf)
    return out


def accession_from_header(h: str) -> str:
    parts = h.split("|")
    return parts[1] if len(parts) >= 2 else h


def _is_key(conservation: float, highlight: float) -> bool:
    """Whether a column counts as near-invariant (gets outlined + pulled into the
    slice panel). Compares the DISPLAYED, whole-percent conservation against the
    threshold, so a 0.947 column shown as "95%" is treated as 95% — the outline
    matches the number on the bar instead of contradicting it (e.g. label 95% but
    unhighlighted because 0.947 < 0.95)."""
    return round(conservation * 100) >= round(highlight * 100)


def alignment_evidence(
    aln_path, positions, highlight, slice_members, pad, slice_species=None, slice_groups=None
):
    """From the real MSA: per-key-column residue counts, and a real sequence
    slice (genuine flanking residues from real homologs). Returns
    (dist_by_col, slice_html). Empty slice_html if no key columns."""
    raw = parse_fasta(Path(aln_path).read_text())
    aln = {accession_from_header(h): s for h, s in raw.items()}
    return (
        aln,
        _distributions(aln, positions),
        _slice_html(
            aln,
            positions,
            highlight,
            slice_members,
            pad,
            slice_species=slice_species,
            slice_groups=slice_groups,
        ),
    )


def _distributions(aln, positions):
    from collections import Counter

    dist = {}
    for p in positions:
        c = p["alignment_col"]
        counts = Counter(s[c] for s in aln.values() if c < len(s))
        dist[c] = counts.most_common()
    return dist


#: Similarity-band labels for the alignment-slice group brackets (focal excluded).
_SLICE_GROUP_ORDER = (
    ("near", "most sequence similar"),
    ("mid", ""),
    ("far", "least sequence similar"),
)


def _slice_html(
    aln,
    positions,
    highlight,
    slice_members,
    pad,
    max_span=40,
    slice_species=None,
    slice_groups=None,
):
    """Render the FULL orthogroup MSA for the chosen members (focal + references),
    horizontally scrollable, with EVERY near-invariant column where the outlier
    differs highlighted across all rows (and outlined in the focal row). No
    windowing — the whole alignment is shown, so no near-invariant break is hidden.

    When ``slice_groups`` is supplied (accession -> "near"/"mid"/"far" similarity
    band from the domain tree), the non-focal rows are bracketed into three
    dashed boxes so the grouping stays obvious even scrolled into the middle of the
    alignment; ``slice_species`` (accession -> species name) adds the organism under
    each accession label. (`pad`/`max_span` are kept for signature compatibility.)"""
    key = [p for p in positions if _is_key(p["conservation"], highlight)]
    if not key or not slice_members:
        return ""
    keycols = {p["alignment_col"] for p in key}
    width = max((len(s) for s in aln.values()), default=0)
    species = slice_species or {}

    def resolve(acc):
        return next((k for k in aln if acc in k), None)

    def render_seq(seq):
        out = []
        for c in range(width):
            ch = seq[c] if c < len(seq) else "-"
            out.append(f"<b class='kcol'>{esc(ch)}</b>" if c in keycols else esc(ch))
        return "".join(out)

    def row_html(acc, i):
        k = resolve(acc)
        if not k:
            return ""
        cls = "tgt" if i == 0 else "mem"
        tag = " ← outlier" if i == 0 else ""
        sp = species.get(acc, "")
        lab = f"<span class='sacc'>{esc(acc)}</span>"
        if sp:
            lab += f"<span class='ssp'>{esc(sp)}</span>"
        return (
            f"<div class='srow'><span class='slab {cls}'>{lab}</span>"
            f"<code class='{cls}'>{render_seq(aln[k])}</code>"
            f"<span class='stag'>{tag}</span></div>"
        )

    ruler = "".join("↑" if c in keycols else "&nbsp;" for c in range(width))
    ruler_row = (
        f"<div class='srow'><span class='slab'></span>" f"<code class='ruler'>{ruler}</code></div>"
    )

    def band(label, inner, cls):
        """One row group: a fixed-width left rail (similarity label rotated 90° left,
        one word per vertical line to stay short; empty for focal/ruler so columns
        still align) beside the dashed box of rows."""
        words = "<br>".join(esc(w) for w in label.split())
        lab = f"<span class='sgroup-lab'><span class='slw'>{words}</span></span>"
        return f"<div class='sgroup {cls}'>{lab}<div class='sgroup-box'>{inner}</div></div>"

    if slice_groups:
        # Focal + ruler as "plain" bands (empty rail, no box) so every row's
        # sequence starts at the same x; one dashed box per similarity band between.
        rows = band("", row_html(slice_members[0], 0), "plain")
        for gkey, glab in _SLICE_GROUP_ORDER:
            members_in = [
                (i, a) for i, a in enumerate(slice_members) if i > 0 and slice_groups.get(a) == gkey
            ]
            if not members_in:
                continue
            inner = "".join(row_html(a, i) for i, a in members_in)
            rows += band(glab, inner, f"sg-{gkey}")
        rows += band("", ruler_row, "plain ruler")
    else:
        rows = "".join(row_html(a, i) for i, a in enumerate(slice_members)) + ruler_row
    n_key = len(keycols)
    return f"""
  <p class="sec-label sub">Full length alignment</p>
  <p class="sec-sub">Subset of orthogroup MSA. ↑ marks all {n_key} near-invariant column(s) where the outlier differs from consensus homologs.</p>
  <div class="panel slice">
    <p class="scroll-hint">↔ scroll horizontally to see the full alignment</p>
    <div class="slice-scroll">{rows}
    </div>
  </div>"""


def _ref_link(r: dict) -> tuple[str | None, str | None]:
    """(href, label) for the citation — PMID, else DOI, else a raw url."""
    pmid = str(r.get("pmid") or "").strip()
    doi = str(r.get("doi") or "").strip()
    url = str(r.get("url") or "").strip()
    if pmid:
        return f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/", f"PMID:{pmid}"
    if doi:
        return f"https://doi.org/{doi}", f"doi:{doi}"
    if url:
        return url, "link"
    return None, None


def _references_html(refs, og: str) -> str:
    """A 'Literature' section listing relevant publications — a brief summary
    (if given) and the citation, with a link. Entries carrying an `og` that
    differs from this candidate's are skipped, so one shared references file can
    serve many figures. (Stance tagging is intentionally omitted for now.)"""
    if not refs:
        return ""
    items = []
    for r in refs:
        if r.get("og") and og and r["og"] != og:
            continue
        href, linklabel = _ref_link(r)
        cite = " ".join(
            x
            for x in [esc(r.get("authors", "")), f"({esc(r['year'])})" if r.get("year") else ""]
            if x
        )
        title = esc(r.get("title", ""))
        journal = esc(r.get("journal", ""))
        link = (
            f' · <a href="{esc(href)}" target="_blank" rel="noopener">{esc(linklabel)}</a>'
            if href
            else ""
        )
        cite_line = (
            f"{cite + '. ' if cite else ''}{title}" f"{'. ' + journal if journal else ''}{link}"
        )
        summary = esc(r.get("summary", ""))
        sum_html = f'<span class="ref-sum">{summary}</span>' if summary else ""
        items.append(f'<li class="ref">{sum_html}<div class="ref-cite">{cite_line}</div></li>')
    if not items:
        return ""
    return (
        '<p class="sec-label">Literature</p>'
        '<p class="sec-sub">Publications relevant to this finding.</p>'
        f'<ul class="reflist">{"".join(items)}</ul>'
    )


def _struct_cons_map(struct_cons) -> dict:
    """{alignment_col: {rmsf, plddt, n}} from struct_conservation rows (list of
    dicts or already a dict)."""
    out = {}
    rows = struct_cons.get("rows", struct_cons) if isinstance(struct_cons, dict) else struct_cons
    for r in rows or []:
        try:
            c = int(float(r["alignment_col"]))
        except (KeyError, TypeError, ValueError):
            continue
        out[c] = {
            "rmsf": float(r.get("struct_rmsf")) if r.get("struct_rmsf") not in (None, "") else None,
            "plddt": r.get("mean_plddt"),
            "n": int(float(r["n_structures"])) if r.get("n_structures") not in (None, "") else None,
        }
    return out


def build(
    div: dict,
    detail: dict | None,
    highlight: float,
    aln_path=None,
    slice_members=None,
    slice_pad=8,
    references=None,
    struct_cons=None,
    struct_div=None,
    style="default",
    func_sites=None,
    func_ref=None,
    protein_arch=None,
    slice_species=None,
    slice_groups=None,
) -> str:
    # Point the residue-divergence ramp at the active style's endpoints. metric_style()
    # and the .gradbar legend read these module globals. embed_fonts=False: the top-level
    # brief embeds the fonts once; a standalone figure references them by family name.
    global RAMP_LO, RAMP_HI
    _pal = brief_style.palette(style)
    RAMP_LO, RAMP_HI = _pal["ramp_lo"], _pal["ramp_hi"]
    positions = [p for p in div.get("positions", []) if p.get("kind") == "substitution"]
    positions.sort(key=lambda p: p["alignment_col"])
    span = div.get("domain_span") or [None, None]
    if isinstance(span, dict):
        span = [span.get("start"), span.get("end")]
    s0, s1 = span[0], span[1]

    # metadata (from get_domain_detail if supplied)
    d = detail or {}
    organism = d.get("organism", "")
    protein = (d.get("protein_name", "") or "").split("(")[0].strip() or "this domain"
    signature = d.get("signature", div.get("source", ""))
    plddt = (d.get("structure_confidence") or {}).get("mean_plddt")
    drivers = d.get("phys_drivers", {})
    acc, og, dom = div.get("accession", ""), div.get("og", ""), div.get("domain", "")
    n_bg = div.get("n_background")

    net = sum(CHARGE.get(p["target_aa"], 0) - CHARGE.get(p["consensus_aa"], 0) for p in positions)
    key_positions = [p for p in positions if _is_key(p["conservation"], highlight)]

    # ---- real-alignment evidence (optional): residue counts + sequence slice
    dist_by_col, slice_html = {}, ""
    if aln_path:
        _, dist_by_col, slice_html = alignment_evidence(
            aln_path,
            positions,
            highlight,
            slice_members,
            slice_pad,
            slice_species=slice_species,
            slice_groups=slice_groups,
        )

    # ---- provenance chips
    chips = [
        f"<span class='tag'><b>{esc(acc)}</b>{' · ' + esc(organism) if organism else ''}</span>",
        f"<span class='tag'>{esc(og)} · {esc(dom)}"
        + (f" · chain <b>{s0}–{s1}</b>" if s0 else "")
        + "</span>",
        f"<span class='tag'>vs <b>{esc(n_bg)}</b> homologs</span>",
    ]
    if signature:
        chips.append(f"<span class='tag'>signature <b>{esc(signature_label(signature))}</b></span>")
    if plddt is not None:
        chips.append(f"<span class='tag ok'>model pLDDT <b>{plddt:.1f}</b></span>")

    # ---- domain track ticks
    ticks, flags = [], []
    for p in positions:
        cr = p.get("chain_residue")
        if cr is not None and s0 is not None and s1 and s1 > s0:
            pct = (cr - s0) / (s1 - s0) * 100
        else:
            continue
        pct = min(99.0, max(0.0, pct))
        key = _is_key(p["conservation"], highlight)
        ticks.append(f"<div class='tick{' focus' if key else ''}' style='left:{pct:.1f}%'></div>")
        if key:
            lab = f"{p['consensus_aa']}{cr}{p['target_aa']}"
            flags.append((pct, lab))
    flags.sort()
    flag_html = ""
    for i, (pct, lab) in enumerate(flags):
        top = -44 if i % 2 == 0 else -72  # stagger to avoid overlap
        # Connector length so the line spans from the flag's bottom edge down to
        # ~6px into the track, regardless of which staggered row the flag is on
        # (flag box height ≈ 19px; abs(top) − 13 lands ~6px inside the track).
        stub = abs(top) - 13
        flag_html += (
            f"<div class='flag' style='left:{pct:.1f}%;top:{top}px;"
            f"--stub:{stub}px'>{esc(lab)}</div>"
        )

    # Functional sites (◆) are plotted on the FULL-protein architecture bar (built
    # below), NOT on this domain track — most lie outside the focal domain (the
    # catalytic machinery is elsewhere in the chain). The coloured-◆ key (func_sub,
    # appended to the section-1 description) is built alongside the arch.
    func_sub = ""

    axis = ""
    if s0 is not None and s1:
        steps = [s0 + (s1 - s0) * k / 4 for k in range(5)]
        axis = "".join(f"<span>{int(round(v))}</span>" for v in steps)

    # ---- alignment block rows
    def cols_html(render) -> str:
        return "".join(
            f"<span class='col{' key' if _is_key(p['conservation'], highlight) else ''}'>"
            f"{render(p)}</span>"
            for p in positions
        )

    bars = cols_html(
        lambda p: f"<span class='cbar'><i style='height:{max(6, round(p['conservation']*46))}px'></i></span>"
    )
    pcts = cols_html(lambda p: f"<span class='cpct'>{round(p['conservation']*100)}%</span>")
    cons_row = cols_html(lambda p: f"<span class='tile cons'>{esc(p['consensus_aa'])}</span>")

    def _tile_title(c, t, m):
        lab = metric_label(c, t, m)
        return f"{c}→{t} · {lab} from consensus" if lab else "gap / indel — no distance defined"

    def _tgt_tile(p):
        c, t = p["consensus_aa"], p["target_aa"]
        key = " key" if _is_key(p["conservation"], highlight) else ""
        # Embed BOTH metrics so the page can recolour live without re-rendering.
        data = " ".join(
            f"data-style-{m}='{metric_style(c, t, m)}' " f'data-t-{m}="{esc(_tile_title(c, t, m))}"'
            for m in METRICS
        )
        return (
            f"<span class='tile tam diff{key}' {data} "
            f"style='{metric_style(c, t, COLOR_METRIC)}' "
            f'title="{esc(_tile_title(c, t, COLOR_METRIC))}">{esc(t)}</span>'
        )

    tgt_row = cols_html(_tgt_tile)
    nums = cols_html(
        lambda p: f"<span class='colnum'>{esc(p.get('chain_residue') or p.get('domain_local_residue'))}</span>"
    )

    # ---- structural row (optional): per-column backbone RMSF + a section
    #      listing where this protein is ALSO structurally divergent.
    scons = _struct_cons_map(struct_cons)
    sdiv = (
        struct_div.get("positions", struct_div)
        if isinstance(struct_div, dict)
        else (struct_div or [])
    )
    # If rows carry an accession (e.g. the raw *_struct_divergent.csv for all
    # members), keep only this target's; an MCP JSON is already filtered.
    sdiv = [p for p in sdiv if not p.get("accession") or p.get("accession") == acc]
    sdiv = [
        {**p, "alignment_col": int(float(p["alignment_col"]))}
        for p in sdiv
        if p.get("alignment_col") not in (None, "")
    ]
    sdiv_cols = {p["alignment_col"] for p in sdiv}
    sdiv_by_col = {p["alignment_col"]: p for p in sdiv}  # for the per-protein tooltip
    n_struct = max((v["n"] for v in scons.values() if v.get("n")), default=0)
    struct_block = struct_note = struct_section = struct_legend = ""
    if scons:
        # arcadia: the struct row is a two-state threshold marker — blue where the
        # column crosses the structural-divergence threshold (the same `sdiv` flag
        # listed later), a neutral teal below it — NOT a per-value heat gradient.
        # default keeps its teal/amber/red bins (via the CSS classes, untouched).
        _arc = brief_style.is_arcadia(style)
        _sr_blue, _sr_cons_bg, _sr_cons_fg = (
            _pal["srmsf-div"],
            _pal["srmsf-cons"],
            _pal["teal-deep"],
        )

        def _ff(v):
            try:
                return float(v)
            except (TypeError, ValueError):
                return None

        def _srmsf(p):
            sc = scons.get(p["alignment_col"])
            if not sc or sc["rmsf"] is None:
                return "<span class='srmsf none'>·</span>"
            r = sc["rmsf"]
            over = p["alignment_col"] in sdiv_cols
            cls = "div" if over else "cons" if r <= 1.0 else "mid" if r <= 1.5 else "hi"
            st = ""
            if _arc:
                # Text colour via the CSS var (not the resolved hex) so the brief's
                # "green text → ink" pass can retint it to match the consensus
                # residues; standalone renders identically (var resolves to teal-deep).
                st = (
                    f" style='background:{_sr_blue};color:#fff'"
                    if over
                    else f" style='background:{_sr_cons_bg};color:var(--teal-deep)'"
                )
            # Tooltip spells out the TWO measures: the number is the family-wide
            # backbone spread; the blue flag (over) is this protein's own deviation.
            title = (
                f"family backbone spread {r:.2f} Å · Cα RMSF across {sc['n']} "
                f"models · mean pLDDT {sc['plddt']}"
            )
            if over:
                sd = sdiv_by_col.get(p["alignment_col"], {})
                dev, ratio = _ff(sd.get("target_deviation")), _ff(sd.get("deviation_ratio"))
                bg, pl = _ff(sd.get("background_rmsf")), sd.get("target_plddt")
                extra = "this protein Cα"
                extra += (
                    f" {dev:.2f} Å off the group centroid"
                    if dev is not None
                    else " diverges from the group"
                )
                if ratio is not None:
                    extra += (
                        f" ({ratio:.1f}× the {bg:.2f} Å local spread)"
                        if bg is not None
                        else f" ({ratio:.1f}× the local spread)"
                    )
                if pl not in (None, ""):
                    extra += f" · target pLDDT {pl}"
                title += " — " + extra
            return f"<span class='srmsf {cls}'{st} title='{title}'>{r:.1f}</span>"

        # A pale box ties the "family RMSF Å" row label to its legend key (arcadia).
        _lab_cls = " srmsf-lab" if _arc else ""
        struct_block = (
            f'<div class="aln-row"><span class="rowlab consv{_lab_cls}">family RMSF Å</span>'
            f"{cols_html(_srmsf)}</div>"
        )
        shown_div = sdiv_cols & {p["alignment_col"] for p in positions}
        _hl = "blue" if brief_style.is_arcadia(style) else "red"
        note_inner = (
            f"Two different measures per column. "
            f"The <b>number</b> is the <b>family</b> backbone spread — Cα RMSF across up to "
            f"{n_struct} superposed models (low = the fold is tightly conserved there). The "
            f"<b>{_hl} fill</b> is a separate per-protein flag, set where <em>this</em> "
            f"protein's own Cα sits far from the group centroid — independent of that number, "
            f"so a low-spread column can be flagged (it broke away where the family is rigid) "
            f"while a floppy high-spread loop is not. "
            + (
                f"Here, the {_hl} columns are sequence-divergent positions where this protein's "
                f"backbone ALSO diverges. <b>Elsewhere, low spread where the sequence diverges = "
                f"the fold is conserved: the physicochemical properties moved, not the shape.</b>"
                if shown_div
                else "None of the sequence-divergent columns is structurally divergent for this "
                "protein — <b>the backbone is conserved exactly where the physicochemical "
                "properties moved, the hallmark of a functional-novelty (not fold-change) "
                "candidate.</b>"
            )
            + (
                ""
                if not (sdiv and not shown_div)
                else " (This protein does diverge structurally elsewhere — see below.)"
            )
        )
        if _arc:
            # arcadia: group the two struct-row legend entries in a pale box (same
            # tint as the row label, so they read as one unit) and move the verbose
            # explanation into a styled hover tooltip (a real element, not the native
            # `title`, so long text + <b> render reliably), instead of a paragraph below.
            struct_note = ""
            struct_legend = (
                '<span class="srmsf-key" tabindex="0">'
                '<span class="lg"><span class="sw" style="background:var(--srmsf-cons)"></span> number = family backbone spread</span>'
                '<span class="lg"><span class="sw" style="background:var(--srmsf-div)"></span> blue = this protein diverges from the group</span>'
                '<span class="srmsf-info"><span class="srmsf-ibadge">i</span> details</span>'
                f'<span class="srmsf-tip">{note_inner}</span></span>'
            )
        else:
            struct_note = f'<p class="sec-sub" style="margin-top:14px">{note_inner}</p>'
    if sdiv:
        li = []
        for p in sorted(
            sdiv, key=lambda x: (x.get("alignment_col") is None, x.get("alignment_col"))
        ):
            chain = p.get("chain_residue")
            dev = float(p["target_deviation"]) if p.get("target_deviation") is not None else 0.0
            ratio = float(p.get("deviation_ratio") or 0)
            bg = float(p.get("background_rmsf") or 0)
            pl = p.get("target_plddt")
            pl_txt = f" · target pLDDT {pl}" if pl is not None else ""
            li.append(
                f'<li class="ref"><span class="ref-sum">chain '
                f'{esc(chain if chain is not None else "?")} (col {esc(p.get("alignment_col"))}) '
                f'— Cα {dev:.1f} Å from the group centroid, {ratio:.1f}× the background spread'
                f'</span><div class="ref-cite">background RMSF {bg:.2f} Å{pl_txt}</div></li>'
            )
        # Show the first 6 divergent chains; tuck any overflow behind a native
        # <details> dropdown so a long list (some proteins have dozens) doesn't
        # dominate the page. No JS — self-contained.
        _SHOW = 6
        head = "".join(li[:_SHOW])
        more = ""
        if len(li) > _SHOW:
            more = (
                '<details class="more-chains" style="margin-top:8px">'
                '<summary style="cursor:pointer;font-family:var(--mono);font-size:12px;'
                f'color:var(--teal)">Show {len(li) - _SHOW} more</summary>'
                f'<ul class="reflist" style="margin-top:12px">{"".join(li[_SHOW:])}</ul>'
                '</details>'
            )
        struct_section = (
            '<p class="sec-label sub">Structural divergence</p>'
            '<p class="sec-sub">Columns where this protein\'s backbone sits far from the '
            "other members' superposed Cα — same column frame as the sequence view. "
            "Discount low-pLDDT hits as possible model loops.</p>"
            f'<ul class="reflist">{head}</ul>{more}'
        )

    # ---- focus cards
    card_list = []
    for p in key_positions:
        cls, lab = role_of(p["consensus_aa"], p["target_aa"])
        col = p["alignment_col"]
        # prefer the REAL residue counts from the MSA when available
        if dist_by_col.get(col):
            d = dict(dist_by_col[col])
            n_cons = d.get(p["consensus_aa"], 0)
            n_tgt_elsewhere = d.get(p["target_aa"], 0) - 1  # minus the outlier itself
            tally = " · ".join(
                f"{esc(aa)}×{n}" for aa, n in dist_by_col[col] if aa not in GAP_CHARS
            )
            note = (
                f"<b>{AA3.get(p['consensus_aa'], p['consensus_aa'])} in {n_cons}"
                f"/{esc(n_bg)} homologs.</b> Full column: {tally}. "
                f"{esc(organism) or 'The outlier'} alone carries "
                f"{AA3.get(p['target_aa'], p['target_aa'])} — it appears in "
                f"<b>{max(0, n_tgt_elsewhere)}</b> other homolog(s)."
            )
        else:
            note = (
                f"{AA3.get(p['consensus_aa'], p['consensus_aa'])} in "
                f"~{round(p['conservation']*(n_bg or 0))} of {esc(n_bg)} homologs; "
                f"{esc(organism) or 'the outlier'} carries "
                f"{AA3.get(p['target_aa'], p['target_aa'])}."
            )
        card_list.append(f"""
      <div class="card">
        <div class="card-top">
          <span class="mut"><span class="from">{esc(p['consensus_aa'])}</span><span class="pos">{esc(p.get('chain_residue') or p.get('domain_local_residue'))}</span><span class="to">{esc(p['target_aa'])}</span></span>
          <span class="role {cls}">{esc(lab)}</span>
          <span class="coords">alignment col {col} · {round(p['conservation']*100)}% conserved · occupancy {p['occupancy']:.0%}</span>
        </div>
        <p class="cons-note">{note}</p>
      </div>""")

    # Show the first 6 near-invariant cards; tuck any overflow behind a native
    # <details> dropdown (some outliers break dozens of columns). No JS —
    # self-contained; mirrors the structural-divergence list above.
    _CARDS_SHOW = 6
    cards = "".join(card_list[:_CARDS_SHOW])
    if len(card_list) > _CARDS_SHOW:
        cards += (
            '<details class="more-cards" style="margin-top:10px">'
            '<summary style="cursor:pointer;font-family:var(--mono);font-size:12px;'
            f'color:var(--teal)">Show {len(card_list) - _CARDS_SHOW} more near-invariant '
            'position(s)</summary>'
            f'<div style="margin-top:12px">{"".join(card_list[_CARDS_SHOW:])}</div>'
            '</details>'
        )

    # ---- charge mechanism panel (only meaningful when net charge moved)
    mech = ""
    if net != 0:
        chg_pos = [
            p
            for p in positions
            if CHARGE.get(p["target_aa"], 0) != CHARGE.get(p["consensus_aa"], 0)
        ]
        terms = ", ".join(
            f"{p['consensus_aa']}{p.get('chain_residue') or ''}{p['target_aa']}" for p in chg_pos
        )
        direction = "↑" if net > 0 else "↓"
        zline = ""
        if drivers.get("isoelectric_point"):
            zline += f"<span class='z'>isoelectric_point z = {drivers['isoelectric_point']['z']:.1f}</span>"
        if drivers.get("charge_at_pH_7"):
            zline += f"<span class='z'>charge@pH7 z = {drivers['charge_at_pH_7']['z']:.1f}</span>"
        mech = f"""
  <p class="sec-label">Net side-chain charge change</p>
  <div class="mech">
    <p class="mech-eyebrow">charged substitutions: {esc(terms)}</p>
    <div class="mech-flow">
      <div class="mech-out big">
        <span class="pi">net Δ charge <span class="up">{'+' if net > 0 else ''}{net}</span></span>
        <span class="pi sub">pI <span class="up">{direction}</span></span>
        {zline}
      </div>
    </div>
    <p class="mech-cap">Charge-altering substitutions sum to a net side-chain charge change of {'+' if net > 0 else ''}{net}, shifting the isoelectric point {'up' if net > 0 else 'down'} — the property the physicochemical scan flagged. Note: His is treated as neutral here; verify if a His substitution is involved.</p>
  </div>"""

    title = f"Where {esc(organism) or esc(acc)} {esc(protein)} breaks the genus alignment"
    lede = (
        f"Aligned against {esc(n_bg)} orthogroup homologs, this domain matches the "
        f"consensus everywhere except {len(positions)} column(s). "
        + (
            "The near-invariant one(s) are outlined; one nets a charge change that "
            "explains the flagged isoelectric-point shift."
            if net != 0
            else "The most conserved columns it breaks are outlined."
        )
    )

    # ---- full-protein architecture schematic, rendered INSIDE the section-1
    # panel directly above the variable-sites track: the whole chain as a bar with
    # every annotated domain as a coloured block, the focal domain outlined, and a
    # funnel connector fanning from the focal block out to the full-width track
    # below (so it reads as a zoom into that domain). Colours match the
    # OG-alignment viewer + the 2D architecture plots.
    arch_html = ""
    focal_col = None  # colour of the focal block in the arch bar; outlines the zoom track
    doms = (protein_arch or {}).get("domains") or []
    L = (protein_arch or {}).get("length")
    # Per-domain modality glyph (mirrors the gallery cross-domain glyph): 3 marks =
    # sequence tree / physicochemical / structural; o = outlier, - = tested-clean,
    # · = not scored. From get_domain_detail's sibling summary, keyed by base domain
    # name. Read from `detail` (not `d`) because the loop below rebinds `d`.
    _glyph_by_dom = {
        brief_style.base_domain(e.get("domain", "")): e.get("glyph", "")
        for e in ((detail or {}).get("sibling_summary") or {}).get("protein_domains", [])
        if e.get("glyph")
    }
    if doms and L:
        dcolors = brief_style.domain_colors([d["label"] for d in doms], style)
        blocks = []
        focal_l = focal_r = focal_base = None
        for d in sorted(doms, key=lambda x: int(x["start"])):
            ds, de = int(d["start"]), int(d["end"])
            left = max(0.0, min(99.0, ds / L * 100))
            width = max(0.8, min(100 - left, (de - ds + 1) / L * 100))
            base = brief_style.base_domain(d["label"])
            col = dcolors.get(base, _pal["ink-faint"])
            focal = s0 is not None and ds == s0 and de == s1
            if focal:
                focal_l, focal_r, focal_base = left, left + width, base
                focal_col = col
            gl = _glyph_by_dom.get(base, "")
            gl_html = f"<span class='arch-gl'> {esc(gl)}</span>" if gl else ""
            blocks.append(
                f"<div class='arch-dom{' focal' if focal else ''}' "
                f"style='left:{left:.1f}%;width:{width:.1f}%;background:{col}' "
                f"title='{esc(d['label'])} · {ds}–{de}'><span>{esc(base)}{gl_html}</span></div>"
            )
        # Funnel connector from the focal block (top) to the full track width
        # (bottom). Only when we located the focal domain in the manifest.
        connector = ""
        if focal_l is not None:
            connector = (
                '<svg class="zoom-svg" viewBox="0 0 100 20" preserveAspectRatio="none" '
                'aria-hidden="true">'
                f'<polygon points="{focal_l:.1f},0 {focal_r:.1f},0 100,20 0,20" '
                'fill="#d6dbd3"/></svg>'
            )
        cap_dom = (
            f"the <b>{esc(focal_base)}</b> section" if focal_base else "the highlighted section"
        )

        # Functional sites above the full-protein bar — ONE ROW PER KIND (active /
        # binding / disulfide), each with a left-hand category label. The bar, the
        # funnel and every marker row are laid out as label-gutter + track, so they
        # all share one left gutter and stay column-aligned. Disulfide-bonded
        # cysteines are joined by a HORIZONTAL green line in the disulfide row.
        _ROWL = {
            "active": "active sites",
            "binding": "binding sites",
            "disulfide": "disulfide bonds",
        }
        by_kind: dict = {}
        kinds_here, pos, ss_pairs = [], {}, []
        for fs in func_sites or []:
            r = fs.get("resi") or fs.get("chain_residue")
            if r is None or not (1 <= r <= L):
                continue
            kind = fs.get("kind") or "site"
            if kind not in _ROWL:  # drop generic "site" / unknown kinds
                continue
            fp = max(0.0, min(100.0, (r - 0.5) / L * 100))
            by_kind.setdefault(kind, []).append((fp, fs.get("label", "")))
            kinds_here.append(kind)
            pos[r] = fp
            if kind == "disulfide" and fs.get("partner") is not None:
                ss_pairs.append((r, fs["partner"], fp))

        def _arch_row(label, inner, cls=""):
            return (
                f"<div class='arch-row {cls}'><span class='arch-lbl'>{label}</span>"
                f"<div class='arch-track'>{inner}</div></div>"
            )

        rows_html = ""
        for kind in ("active", "binding", "disulfide"):
            if kind not in by_kind:
                continue
            col = brief_style.func_site_color(kind)
            cells = "".join(
                f"<div class='fsite {esc(kind)}' style='left:{fp:.2f}%;background:{col}' "
                f"title='{esc(lab)}'></div>"
                for fp, lab in by_kind[kind]
            )
            links = ""
            if kind == "disulfide":
                seen_pair = set()
                for r, partner, fp in ss_pairs:
                    if partner in pos and tuple(sorted((r, partner))) not in seen_pair:
                        seen_pair.add(tuple(sorted((r, partner))))
                        x1, x2 = sorted((fp, pos[partner]))
                        links += (
                            f"<div class='ss-line' style='left:{x1:.2f}%;"
                            f"width:{max(0.3, x2 - x1):.2f}%;background:{col}'></div>"
                        )
            rows_html += _arch_row(_ROWL[kind], links + cells)

        # Grey box behind the ◆ rows when the sites are INFERRED (projected from a
        # reviewed relative), not read from the focal protein's own UniProt entry.
        inferred = bool(func_ref) and func_ref != acc
        fs_rows = (
            f"<div class='fs-rows{' inferred' if inferred else ''}'>{rows_html}</div>"
            if rows_html
            else ""
        )

        bar_row = _arch_row("", f"<div class=\"arch-bar\">{''.join(blocks)}</div>", "arch-barrow")
        funnel_row = _arch_row("", connector, "arch-funnelrow") if connector else ""

        arch_html = (
            f'<p class="arch-cap">Full protein — {esc(acc)}, {L} aa '
            f"({cap_dom} is expanded below)</p>"
            f'<div class="arch-annot">{fs_rows}{bar_row}{funnel_row}</div>'
        )

        if rows_html:
            _link = (
                (
                    f'<a class="uni" href="https://www.uniprot.org/uniprotkb/{esc(func_ref)}/entry" '
                    f'target="_blank" rel="noopener">{esc(func_ref)}</a>'
                )
                if func_ref
                else ""
            )
            swatches = ", ".join(
                f"<span style='color:{brief_style.func_site_color(k)}'>◆</span> {_ROWL[k]}"
                for k in ("active", "binding", "disulfide")
                if k in set(kinds_here)
            )
            if func_ref and func_ref == acc:
                func_sub = (
                    f" Functional sites on the schematic ({swatches}) from this "
                    f"protein's UniProt entry ({_link})."
                )
            elif func_ref:
                func_sub = (
                    f" Functional sites on the schematic ({swatches}) — {_link}'s, "
                    f"projected via the alignment."
                )

    # When the outlier has NO substitutions at conserved columns (its divergence is
    # physicochemical/structural, or only a boundary indel), sections 2-3 would be
    # empty grids that read as broken. Suppress them and drop a single note into
    # section 1 instead; the arch, the physchem panel, and the structural-divergence
    # section still carry the evidence.
    hl_pct = round(highlight * 100)
    metric_name = METRIC_NAMES[COLOR_METRIC]

    # Deletions (columns the orthogroup conserves but this domain lacks) are not
    # substitutions, so they don't get a tick, but they still matter. Mark each
    # contiguous deleted run with an up-triangle ▲ below the domain track.
    del_marks, del_sub = "", ""
    dels = sorted(
        (p for p in div.get("positions", []) if p.get("kind") == "deletion"),
        key=lambda p: (p.get("alignment_col") or 0),
    )
    runs: list[dict] = []
    for p in dels:
        col, cr, aa = p.get("alignment_col"), p.get("chain_residue"), p.get("consensus_aa") or ""
        if runs and col is not None and col == runs[-1]["last"] + 1:
            runs[-1]["last"] = col
            runs[-1]["n"] += 1
            runs[-1]["seq"] += aa
        else:
            runs.append({"last": col, "n": 1, "seq": aa, "cr": cr})
    if runs and s0 is not None and s1 and s1 > s0:
        for r in runs:
            cr = r["cr"]
            if cr is None:
                continue
            fp = min(99.0, max(0.0, (cr - s0) / (s1 - s0) * 100))
            plural = "s" if r["n"] != 1 else ""
            del_marks += (
                f"<div class='del-mark' style='left:{fp:.1f}%' "
                f"title='{r['n']} deleted residue{plural} ({esc(r['seq'])})'>▲</div>"
            )
        del_sub = " ▲ marks a residue the orthogroup conserves but this domain lacks (a deletion)."

    # Functional sites that fall INSIDE the focal domain are drawn on the track (the
    # extracted-domain inset) as dashed vertical lines spanning its height, coloured
    # per kind, so their location within the domain sits alongside the divergent ticks.
    track_fsites = ""
    if s0 is not None and s1 and s1 > s0:
        for fs in func_sites or []:
            r = fs.get("resi") or fs.get("chain_residue")
            kind = fs.get("kind") or "site"
            if r is None or kind not in ("active", "binding", "disulfide") or not (s0 <= r <= s1):
                continue
            fp = min(100.0, max(0.0, (r - s0) / (s1 - s0) * 100))
            col = brief_style.func_site_color(kind)
            # line and ◆ are siblings on the track, BOTH anchored at left:fp% and
            # self-centred there, so neither depends on the other's border geometry.
            track_fsites += (
                f"<div class='track-fsite' style='left:{fp:.2f}%;"
                f"border-color:{col}' title='{esc(fs.get('label', ''))}'></div>"
                f"<span class='track-fdia' style='left:{fp:.2f}%;"
                f"background:{col}'></span>"
            )
    if track_fsites:
        func_sub += (
            " Dashed lines on the track mark the sites that fall inside this domain, "
            "each with its coloured ◆ at the site."
        )
    # Per-domain modality glyph legend — prose, right after the functional-site note,
    # rather than a block under the architecture bar. Explains the o/-/· marks on the
    # schematic domain labels (the cross-domain view).
    if _glyph_by_dom and arch_html:
        func_sub += (
            " Each domain in the schematic above is marked with its per-modality outlier "
            "status (sequence tree, physicochemical, structural): o = outlier, - = "
            "tested-clean, · = not scored, so a flagged sibling domain is visible at a glance."
        )

    # Label the track (the zoomed focal domain) in the blank left gutter, so it reads
    # as the same domain the architecture bar highlights — expanded.
    _domlab = brief_style.base_domain(div.get("domain", "")) or ""
    track_domlabel = f'<span class="track-domlabel">{esc(_domlab)}</span>' if _domlab else ""
    # Dotted outline on the zoom track, coloured to match the focal block in the
    # architecture bar above, so it's obvious which domain is expanded.
    track_style = f' style="border-color:{focal_col}"' if focal_col else ""

    no_subs = len(positions) == 0
    if no_subs:
        seq_note = (
            '<p class="cons-note" style="margin:14px 0 0;padding:14px 16px;background:var(--card);'
            'border:1px solid var(--line);border-radius:10px">This outlier has <b>no substitutions '
            "at conserved columns</b>: at every position the orthogroup conserves, it carries the "
            "consensus residue. Its divergence is physicochemical and/or structural (see the "
            "drivers panel above and the structural-divergence section below), not a sequence "
            "substitution"
            + (" (any deletions are marked ▲ on the track above)." if runs else ".")
            + "</p>"
        )
        sec2 = sec3 = ""
    else:
        seq_note = ""
        # Build the alignment rows once, then (arcadia) wrap them in labelled dashed
        # bands so the data TYPES read as groups: the amino-acid rows (conservation /
        # consensus / target) under "Amino acids", the backbone row under "Structure",
        # and the chain-residue row as a borderless band below — every band shares the
        # same left rail + box padding so all columns stay vertically aligned.
        _arc_grp = brief_style.is_arcadia(style)
        _r_cons = f'<div class="aln-row"><span class="rowlab consv">conservation</span>{bars}</div>'
        _r_pct = f'<div class="aln-row"><span class="rowlab consv"></span>{pcts}</div>'
        _r_consensus = (
            f'<div class="aln-row cells"><span class="rowlab cons">consensus</span>{cons_row}</div>'
        )
        _r_target = (
            f'<div class="aln-row cells"><span class="rowlab tam">target</span>{tgt_row}</div>'
        )
        _r_chain = f'<div class="aln-row nums-row"><span class="rowlab consv">chain residue</span>{nums}</div>'
        if _arc_grp:

            def _aband(label, inner, cls=""):
                lab = (
                    f'<span class="agroup-lab"><span>{esc(label)}</span></span>'
                    if label
                    else '<span class="agroup-lab"></span>'
                )
                return f'<div class="agroup {cls}">{lab}<div class="agroup-box">{inner}</div></div>'

            aln_body = _aband("Amino acids", _r_cons + _r_pct + _r_consensus + _r_target)
            if struct_block:
                aln_body += _aband("Structure", struct_block, "struct")
            aln_body += _aband("", _r_chain, "plain")
        else:
            aln_body = _r_cons + _r_pct + _r_consensus + _r_target + struct_block + _r_chain
        # the amino-acid legend keys (consensus / near-invariant / Grantham ramp); in the
        # grouped layout, box them in the SAME grey dashed line as the "Amino acids" band
        # so the legend pairs visually with its section (struct keys keep the blue box).
        _aa_legend = (
            '<span class="lg"><span class="sw cons"></span> genus consensus</span>'
            '<span class="lg"><span class="sw key"></span> near-invariant column</span>'
            '<span class="lg"><span style="display:flex;flex-direction:column"><span class="gradbar">'
            '</span><span class="gradends"><span>conservative</span><span>radical</span></span></span> '
            f'target, by <span class="metric-name">{metric_name}</span></span>'
        )
        if _arc_grp:
            _aa_legend = f'<span class="aa-legend">{_aa_legend}</span>'
        _legend_html = f'<div class="aln-legend">{_aa_legend}{struct_legend}</div>'
        sec2 = (
            '<p class="sec-label">2 · Genus consensus vs. target</p>'
            f'<p class="sec-sub">Bar height = fraction of homologs carrying the consensus residue. '
            f"Columns ≥{hl_pct}% conserved are outlined. Each <b>target</b> tile is shaded by its "
            f'<b class="metric-name">{metric_name}</b> from the consensus residue, pale for a '
            f"conservative swap, deep amber for a physicochemically radical one (hover a tile for "
            f"the score).</p>"
            '<div class="metric-toggle" role="group" aria-label="Colour metric">'
            '<span class="mt-label">colour by</span>'
            '<button type="button" class="mbtn" data-m="grantham" aria-pressed="false">Grantham</button>'
            '<button type="button" class="mbtn" data-m="driver" aria-pressed="false">charge-aware</button>'
            "</div>"
            '<div class="panel"><p class="scroll-hint">↔ scroll horizontally to see all columns</p>'
            '<div class="aln-scroll"><div class="aln">'
            f"{aln_body}"
            "</div></div>"
            # arcadia: legends sit BELOW the white panel (each boxed key gets its own
            # white fill so the dashed/blue outline reads on the cream page); default
            # keeps them inside the panel above the struct note.
            + ("" if _arc_grp else _legend_html)
            + f"{struct_note}</div>"
            + (_legend_html if _arc_grp else "")
        )
        sec3 = '<p class="sec-label">3 · Near-invariant positions along the domain</p>' + cards

    return (
        TEMPLATE.format(
            title=title,
            lede=lede,
            chips="\n    ".join(chips),
            protein_arch=arch_html,
            track_ticks="".join(ticks),
            flags=flag_html,
            func_sub=func_sub,
            del_sub=del_sub,
            del_marks=del_marks,
            track_fsites=track_fsites,
            track_domlabel=track_domlabel,
            track_style=track_style,
            axis=axis,
            seq_note=seq_note,
            sec2=sec2,
            sec3=sec3,
            mech=mech,
            evidence=slice_html,
            struct_section=struct_section,
            references=_references_html(references, og),
            highlight=hl_pct,
            n_bg=esc(n_bg),
            basis=esc(div.get("coordinate_basis", "")),
            source=esc(div.get("source", "")),
            acc=esc(acc),
            plddt_note=(
                f" The domain model is high-confidence (mean pLDDT {plddt:.1f})."
                if plddt is not None
                else ""
            ),
            root_css=brief_style.root_css(style, embed_fonts=False),
            ramp_lo=RAMP_LO,
            ramp_hi=RAMP_HI,
        )
        + _toggle_script()
    )


TEMPLATE = """<!doctype html>
<meta charset="utf-8">
<title>{title}</title>
<style>
  {root_css}
  *{{box-sizing:border-box}}
  body{{margin:0;background:var(--paper);color:var(--ink);font-family:var(--sans);
    line-height:1.55;-webkit-font-smoothing:antialiased}}
  .wrap{{max-width:820px;margin:0 auto;padding:48px 24px 64px}}
  .eyebrow{{font-family:var(--mono);font-size:11px;letter-spacing:.14em;text-transform:uppercase;color:var(--teal);margin:0 0 14px;font-weight:600}}
  h1{{font-family:var(--serif);font-weight:600;font-size:30px;line-height:1.18;margin:0 0 14px;text-wrap:balance;letter-spacing:-.01em}}
  .lede{{font-size:16px;color:var(--ink-soft);margin:0 0 22px;max-width:64ch}}
  .provenance{{display:flex;flex-wrap:wrap;gap:8px 10px;font-family:var(--mono);font-size:12px;padding:14px 0 0;border-top:1px solid var(--line)}}
  .tag{{background:var(--card);border:1px solid var(--line);border-radius:5px;padding:4px 9px;color:var(--ink-soft);white-space:nowrap}}
  .tag b{{color:var(--ink);font-weight:600}} .tag.ok b{{color:var(--teal)}}
  .sec-label{{font-family:var(--mono);font-size:13px;letter-spacing:.12em;text-transform:uppercase;color:var(--ink-faint);margin:44px 0 8px;font-weight:600}}
  .sec-sub{{font-size:14px;color:var(--ink-soft);margin:0 0 20px;max-width:64ch}}
  .panel{{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:24px 26px}}
  /* full-protein architecture schematic — sits at the TOP of the section-1
     panel: the chain as a light bar, each annotated domain a coloured block
     (positioned by residue span), the focal domain outlined, then a funnel
     connector fanning from the focal block to the full-width track below.
     Colours match the OG-alignment viewer + 2D plots. */
  .arch-cap{{font-family:var(--mono);font-size:11px;color:var(--ink-faint);margin:0 0 9px}}
  /* per-domain modality glyph appended to the block label (legend is in the prose) */
  .arch-dom .arch-gl{{letter-spacing:2px;font-weight:400;opacity:.92}}
  .arch-cap b{{color:var(--ink-soft)}}
  .arch-bar{{position:relative;height:28px;border-radius:6px;background:var(--line);overflow:visible}}
  .arch-dom{{position:absolute;top:0;bottom:0;border-radius:5px;display:flex;align-items:center;justify-content:center;overflow:hidden;color:#fff;font-family:var(--mono);font-size:10px}}
  .arch-dom span{{padding:0 4px;white-space:nowrap;text-shadow:0 1px 1px rgba(0,0,0,.28)}}
  /* focal domain: no heavy outline — the funnel connector below already marks it;
     just keep it on top so it isn't overdrawn by a neighbour. */
  .arch-dom.focal{{z-index:2}}
  .zoom-svg{{display:block;width:100%;height:20px}}
  /* N-term/domain/C-term row now sits BELOW the track. The track, its labels and
     the axis are inset by the arch label gutter (116px + 9px gap) so the
     domain-difference track fills the same track column and aligns with the
     architecture bar + ◆ rows above it. */
  .track-head{{display:flex;justify-content:space-between;font-family:var(--mono);font-size:11.5px;color:var(--ink-faint);margin:7px 0 0 125px}}
  /* focal-domain inset + funnel are a slightly DARKER grey than the arch-bar
     backbone (var(--line)), so the zoomed domain stands apart from the non-domain
     chain. Kept in sync with the funnel polygon fill below. */
  .track{{position:relative;height:34px;border-radius:6px;background:#d6dbd3;border:2px dotted #c9cfc6;margin:80px 0 18px 125px}}
  /* label in the blank left gutter naming the domain this track zooms into */
  .track-domlabel{{position:absolute;left:-125px;top:0;bottom:0;width:116px;display:flex;flex-direction:column;align-items:flex-end;justify-content:center;gap:1px;padding-right:9px;text-align:right;font-family:var(--mono);font-size:12px;color:var(--ink-soft);line-height:1.1}}
  /* deletion markers: an up-triangle just below the track, one per contiguous
     deleted run (columns the orthogroup conserves but this domain lacks) */
  .del-mark{{position:absolute;bottom:-15px;transform:translateX(-50%);color:var(--figvar-ink,var(--figvar));font-size:11px;line-height:1;z-index:2;cursor:default}}
  .tick{{position:absolute;top:-7px;bottom:-7px;width:2px;background:var(--tick);transform:translateX(-1px)}}
  .tick.focus{{width:3px;background:var(--figvar);z-index:3}}
  .flag{{position:absolute;transform:translateX(-50%);font-family:var(--mono);font-size:11px;line-height:15px;font-weight:600;color:var(--figvar-ink,var(--figvar));white-space:nowrap;background:var(--card);padding:1px 5px;border:1px solid var(--figvar-soft);border-radius:4px}}
  /* Connector runs from the flag's bottom down to (slightly into) the track.
     --stub is set PER FLAG from its staggered top offset, so a label on the
     higher row reaches the track instead of floating above it. */
  .flag:after{{content:"";position:absolute;left:50%;top:100%;width:1px;height:var(--stub,10px);background:var(--figvar)}}
  .fsite{{position:absolute;width:9px;height:9px;background:var(--gap);border:1.5px solid var(--paper);transform:translateX(-50%) rotate(45deg);z-index:2}}
  /* functional sites above the full-protein architecture bar — one labelled ROW per
     kind (active/binding/disulfide). Every row is [label gutter | track]; the bar
     and funnel use the same gutter so all stay column-aligned. The disulfide row
     joins bonded cysteines with a horizontal green line. */
  .arch-annot{{margin:0 0 4px}}
  /* grey box behind the ◆ rows = the functional sites are INFERRED (projected from
     a relative), not read from this protein's own UniProt record */
  .fs-rows.inferred{{border:1px dashed rgba(120,122,128,.55);border-radius:7px;padding:3px 0}}
  /* functional site inside the focal domain, drawn on the track as a dashed vertical
     line spanning its height (colour set inline per kind) */
  /* dashed line self-centred on fp% (translateX offsets the 1.5px border so its
     centre lands on the residue position, not 0.75px to the right of it) */
  .track-fsite{{position:absolute;top:0;bottom:0;width:0;border-left:1.5px dashed;transform:translateX(-0.75px);z-index:1}}
  /* ◆ also self-centred on fp%, matching the architecture-bar functional-site diamonds */
  .track-fdia{{position:absolute;top:50%;width:9px;height:9px;border:1.5px solid var(--paper);transform:translate(-50%,-50%) rotate(45deg);z-index:3}}
  .arch-row{{display:flex;align-items:center;gap:9px;height:14px}}
  .arch-lbl{{flex:0 0 116px;text-align:right;font-family:var(--mono);font-size:10px;color:var(--ink-soft);white-space:nowrap;line-height:1}}
  .arch-track{{position:relative;flex:1 1 auto;height:100%}}
  .arch-track .fsite{{bottom:3px}}
  .ss-line{{position:absolute;bottom:6px;height:2px;z-index:1}}
  .arch-barrow{{height:28px;margin-top:2px}}
  .arch-funnelrow{{height:20px}}
  .axis{{display:flex;justify-content:space-between;font-family:var(--mono);font-size:11px;color:var(--ink-faint);margin-left:125px}}
  .aln-scroll{{overflow-x:auto;padding-bottom:6px;margin-top:6px}}
  /* affordance so readers notice the alignment/slice scrolls horizontally */
  .scroll-hint{{font-family:var(--mono);font-size:10px;letter-spacing:.04em;color:var(--ink-faint);margin:0 0 6px}}
  .aln{{display:inline-block;min-width:100%}}
  /* section-3 data-type bands (arcadia): dashed box + rotated left label around a
     group of rows, mirroring section 4's bands. Every band shares the 30px rail +
     1px box border + 8px box padding-left, so all columns stay vertically aligned
     (the 'plain' chain-residue band keeps them via a transparent border). */
  .agroup{{display:flex;align-items:stretch;gap:6px;width:max-content;min-width:100%}}
  .agroup+.agroup{{margin-top:7px}}
  .agroup-lab{{flex:0 0 30px;display:flex;align-items:center;justify-content:center}}
  .agroup-lab span{{writing-mode:vertical-rl;transform:rotate(180deg);text-align:center;font-family:var(--mono);font-size:9px;letter-spacing:.08em;text-transform:uppercase;color:var(--ink-faint)}}
  .agroup-box{{flex:1 1 auto;min-width:0;border:1px dashed rgba(120,122,128,.5);border-radius:7px;padding:8px 10px 8px 8px}}
  /* the structural band's box is a solid BLUE line (ties the blue = family-RMSF /
     structural-divergence colour to the whole section, not just the row label) */
  .agroup.struct .agroup-box{{border:1.5px solid var(--srmsf-div)}}
  .agroup.plain{{margin-top:-4px}}
  .agroup.plain .agroup-box{{border-color:transparent;padding-top:0;padding-bottom:0}}
  .agroup.plain .aln-row.nums-row{{margin-top:0}}
  .aln-row{{display:flex;align-items:flex-end;gap:5px}}
  .aln-row.cells{{align-items:stretch}}
  /* chain-residue numbers row (now below family RMSF Å): centre the vertical numbers
     with their label instead of bottom-aligning them */
  .aln-row.nums-row{{align-items:center;margin-top:5px}}
  .aln-row.nums-row .colnum{{margin-top:0}}
  .rowlab{{flex:0 0 112px;min-width:0;font-family:var(--mono);font-size:12px;text-align:right;padding-right:8px;align-self:center;white-space:nowrap}}
  .rowlab.cons{{color:var(--teal-deep);font-weight:600}}
  .rowlab.tam{{color:var(--figvar-ink,var(--figvar));font-weight:600}}
  .rowlab.consv{{color:var(--ink-faint)}}
  .col{{flex:0 0 40px;display:flex;flex-direction:column;align-items:center}}
  .cbar{{width:40px;height:46px;display:flex;align-items:flex-end;justify-content:center;margin-bottom:5px}}
  .cbar i{{display:block;width:20px;background:var(--teal);border-radius:2px 2px 0 0;opacity:.85}}
  .cpct{{font-family:var(--mono);font-size:9.5px;color:var(--ink-faint);margin-bottom:4px;font-variant-numeric:tabular-nums}}
  .tile{{width:40px;height:40px;border-radius:6px;display:flex;align-items:center;justify-content:center;font-family:var(--mono);font-weight:700;font-size:18px;border:1px solid var(--line)}}
  .tile.cons{{background:var(--cons-bg);color:var(--teal-deep)}}
  .tile.tam.diff{{background:var(--amber-soft);color:var(--amber-text);border-color:var(--amber)}}
  .tile.tam.diff.key{{border-color:var(--figvar) !important;outline:2px solid var(--figvar);outline-offset:1px}}
  .colnum{{font-family:var(--mono);font-size:10.5px;color:var(--ink-faint);margin-top:6px;font-variant-numeric:tabular-nums;writing-mode:vertical-rl;transform:rotate(180deg);height:34px}}
  .srmsf{{width:40px;height:24px;display:flex;align-items:center;justify-content:center;font-family:var(--mono);font-size:11px;border-radius:4px;font-variant-numeric:tabular-nums;margin-top:4px}}
  .srmsf.cons{{background:var(--srmsf-cons);color:var(--teal-deep)}}
  .srmsf.mid{{background:var(--amber-soft);color:var(--amber-text)}}
  .srmsf.hi{{background:var(--srmsf-hi);color:var(--neg)}}
  .srmsf.div{{background:var(--srmsf-div);color:#fff;font-weight:700}}
  .srmsf.none{{color:var(--ink-faint)}}
  .col.key .colnum{{color:var(--figvar-ink,var(--figvar));font-weight:600}}
  .aln-legend{{display:flex;flex-wrap:wrap;gap:16px;font-size:12px;color:var(--ink-soft);margin-top:18px}}
  /* amino-acid legend keys boxed in the same grey dashed line as the "Amino acids"
     band (pairs with the blue struct-key box, which mirrors the "Structure" band) */
  .aa-legend{{display:inline-flex;flex-wrap:wrap;align-items:center;gap:8px 14px;background:var(--card);border:1px dashed rgba(120,122,128,.5);border-radius:8px;padding:5px 11px}}
  /* pale box tying the structural-RMSF row label to its legend key (same tint), with
     the full explanation on hover instead of a paragraph below */
  .srmsf-key{{position:relative;display:inline-flex;flex-wrap:wrap;align-items:center;gap:8px 14px;background:var(--card);border:1.5px solid var(--srmsf-div);border-radius:8px;padding:5px 11px;cursor:help}}
  .srmsf-info{{display:inline-flex;align-items:center;gap:5px;font-family:var(--mono);font-size:10px;color:var(--srmsf-div);white-space:nowrap}}
  .srmsf-ibadge{{display:inline-flex;align-items:center;justify-content:center;width:14px;height:14px;border:1px solid var(--srmsf-div);border-radius:50%;font-family:var(--serif);font-style:italic;font-size:10px;line-height:1}}
  /* hover/focus tooltip: a real element (not native title) so long text + bold render */
  .srmsf-tip{{position:absolute;left:0;top:calc(100% + 8px);z-index:30;display:none;width:min(440px,86vw);background:var(--ink);color:var(--paper);padding:11px 13px;border-radius:8px;box-shadow:0 6px 24px rgba(0,0,0,.22);font-family:var(--sans);font-size:12px;font-weight:400;line-height:1.5;letter-spacing:normal;text-transform:none;white-space:normal}}
  .srmsf-tip b{{color:#fff;font-weight:700}} .srmsf-tip em{{font-style:italic}}
  .srmsf-key:hover .srmsf-tip,.srmsf-key:focus-within .srmsf-tip{{display:block}}
  .rowlab.srmsf-lab{{color:var(--srmsf-div)}}
  .lg{{display:inline-flex;align-items:center;gap:7px}}
  .sw{{width:14px;height:14px;border-radius:3px;border:1px solid var(--line)}}
  .sw.cons{{background:var(--cons-bg)}} .sw.diff{{background:var(--amber-soft);border-color:var(--amber)}}
  .sw.key{{background:var(--amber-soft);outline:2px solid var(--figvar);outline-offset:-3px}}
  .gradbar{{width:210px;height:14px;border-radius:3px;border:1px solid var(--line);background:linear-gradient(90deg,{ramp_lo},{ramp_hi})}}
  .gradends{{display:flex;justify-content:space-between;width:210px;font-family:var(--mono);font-size:10.5px;color:var(--ink-faint);margin-top:3px}}
  .metric-toggle{{display:inline-flex;align-items:center;gap:8px;margin:0 0 16px;font-family:var(--mono)}}
  .mt-label{{color:var(--ink-faint);text-transform:uppercase;letter-spacing:.11em;font-size:10.5px}}
  .mbtn{{font-family:var(--mono);font-size:12px;padding:5px 12px;border:1px solid var(--line);background:var(--card);color:var(--ink-soft);border-radius:6px;cursor:pointer}}
  .mbtn[aria-pressed="true"]{{background:var(--amber-soft);border-color:var(--amber);color:var(--amber-text);font-weight:600}}
  .mbtn:focus-visible{{outline:2px solid var(--teal);outline-offset:2px}}
  .tile.tam{{transition:background .16s ease,color .16s ease}}
  @media (prefers-reduced-motion:reduce){{.tile.tam{{transition:none}}}}
  .card{{background:var(--card);border:1px solid var(--line);border-radius:12px;padding:22px 24px;margin-bottom:18px}}
  .card-top{{display:flex;align-items:baseline;gap:12px;flex-wrap:wrap;margin-bottom:14px}}
  .mut{{font-family:var(--mono);font-size:22px;font-weight:600}}
  .mut .from{{color:var(--teal)}} .mut .to{{color:var(--figvar-ink,var(--figvar))}} .mut .pos{{color:var(--ink)}}
  .coords{{font-family:var(--mono);font-size:12px;color:var(--ink-faint);margin-left:auto}}
  .role{{font-family:var(--mono);font-size:11px;letter-spacing:.06em;text-transform:uppercase;font-weight:600;padding:3px 8px;border-radius:4px}}
  .role.charge{{background:var(--neg-soft);color:var(--neg)}}
  .role.arom{{background:var(--amber-soft);color:var(--amber-text)}}
  .cons-note{{font-size:13px;color:var(--ink-soft);margin:0}}
  .mech{{background:var(--mech-bg);color:var(--mech-fg);border-radius:14px;padding:28px 26px}}
  .mech-eyebrow{{font-family:var(--mono);font-size:11px;letter-spacing:.12em;text-transform:uppercase;color:var(--mech-accent);font-weight:600;margin:0 0 18px}}
  .mech-flow{{display:flex;gap:14px;flex-wrap:wrap}}
  .mech-out{{background:linear-gradient(160deg,var(--mech-out-a),var(--mech-out-b));border:1px solid var(--mech-out-border);border-radius:10px;padding:18px 22px;display:flex;flex-direction:column;gap:6px}}
  .mech-out .pi{{font-family:var(--serif);font-size:24px;font-weight:600;color:#fff}}
  .mech-out .pi.sub{{font-size:18px}} .mech-out .pi .up{{color:var(--mech-up)}}
  .mech-out .z{{font-family:var(--mono);font-size:12px;color:var(--mech-z)}}
  .mech-cap{{font-size:13px;color:var(--mech-cap);margin:18px 0 0;line-height:1.5}}
  .slice .slice-scroll{{overflow-x:auto;font-family:var(--mono);font-size:13px;line-height:1.7}}
  .srow{{display:flex;align-items:center;white-space:nowrap}}
  .slab{{flex:0 0 140px;min-width:0;overflow:hidden;display:flex;flex-direction:column;align-items:flex-end;text-align:right;padding-right:12px;color:var(--ink-faint);font-size:11px;line-height:1.25}}
  .slab .sacc{{display:block;color:var(--ink-soft);font-weight:600}}
  .slab .ssp{{display:block;font-style:italic;font-size:9.5px;font-weight:400;color:var(--ink-faint);opacity:.85;margin-top:-3px;line-height:1.15}}
  .slab.tgt{{color:var(--figvar-ink,var(--figvar));font-weight:600}}
  .slab.tgt .sacc{{color:var(--figvar-ink,var(--figvar))}}
  .slab.tgt .ssp{{color:var(--figvar-ink,var(--figvar));opacity:.8}}
  /* similarity-band brackets: dashed box round each group of 3, visible mid-scroll,
     with a fixed-width left rail carrying the band label rotated 90° to the left */
  .sgroup{{display:flex;align-items:stretch;width:max-content;min-width:100%;margin:6px 0;gap:5px}}
  .sgroup-lab{{flex:0 0 32px;display:flex;align-items:center;justify-content:center}}
  .sgroup-lab .slw{{writing-mode:vertical-rl;transform:rotate(180deg);text-align:center;line-height:1.3;font-family:var(--mono);font-size:8px;letter-spacing:.06em;text-transform:uppercase;color:var(--ink-faint)}}
  .sgroup-box{{flex:1 1 auto;min-width:0;border:1px dashed rgba(120,122,128,.5);border-radius:6px;padding:3px 6px 3px 0}}
  .sgroup.plain{{margin:0}}
  .sgroup.plain .sgroup-box{{border-color:transparent;border-radius:0;padding-top:0;padding-bottom:0}}
  /* ruler row: pull the ↑ marks up snug under the last group's bottom border */
  .sgroup.ruler{{margin-top:-8px}}
  .sgroup.ruler code.ruler{{line-height:1}}
  .srow code{{color:var(--ink-soft);letter-spacing:1px}}
  .srow code.tgt{{color:var(--ink);font-weight:600}}
  .srow code.ruler{{color:var(--figvar-ink,var(--figvar));letter-spacing:1px}}
  .kcol{{background:var(--figvar-soft);color:var(--figvar-text);border-radius:3px;padding:0;font-weight:700}}
  code.tgt .kcol{{outline:1.5px solid var(--figvar)}}
  .stag{{color:var(--figvar-ink,var(--figvar));font-size:11px;padding-left:8px}}
  .reflist{{list-style:none;padding:0;margin:0;display:flex;flex-direction:column;gap:12px}}
  .ref{{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px}}
  .ref-sum{{font-size:14px;color:var(--ink)}}
  .ref-cite{{font-size:12.5px;color:var(--ink-faint);margin-top:7px;line-height:1.5}}
  .ref-cite a{{color:var(--teal);text-decoration:none;font-family:var(--mono);font-size:12px}}
  .ref-cite a:hover{{text-decoration:underline}}
  .uni{{color:var(--teal);text-decoration:none}} .uni:hover{{text-decoration:underline}}
  .foot{{margin-top:34px;padding-top:18px;border-top:1px solid var(--line);font-size:12.5px;color:var(--ink-faint);line-height:1.6}}
  .foot b{{color:var(--ink-soft)}} .foot .em{{color:var(--ink-soft);font-style:italic}}
  @media (max-width:560px){{h1{{font-size:25px}}.coords{{margin-left:0;flex-basis:100%}}.rowlab{{flex-basis:64px;font-size:11px}}}}
</style>

<div class="wrap">
  <p class="eyebrow">divergent-conserved positions · orthogroup own frame</p>
  <h1>{title}</h1>
  <p class="lede">{lede}</p>
  <div class="provenance">
    {chips}
  </div>

  <p class="sec-label">1 · Variable sites along the domain</p>
  <p class="sec-sub">Each tick is a column where the target carries a different residue than the conserved genus consensus. Near-invariant ones (≥{highlight}%) are labelled.{del_sub}{func_sub}</p>
  <div class="panel">
    {protein_arch}
    <div class="track"{track_style}>{track_domlabel}{flags}{track_ticks}{track_fsites}{del_marks}</div>
    <div class="axis">{axis}</div>
    <div class="track-head"><span>N-term</span><span>domain</span><span>C-term</span></div>
  </div>
  {seq_note}

  {sec2}

  {struct_section}

  {evidence}

  {sec3}
  {mech}

  {references}

  <p class="foot">
    <b>Frame:</b> conservation, consensus and occupancy are computed within the orthogroup's own MSA over the {n_bg} background members (the target excluded, so it can't mask its own signal). <b>Coordinates:</b> <span class="em">alignment_col</span> is the 0-based MSA column; <span class="em">chain residue</span> is the target's own full-chain numbering (basis: {basis}). Source: {source}.{plddt_note} Numbers are derived from the triage MSA, not a hand-curated alignment — regenerate with <span class="em">scripts/render_divergence_figure.py</span>.
  </p>
</div>
"""


# Live metric toggle. Plain string (NOT .format'd), so the JS braces stay
# literal. Each target tile carries data-style-<m>/data-t-<m> for both metrics
# and each card score a data-<m>; clicking a button swaps them in place.
_TOGGLE_JS = """
<script>
(function(){
  var NAMES = {grantham: "Grantham distance", driver: "charge/property divergence"};
  function apply(m){
    document.querySelectorAll(".tile.tam").forEach(function(el){
      var s = el.getAttribute("data-style-" + m), t = el.getAttribute("data-t-" + m);
      if (s) { el.style.cssText = s; }
      if (t) { el.setAttribute("title", t); }
    });
    document.querySelectorAll(".metric-name").forEach(function(el){ el.textContent = NAMES[m]; });
    document.querySelectorAll(".mbtn").forEach(function(b){
      b.setAttribute("aria-pressed", b.getAttribute("data-m") === m ? "true" : "false");
    });
  }
  document.querySelectorAll(".mbtn").forEach(function(b){
    b.addEventListener("click", function(){ apply(b.getAttribute("data-m")); });
  });
  apply("__INITIAL_METRIC__");
})();
</script>
"""


def _toggle_script() -> str:
    return _TOGGLE_JS.replace("__INITIAL_METRIC__", COLOR_METRIC)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("divergence_json", help="analyze_domain_divergence-shaped JSON")
    ap.add_argument("--detail", help="get_domain_detail JSON (organism, drivers, pLDDT)")
    ap.add_argument("--out", default="divergence_figure.html")
    ap.add_argument(
        "--highlight-threshold",
        type=float,
        default=0.95,
        help="conservation cutoff to outline/label a column (default 0.95)",
    )
    ap.add_argument(
        "--metric",
        choices=["grantham", "driver"],
        default="grantham",
        help="how the focal tile is shaded by distance from consensus: "
        "'grantham' (composition/polarity/volume, the standard) or "
        "'driver' (charge/hydropathy/aromaticity/volume — charge-sensitive, "
        "use when the candidate's signal is electrostatic). Default grantham.",
    )
    ap.add_argument(
        "--alignment",
        help="the per-domain .aln; enables REAL residue " "counts + a genuine sequence slice",
    )
    ap.add_argument(
        "--slice-members",
        help="comma-separated accessions to show as "
        "rows in the real slice (first = the outlier/target)",
    )
    ap.add_argument(
        "--slice-pad",
        type=int,
        default=8,
        help="columns of flanking context each side of the key columns",
    )
    ap.add_argument(
        "--references",
        help="JSON list of literature references "
        "(each: stance, summary, title, authors, year, journal, pmid/doi/url) "
        "rendered as a Literature section at the bottom",
    )
    ap.add_argument(
        "--struct-conservation",
        help="per-column structural conservation "
        "(domain_scoping *_struct_conservation.csv, or its JSON) — adds a "
        "backbone-RMSF row to the alignment block",
    )
    ap.add_argument(
        "--struct-divergent",
        help="this protein's structural-divergence "
        "(analyze_structural_divergence JSON, or *_struct_divergent.csv rows) — "
        "marks structurally-divergent columns + a Structure section",
    )
    ap.add_argument(
        "--style",
        default="default",
        choices=("default", "arcadia", "arcadia_accessible"),
        help="visual style: `default` (legacy), `arcadia` (Arcadia brand palette), "
        "or `arcadia_accessible` (arcadia re-tuned to WCAG 2.1 AA).",
    )
    args = ap.parse_args()

    global COLOR_METRIC
    COLOR_METRIC = args.metric

    def _load(path):
        if not path:
            return None
        text = Path(path).read_text()
        if path.endswith(".csv"):
            import csv as _csv
            import io as _io

            return list(_csv.DictReader(_io.StringIO(text)))
        return json.loads(text)

    div = json.loads(Path(args.divergence_json).read_text())
    detail = json.loads(Path(args.detail).read_text()) if args.detail else None
    members = [m.strip() for m in args.slice_members.split(",")] if args.slice_members else None
    references = json.loads(Path(args.references).read_text()) if args.references else None
    struct_cons = _load(args.struct_conservation)
    struct_div = _load(args.struct_divergent)
    _html = build(
        div,
        detail,
        args.highlight_threshold,
        aln_path=args.alignment,
        slice_members=members,
        slice_pad=args.slice_pad,
        references=references,
        struct_cons=struct_cons,
        struct_div=struct_div,
        style=args.style,
    )
    _html = brief_style.finalize_standalone(_html, args.style)
    Path(args.out).write_text(_html)
    n = len([p for p in div.get("positions", []) if p.get("kind") == "substitution"])
    print(
        f"wrote {args.out}  ({n} substitution columns; "
        f"highlight ≥{round(args.highlight_threshold*100)}%)"
    )
    print("Open it, or publish via the Artifact flow for a shareable link.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
