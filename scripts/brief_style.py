"""Shared design tokens for the candidate-brief renderers.

Used by ``render_candidate_brief``, ``render_divergence_figure`` and
``render_structure_viewer`` so the brief's look is driven by a single palette and
switching styles is one flag (``--style``), mirroring the figures pipeline.

Three styles:

* ``default`` — the brief's original teal/amber palette + system-font stacks.
  The token *values* are byte-identical to what the renderers hardcoded before,
  so ``--style default`` renders exactly as it always has (revertible).
* ``arcadia`` — the Arcadia Science brand palette (the same hexes as the plotting
  style guide / arcadia_pycolor) plus embedded Atkinson Hyperlegible web fonts,
  to match the style guide and approximate arcadiascience.com while staying
  compliant. Falls back to a non-embedded Atkinson font stack (with a warning)
  if the font files aren't installed, so a report never fails to build.
* ``arcadia_accessible`` — ``arcadia`` re-tuned to clear WCAG 2.1 AA. Inherits
  every arcadia token and overrides only the ones that failed as *text* (see
  :data:`_ARCADIA_ACCESSIBLE`); the renderers additionally gate real ``<h2>``
  headings, a ``lang`` attribute, table ``scope``, and viewer ARIA on
  :func:`is_accessible`. ``default`` and ``arcadia`` output is unchanged.

Each renderer emits its ``:root{…}`` from :func:`root_css` (which also emits the
``@font-face`` block for arcadia) and reads the few non-CSS colours (the residue
divergence ramp, the 3Dmol cartoon colours) from :func:`palette`.
"""

from __future__ import annotations
import base64
import glob
import os
import re
import sys

# --- CSS design tokens (superset across the three renderers) ----------------
# default values are copied verbatim from the renderers' original :root blocks.
_DEFAULT = {
    "paper": "#f4f7f6",
    "card": "#fff",
    "ink": "#16202e",
    "ink-soft": "#46586b",
    "ink-faint": "#7d8d9c",
    "line": "#dde6e4",
    "teal": "#1f7a6d",
    "teal-deep": "#155c52",
    "teal-soft": "#cfe6e1",
    "amber": "#cc7a1f",
    "amber-soft": "#f6e6cf",
    # figure "variant / near-invariant site" accent (section-1 flags, section-2
    # amino-acid squares, slice outliers). Default values == the amber trio so the
    # default figure renders byte-identically; arcadia rebrands these to purple.
    "figvar": "#cc7a1f",
    "figvar-soft": "#f6e6cf",
    "figvar-text": "#9a5c14",
    "neg": "#c33149",
    "neg-soft": "#f3d6dc",
    "slate": "#5b6b7d",
    # colour of the non-outlier variant ticks in the section-1 domain track. Its
    # default value == the old hardcoded `--slate`, so `--style default` renders
    # byte-identically; arcadia rebrands it to a neutral grey (see below).
    "tick": "#5b6b7d",
    "good": "#2d6a4f",
    "good-soft": "#d8ece1",
    "gap": "#b07d2b",
    "gap-soft": "#f3e6cd",
    "applied-text": "#b07d2b",  # text colour of the "speculative" applied-angle banner
    "violet": "#7b3fa0",
    # divergence-figure panel accents — routed through the palette so arcadia can
    # rebrand them; default values are the figure's original literals.
    "cons-bg": "#eef6f4",
    "amber-text": "#9a5c14",
    "srmsf-cons": "#dcefe9",
    "srmsf-hi": "#f3d6dc",
    "srmsf-div": "#c33149",
    "mech-bg": "#10202c",
    "mech-fg": "#e7eef0",
    "mech-accent": "#79c8bb",
    "mech-out-a": "#1d4b41",
    "mech-out-b": "#163b34",
    "mech-out-border": "#2c6a5c",
    "mech-up": "#7fe3c8",
    "mech-z": "#9fd9cd",
    "mech-cap": "#a9c2c0",
    "mono": 'ui-monospace,"SF Mono",Menlo,Consolas,monospace',
    "sans": '-apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif',
    "serif": 'Georgia,"Iowan Old Style",Cambria,"Times New Roman",serif',
    # non-CSS colours (Python-level): residue divergence ramp + 3Dmol cartoon.
    "ramp_lo": "#fbf1e0",
    "ramp_hi": "#8f3d0a",
    "cartoon_domain": "#1f7a6d",
    "cartoon_rest": "#d9e2e1",
    "mark_seq": "#c33149",
    "mark_struct": "#cc7a1f",
    "mark_both": "#7b3fa0",
    # per-domain palette (one colour per base domain) — matplotlib Set2, matching
    # the 2D architecture plots' default. Non-CSS (a list); excluded from :root.
    "domain_palette": [
        "#66c2a5",
        "#fc8d62",
        "#8da0cb",
        "#e78ac3",
        "#a6d854",
        "#ffd92f",
        "#e5c988",
        "#b3b3b3",
    ],
}

# Arcadia brand palette (matches the plotting style guide / arcadia_pycolor).
# Neutrals for paper/ink/lines; Seaweed as the teal accent, Amber/Dragon for
# the warm + negative signals, Aster for the "both" violet.
_ARCADIA = {
    "paper": "#FDF8F2",
    "card": "#FFFFFF",  # paper = arcadiascience.com section background (its warm cream)
    "ink": "#09090A",
    "ink-soft": "#43413F",
    "ink-faint": "#8F8885",
    "line": "#EBEDE8",
    "teal": "#3B9886",
    "teal-deep": "#2B7566",
    "teal-soft": "#D6EAE4",
    "amber": "#F28360",
    "amber-soft": "#FFE0D2",
    # sequence-divergent marker accent = Rose pink (matches the viewer's `mark_seq`),
    # with a light rose fill and a dark-rose text tone. This is the ONE hue for
    # "sequence-divergent site" across every renderer: section-1 near-invariant flags
    # + ticks, section-2 near-invariant column outlines, the slice ruler/highlights,
    # and the 3D sequence-break marks. The amber trio stays the physicochemical
    # MAGNITUDE ramp (target tiles / metric toggle) — a separate axis, left alone.
    "figvar": "#F898AE",
    "figvar-soft": "#FDE0E8",
    "figvar-text": "#A23A57",
    "neg": "#C85152",
    "neg-soft": "#F8C5C1",
    "slate": "#8A99AD",
    # non-outlier variant ticks (section-1 track) = a neutral grey, so they read as
    # "just a variant site" and never compete with the pink near-invariant flags.
    "tick": "#8F8885",
    "good": "#3B9886",
    "good-soft": "#D6EAE4",
    "gap": "#F7B846",
    "gap-soft": "#F5E4BE",
    "applied-text": "#8F8885",  # = ink-faint, so the "speculative" banner text matches section headers
    "violet": "#7A77AB",
    # divergence-figure panel accents, rebranded to Arcadia (dark seaweed panel,
    # warm dark amber text, seaweed/dragon-soft tints).
    "cons-bg": "#E7F1EE",
    "amber-text": "#8A4B2F",
    "srmsf-cons": "#D6EAE4",
    "srmsf-hi": "#F8C5C1",
    "srmsf-div": "#5088C5",  # structurally divergent = Aegean blue (matches the viewer's struct mark)
    "mech-bg": "#10332C",
    "mech-fg": "#EDE0D6",
    "mech-accent": "#8FD4C4",
    "mech-out-a": "#1E5247",
    "mech-out-b": "#16413A",
    "mech-out-border": "#2E7264",
    "mech-up": "#8FE3CE",
    "mech-z": "#A9D9CD",
    "mech-cap": "#B0C8C4",
    # Atkinson Hyperlegible (embedded via @font-face below when available).
    "mono": '"Atkinson Hyperlegible Mono",ui-monospace,Menlo,Consolas,monospace',
    "sans": '"Atkinson Hyperlegible Next","Atkinson Hyperlegible",-apple-system,sans-serif',
    "serif": '"Atkinson Hyperlegible Next","Atkinson Hyperlegible",Georgia,serif',
    # divergence ramp stays in the amber family (pale coral -> deep burnt amber =
    # `amber-text`) so the target tiles, their `--amber` borders, and the legend
    # gradbar all cohere — matching the default design (was oat->dragon-red, which
    # clashed with the amber "target" theming around the tiles).
    "ramp_lo": "#FFE0D2",
    "ramp_hi": "#8A4B2F",
    "cartoon_domain": "#3B9886",
    "cartoon_rest": "#DBD1C3",
    # focal-site residue marks: sequence near-invariant break = Rose pink,
    # structurally divergent = Aegean blue, both = Aster (a pink-blue blend, so it
    # reads as the mix of the two single marks and stays distinct from either).
    "mark_seq": "#F898AE",
    "mark_struct": "#5088C5",
    "mark_both": "#7A77AB",
    # per-domain palette (section-5 OG structural-alignment viewer, via domain_colors()).
    # Ordered so domain1/2/3 = Seaweed teal / Amber orange / Aster purple: teal matches the
    # focal-domain tint in the single-protein viewer (section 4), and the triad is kept clear
    # of the residue-outlier marks (seq = Rose pink #F898AE, struct = Aegean blue #5088C5).
    # The old arcadia_pycolor-primary order started with blue, colliding with the struct mark;
    # blue and pink are now pushed to the tail so early domains never share an outlier colour.
    # Non-CSS (a list); excluded from :root.
    "domain_palette": [
        "#3B9886",
        "#F28360",
        "#7A77AB",
        "#F7B846",
        "#97CD78",
        "#C85152",
        "#FFB883",
        "#BABEE0",
        "#F5E4BE",
        "#5088C5",
        "#73B5E3",
        "#F898AE",
    ],
}

# Arcadia palette re-tuned to clear WCAG 2.1 AA text contrast (4.5:1 for normal
# text) while staying recognisably Arcadia. Inherits every arcadia token and
# overrides ONLY the ones whose default arcadia value fails as *text on its
# background* — verified against paper (#FDF8F2), card (#fff) and each pill tint:
#   ink-faint / applied-text  3.3:1 -> darkened (pervasive: all secondary text)
#   teal (eyebrow, links)     3.3-3.5 -> deepened seaweed (white-on-teal still ok)
#   teal-deep, good           2.8-8.2 -> deepened (good pill was 2.78:1)
#   gap + gap-soft            1.4:1  -> dark-amber text on a lighter tint (worst)
#   neg (CONTRADICTED pill)   2.9:1  -> deepened dragon red
#   slate (UNCLEAR pill)      -> deepened for the cool-grey pill background
# This is a refinement base: tune the hexes here and every renderer follows via
# --style arcadia_accessible. Beyond the text tokens above, this palette also
# covers: the physchem driver text (phys_*_text), the residue-mark TEXT tones
# (mark_*_text / figvar-ink, >=4.5:1), and — for WCAG 1.4.11 non-text contrast
# (>=3:1) — the rose graphical marks themselves (figvar / mark_seq), which the
# vivid arcadia #F898AE missed at ~2:1. The rose mark is set == the rose text tone
# so every "sequence / target" cue (dots, flags, tile outlines, 3D, labels) is one
# colour. The blue (mark_struct #5088C5, 3.5:1) and aster (mark_both #7A77AB,
# 3.9:1) marks already clear 3:1, so they keep their brighter arcadia fill and are
# left un-unified with their darker text tones.
_ARCADIA_ACCESSIBLE = {
    **_ARCADIA,
    "ink-faint": "#6E6763",
    "applied-text": "#6E6763",  # kept == ink-faint (matches section headers)
    "teal": "#2B7566",
    "teal-deep": "#21584A",
    "good": "#21584A",
    "good-soft": "#D6EAE4",
    "gap": "#7A4E00",
    "gap-soft": "#FBEFD3",
    "neg": "#992C2D",
    "slate": "#556275",
    # structurally-divergent blue, deepened so it clears 4.5:1 as legend text and
    # keeps white-on-fill legible (used as both a tint fill and a caption colour).
    "srmsf-div": "#3A6FA5",
    # section-3 consensus-row tiles + family-RMSF "conserved" cells: neutral light
    # grey instead of the seaweed-green tints (green is reserved for domain colours).
    # Their legend swatches read these same tokens, so the keys update automatically.
    "cons-bg": "#EBEDE8",
    "srmsf-cons": "#EBEDE8",
    # rose "sequence-divergent / target" GRAPHICAL marks (dots, section-1 flags +
    # ticks, tile/kcol outlines, the flag connector line, the 3D seq-break cartoon):
    # arcadia's vivid #F898AE sat at ~2:1 vs the page and missed WCAG 1.4.11 (3:1).
    # Set == the rose TEXT tone (figvar-ink / mark_seq_text) so the whole rose cue is
    # one colour; #8E2F49 gives ~7.5:1, well clear of 3:1. `figvar-text` (the .kcol
    # label on figvar-soft) joins them so there is a single rose everywhere. No text
    # is ever drawn ON these fills, so darkening them breaks no contrast.
    "figvar": "#8E2F49",
    "mark_seq": "#8E2F49",
    "figvar-text": "#8E2F49",
    # --- text-only variants of the residue-mark / physchem-driver hues -------
    # These exist ONLY in the accessible palette. The renderers reference them via
    # CSS `var(--mark_*_text, var(--mark_*))` and Python `pal.get(...)`, so default
    # and arcadia (which lack them) fall back to the vivid mark/driver hue and
    # render byte-for-byte as before. Here they are darkened to >=4.5:1 as text
    # while the vivid `mark_*` stay on the graphical dots / 3D cartoon / swatches.
    "mark_seq_text": "#8E2F49",  # rose, sequence-divergent label text
    "mark_struct_text": "#3A6FA5",  # blue, structurally-divergent label text
    "mark_both_text": "#565399",  # aster, "both" label text
    "phys_hi_text": "#C42D22",  # physchem driver ↑ (high) summary text
    "phys_lo_text": "#1A5C8A",  # physchem driver ↓ (low) summary text
    # dark-rose TEXT tone for the "target / near-invariant" figvar accent wherever
    # it's used as *text* (flags, target row/slice labels, mutation "to" residue,
    # ruler). The vivid `figvar` rose stays on the fills/outlines/tile borders; the
    # renderers use `var(--figvar-ink, var(--figvar))` so default/arcadia (no
    # figvar-ink) keep the vivid tone. == mark_seq_text (same "sequence" rose hue);
    # chosen dark enough to still clear 4.5:1 where the target species subline
    # (`.slab.tgt .ssp`) renders it at opacity:.8 (4.79:1 over paper).
    "figvar-ink": "#8E2F49",
}

_PALETTES = {"default": _DEFAULT, "arcadia": _ARCADIA, "arcadia_accessible": _ARCADIA_ACCESSIBLE}


#: Style names in the Arcadia family — share arcadia's non-palette behaviour
#: (embedded Atkinson fonts, the pink/blue/blend residue-mark colour words, the
#: figure's arcadia layout flag). Membership is by prefix so future arcadia_*
#: refinements are picked up automatically.
def is_arcadia(style: str) -> bool:
    return str(style).startswith("arcadia")


def is_accessible(style: str) -> bool:
    """True for the WCAG-tuned style(s). Renderers gate their accessibility
    enhancements (real headings, ``lang``, table scope, viewer ARIA + keyboard
    support) on this so ``default`` and plain ``arcadia`` output is unchanged —
    only ``arcadia_accessible`` gains the extra semantics. Substring match so any
    future ``*accessible*`` variant is covered."""
    return "accessible" in str(style)


import re as _re  # noqa: E402

#: One-line section labels are emitted as ``<p class="sec-label">…</p>`` for
#: layout, but a screen reader then gets no heading outline. :func:`promote_headings`
#: rewrites them to real headings (the ``.sec-label`` class still drives all styling,
#: so the rendering is pixel-identical). Top-level section labels become ``<h2>``;
#: those emitted as ``sec-label sub`` — the figure's "Full length alignment" /
#: "Structural divergence", the viewer's residue-list headers, the OG viewer's
#: "proteins — toggle" — become ``<h3>`` so the outline nests under the ``N ·``
#: section they belong to instead of sitting flat. Applied as the LAST build step in
#: accessible mode only. Non-greedy, no DOTALL: labels are single-line.
_SECLABEL_RE = _re.compile(r'<p class="(sec-label[^"]*)">(.*?)</p>')


def promote_headings(html: str) -> str:
    """Rewrite ``<p class="sec-label…">`` section labels to real headings, keyed by
    the class list (the full class string is preserved, so styling is unchanged):
    a label carrying the ``sub`` class becomes an ``<h3>`` (nested under its parent
    section); every other ``sec-label`` — including modifier classes like
    ``summary-head`` — becomes an ``<h2>`` (see above)."""

    def _repl(m):
        cls = m.group(1)
        tag = "h3" if "sub" in cls.split() else "h2"
        return f'<{tag} class="{cls}">{m.group(2)}</{tag}>'

    return _SECLABEL_RE.sub(_repl, html)


#: Green (the seaweed teal / teal-deep / good tokens) is reserved for DOMAIN
#: colours, so nothing is rendered green as TEXT. The lookbehind skips
#: `background-color:` / `border-color:` / `outline-color:` (preceded by `-`), so
#: only true `color:` text declarations are rewritten — green fills/borders/rings
#: keep their colour. `teal-deep` is listed before `teal` so the alternation is
#: unambiguous (both require the closing `)`, so `--teal` never matches `--teal-deep`).
_GREEN_TEXT_RE = _re.compile(r"(?<![-\w])color:\s*var\(--(?:teal-deep|teal|good)\)")


def blacken_green_text(html: str) -> str:
    """Rewrite every green TEXT colour to the ink text colour (see above)."""
    return _GREEN_TEXT_RE.sub("color:var(--ink)", html)


def finalize_standalone(html: str, style: str) -> str:
    """Last-step accessibility pass for a STANDALONE page (figure / structure /
    OG-alignment viewer): declare the document language (WCAG 3.1.1) and promote
    section labels to ``<h2>`` (1.3.1/2.4.6). No-op unless ``style`` is accessible.

    The candidate brief does NOT use this — it runs its own promote/lang AFTER
    splicing, so the figure/viewer bodies it embeds keep their ``<p class="sec-label">``
    markers intact for the splice ``.find()`` calls."""
    if not is_accessible(style):
        return html
    html = promote_headings(html)
    if "<html" not in html:
        html = html.replace("<!doctype html>", '<!doctype html>\n<html lang="en">', 1)
    return html


# Atkinson variable fonts -> (family, font-style, glob). Both the upright and
# italic faces are embedded per family under the SAME family name (distinguished
# by font-style), so `font-style:normal` text is upright and only elements we
# explicitly italicise use the real italic face. The upright glob excludes the
# "-Italic-" file (which otherwise sorts first and would make ALL text italic).
_FONT_FACES = (
    ("Atkinson Hyperlegible Next", "normal", "*AtkinsonHyperlegibleNext-VariableFont*.ttf"),
    ("Atkinson Hyperlegible Next", "italic", "*AtkinsonHyperlegibleNext-Italic-VariableFont*.ttf"),
    ("Atkinson Hyperlegible Mono", "normal", "*AtkinsonHyperlegibleMono-VariableFont*.ttf"),
    ("Atkinson Hyperlegible Mono", "italic", "*AtkinsonHyperlegibleMono-Italic-VariableFont*.ttf"),
)
_FONT_DIRS = ("~/Library/Fonts", "/Library/Fonts", "~/.fonts", "/usr/share/fonts")


def palette(style: str = "default") -> dict:
    """Return the token dict for ``style`` (unknown styles fall back to default)."""
    return dict(_PALETTES.get(style, _DEFAULT))


_BASE_DOMAIN_RE = re.compile(r"^((?:put|fin)?dom(?:ain)?\d+)(?:_copy\d+)?$")


def base_domain(label: str) -> str:
    """`domain2_copy3` -> `domain2`; anything unrecognised passes through."""
    m = _BASE_DOMAIN_RE.match(str(label))
    return m.group(1) if m else str(label)


_FUNC_KIND_LABEL = {
    "active": "active site",
    "binding": "binding site",
    "site": "site",
    "disulfide": "disulfide bond",
}

#: Distinct colours per functional-site kind (shared by the 2D domain track and
#: the 3D viewer). Chosen to stand apart from the divergent-residue marks
#: (pink/blue/purple) and the domain palette (teal/coral): active = red
#: (catalytic), binding = amber (ligand/metal), disulfide = dark grey (structural,
#: drawn with the pair linked). "site" (generic) uses a lighter neutral grey.
FUNC_SITE_COLORS = {
    "active": "#C0392B",  # red
    "binding": "#E0A526",  # amber/gold
    "disulfide": "#43413F",  # dark grey — the shared neutral ramp's "dark" step (= ink-soft)
    "site": "#8A8D91",  # neutral grey
}


def func_site_color(kind: str) -> str:
    return FUNC_SITE_COLORS.get(kind, FUNC_SITE_COLORS["site"])


def func_kinds_phrase(kinds) -> str:
    """Human phrase for the UniProt feature kinds actually shown as ◆ markers, e.g.
    ["disulfide"] -> "disulfide bond"; ["active","binding"] -> "active site and
    binding site". Keeps the legend honest instead of always saying "active/binding
    site" (which mislabels disulfide/site features). Order preserved, deduped."""
    names: list[str] = []
    for k in kinds:
        n = _FUNC_KIND_LABEL.get(k, str(k))
        if k and n not in names:
            names.append(n)
    if not names:
        return "functional site"
    if len(names) == 1:
        return names[0]
    return ", ".join(names[:-1]) + " and " + names[-1]


def domain_colors(labels, style: str = "default") -> dict:
    """Map each **base** domain label -> hex, from the same `domain_palette` the
    2D architecture plots use (so `domain2` is the same colour in the plot and the
    3D viewer). Copies (`_copyN`) share their base colour. Bases are ordered by
    domain number for a stable, plot-consistent assignment."""
    pal = palette(style)["domain_palette"]  # list of hex strings
    seen: list[str] = []
    for lab in labels:
        b = base_domain(lab)
        if b not in seen:
            seen.append(b)

    def _key(b: str):
        m = re.search(r"(\d+)", b)
        return (0, int(m.group(1)), b) if m else (1, 0, b)

    return {b: pal[i % len(pal)] for i, b in enumerate(sorted(seen, key=_key))}


def domain_color(label, style: str = "default") -> str:
    """Colour for a SINGLE domain label, by its domain number — ``palette[N-1]`` for
    ``domainN`` — so a domain is tinted the SAME colour in the single-protein viewer
    (section 4) as in the OG-alignment viewer (section 5). :func:`domain_colors`
    assigns palette entries in domain-number order across a homologous OG, so for the
    contiguous ``domain1..K`` architecture these members share, ``domainN`` lands on
    ``palette[N-1]`` there too. Unrecognised labels fall back to the first entry."""
    pal = palette(style)["domain_palette"]
    m = re.search(r"(\d+)", base_domain(label))
    idx = (int(m.group(1)) - 1) if m else 0
    return pal[idx % len(pal)]


def _find_font(pattern: str) -> str | None:
    for d in _FONT_DIRS:
        hits = sorted(glob.glob(os.path.join(os.path.expanduser(d), pattern)))
        if hits:
            return hits[0]
    return None


def _font_face_css() -> str:
    """@font-face rules embedding the Atkinson TTFs as data URIs. Empty string
    (with a stderr warning) if the fonts aren't installed — the CSS family names
    then just fall back to the stack in the arcadia tokens."""
    faces, missing = [], []
    for family, fstyle, pattern in _FONT_FACES:
        path = _find_font(pattern)
        if path is None:
            missing.append(f"{family} ({fstyle})")
            continue
        b64 = base64.b64encode(open(path, "rb").read()).decode("ascii")
        faces.append(
            f"@font-face{{font-family:'{family}';font-style:{fstyle};"
            f"font-weight:100 900;font-display:swap;"
            f"src:url(data:font/ttf;base64,{b64}) format('truetype')}}"
        )
    if missing:
        print(
            "[brief_style] Atkinson fonts not found for: "
            + ", ".join(missing)
            + " — arcadia report will use the fallback font stack. Install from "
            "Google Fonts for full brand fidelity.",
            file=sys.stderr,
        )
    return "\n".join(faces)


def root_css(style: str = "default", *, embed_fonts: bool = True) -> str:
    """CSS to prepend to a renderer's stylesheet: the ``:root{…}`` token block,
    preceded (for arcadia, when ``embed_fonts``) by ``@font-face`` embeds.

    Colour/length tokens whose names are non-CSS (ramp_*, cartoon_*, mark_*) are
    excluded from ``:root``. Set ``embed_fonts=False`` when a page already embeds
    the fonts once (e.g. the brief embeds them; its spliced figure/viewer blocks
    should not re-embed the ~1 MB of font data)."""
    tok = palette(style)
    # ramp_/cartoon_ are Python-only (residue ramp lerp + 3Dmol cartoon); domain_palette
    # is a list. mark_seq/mark_struct/mark_both ARE emitted as CSS vars so the viewer's
    # residue cards + legend and the 3D cartoon share one source of truth.
    css_tokens = {
        k: v
        for k, v in tok.items()
        if not (k.startswith(("ramp_", "cartoon_")) or k == "domain_palette")
    }
    root = ":root{" + "".join(f"--{k}:{v};" for k, v in css_tokens.items()) + "}"
    if is_arcadia(style) and embed_fonts:
        return _font_face_css() + "\n" + root
    return root
