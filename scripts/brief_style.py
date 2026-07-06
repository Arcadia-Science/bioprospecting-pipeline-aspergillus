"""Shared design tokens for the candidate-brief renderers.

Used by ``render_candidate_brief``, ``render_divergence_figure`` and
``render_structure_viewer`` so the brief's look is driven by a single palette and
switching styles is one flag (``--style``), mirroring the figures pipeline.

Two styles:

* ``default`` — the brief's original teal/amber palette + system-font stacks.
  The token *values* are byte-identical to what the renderers hardcoded before,
  so ``--style default`` renders exactly as it always has (revertible).
* ``arcadia`` — the Arcadia Science brand palette (the same hexes as the plotting
  style guide / arcadia_pycolor) plus embedded Atkinson Hyperlegible web fonts,
  to match the style guide and approximate arcadiascience.com while staying
  compliant. Falls back to a non-embedded Atkinson font stack (with a warning)
  if the font files aren't installed, so a report never fails to build.

Each renderer emits its ``:root{…}`` from :func:`root_css` (which also emits the
``@font-face`` block for arcadia) and reads the few non-CSS colours (the residue
divergence ramp, the 3Dmol cartoon colours) from :func:`palette`.
"""
from __future__ import annotations

import base64
import glob
import os
import sys

# --- CSS design tokens (superset across the three renderers) ----------------
# default values are copied verbatim from the renderers' original :root blocks.
_DEFAULT = {
    "paper": "#f4f7f6", "card": "#fff",
    "ink": "#16202e", "ink-soft": "#46586b", "ink-faint": "#7d8d9c",
    "line": "#dde6e4",
    "teal": "#1f7a6d", "teal-deep": "#155c52", "teal-soft": "#cfe6e1",
    "amber": "#cc7a1f", "amber-soft": "#f6e6cf",
    "neg": "#c33149", "neg-soft": "#f3d6dc",
    "slate": "#5b6b7d",
    "good": "#2d6a4f", "good-soft": "#d8ece1",
    "gap": "#b07d2b", "gap-soft": "#f3e6cd",
    "applied-text": "#b07d2b",  # text colour of the "speculative" applied-angle banner
    "violet": "#7b3fa0",
    # divergence-figure panel accents — routed through the palette so arcadia can
    # rebrand them; default values are the figure's original literals.
    "cons-bg": "#eef6f4", "amber-text": "#9a5c14",
    "srmsf-cons": "#dcefe9", "srmsf-hi": "#f3d6dc",
    "mech-bg": "#10202c", "mech-fg": "#e7eef0", "mech-accent": "#79c8bb",
    "mech-out-a": "#1d4b41", "mech-out-b": "#163b34", "mech-out-border": "#2c6a5c",
    "mech-up": "#7fe3c8", "mech-z": "#9fd9cd", "mech-cap": "#a9c2c0",
    "mono": 'ui-monospace,"SF Mono",Menlo,Consolas,monospace',
    "sans": '-apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif',
    "serif": 'Georgia,"Iowan Old Style",Cambria,"Times New Roman",serif',
    # non-CSS colours (Python-level): residue divergence ramp + 3Dmol cartoon.
    "ramp_lo": "#fbf1e0", "ramp_hi": "#8f3d0a",
    "cartoon_domain": "#1f7a6d", "cartoon_rest": "#d9e2e1",
    "mark_seq": "#c33149", "mark_struct": "#cc7a1f", "mark_both": "#7b3fa0",
}

# Arcadia brand palette (matches the plotting style guide / arcadia_pycolor).
# Neutrals for paper/ink/lines; Seaweed as the teal accent, Amber/Dragon for
# the warm + negative signals, Aster for the "both" violet.
_ARCADIA = {
    "paper": "#FFF6F6", "card": "#FFFFFF",
    "ink": "#09090A", "ink-soft": "#43413F", "ink-faint": "#8F8885",
    "line": "#EBEDE8",
    "teal": "#3B9886", "teal-deep": "#2B7566", "teal-soft": "#D6EAE4",
    "amber": "#F28360", "amber-soft": "#FFE0D2",
    "neg": "#C85152", "neg-soft": "#F8C5C1",
    "slate": "#8A99AD",
    "good": "#3B9886", "good-soft": "#D6EAE4",
    "gap": "#F7B846", "gap-soft": "#F5E4BE",
    "applied-text": "#8F8885",  # = ink-faint, so the "speculative" banner text matches section headers
    "violet": "#7A77AB",
    # divergence-figure panel accents, rebranded to Arcadia (dark seaweed panel,
    # warm dark amber text, seaweed/dragon-soft tints).
    "cons-bg": "#E7F1EE", "amber-text": "#8A4B2F",
    "srmsf-cons": "#D6EAE4", "srmsf-hi": "#F8C5C1",
    "mech-bg": "#10332C", "mech-fg": "#EDE0D6", "mech-accent": "#8FD4C4",
    "mech-out-a": "#1E5247", "mech-out-b": "#16413A", "mech-out-border": "#2E7264",
    "mech-up": "#8FE3CE", "mech-z": "#A9D9CD", "mech-cap": "#B0C8C4",
    # Atkinson Hyperlegible (embedded via @font-face below when available).
    "mono": '"Atkinson Hyperlegible Mono",ui-monospace,Menlo,Consolas,monospace',
    "sans": '"Atkinson Hyperlegible Next","Atkinson Hyperlegible",-apple-system,sans-serif',
    "serif": '"Atkinson Hyperlegible Next","Atkinson Hyperlegible",Georgia,serif',
    # divergence ramp stays in the amber family (pale coral -> deep burnt amber =
    # `amber-text`) so the target tiles, their `--amber` borders, and the legend
    # gradbar all cohere — matching the default design (was oat->dragon-red, which
    # clashed with the amber "target" theming around the tiles).
    "ramp_lo": "#FFE0D2", "ramp_hi": "#8A4B2F",
    "cartoon_domain": "#3B9886", "cartoon_rest": "#DBD1C3",
    "mark_seq": "#C85152", "mark_struct": "#F28360", "mark_both": "#7A77AB",
}

_PALETTES = {"default": _DEFAULT, "arcadia": _ARCADIA}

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
            "[brief_style] Atkinson fonts not found for: " + ", ".join(missing)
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
    css_tokens = {k: v for k, v in tok.items()
                  if not (k.startswith(("ramp_", "cartoon_", "mark_")))}
    root = ":root{" + "".join(f"--{k}:{v};" for k, v in css_tokens.items()) + "}"
    if style == "arcadia" and embed_fonts:
        return _font_face_css() + "\n" + root
    return root
