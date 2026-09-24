"""Modality vocabulary shared by the pipeline, the MCP server, and the briefs.

The three detection modalities and their fixed order are the load-bearing
convention: a per-domain glyph, a `protein_domain_signature` string, and a
modality-signature class all encode meaning *by position* in `MODALITY_ORDER`.
Defining them once here is what lets a reader (or a downstream parser) rely on
"first char = patristic" without any copy drifting out of step.

Stdlib-only by design so every consumer — including the dependency-light MCP
env — can import it without pulling the scientific stack.
"""

from __future__ import annotations
import re

MODALITY_ORDER: tuple[str, str, str] = ("patristic", "physchem", "structural")

OUTLIER_GLYPH = "o"
CLEAN_GLYPH = "-"
UNSCORED_GLYPH = "·"

SIGNATURE_NOTES: dict[str, str] = {
    "physchem_only": (
        "Physicochemical outlier with no flagged structural or patristic signal. "
        "Candidate for functional follow-up only when both comparisons were scored; "
        "absence of a flag does not establish conservation."
    ),
    "all_three": (
        "Strongly diverged on every axis: neofunctionalization candidate, "
        "but verify the structure is not a low-confidence model before trusting."
    ),
    "structural_only": (
        "Structural divergence without sequence/biochemical divergence: "
        "either real structural plasticity OR a predicted-structure / domain-"
        "segmentation artifact. CHECK MODEL CONFIDENCE FIRST."
    ),
    "patristic_only": (
        "Fast sequence evolution without chemical or structural consequence: "
        "usually drift / relaxed constraint. Lower priority."
    ),
    "physchem+structural": (
        "Chemistry and fold both shifted without unusual tree distance: "
        "possible convergent or compensated remodeling."
    ),
    "patristic+physchem": (
        "Diverged in sequence and chemistry but fold conserved: selection on "
        "surface properties is plausible."
    ),
    "patristic+structural": "Diverged in sequence and fold but chemistry conserved.",
    "none": "No modality flagged.",
}

GLYPH_LEGEND = (
    "3 chars = (patristic, physicochemical, structural); "
    "o = outlier, - = tested-clean, · = not scored"
)


def domain_sort_key(domain: str) -> tuple[int, str]:
    """Natural sort for `domainN` labels so `domain2` precedes `domain10`."""
    m = re.search(r"(\d+)", str(domain))
    return (int(m.group(1)) if m else 0, str(domain))


def classify_signature(patristic: bool, physchem: bool, structural: bool) -> str:
    """Map the three per-modality outlier flags to a signature class.

    Returns one of the keys in :data:`SIGNATURE_NOTES`: ``none``, ``all_three``,
    a single-modality ``*_only``, or a ``+``-joined combination in
    :data:`MODALITY_ORDER` order. The combination order is fixed so the string
    is a stable dict key for :data:`SIGNATURE_NOTES`.
    """
    flags = {"patristic": patristic, "physchem": physchem, "structural": structural}
    parts = [m for m in MODALITY_ORDER if flags[m]]
    if not parts:
        return "none"
    if len(parts) == 3:
        return "all_three"
    if parts == ["physchem"]:
        return "physchem_only"
    if parts == ["structural"]:
        return "structural_only"
    if parts == ["patristic"]:
        return "patristic_only"
    return "+".join(parts)


MODALITY_WORDS: dict[str, str] = {
    "physchem": "physicochemical",
    "structural": "structural",
    "patristic": "sequence-tree",
    "tree": "sequence-tree",
}


def signature_label(sig: str | None) -> str:
    """Human-readable rendering of a signature class from :func:`classify_signature`.

    ``all_three`` → "all three modalities"; ``physchem_only`` → "physicochemical
    only"; a ``+``-joined combo → " + "-joined modality words. Empty in → empty out.
    """
    if not sig:
        return sig or ""
    s = str(sig).strip()
    if s == "all_three":
        return "all three modalities"
    if s.endswith("_only"):
        base = s[: -len("_only")]
        return f"{MODALITY_WORDS.get(base, base)} only"
    if "+" in s:
        return " + ".join(MODALITY_WORDS.get(p, p) for p in s.split("+"))
    return MODALITY_WORDS.get(s, s.replace("_", " "))


def parse_protein_signature(signature: str) -> dict[str, dict[str, str]]:
    """Inverse of :func:`encode_protein_signature`.

    `d1:o-·|d2:···` → `{d1: {patristic:'o', physchem:'-', structural:'·'}, …}`.
    Unknown / short glyph runs pad with :data:`UNSCORED_GLYPH`. This is the one
    canonical decoder, so the MCP server and the briefs reconstruct the full
    3-state per-domain map from the single `protein_domain_signature` column
    rather than recomputing it or drifting from what the pipeline wrote.
    """
    states: dict[str, dict[str, str]] = {}
    for seg in str(signature or "").split("|"):
        if ":" not in seg:
            continue
        dom, glyph = seg.split(":", 1)
        dom = dom.strip()
        if not dom:
            continue
        states[dom] = {
            m: (glyph[i] if i < len(glyph) else UNSCORED_GLYPH)
            for i, m in enumerate(MODALITY_ORDER)
        }
    return states


def encode_protein_signature(domain_states: dict[str, dict[str, str]]) -> str:
    """Encode a `{domain: {modality: glyph}}` map to the `d1:o-·|d2:···` string.

    Domains are natural-sorted; missing modalities render as
    :data:`UNSCORED_GLYPH`. Round-trips with :func:`parse_protein_signature`.
    """
    return "|".join(
        f"{d}:" + "".join(domain_states[d].get(m, UNSCORED_GLYPH) for m in MODALITY_ORDER)
        for d in sorted(domain_states, key=domain_sort_key)
    )


def build_sibling_context(domain_states: dict[str, dict[str, str]], focal_domain: str) -> dict:
    """Per-protein cross-domain outlier context from per-domain modality states.

    `domain_states` is `{domain: {modality: glyph_char}}` for every domain of ONE
    protein, where each char is :data:`OUTLIER_GLYPH` ('o'), :data:`CLEAN_GLYPH`
    ('-', scored but not an outlier), or :data:`UNSCORED_GLYPH` ('·', not scored
    by that modality). `focal_domain` names the domain the caller is looking at.
    Returns:

      * `protein_domains`  — one entry per domain (natural-sorted): `{domain,
        is_focal, glyph, flagged_modalities, scored_modalities, is_<m>_outlier,
        is_<m>_scored, n_modalities}`.
      * `n_protein_domains`, `n_sibling_domains_flagged`, `has_flagged_sibling`
      * `same_modalities`      — modalities where BOTH the focal domain AND some
        other domain are flagged (a repeated signal).
      * `different_modalities` — modalities where some OTHER domain is flagged but
        the focal domain is NOT (a complementary signal elsewhere in the protein).
      * `signature`            — compact `domain1:o-·|domain2:···` string.

    Only :data:`OUTLIER_GLYPH` counts as flagged; both `-` and `·` are "not
    flagged" but kept distinct so "tested-clean" never masquerades as "not
    scored". Pure/deterministic (no I/O).
    """
    order = MODALITY_ORDER
    domains = sorted(domain_states, key=domain_sort_key)
    focal = str(focal_domain)
    focal_flagged = {m for m in order if domain_states.get(focal, {}).get(m) == OUTLIER_GLYPH}

    breakdown = []
    other_union: set[str] = set()
    n_sib_flagged = 0
    for d in domains:
        st = domain_states[d]
        flagged = [m for m in order if st.get(m) == OUTLIER_GLYPH]
        scored = [m for m in order if st.get(m) in (OUTLIER_GLYPH, CLEAN_GLYPH)]
        is_focal = d == focal
        breakdown.append(
            {
                "domain": d,
                "is_focal": is_focal,
                "glyph": "".join(st.get(m, UNSCORED_GLYPH) for m in order),
                "flagged_modalities": flagged,
                "scored_modalities": scored,
                "n_modalities": len(flagged),
                **{f"is_{m}_outlier": st.get(m) == OUTLIER_GLYPH for m in order},
                **{f"is_{m}_scored": st.get(m) in (OUTLIER_GLYPH, CLEAN_GLYPH) for m in order},
            }
        )
        if not is_focal:
            if flagged:
                n_sib_flagged += 1
            other_union.update(flagged)

    same = [m for m in order if m in focal_flagged and m in other_union]
    diff = [m for m in order if m in other_union and m not in focal_flagged]
    return {
        "protein_domains": breakdown,
        "n_protein_domains": len(domains),
        "n_sibling_domains_flagged": n_sib_flagged,
        "has_flagged_sibling": n_sib_flagged > 0,
        "same_modalities": same,
        "different_modalities": diff,
        "signature": encode_protein_signature(domain_states),
    }
