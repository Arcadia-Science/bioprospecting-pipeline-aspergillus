"""Two-axis literature assessment: how well a paper MATCHES a finding, and
whether it AGREES with it.

The single `stance` field this replaces conflated the two. `CONFIRMED` /
`SUPPORTED` / `CONTRADICTED` / `UNCLEAR` are agreement verdicts, but `NOVEL_GAP`
is not a verdict at all — it says nothing specific enough was found, which is a
statement about *applicability*. The brief renderer had to give it its own colour
("off the corroboration axis") to keep it from reading as weak support. Splitting
the axes removes that special case: a paper gets a **specificity** grade 1-5 and,
only if it is specific enough to bear on the claim, a **concordance** verdict.

SPECIFICITY IS DERIVED, NOT ASSERTED
------------------------------------
Graders record which fields of the data packet the paper actually matched, and
:func:`grade_from_matches` turns that set into the 1-5 grade. A holistic "this
feels like a 4" is not reproducible across sessions or reviewers; a checklist
plus a required evidence snippet is auditable. The rung that matters most (5,
"names the same residue change") is also the one abstracts almost never support,
so entries carry `evidence_source` and a 5 from an abstract alone is suspect.

Stdlib only, so the MCP server, the brief renderer and the scripts can all agree
on one definition without pulling in dependencies.
"""

from __future__ import annotations

# ---------------------------------------------------------------------------
# Axis 1 — specificity: what did the paper match?
# ---------------------------------------------------------------------------

#: Packet fields a paper can be matched on. `property_class` (the paper discusses
#: the same *kind* of change: charge, hydrophobicity, aromatic content) is
#: RECORDED but does not set the grade: each rung is one clear thing — right
#: family/taxon (3), right region (4), names the change (5) — so a paper that
#: matches the region without discussing the property class is still a 4.
#: property_class earns its keep at stage 3, where it informs the verdict.
MATCH_FIELDS = (
    "genus",
    "species",
    "family",
    "region",
    "property_class",
    "residue",
)

#: grade -> (label, what it means, what the grader must have seen)
SPECIFICITY_LEVELS: dict[int, tuple[str, str]] = {
    1: (
        "tangential",
        "Touches the organism or the protein family in passing, with no bearing on this domain.",
    ),
    2: (
        "protein family or organism only",
        "Same protein family in a different organism, or the same organism for another protein.",
    ),
    3: (
        "protein family in this taxon",
        "Same protein family and the same genus or species, but not this domain or region.",
    ),
    4: (
        "same region, no residues",
        "Same protein family, same taxon, and the same domain or region; specific residues "
        "or shifts are not named.",
    ),
    5: (
        "names the same change",
        "Names one or more of the same residue positions or the same specific shift.",
    ),
}

MIN_GRADE_FOR_CONCORDANCE = 3
"""Below this, a paper cannot corroborate or contradict the finding, and its
`concordance` must be null. A grade-1 hit agreeing with you is not evidence."""


def grade_from_matches(matched_on) -> int:
    """Specificity grade 1-5 from the set of matched packet fields.

    Ladder (first rule that fits, strongest first):
      5  residue named
      4  family + (genus|species) + region
      3  family + (genus|species)
      2  family alone, or organism alone
      1  anything else, including an empty set

    Raises ValueError on unknown field names — a typo must not silently
    downgrade a paper.
    """
    matched = set(matched_on or ())
    unknown = matched - set(MATCH_FIELDS)
    if unknown:
        raise ValueError(f"unknown match field(s): {sorted(unknown)}; expected {MATCH_FIELDS}")

    taxon = bool(matched & {"genus", "species"})
    family = "family" in matched

    if "residue" in matched:
        return 5
    if family and taxon and "region" in matched:
        return 4
    if family and taxon:
        return 3
    if family or taxon:
        return 2
    return 1


def specificity_label(grade: int) -> str:
    """Short human label for a grade; 'unknown' for anything off the scale
    (including v1 entries that predate this axis)."""
    entry = SPECIFICITY_LEVELS.get(int(grade)) if _is_int(grade) else None
    return entry[0] if entry else "unknown"


def specificity_dots(grade: int, *, filled: str = "●", empty: str = "○") -> str:
    """`●●●●○` for grade 4. Reads faster than a bare number in a dense table."""
    if not _is_int(grade) or not 1 <= int(grade) <= 5:
        return empty * 5
    g = int(grade)
    return filled * g + empty * (5 - g)


# ---------------------------------------------------------------------------
# Axis 2 — concordance: does it agree?
# ---------------------------------------------------------------------------

#: Retired v1 vocabulary. Kept only so consumers can produce a precise error:
#: these entries carry no `matched_on`, so they cannot be honestly graded, and the
#: decision was to require re-authoring rather than invent grades. The four
#: observed spellings of the gap stance are all listed deliberately.
LEGACY_STANCES = (
    "CONFIRMED",
    "SUPPORTED",
    "CONTRADICTED",
    "UNCLEAR",
    "NOVEL_GAP",
    "NOVEL-GAP",
    "NOVEL / GAP",
    "NOVEL/GAP",
)


def legacy_entry_error(entry: dict, *, where: str = "literature entry") -> str | None:
    """Message explaining that a v1 `stance` entry must be re-authored, or None if
    the entry is not a legacy one."""
    stance = entry.get("stance")
    if stance is None:
        return None
    return (
        f"{where} uses the retired `stance` field ({stance!r}) and records no "
        "`matched_on`, so it cannot be graded. Re-run the three-stage literature "
        "pass for this candidate: stage 2 records which packet fields the paper "
        "matched, stage 3 records the verdict and the claim it bears on."
    )


#: What a verdict is ABOUT. The distinction exists because the two need different
#: evidence: a claim about the family is taxon-portable (a yeast paper settles
#: "this family does X"), while a claim about the finding needs this taxon and this
#: region. Gating both at grade >= 3 made the most valuable negative evidence
#: unrecordable — a model-organism paper showing the substituted residues are
#: essential CONTRADICTS the finding's premise, and it arrives at grade 2.
CLAIM_SCOPES: dict[str, str] = {
    "family": "About the protein family in general; needs `family` in matched_on, any organism.",
    "finding": "About this specific finding in this taxon and region; needs specificity >= 3.",
}


#: verdict -> what it asserts. ORTHOGONAL is the one people skip: the paper is
#: specific enough to be relevant but simply does not speak to our claim, which
#: is different from having looked and found disagreement.
CONCORDANCE: dict[str, str] = {
    "SUPPORTS": "Reports something that independently backs the claim.",
    "CONTRADICTS": "Reports something incompatible with the claim.",
    "ORTHOGONAL": "Relevant to the system but says nothing about this claim.",
    "INSUFFICIENT": "Bears on the claim but the evidence is too weak to call.",
}


EVIDENCE_SOURCES = ("abstract", "full_text")
"""Where the justifying snippet came from. A grade 5 from an abstract alone is
allowed (abstracts do sometimes name a mutant) but flagged: see
:func:`assessment_notes`."""


def validate_paper(paper: dict) -> list[str]:
    """Problems with one `papers` record; empty means valid.

    A paper is bibliography, not judgement: it carries the citation and an
    identifier, and nothing about any particular finding. Keeping the citation
    here (rather than on each assessment) is why a DOI fix propagates to every
    brief at once."""
    problems: list[str] = []
    if not (paper.get("cite") or "").strip():
        problems.append("`cite` is required (PubMed/bioRxiv terms require attribution)")
    if not ((paper.get("doi") or "").strip() or (paper.get("pmid") or "").strip()):
        problems.append("a `doi` or `pmid` is required as the paper's key")
    return problems


def validate_assessment(assessment: dict) -> list[str]:
    """Problems with one `assessments` record; empty means valid.

    These are the invariants that keep the two axes from collapsing back into one:
      * the grade must equal what `matched_on` implies (no hand-tuned grades),
      * a specific claim must carry the snippet that justifies it,
      * concordance is required at grade >= 3 and forbidden below it,
      * a verdict must name the claim it bears on,
      * the assessment must point at a paper and at the packet it was judged
        against, so staleness is detectable when the finding changes.
    """
    problems: list[str] = []
    matched = assessment.get("matched_on")
    grade = assessment.get("specificity")

    if not (assessment.get("paper") or "").strip():
        problems.append("`paper` (the doi/pmid key) is required")
    if not (assessment.get("packet_hash") or "").strip():
        problems.append("`packet_hash` is required, or staleness cannot be detected")

    if matched is None or grade is None:
        problems.append("both `matched_on` and `specificity` are required")
    else:
        try:
            expected = grade_from_matches(matched)
        except ValueError as exc:
            problems.append(str(exc))
        else:
            if int(grade) != expected:
                problems.append(
                    f"specificity {grade} does not match matched_on {sorted(set(matched))} "
                    f"(implies {expected}); grades are derived, not assigned"
                )

    if _is_int(grade) and int(grade) >= 4 and not (assessment.get("evidence") or "").strip():
        problems.append("grade >= 4 requires an `evidence` snippet")

    src = assessment.get("evidence_source")
    if src is not None and src not in EVIDENCE_SOURCES:
        problems.append(f"unknown evidence_source {src!r}; expected {list(EVIDENCE_SOURCES)}")

    verdict = assessment.get("concordance")
    scope = assessment.get("claim_scope")
    family_matched = "family" in set(matched or ())
    specific_enough = _is_int(grade) and int(grade) >= MIN_GRADE_FOR_CONCORDANCE

    if verdict is not None:
        if verdict not in CONCORDANCE:
            problems.append(f"unknown concordance {verdict!r}; expected {sorted(CONCORDANCE)}")
        if scope not in CLAIM_SCOPES:
            problems.append(
                f"a verdict requires `claim_scope` in {sorted(CLAIM_SCOPES)} — whether it is "
                "about the family or about this finding"
            )
        elif scope == "finding" and not specific_enough:
            problems.append(
                f"a finding-scope verdict needs specificity >= {MIN_GRADE_FOR_CONCORDANCE}; "
                f"this is {grade}. Either raise the match or scope the claim to the family."
            )
        elif scope == "family" and not family_matched:
            problems.append(
                "a protein-family-scope verdict needs `family` in matched_on; matching only "
                "the organism says nothing about the protein family"
            )
        if not (assessment.get("claim_assessed") or "").strip():
            problems.append("`concordance` requires `claim_assessed` naming what it bears on")
    elif specific_enough:
        problems.append(
            f"specificity {grade} (>= {MIN_GRADE_FOR_CONCORDANCE}) requires a `concordance` "
            "verdict: a paper this specific must be judged"
        )
    return problems


def validate_brief_reference(entry: dict) -> list[str]:
    """Problems with one `literature` entry in a brief.json; empty means valid.

    A brief entry is an assessment already joined to its paper, so it carries the
    citation and both axes but NOT the sidecar's bookkeeping keys (`paper`,
    `packet_hash`). Same grading and scope rules, different required set — which is
    why this is separate from :func:`validate_assessment` rather than a flag on it."""
    legacy = legacy_entry_error(entry, where="brief literature entry")
    if legacy:
        return [legacy]
    problems = [
        p
        for p in validate_assessment({**entry, "paper": "n/a", "packet_hash": "n/a"})
        if "`paper`" not in p and "`packet_hash`" not in p
    ]
    if not (entry.get("cite") or "").strip():
        problems.append("`cite` is required (PubMed/bioRxiv terms require attribution)")
    return problems


def assessment_notes(assessment: dict) -> list[str]:
    """Non-blocking caveats a reader should see. Distinct from
    :func:`validate_assessment`: these do not make the record invalid, they mark
    what to trust less."""
    notes: list[str] = []
    grade = assessment.get("specificity")
    if _is_int(grade) and int(grade) == 5 and assessment.get("evidence_source") == "abstract":
        notes.append(
            "grade 5 rests on an abstract alone; residue-level claims are usually "
            "only verifiable in full text"
        )
    if _is_int(grade) and int(grade) >= 4 and not assessment.get("evidence_source"):
        notes.append("no `evidence_source` recorded, so the snippet's provenance is unknown")
    return notes


# ---------------------------------------------------------------------------
# Derived summaries
# ---------------------------------------------------------------------------


def novelty_statement(entries, *, searched: list[dict] | None = None) -> str:
    """One line on how well-covered the finding is, replacing the old NOVEL_GAP
    stance. Says how hard we looked, which a stance pill cannot express."""
    grades = [int(e["specificity"]) for e in entries or () if _is_int(e.get("specificity"))]
    best = max(grades, default=0)
    where = ""
    if searched:
        sources = sorted({s.get("source", "?") for s in searched})
        dates = sorted({s.get("date", "") for s in searched if s.get("date")})
        where = f" Searched {', '.join(sources)}" + (f" on {dates[-1]}" if dates else "") + "."
    # Family-scope verdicts are reported separately: "nothing specific enough" must
    # not read as "nothing is known about this protein".
    fam = [e for e in entries or () if e.get("claim_scope") == "family" and e.get("concordance")]
    fam_note = (
        f" The protein family itself is documented ({len(fam)} paper"
        f"{'s' if len(fam) != 1 else ''} assessed at family level)."
        if fam
        else ""
    )
    if best >= 5:
        return f"Published work names the same change (best match grade {best}).{where}"
    if best >= MIN_GRADE_FOR_CONCORDANCE:
        return (
            f"The finding is documented at the family and taxon level (best match grade {best}), "
            f"but no retrieved paper names the specific change.{fam_note}{where}"
        )
    return (
        f"No retrieved paper is specific enough to bear on this finding "
        f"(best grade {best}).{fam_note}{where}"
    )


def sort_key(entry: dict) -> tuple:
    """Verdicts about THIS finding first, then most specific, then agreement before
    disagreement — so the reader meets the strongest evidence at the top and family
    background sits below it rather than competing with it."""
    order = {"SUPPORTS": 0, "CONTRADICTS": 1, "ORTHOGONAL": 2, "INSUFFICIENT": 3, None: 4}
    grade = int(entry["specificity"]) if _is_int(entry.get("specificity")) else 0
    scope_rank = 0 if entry.get("claim_scope") == "finding" else 1
    return (scope_rank, -grade, order.get(entry.get("concordance"), 5))


def _is_int(v) -> bool:
    try:
        int(v)
    except (TypeError, ValueError):
        return False
    return True
