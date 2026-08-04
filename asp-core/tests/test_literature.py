"""Truth table for the two-axis literature vocabulary.

The whole point of deriving specificity from `matched_on` is reproducibility, so
the ladder is pinned exhaustively here rather than described in prose. If a rung
moves, this file is where it has to be argued for.
"""

from __future__ import annotations

import pytest
from asp_core import literature as lit

# (matched_on, expected grade, why)
LADDER = [
    ((), 1, "nothing matched"),
    (("genus",), 2, "organism alone"),
    (("species",), 2, "organism alone, more precise but still organism-only"),
    (("family",), 2, "family alone, wrong organism"),
    (("region",), 1, "a region with no family or taxon is not relevant"),
    (("property_class",), 1, "a property class alone says nothing"),
    (("family", "genus"), 3, "family in this taxon"),
    (("family", "species"), 3, "family in this taxon, species-level"),
    (("family", "species", "region"), 4, "region is what lifts 3 to 4"),
    (("family", "species", "property_class"), 3, "property class alone does NOT lift it"),
    (
        ("family", "genus", "region", "property_class"),
        4,
        "property class adds nothing to the grade",
    ),
    (("family", "species", "region", "property_class"), 4, "same, species-level"),
    (("region",), 1, "a region with no family or taxon is still not relevant"),
    (("residue",), 5, "naming the residue outranks everything else"),
    (("family", "species", "region", "property_class", "residue"), 5, "full match"),
    (("genus", "residue"), 5, "residue dominates even a thin surround"),
]


@pytest.mark.parametrize("matched,expected,why", LADDER)
def test_grade_ladder(matched, expected, why):
    assert lit.grade_from_matches(matched) == expected, why


def test_grade_is_order_and_duplicate_insensitive():
    a = lit.grade_from_matches(["family", "species", "region", "property_class"])
    b = lit.grade_from_matches(["property_class", "region", "family", "species", "family"])
    assert a == b == 4


def test_property_class_is_recorded_but_never_changes_the_grade():
    """Decided rubric: each rung is one thing (taxon / region / residue). The
    property class informs the stage-3 verdict, not the grade."""
    for base in (["family", "species"], ["family", "species", "region"], ["residue"]):
        assert lit.grade_from_matches(base) == lit.grade_from_matches([*base, "property_class"])


def test_unknown_match_field_raises_rather_than_downgrading():
    """A typo must not silently cost a paper two grades."""
    with pytest.raises(ValueError, match="unknown match field"):
        lit.grade_from_matches(["family", "speceis"])


def test_every_grade_has_a_label_and_dots():
    for g in range(1, 6):
        assert lit.specificity_label(g) != "unknown"
        assert lit.specificity_dots(g).count("●") == g
    assert lit.specificity_label(None) == "unknown"
    assert lit.specificity_label(9) == "unknown"
    assert lit.specificity_dots(None) == "○" * 5  # v1 entries render as empty, not as 1


# --------------------------------------------------------------------------- #
# Normalized schema: a paper is bibliography, an assessment is judgement.
# The split is what lets one paper be graded differently for two candidates.
# --------------------------------------------------------------------------- #
def _entry(**over):
    base = {
        "paper": "10.1016/j.ejmech.2016.03.035",
        "packet_hash": "60ff4d97d96b320a",
        "matched_on": ["family", "species", "region", "property_class"],
        "specificity": 4,
        "evidence": "…the N-lobe surface is more hydrophobic in section 3…",
        "evidence_source": "full_text",
        "concordance": "SUPPORTS",
        "claim_scope": "finding",
        "claim_assessed": "the domain's hydrophobicity is shifted",
    }
    base.update(over)
    return base


def test_valid_assessment_has_no_problems():
    assert lit.validate_assessment(_entry()) == []


def test_paper_record_needs_a_citation_and_a_key():
    assert lit.validate_paper({"cite": "Someone et al.", "doi": "10.1/x"}) == []
    assert lit.validate_paper({"cite": "Someone et al.", "pmid": "27131621"}) == []
    assert any("`cite` is required" in p for p in lit.validate_paper({"doi": "10.1/x"}))
    assert any("doi` or `pmid`" in p for p in lit.validate_paper({"cite": "Someone et al."}))


def test_assessment_must_point_at_a_paper_and_a_packet():
    assert any("`paper`" in p for p in lit.validate_assessment(_entry(paper="")))
    assert any("`packet_hash`" in p for p in lit.validate_assessment(_entry(packet_hash="")))


def test_one_paper_can_carry_different_grades_for_different_findings():
    """The reason for normalizing: the same paper is a 4 for the species it
    studied and a 3 for a sibling species in the same family."""
    same_species = _entry(matched_on=["family", "species", "region"], specificity=4)
    other_species = _entry(
        packet_hash="e6c778b3ae0d77ea", matched_on=["family", "genus"], specificity=3, evidence=""
    )
    assert lit.validate_assessment(same_species) == []
    assert lit.validate_assessment(other_species) == []
    assert same_species["paper"] == other_species["paper"]


def test_abstract_only_grade_5_is_valid_but_noted():
    a = _entry(
        matched_on=["residue"],
        specificity=5,
        evidence_source="abstract",
        evidence="…the Y113F mutant showed…",
    )
    assert lit.validate_assessment(a) == []
    assert any("abstract alone" in n for n in lit.assessment_notes(a))
    b = dict(a, evidence_source="full_text")
    assert lit.assessment_notes(b) == []


def test_unknown_evidence_source_is_rejected():
    assert any(
        "unknown evidence_source" in p
        for p in lit.validate_assessment(_entry(evidence_source="hearsay"))
    )


def test_legacy_stance_entry_is_told_to_be_re_authored():
    """Decision: no back-fill, no invented grades. The consumer must say why."""
    msg = lit.legacy_entry_error(
        {"stance": "SUPPORTED", "cite": "Old et al."}, where="briefs/x.json"
    )
    assert msg and "briefs/x.json" in msg and "retired" in msg and "three-stage" in msg
    assert lit.legacy_entry_error(_entry()) is None


def test_hand_tuned_grade_is_rejected():
    problems = lit.validate_assessment(_entry(specificity=5))
    assert any("grades are derived" in p for p in problems)


def test_specific_claim_requires_evidence_snippet():
    problems = lit.validate_assessment(_entry(evidence="  "))
    assert any("requires an `evidence` snippet" in p for p in problems)


def test_concordance_required_at_grade_3_and_above():
    problems = lit.validate_assessment(
        _entry(matched_on=["family", "species"], specificity=3, concordance=None, evidence="")
    )
    assert any("requires a `concordance` verdict" in p for p in problems)


# --------------------------------------------------------------------------- #
# claim_scope: a family claim is taxon-portable, a finding claim is not.
# Gating both at grade >= 3 made the most valuable negative evidence
# unrecordable — a model-organism paper showing the substituted residues are
# essential CONTRADICTS the premise, and it arrives at grade 2.
# --------------------------------------------------------------------------- #
def test_finding_scope_verdict_below_grade_3_is_rejected():
    """A tangential paper 'agreeing' about THIS finding is the original confusion."""
    problems = lit.validate_assessment(
        _entry(matched_on=["genus"], specificity=2, evidence="", concordance="SUPPORTS")
    )
    assert any("finding-scope verdict needs specificity" in p for p in problems)


def test_family_scope_verdict_is_allowed_at_grade_2():
    """The yeast-Pus1 case: the family's function is settled by a paper in another
    organism, and that has to be recordable."""
    a = _entry(
        matched_on=["family"],
        specificity=2,
        evidence="",
        claim_scope="family",
        concordance="SUPPORTS",
        claim_assessed="Pus1 catalyses multisite tRNA pseudouridylation",
    )
    assert lit.validate_assessment(a) == []


def test_family_scope_contradiction_at_grade_2_is_recordable():
    """The whole reason for the scope split: this is the most useful finding a
    literature pass can produce, and the old gate discarded it."""
    a = _entry(
        matched_on=["family"],
        specificity=2,
        evidence="",
        claim_scope="family",
        concordance="CONTRADICTS",
        claim_assessed="the substituted cysteines are dispensable for catalysis",
    )
    assert lit.validate_assessment(a) == []


def test_family_scope_needs_the_family_actually_matched():
    """Grade 2 also covers 'same organism, different protein', which supports
    nothing about the family."""
    problems = lit.validate_assessment(
        _entry(
            matched_on=["genus"],
            specificity=2,
            evidence="",
            claim_scope="family",
            concordance="SUPPORTS",
        )
    )
    assert any("needs `family` in matched_on" in p for p in problems)


def test_a_verdict_must_declare_its_scope():
    problems = lit.validate_assessment(_entry(claim_scope=None))
    assert any("requires `claim_scope`" in p for p in problems)


def test_a_specific_paper_must_still_be_judged():
    problems = lit.validate_assessment(
        _entry(
            matched_on=["family", "species", "region"],
            specificity=4,
            concordance=None,
            claim_scope=None,
        )
    )
    assert any("requires a `concordance` verdict" in p for p in problems)


def test_finding_scope_verdicts_sort_above_family_background():
    finding = _entry(matched_on=["family", "genus"], specificity=3, evidence="")
    family = _entry(
        matched_on=["family"],
        specificity=2,
        evidence="",
        claim_scope="family",
        concordance="SUPPORTS",
    )
    ordered = sorted([family, finding], key=lit.sort_key)
    assert ordered[0]["claim_scope"] == "finding"


def test_novelty_reports_family_coverage_separately():
    """'Nothing specific enough' must not read as 'nothing is known'."""
    family = _entry(
        matched_on=["family"],
        specificity=2,
        evidence="",
        claim_scope="family",
        concordance="SUPPORTS",
    )
    msg = lit.novelty_statement([family])
    assert "no retrieved paper is specific enough" in msg.lower()
    assert "family itself is documented" in msg
    assert "1 paper assessed" in msg


def test_verdict_must_name_the_claim():
    problems = lit.validate_assessment(_entry(claim_assessed=""))
    assert any("claim_assessed" in p for p in problems)


def test_unknown_verdict_is_rejected():
    problems = lit.validate_assessment(_entry(concordance="AGREES"))
    assert any("unknown concordance" in p for p in problems)


def test_v1_entry_without_the_axes_is_reported_not_crashed():
    """A legacy entry reaching the validator must produce complaints, never an
    exception, so the caller can name the file and ask for a re-run."""
    problems = lit.validate_assessment({"stance": "SUPPORTED"})
    assert problems and all(isinstance(p, str) for p in problems)


# --------------------------------------------------------------------------- #
# derived summaries
# --------------------------------------------------------------------------- #
def test_novelty_statement_tracks_the_best_grade():
    assert "names the same change" in lit.novelty_statement(
        [_entry(), _entry(matched_on=["residue"], specificity=5, concordance="SUPPORTS")]
    )
    assert (
        "no retrieved paper names the specific change" in lit.novelty_statement([_entry()]).lower()
    )
    assert (
        "no retrieved paper is specific enough"
        in lit.novelty_statement(
            [_entry(matched_on=["genus"], specificity=2, evidence="", concordance=None)]
        ).lower()
    )
    assert "no retrieved paper is specific enough" in lit.novelty_statement([]).lower()


def test_novelty_statement_reports_where_we_looked():
    """The claim 'this is novel' is only as good as the search behind it."""
    s = lit.novelty_statement([], searched=[{"source": "pubmed", "date": "2026-08-04"}])
    assert "pubmed" in s and "2026-08-04" in s


def test_sort_puts_specific_and_supporting_first():
    weak = _entry(matched_on=["genus"], specificity=2, evidence="", concordance=None)
    contra = _entry(matched_on=["residue"], specificity=5, concordance="CONTRADICTS")
    strong = _entry(matched_on=["residue"], specificity=5, concordance="SUPPORTS")
    assert [e["specificity"] for e in sorted([weak, contra, strong], key=lit.sort_key)] == [5, 5, 2]
    assert sorted([contra, strong], key=lit.sort_key)[0]["concordance"] == "SUPPORTS"


# --------------------------------------------------------------------------- #
# brief.json entries: same rules, different required set
# --------------------------------------------------------------------------- #
def _brief_ref(**over):
    base = {
        "cite": "Sebastián-Pérez V, et al. Eur J Med Chem. 2016;116:281-289.",
        "url": "https://doi.org/10.1016/j.ejmech.2016.03.035",
        "summary": "GskA inhibitors abolish A. nidulans colony growth.",
        "matched_on": ["family", "genus", "region"],
        "specificity": 4,
        "evidence": "Docking studies located the binding site.",
        "evidence_source": "abstract",
        "concordance": "SUPPORTS",
        "claim_scope": "finding",
        "claim_assessed": "GskA is a viable antifungal target",
    }
    base.update(over)
    return base


def test_brief_reference_needs_no_sidecar_keys():
    """A brief entry has no `paper`/`packet_hash` — those are bookkeeping."""
    assert lit.validate_brief_reference(_brief_ref()) == []


def test_brief_reference_still_enforces_both_axes():
    assert any(
        "grades are derived" in p for p in lit.validate_brief_reference(_brief_ref(specificity=5))
    )
    assert any(
        "finding-scope verdict needs specificity" in p
        for p in lit.validate_brief_reference(
            _brief_ref(matched_on=["genus"], specificity=2, evidence="")
        )
    )
    assert any("`cite` is required" in p for p in lit.validate_brief_reference(_brief_ref(cite="")))


def test_brief_reference_rejects_a_v1_stance_entry_with_one_clear_message():
    problems = lit.validate_brief_reference({"stance": "SUPPORTED", "cite": "Old et al."})
    assert len(problems) == 1 and "retired" in problems[0] and "three-stage" in problems[0]
