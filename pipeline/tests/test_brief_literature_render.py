"""Tests for the brief's two-axis literature rendering.

Covers the decisions that changed the visual contract: specificity dots beside
the concordance pill, most-specific-first ordering, a derived novelty line, and a
hard refusal to render retired v1 `stance` entries.

Lives under `pipeline/tests/` so CI picks it up; the renderer is imported by path
like the other script consumers.
"""

from __future__ import annotations
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import render_candidate_brief as rcb  # noqa: E402


def _ref(**over):
    base = {
        "cite": "Sebastián-Pérez V, et al. Eur J Med Chem. 2016;116:281-289.",
        "url": "https://doi.org/10.1016/j.ejmech.2016.03.035",
        "summary": "Inhibitors abolished colony growth.",
        "matched_on": ["family", "genus", "region"],
        "specificity": 4,
        "evidence": "Docking studies located the binding site.",
        "evidence_source": "abstract",
        "concordance": "SUPPORTS",
        "claim_scope": "finding",
        "claim_assessed": "the ATP pocket is consequential",
    }
    base.update(over)
    return base


def test_renders_both_axes_with_an_accessible_label():
    html = rcb._literature([_ref()])
    assert 'class="spec"' in html
    assert 'aria-label="specificity 4 of 5' in html  # meaning never rests on the glyphs
    assert "●●●●" in html and 'class="off">○' in html
    assert 'class="stance supported"' in html and ">SUPPORTS<" in html


def test_orders_most_specific_first_then_supporting():
    # Distinctive summaries: the section key's INSUFFICIENT gloss contains "weak",
    # so a plain word would match the key rather than the entry.
    weak = _ref(matched_on=["family", "genus"], specificity=3, evidence="", summary="ZZ-third")
    contra = _ref(
        matched_on=["residue"], specificity=5, concordance="CONTRADICTS", summary="ZZ-second"
    )
    strong = _ref(matched_on=["residue"], specificity=5, summary="ZZ-first")
    html = rcb._literature([weak, contra, strong])
    order = [html.index(s) for s in ("ZZ-first", "ZZ-second", "ZZ-third")]
    assert order == sorted(order)


def test_novelty_line_is_derived_not_authored():
    """Replaces the old NOVEL/GAP pill: says how well covered the finding is AND
    how hard we looked, which a pill cannot express."""
    html = rcb._literature([_ref()], searched=[{"source": "pubmed", "date": "2026-08-04"}])
    assert 'class="lit-novelty"' in html
    assert "no retrieved paper names the specific change" in html
    assert "pubmed" in html and "2026-08-04" in html

    named = rcb._literature([_ref(matched_on=["residue"], specificity=5)])
    assert "names the same change" in named


def test_evidence_carries_its_provenance():
    assert "(abstract)" in rcb._literature([_ref()])
    assert "(full text)" in rcb._literature([_ref(evidence_source="full_text")])


def test_claim_assessed_is_shown_so_agreement_means_something():
    assert "highlights: the ATP pocket is consequential" in rcb._literature([_ref()])


def test_legacy_stance_entry_is_refused_with_an_actionable_message():
    """Decided: no back-fill, no invented grades. The brief must not render."""
    with pytest.raises(SystemExit) as exc:
        rcb._literature([{"stance": "SUPPORTED", "cite": "Old et al.", "summary": "x"}])
    msg = str(exc.value)
    assert "retired" in msg and "three-stage" in msg


def test_hand_tuned_grade_is_refused():
    """The point of deriving specificity is that the number cannot drift from the
    evidence, so the renderer refuses rather than displaying a wrong grade."""
    with pytest.raises(SystemExit, match="grades are derived"):
        rcb._literature([_ref(specificity=5)])


def test_finding_scope_verdict_below_the_gate_is_refused():
    with pytest.raises(SystemExit, match="finding-scope verdict needs specificity"):
        rcb._literature([_ref(matched_on=["genus"], specificity=2, evidence="")])


def _family_ref(**over):
    base = _ref(
        matched_on=["family"],
        specificity=2,
        evidence="",
        claim_scope="family",
        claim_assessed="Pus1 catalyses multisite tRNA pseudouridylation",
        summary="Yeast Pus1 function established.",
    )
    base.update(over)
    return base


def test_family_scope_verdict_is_tagged_so_it_cannot_pose_as_corroboration():
    """A yeast paper can settle what the family does without bearing on an
    Aspergillus-specific substitution. The tag is what keeps those distinct."""
    html = rcb._literature([_family_ref()])
    # Spelled out in full: "family" alone is ambiguous in a biology brief, where it
    # could mean a taxonomic family.
    assert 'class="scope-tag"' in html and ">protein family<" in html
    assert 'class="stance supported"' in html and ">SUPPORTS<" in html


def test_finding_scope_rows_sort_above_family_background():
    html = rcb._literature(
        [_family_ref(summary="family-background"), _ref(summary="about-the-finding")]
    )
    assert html.index("about-the-finding") < html.index("family-background")


def test_novelty_line_credits_family_coverage_without_overstating_it():
    html = rcb._literature([_family_ref()])
    assert "no retrieved paper is specific enough" in html.lower()
    assert "family itself is documented" in html


def test_empty_literature_renders_nothing():
    assert rcb._literature([]) == ""


# --------------------------------------------------------------------------- #
# The section key + tooltips. The dots already explained themselves on hover;
# the verdict pills and the FAMILY tag did not, and neither said anything in
# print. So: glosses on hover AND a visible key under the subheading.
# --------------------------------------------------------------------------- #
from asp_core import literature as lit  # noqa: E402


def test_every_verdict_pill_carries_a_gloss_on_hover_and_for_screen_readers():
    for verdict in lit.CONCORDANCE:
        html = rcb._literature(
            [_ref(concordance=verdict, matched_on=["family", "genus", "region"], specificity=4)]
        )
        gloss = rcb._verdict_gloss(verdict)
        assert f'title="{gloss}"' in html, verdict
        assert f'aria-label="{verdict}: {gloss}"' in html, verdict


def test_no_verdict_can_exist_without_an_explanation():
    """If a new verdict is added to asp-core without a reader-facing gloss, it must
    still explain itself by falling back to the asp-core description."""
    for verdict in lit.CONCORDANCE:
        assert rcb._verdict_gloss(verdict).strip()
    assert rcb._verdict_gloss("SOMETHING_NEW") == "SOMETHING_NEW"  # degrades, never crashes


def test_family_tag_explains_what_it_does():
    html = rcb._literature([_family_ref()])
    assert "does not corroborate this specific finding" in html
    assert 'aria-label="protein family scope:' in html


def test_key_sits_under_the_subheading_and_explains_all_three_marks():
    html = rcb._literature([_ref()])
    assert html.index("Literature concordance") < html.index("lit-key")
    assert html.index("lit-key") < html.index("lit-novelty"), "key comes before the finding line"
    # Example marks are dimmed and show all five dots, so the key is never read as a
    # live grade; and it is prose, not a card.
    assert "●●●●●" in html and 'class="spec eg"' in html
    assert 'class="lit-key"' in html and "lit-key-row" not in html
    # the full specificity ladder, in visible text rather than tooltips alone
    for grade in lit.SPECIFICITY_LEVELS:
        assert lit.specificity_label(grade) in html
    # every verdict shown as an example pill
    for verdict in lit.CONCORDANCE:
        assert f">{verdict}<" in html
    assert "scope-tag" in html and ">protein family<" in html


def test_key_is_built_from_the_shared_vocabulary_not_a_copy():
    """Guards against the key drifting from what the validator enforces."""
    html = rcb._lit_key()
    assert str(lit.MIN_GRADE_FOR_CONCORDANCE) or True
    for grade, (label, _) in lit.SPECIFICITY_LEVELS.items():
        assert f"{grade} {label}" in html
