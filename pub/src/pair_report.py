"""Property/context views and transparent quality audit for checked example pairs."""

from __future__ import annotations
import base64
import importlib.metadata
import inspect
import json
from pathlib import Path

import numpy as np
from asp_core.artifacts import sha256

from .case_sources import explorer_module
from .noveltree_figures import save
from .pairs import analyze_pairs
from .sources import write_json
from .style import arcadia_style

FIGURE = "checked-pair-properties"
CONTEXT_FIGURE = "domain-context-contrast"
LABELS = {
    "hydrophobicity_contrast": "Larger hydrophobicity difference",
    "pi_contrast": "Larger pI difference",
    "property_retention": "Divergent sequences, smaller differences",
    "context_contrast": "Full-protein context contrast",
}


def make_figure(root, examples, name=FIGURE, *, full_confidence=False):
    style = arcadia_style()
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "svg.hashsalt": "aspergillus-pair-v1",
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "font.size": 15,
            "axes.titlesize": 15,
            "axes.labelsize": 15,
            "xtick.labelsize": 14.5,
            "ytick.labelsize": 14.5,
            "legend.fontsize": 15,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    # Same encoding as the main domain/full-protein figure: colour = property,
    # line style = protein (A solid, B dashed); confidence profiles are neutral.
    property_colors = {
        "gravy_kyte_doolittle": style["neutral_dark"],
        "isoelectric_point": style["property_alt"],
    }
    styles = ("-", "--")
    fig, axes = plt.subplots(
        len(examples), 3, figsize=(13, 3.6 * len(examples)), squeeze=False, sharey="col"
    )
    for row, ex in enumerate(examples):
        for col, key, label in (
            (0, "gravy_kyte_doolittle", "GRAVY"),
            (1, "isoelectric_point", "Predicted pI"),
        ):
            ax = axes[row, col]
            for i, r in enumerate(ex["records"]):
                values = [r["values"][scope][key] for scope in ("domain", "full")]
                ax.plot(
                    [0, 1],
                    values,
                    color=property_colors[key],
                    linestyle=styles[i],
                    marker="o",
                    markersize=5,
                    label=f"{'AB'[i]} · {r['accession']}",
                )
                for x, y in enumerate(values):
                    other = ex["records"][1 - i]["values"][("domain", "full")[x]][key]
                    above = y > other or (y == other and i == 0)
                    ax.annotate(
                        f"{y:.3f}" if key == "gravy_kyte_doolittle" else f"{y:.2f}",
                        (x, y),
                        xytext=(5, 5 if above else -5),
                        textcoords="offset points",
                        va="bottom" if above else "top",
                        color=style["hist_kept"],
                        fontsize=15,
                    )
            ax.set(
                xticks=[0, 1],
                xticklabels=["Domain", "Full protein"],
                ylabel=label,
                xlim=(-0.2, 1.3),
            )
            ax.margins(y=0.3)
            ax.set_title(f"{LABELS[ex['role']]}\n{ex['og']}/{ex['domain']}" if col == 0 else label)
            if col == 0:
                ax.legend(loc="best", frameon=False)
        ax = axes[row, 2]
        for i, r in enumerate(ex["records"]):
            values = r["full_plddt"] if full_confidence else r["domain_plddt"]
            if full_confidence:
                for boundary in (r["start"] - 1, r["end"]):
                    if 0 < boundary < len(r["sequence"]):
                        ax.axvline(
                            100 * boundary / len(r["sequence"]),
                            color=style["neutral_mid"],
                            linestyle=":",
                            linewidth=1,
                        )
            ax.plot(
                np.linspace(0, 100, len(values)),
                values,
                color=style["neutral_mid"],
                linewidth=1.1,
                linestyle=styles[i],
                label=f"{'AB'[i]}: {r['start']}–{r['end']} / {len(r['sequence'])} aa",
            )
        ax.axhline(70, color=style["bound_line"], linestyle="--", linewidth=1)
        ax.set(
            xlabel="Position within full protein (%)"
            if full_confidence
            else "Position within domain (%)",
            ylabel="Residue pLDDT",
            ylim=(0, 103),
            xlim=(0, 100),
            title=(
                f"Confidence · identity {ex['evidence']['shorter_identity']:.1%}, "
                f"TM {ex['evidence']['tm_avg']:.3f}"
            ),
        )
        ax.legend(loc="lower center", frameon=False)
    for col, key in enumerate(("gravy_kyte_doolittle", "isoelectric_point")):
        values = [
            r["values"][scope][key]
            for ex in examples
            for r in ex["records"]
            for scope in ("domain", "full")
        ]
        lower, upper = min(values), max(values)
        pad = max(0.1, (upper - lower) * 0.15)
        axes[0, col].set_ylim(lower - pad, upper + pad)
    fig.tight_layout(h_pad=3, w_pad=3)
    files = save(fig, root / "figures", name)
    plt.close(fig)
    return files


def build_pairs(root):
    from .context import analyze_context

    stats, examples, exports = analyze_pairs(root)
    context_stats, context_example, context_exports = analyze_context(root, examples)
    return render_pairs(
        root,
        stats,
        examples,
        context_stats,
        context_example,
        exports + context_exports,
        redraw=True,
    )


def render_pairs(root, stats, examples, context_stats, context_example, exports, *, redraw=False):
    from .report import download, html_table

    if redraw:
        from aspergillus_bioutility.lib import domain_properties, structure_properties, tm_scores

        files = make_figure(root, examples)
        files += make_figure(root, [context_example], CONTEXT_FIGURE, full_confidence=True)
        style = json.loads((root / "manifests/noveltree_figures.json").read_text())
        manifest = dict(
            schema_version=1,
            inputs={
                **stats["inputs"],
                "context_source_lock": context_stats["inputs"]["source_lock"],
            },
            context_stats_sha256=sha256(root / "stats/context.json"),
            context_config_sha256=sha256(root / "config/context.json"),
            config_sha256=sha256(root / "config/pairs.json"),
            stats_sha256=sha256(root / "stats/pairs.json"),
            code={
                n: sha256(root / "src" / n)
                for n in (
                    "pairs.py",
                    "context.py",
                    "pair_selection.py",
                    "pair_sources.py",
                    "pair_report.py",
                    "case_sources.py",
                    "cohort.py",
                    "cohort_sources.py",
                    "coverage.py",
                    "coverage_sources.py",
                    "sources.py",
                    "outliers.py",
                    "noveltree_figures.py",
                    "style.py",
                    "plot_export.py",
                    "report.py",
                )
            },
            shared_code={
                m.__name__: sha256(Path(inspect.getfile(m)))
                for m in (explorer_module(), domain_properties, structure_properties, tm_scores)
            },
            environment={
                **style["environment"],
                **{n: importlib.metadata.version(n) for n in ("pandas", "scipy", "biopython")},
            },
            font_sha256=style["font_sha256"],
            shared_style_sha256=style["shared_style_sha256"],
            style_assets=style["style_assets"],
            figure_files={p.name: dict(sha256=sha256(p), bytes=p.stat().st_size) for p in files},
            exports={n: sha256(root / "exports" / n) for n in exports},
        )
        write_json(root / "manifests/pair_figures.json", manifest)
    panel = '<section id="checked-pairs"><h2>Quality-checked examples from the broader screen</h2>'
    panel += (
        "<p>These three pairs illustrate physical-property comparisons, not validated functions. "
    )
    panel += (
        "They need not contain a protein flagged by an "
        "original peripherality screen. Both endpoints "
    )
    panel += (
        "passed the declared sequence/model, confidence, "
        "length and alignment checks. Passing thresholds "
    )
    panel += (
        "does not remove all uncertainty: inspect the "
        "confidence profiles and exact domain spans below.</p>"
    )
    image = base64.b64encode((root / "figures" / f"{FIGURE}.svg").read_bytes()).decode()
    caption = (
        "Each row is one pair from a distinct OG. Solid lines identify A and dashed lines "
        "identify B; colour identifies the property (dark teal: GRAVY; pink: pI). "
        "Left and middle use common property scales "
        "across rows and connect domain/full-protein calculations for the same protein. "
        "Right shows per-residue domain confidence on a normalized position axis, "
        "not an alignment coordinate; the dashed line is pLDDT 70. Legend spans are "
        "one-based inclusive coordinates followed by full length. Saved TM scores "
        "are reused, not recomputed from retrieved models. Boundaries remain pipeline "
        "assignments: coordinate/sequence agreement is checked, not independent "
        "proof of an optimal construct."
    )
    panel += (
        f'<figure style="margin:24px 0"><img alt="{FIGURE}" style="width:100%;height:auto" '
        f'src="data:image/svg+xml;base64,{image}"><figcaption>{caption}</figcaption></figure><p>'
    )
    for suffix, mime in [
        ("svg", "image/svg+xml"),
        ("pdf", "application/pdf"),
        ("png", "image/png"),
    ]:
        p = root / "figures" / f"{FIGURE}.{suffix}"
        panel += download(p.name, p.read_bytes(), mime, suffix.upper()) + " · "
    panel += "</p>"
    panel += html_table(
        [
            "Example",
            "Pair (A / B)",
            "Identity",
            "TM",
            "Also TM ≥0.9?",
            "Absolute domain GRAVY / pI difference",
        ],
        [
            [
                LABELS[e["role"]],
                " / ".join(r["accession"] for r in e["records"]),
                f"{e['evidence']['shorter_identity']:.1%}",
                f"{e['evidence']['tm_avg']:.3f}",
                "Yes" if e["evidence"]["tm_avg"] >= 0.9 else "No",
                " / ".join(
                    f"{e['absolute_differences']['domain'][k]:.3f}"
                    for k in ("gravy_kyte_doolittle", "isoelectric_point")
                ),
            ]
            for e in examples
        ],
    )
    panel += html_table(
        [
            "Example / member",
            "Organism",
            "Domain span / full length",
            "Domain / full mean pLDDT",
            "Domain residues ≥70",
            "First / last 10 domain residues: mean pLDDT",
        ],
        [
            [
                f"{LABELS[e['role']]} · {'AB'[i]} · {r['accession']}",
                r["organism"],
                f"{r['start']}–{r['end']} / {len(r['sequence'])}",
                (
                    f"{r['confidence']['domain_mean_plddt']:.1f} "
                    f"/ {r['confidence']['full_mean_plddt']:.1f}"
                ),
                f"{r['confidence']['domain_confident_fraction']:.1%}",
                (
                    f"{r['confidence']['domain_start_10_mean_plddt']:.1f} "
                    f"/ {r['confidence']['domain_end_10_mean_plddt']:.1f}"
                ),
            ]
            for e in examples
            for i, r in enumerate(e["records"])
        ],
    )
    panel += "<details><summary>Selection rules and every candidate checked</summary>"
    panel += (
        "<p>The pool is restricted to identical "
        "representative pairs exported under both broad-screen "
    )
    panel += (
        "metrics. It is not an exhaustive search of all pairs. The four earlier worked-example OGs "
    )
    panel += (
        "are excluded, and each new role uses a different OG. Large-difference examples rank by "
        "decreasing absolute domain GRAVY or pI difference. Small-difference candidates must have "
        "both differences at or below their medians among shared small-difference representatives, "
        "then rank by increasing "
    )
    panel += (
        "sequence identity. OG, exact domain and accession order break ties. Roles are processed "
    )
    panel += "in the displayed order. No functional annotation enters ranking.</p>"
    cfg = stats["rules"]
    panel += (
        f"<p>Both domains must have ≥{cfg['minimum_domain_length']} "
        f"residues, mean domain and full-model "
    )
    panel += (
        f"pLDDT ≥{cfg['minimum_domain_mean_plddt']} and "
        f"≥{cfg['minimum_full_mean_plddt']}, respectively, "
    )
    panel += f"and ≥{cfg['minimum_domain_confident_fraction']:.0%} domain residues at pLDDT ≥70. "
    panel += (
        f"Columns containing residues from both proteins must "
        f"cover ≥{cfg['minimum_aligned_fraction_of_longer']:.0%} "
    )
    panel += (
        "of the longer domain. Full lengths must fall "
        "within the saved finite-physicochemical-score "
    )
    panel += "cohort’s mean ± (two sample SD + five residues), with bounds rounded to 0.1 residue. "
    panel += (
        "The exact FASTA slices must match the saved alignment and reproduce its pair identity; "
    )
    panel += (
        "models must match full sequences/numbering and reproduce available saved domain structure "
    )
    panel += (
        "properties. Raw broad-screen eligibility, metric flags and effects are replayed for each "
    )
    panel += (
        "attempt. Confidence-restricted surface properties are recalculated for the endpoints and "
    )
    panel += "included in downloads; they do not redefine the cohort-wide rank categories.</p>"
    bounds = stats["selection"]["retention_effect_bounds"]
    panel += (
        f"<p>Observed small-difference-pool median caps: GRAVY "
        f"{bounds['gravy_kyte_doolittle_abs_difference']:.5f}; "
    )
    panel += (
        f"pI {bounds['isoelectric_point_abs_difference']:.5f}. "
        f"These are selection aids, not validated "
    )
    panel += (
        "biological equivalence bounds. Boundary confidence is shown descriptively; low values do "
    )
    panel += (
        "not trigger an additional selection rule. Pairs near the TM or confidence cutoffs warrant "
    )
    panel += "particular care. No statistical claim is made from this selected set.</p>"
    panel += html_table(
        ["Role", "Rank", "OG / domain", "Pair", "Outcome"],
        [
            [
                LABELS[a["role"]],
                a["rank"],
                a["og"] + " / " + a["domain"],
                a["acc_a"] + " / " + a["acc_b"],
                "; ".join(a["reasons"]) or "Selected",
            ]
            for a in stats["selection"]["attempts"]
        ],
    )
    panel += "</details>" + context_panel(root, context_stats, context_example)
    panel += "<p>Local downloads include full/domain sequences, properties, alignment strings, "
    panel += "confidence profiles and the complete selection audit. The standalone figures "
    panel += "contain no sequence exports or private manuscript.</p><p>"
    for name in exports:
        mime = (
            "application/gzip"
            if name.endswith(".gz")
            else "application/json"
            if name.endswith(".json")
            else "text/plain"
        )
        panel += download(name, (root / "exports" / name).read_bytes(), mime, name) + " · "
    for name, directory in [
        ("pairs.json", "stats"),
        ("context.json", "stats"),
        ("pair_figures.json", "manifests"),
    ]:
        panel += (
            download(name, (root / directory / name).read_bytes(), "application/json", name) + " · "
        )
    return dict(
        figure_manifest_sha256=sha256(root / "manifests/pair_figures.json")
    ), panel + "</p></section>"


def context_panel(root, stats, example):
    from .report import download, html_table

    panel = (
        '<section id="context-contrast"><h2>The opposite '
        "direction: similar domains, different full proteins</h2>"
    )
    panel += (
        "<p>This is a bounded follow-up within the three "
        "new checked cohorts, not a second run-wide "
    )
    panel += (
        "screen. Similar focal domains can accompany different sequence composition outside the "
    )
    panel += (
        "domain. The outside segments’ model confidence "
        "and annotation completeness remain relevant "
    )
    panel += "when deciding how to follow up.</p>"
    encoded = base64.b64encode((root / "figures" / f"{CONTEXT_FIGURE}.svg").read_bytes()).decode()
    caption = (
        "The selected pair passes high sequence/TM similarity and the lower-quarter distance "
        "rule for both domain-property metrics. Left and middle connect domain and full-protein "
        "sequence-property values; solid and dashed lines are the two proteins, and colour "
        "identifies the property (dark teal: GRAVY; pink: pI). The right panel shows "
        "full-protein residue pLDDT; "
        "dotted vertical "
        "lines mark the starts of the focal domains, and the horizontal dashed line is pLDDT 70. "
        "Positions are normalized separately for each protein, not aligned. "
        "The additional N-terminal "
        "sequence has low confidence; this is a sequence-composition contrast, not evidence that "
        "the outside segments have different structures or functions."
    )
    panel += (
        f'<figure style="margin:24px 0"><img alt="{CONTEXT_FIGURE}" style="width:100%;height:auto" '
        f'src="data:image/svg+xml;base64,{encoded}"><figcaption>{caption}</figcaption></figure><p>'
    )
    for suffix, mime in [
        ("svg", "image/svg+xml"),
        ("pdf", "application/pdf"),
        ("png", "image/png"),
    ]:
        p = root / "figures" / f"{CONTEXT_FIGURE}.{suffix}"
        panel += download(p.name, p.read_bytes(), mime, suffix.upper()) + " · "
    panel += "</p>"
    panel += html_table(
        [
            "Member",
            "Organism",
            "Focal domain / full length",
            "Outside residues",
            "Outside mean GRAVY",
            "Outside mean pLDDT",
        ],
        [
            [
                r["accession"],
                r["organism"],
                f"{r['start']}–{r['end']} / {len(r['sequence'])}",
                r["outside_domain"]["residues"],
                f"{r['outside_domain']['gravy']:.3f}"
                if r["outside_domain"]["gravy"] is not None
                else "NA",
                f"{r['outside_domain']['mean_plddt']:.1f}"
                if r["outside_domain"]["mean_plddt"] is not None
                else "NA",
            ]
            for r in example["records"]
        ],
    )
    panel += "<p>Full GRAVY is the residue-count-weighted mean of focal-domain and outside-domain "
    panel += "GRAVY. The decomposition is independently checked against the complete sequence. It "
    panel += (
        "accounts for both composition and the relative amount of outside sequence. Low confidence "
    )
    panel += "does not change this sequence calculation, but it limits structural interpretation. "
    panel += "Neither protein triggers a cohort full-length warning; this alone does not establish "
    panel += "that both N-terminal annotations are complete.</p>"
    panel += (
        "<details><summary>Bounded search and endpoint audit</summary><p>Within each of the three "
    )
    panel += (
        "selected OG/domain cohorts, enumerate every observed broad-screen-eligible pair. Require "
    )
    panel += (
        "identity and TM ≥0.8, distances at or below each metric’s group-specific 25th percentile, "
    )
    panel += (
        "and no full-length warning in either endpoint. Rank positive increases in absolute GRAVY "
    )
    panel += (
        "difference from domain to full protein, descending, then stable identifiers. Check both "
    )
    panel += (
        "endpoints using the same sequence/model, confidence, domain length and aligned-coverage "
    )
    panel += (
        "rules as the three examples. This follow-up can reuse an OG: it specifically searches "
    )
    panel += "within those established contexts. Outside confidence is reported, not an additional "
    panel += (
        "post-selection filter. Annotation completeness "
        "and biological effect require follow-up.</p>"
    )
    panel += html_table(
        ["OG / domain", "Eligible pairs", "Similar-domain pairs"],
        [
            [c["og"] + " / " + c["domain"], c["eligible_pairs"], c["similar_domain_pairs"]]
            for c in stats["cohorts"]
        ],
    )
    panel += html_table(
        ["Rank", "Pair", "Increase in absolute GRAVY difference", "Outcome"],
        [
            [
                a["rank"],
                a["acc_a"] + " / " + a["acc_b"],
                f"{a['amplification']:.3f}",
                "; ".join(a["reasons"]) or "Selected",
            ]
            for a in stats["attempts"]
        ],
    )
    return panel + "</details></section>"
