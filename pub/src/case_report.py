"""Local-only case audit, reproducible exports and standalone figure provenance."""

from __future__ import annotations
import base64
import html
import importlib.metadata
import inspect
from pathlib import Path

from asp_core import artifacts, cohort, layout, properties
from asp_core.artifacts import sha256
from aspergillus_bioutility.lib import domain_properties, structure_properties

from .case_figures import FIGURES, make_case_figures
from .case_sources import explorer_module
from .cases import analyze_cases
from .plot_export import figure_provenance
from .sources import write_json

CAPTIONS = (
    "Raw domain screening statistics within each exact-domain physicochemical score cohort. "
    "Vertical offsets separate overlapping points and have no statistical meaning. "
    "Greater anomaly score or tree distance, and lower mean TM-score, indicate peripherality. "
    "Colors identify selected examples, not screening flags; "
    "yellow outlines mark quality warnings.",
    "Domain and full-protein properties for the same sequences. Axes use equal limits and equal "
    "scales; dashed lines indicate equality. Domain surface exposure is calculated in the intact "
    "model, not an isolated domain. All finite pairs remain visible, including quality warnings. "
    "The hydrophobicity comparator contrasts with the focal domain; "
    "it need not be a full-protein extreme.",
    "Rank agreement across all properties, with paired-value denominators. Average tied ranks "
    "and 10% tails on either axis define member weights (5 in a tail, 1 otherwise); pair weights "
    "are their sum. The tie-aware concordance ranges from −1 to +1, with no p-value. Quality "
    "sensitivity excludes full-length warnings, low-confidence models and failed model parity; "
    "it is not a new pipeline filter. A dash means not evaluable: no rank variation "
    "or insufficient pairs.",
    "Exact saved domain coordinates on untrimmed parent sequences. Colored blocks identify "
    "the focal domain group; gray blocks are other assigned domains and thin lines the full "
    "sequence. Composite CATH labels in the table describe uncertain classifications, not "
    "additional domain copies. Length warnings and confidence criteria are retained separately.",
    "Saved domain tree for the evolutionary example and pairwise TM-scores for the structural "
    "example. Crosses mark unavailable TM pairs, separately from zero. "
    "Tree distances reproduce the saved matrix; the display is midpoint-rooted, "
    "not rooted at an inferred evolutionary origin. TM pairs include members outside "
    "the physicochemical cohort and may include length-filtered members; they do not redefine "
    "the pipeline’s eligible mean-TM cohort. Diagonal values are one by convention. "
    "F/C/H labels locate the candidates.",
    "A–C, position of each member of the domain cohort on the three screens' raw statistics; "
    "titles give the focal protein's rescaled modified z (flag threshold 3.5). Vertical offsets "
    "separate points and carry no meaning. Lime squares mark the focal protein; yellow "
    "outlines mark quality warnings (here, a full-length warning for A0A5N5WFZ2). "
    "D, midpoint-rooted domain tree with the focal protein and the central and hydrophobicity "
    "comparators labeled in words; tip symbols match A–C, including the length-warning "
    "protein. Rerooting preserves pairwise distances and does not infer "
    "an evolutionary origin. Beside each tip, the full protein (grey line) with its saved "
    "domain coordinates: the screened domain in dark grey (lime for the focal protein) and "
    "other assigned domains in light grey. Dotted guides connect the highlighted tips to their "
    "architecture rows. Architecture is shown for the physicochemical "
    "cohort. The short-domain tips have evolutionary-distance scores and lack "
    "physicochemical and structural scores. The full-length warning in A–C flags an "
    "atypical parent protein length. "
    "E, saved domain sequence identity "
    "and pairwise TM-score (mean of both length normalizations) for every saved pair, with "
    "pairs involving the focal protein highlighted. "
    "F, percentile of the focal protein among cohort members with both a domain and a "
    "full-protein value; dashed lines mark the 10% tails. Surface properties use residues with "
    "pLDDT ≥70 in the intact model.",
)


def panel(root, stats, exports):
    from .report import download, html_table

    out = '<section id="cases"><h2>Worked examples: from domain screens to candidate proteins</h2>'
    out += "<p>Four illustrative examples contrast a physicochemical-only, structural-only, "
    out += "evolutionary-only and three-screen designation (finite saved rescaled z ≥3.5). "
    out += "Selection favors strong raw effects in manageable families; these examples do not "
    out += "estimate how common any biological mechanism is.</p>"
    out += html_table(
        [
            "Example",
            "OG / domain",
            "Focal protein",
            "Scored cohort / original OG",
            "Quality-checked subset",
        ],
        [
            [
                c["role"],
                c["og"] + " / " + c["domain"],
                c["accession"],
                f"{c['cohort_n']} / {c['original_og_n']}",
                c["quality_checked_n"],
            ]
            for c in stats["cases"]
        ],
    )
    for case in stats["cases"]:
        out += (
            f"<h3>{html.escape(case['role'].capitalize())} · {case['og']} / {case['domain']}</h3>"
        )
        out += html_table(
            [
                "Role / accession",
                "Species",
                "Domain span / full length",
                "Saved CATH label",
                "P / E / S rescaled z",
                "Domain / full mean pLDDT",
                "Quality warnings",
            ],
            [
                [
                    r["comparison_role"].replace("_", " ") + " · " + r["accession"],
                    r["organism"],
                    f"{r['start']}–{r['end']} / {r['full_length']} aa",
                    "; ".join(
                        a.get("cath", "unavailable")
                        for a in r["architecture"]
                        if a["domain_label"] == case["domain"]
                    ),
                    " / ".join(
                        "NA" if r["screen_z"][m] is None else f"{r['screen_z'][m]:.2f}"
                        for m in ("physchem", "patristic", "structural")
                    ),
                    " / ".join(
                        "NA" if r["confidence"][k] is None else f"{r['confidence'][k]:.1f}"
                        for k in ("domain_mean_plddt", "full_mean_plddt")
                    ),
                    "; ".join(r["quality_warnings"]) or "None under declared criteria",
                ]
                for r in case["members"]
            ],
        )
        focal = next(r for r in case["members"] if r["comparison_role"] == "focal")
        out += html_table(
            [
                "Focal: largest raw domain deviations",
                "Domain value",
                "Full-protein value",
                "Units",
                "Domain z",
            ],
            [
                [
                    v["label"],
                    f"{v['domain_value']:.3g}",
                    "NA" if v["full_value"] is None else f"{v['full_value']:.3g}",
                    v["unit"],
                    f"{v['domain_z']:.2f}",
                ]
                for v in focal["largest_raw_property_deviations"]
            ],
        )
        out += "<p>These are raw-property deviations from the domain cohort mean "
        out += (
            "(population SD, no imputation), not IsolationForest attribution or causal effects.</p>"
        )
        out += "<p>Functional identity is not assigned from an outlier designation or CATH label. "
        out += "The exported sequences define proposed constructs; the values are predictions, "
        out += "not measurements of activity, stability, solubility or utility.</p>"
    for name, caption in zip(FIGURES, CAPTIONS, strict=True):
        svg = root / "figures" / f"{name}.svg"
        encoded = base64.b64encode(svg.read_bytes()).decode()
        out += (
            f'<figure style="margin:24px 0"><img style="width:100%;height:auto" alt="{name}" '
            f'src="data:image/svg+xml;base64,{encoded}"><figcaption>'
            f"{html.escape(caption)}</figcaption></figure><p>"
        )
        for suffix, mime in [
            ("svg", "image/svg+xml"),
            ("pdf", "application/pdf"),
            ("png", "image/png"),
        ]:
            p = root / "figures" / f"{name}.{suffix}"
            out += download(p.name, p.read_bytes(), mime, suffix.upper()) + " · "
        out += "</p>"
    out += "<details><summary>Selection, comparison definitions and denominators</summary>"
    out += html_table(["Definition", "Rule"], [[k, v] for k, v in stats["definitions"].items()])
    out += html_table(
        ["Selection step", "Removed", "Remaining"],
        [
            [r["criterion"], r["removed"], r["remaining"]]
            for r in stats["selection"]["sequential_funnel"]
        ],
    )
    out += html_table(
        ["Exact screen pattern", "Eligible candidate memberships"],
        list(stats["selection"]["role_candidates"].items()),
    )
    out += "<p>Candidate groups have 20–60 finite physicochemical scores and at most 100 original "
    out += "OG members, no high alignment difficulty or low dispersion, "
    out += "and run-wide raw-effect percentile "
    out += "≥0.95 for the relevant screen(s). Focal candidates additionally pass sequence/model "
    out += (
        "identity, full-length and domain-confidence checks. The stricter full-model sensitivity "
    )
    out += "does not retrospectively change focal selection.</p></details>"
    out += "<details><summary>Property definitions and scope</summary>"
    from asp_core.properties import feature_definitions

    out += html_table(
        ["Property", "Units", "Definition"],
        [[f["label"], f["unit"], f["description"]] for f in feature_definitions()],
    )
    out += "</details><p>Downloads remain local to this HTML. The member ledger records all three "
    out += "screen scores and warnings. Property CSVs preserve missing values and explicitly name "
    out += "the physicochemical-only pipeline flag; cohort JSON retains "
    out += "the shared explorer contract.</p><p>"
    for name in exports:
        p = root / "exports" / name
        out += download(name, p.read_bytes(), "application/octet-stream", name) + " · "
    for name, directory in [
        ("cases.json", "stats"),
        ("case_figures.json", "manifests"),
        ("case_sources.json", "manifests"),
    ]:
        p = root / directory / name
        out += download(name, p.read_bytes(), "application/json", name) + " · "
    return out + "</p></section>"


def build_cases(root):
    stats, datasets, evidence, exports = analyze_cases(root)
    write_json(root / "stats/cases.json", stats)
    return render_cases(root, stats, exports, plot_inputs=(datasets, evidence))


def render_cases(root, stats, exports, *, plot_inputs=None):
    if plot_inputs is not None:
        files = make_case_figures(root / "figures", stats, *plot_inputs)
        style = figure_provenance()
        manifest = dict(
            schema_version=1,
            source_lock_sha256=sha256(root / "manifests/case_sources.json"),
            config_sha256=sha256(root / "config/cases.json"),
            stats_sha256=sha256(root / "stats/cases.json"),
            code={
                p.name: sha256(p)
                for p in sorted((root / "src").glob("*.py"))
                if not p.name.startswith("repeated_taxa")
            },
            shared_code={
                m.__name__: sha256(Path(inspect.getfile(m)))
                for m in (
                    artifacts,
                    layout,
                    cohort,
                    properties,
                    domain_properties,
                    structure_properties,
                    explorer_module(),
                )
            },
            plotting_code={
                n: sha256(root / "src" / n) for n in ("noveltree_figures.py", "style.py")
            },
            exports={name: sha256(root / "exports" / name) for name in exports},
            figure_files={p.name: dict(sha256=sha256(p), bytes=p.stat().st_size) for p in files},
            environment={
                **style["environment"],
                **{p: importlib.metadata.version(p) for p in ("pandas", "scipy", "biopython")},
            },
            shared_style_sha256=style["shared_style_sha256"],
            style_assets=style["style_assets"],
            font_sha256=style["font_sha256"],
        )
        write_json(root / "manifests/case_figures.json", manifest)
    return {"figure_manifest_sha256": sha256(root / "manifests/case_figures.json")}, panel(
        root, stats, exports
    )
