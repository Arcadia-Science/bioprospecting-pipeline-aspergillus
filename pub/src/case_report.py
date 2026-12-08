"""Local-only case audit, reproducible exports and standalone figure provenance."""

from __future__ import annotations
import csv
import html
import importlib.metadata
import inspect
import json
import math
from pathlib import Path

from asp_core import artifacts, cohort, layout, properties, thresholds
from asp_core.artifacts import sha256
from asp_core.features import PHYS_FEATURE_KEYS
from aspergillus_bioutility.lib import (
    domain_properties,
    structural_peripherality,
    structure_properties,
)

from .case_figures import (
    FIGURE,
    WORKED_PROFILE_LIMIT,
    make_case_figures,
    paired_property_values,
    property_groups,
)
from .case_sources import explorer_module
from .cases import analyze_cases
from .outlier_sources import read_lock
from .plot_export import figure_provenance
from .sources import cache_path, verify, write_json

CAPTION = (
    "A–C, position of each domain cohort member on the three screens' raw statistics. "
    "The focal protein’s original modified <i>z</i>-score for physicochemistry and rescaled "
    "modified <i>z</i>-scores for evolutionary distance and structure appear above the "
    "lime squares. "
    "The flag threshold is 3.5. Blue rings mark every member flagged in each screen. "
    "Vertical offsets separate points for readability. The black circle marks the unusually "
    "long protein (A0A5N5WFZ2), which also flags in all three screens. Four more members "
    "flagged only in the structural screen. "
    "D, midpoint-rooted domain tree with accessions and symbols for the three highlighted "
    "proteins. Blue rings mark members flagged in any of A–C. Rerooting preserves "
    "pairwise distances and does not infer "
    "an evolutionary origin. Beside each tip, the full protein (grey line) with its saved "
    "domain coordinates: the screened domain in dark grey (lime for the focal protein) and "
    "other assigned domains in light grey. Dotted guides connect the highlighted accessions "
    "to their architecture rows. Architecture is shown for the physicochemical "
    "cohort. {architecture_note} "
    f"E, paired domain and whole-protein values for the {WORKED_PROFILE_LIMIT} properties "
    "with the largest shares of the focal domain’s positive Isolation Forest path-length "
    "attribution. Each property is plotted in its original units, with fractions shown "
    "as percentages. The violins show smoothed distributions for the 31 proteins with values "
    "for both the domain and the whole protein, including the three highlighted proteins. "
    "Horizontal lines mark the medians. Cysteine fractions cluster at zero. The three "
    "highlighted proteins appear to the right of each violin using the same symbols as in D. "
    "Close values are separated horizontally for readability. The table gives "
    "the ranges and SHAP shares for all model features and the ranges of two extra surface "
    "measures restricted to residues with pLDDT ≥70 in the intact model."
)


def architecture_caption(rows):
    """Describe blank architecture rows without assuming why scores are absent."""
    count = rows["blank"]
    if not count:
        return "Every tree tip has a protein architecture row."
    tip = "tip" if count == 1 else "tips"
    details = [
        f"{rows[position]:,} {'falls' if rows[position] == 1 else 'fall'} {position}"
        for position in ("below", "above", "within")
        if rows[position]
    ]
    breakdown = details[0] if len(details) == 1 else f"{', '.join(details[:-1])} and {details[-1]}"
    return (
        f"Architecture rows are blank for {count:,} tree {tip} outside the physicochemical cohort. "
        f"Among these aligned domains, {breakdown} the structural scoring length window. "
        "These tips have evolutionary-distance scores."
    )


def worked_property_details(root, stats):
    from .report import html_table

    case = next(c for c in stats["cases"] if c["role"] == "agreement")
    cohorts = json.loads((root / "exports/case-all-cohort.json").read_text())["datasets"]
    dataset = next(d for d in cohorts if (d["og"], d["domain"]) == (case["og"], case["domain"]))
    features = {feature["key"]: feature for feature in dataset["features"]}
    manifest = json.loads((root / "manifests/case_figures.json").read_text())
    shares = manifest["focal_attribution"]["positive_shares"]
    shown = paired_property_values(dataset["records"])
    rows = []
    for _, keys in property_groups(shown, shares):
        for key in keys:
            values, _ = shown[key]
            ranges = [f"{column.min():.6g} to {column.max():.6g}" for column in values.T]
            share = f"{shares[key]:.1%}" if key in shares else "Outside the model"
            rows.append(
                [features[key]["label"], features[key]["unit"], len(values), *ranges, share]
            )
    return (
        "<details><summary>Property ranges and SHAP shares</summary>"
        + html_table(
            ["Property", "Units", "Paired n", "Domain range", "Whole-protein range", "SHAP share"],
            rows,
        ).replace(">Paired n</th>", ">Paired <i>n</i></th>")
        + "</details>"
    )


def panel(root, stats, exports, architecture_note):
    from .report import download, figure_panel, html_table

    out = '<section id="cases"><h2>Worked example flagged by all three screens</h2>'
    out += (
        "<p>The case selection audit retains the earlier comparator cohorts because the "
        "search for the published pI and GRAVY pairs excludes their orthogroups.</p>"
    )
    for case in (c for c in stats["cases"] if c["role"] == "agreement"):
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
    out += figure_panel(
        root,
        FIGURE,
        CAPTION.format(architecture_note=html.escape(architecture_note))
        + worked_property_details(root, stats),
    )
    out = out.replace(">P / E / S rescaled z</th>", ">P / E / S rescaled <i>z</i></th>")
    out = out.replace(">Domain z</th>", ">Domain <i>z</i></th>")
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
    ).replace("large z-scores", "large <i>z</i>-scores")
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


def focal_attribution(root, stats):
    case = next(c for c in stats["cases"] if c["role"] == "agreement")
    focal = next(m for m in case["members"] if m["accession"] == case["selected"]["focal"])
    key = f"{case['og']}_{case['domain']}"
    _, records = read_lock(root)
    record = next(r for r in records if r["kind"] == "driver" and r["key"] == key)
    path = cache_path(root, record)
    verify(path, record)
    with path.open(newline="") as stream:
        rows = [
            r
            for r in csv.DictReader(stream, delimiter="\t")
            if r["protein_id"] == focal["protein_id"]
        ]
    if len(rows) != 1 or not math.isclose(float(rows[0]["iso_score"]), focal["raw"]["physchem"]):
        raise ValueError("Saved attribution does not match the exact focal domain score")
    attribution = {k: float(rows[0][f"{k}_attr"]) for k in PHYS_FEATURE_KEYS}
    positive_mass = sum(max(value, 0) for value in attribution.values())
    if not all(math.isfinite(value) for value in attribution.values()) or positive_mass <= 0:
        raise ValueError("The focal domain lacks a complete positive attribution profile")
    return {k: max(value, 0) / positive_mass for k, value in attribution.items()}, record


def render_cases(root, stats, exports, *, plot_inputs=None):
    if plot_inputs is not None:
        shares, driver_record = focal_attribution(root, stats)
        files, architecture_rows = make_case_figures(
            root / "figures", stats, *plot_inputs, attribution=shares
        )
        style = figure_provenance()
        manifest = dict(
            schema_version=1,
            source_lock_sha256=sha256(root / "manifests/case_sources.json"),
            config_sha256=sha256(root / "config/cases.json"),
            stats_sha256=sha256(root / "stats/cases.json"),
            inputs={"outlier_sources": sha256(root / "manifests/outlier_sources.json")},
            architecture_rows=architecture_rows,
            focal_attribution={
                "source": driver_record["key"],
                "source_sha256": driver_record["sha256"],
                "driver_cutoff": thresholds.DRIVER_ATTR_SHARE_THRESHOLD,
                "display_top_n": WORKED_PROFILE_LIMIT,
                "positive_shares": shares,
            },
            code={
                name: sha256(root / "src" / name)
                for name in (
                    "case_comparisons.py",
                    "case_evidence.py",
                    "case_figures.py",
                    "case_report.py",
                    "case_selection.py",
                    "case_sources.py",
                    "cases.py",
                    "coverage.py",
                    "coverage_sources.py",
                    "outlier_sources.py",
                    "outliers.py",
                    "plot_export.py",
                    "sources.py",
                    "style.py",
                )
            },
            shared_code={
                m.__name__: sha256(Path(inspect.getfile(m)))
                for m in (
                    artifacts,
                    layout,
                    cohort,
                    properties,
                    thresholds,
                    domain_properties,
                    structural_peripherality,
                    structure_properties,
                    explorer_module(),
                )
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
    path = root / "manifests/case_figures.json"
    if plot_inputs is None:
        manifest = json.loads(path.read_text())
    rows = manifest.get("architecture_rows")
    note = architecture_caption(rows) if rows is not None else ""
    return {"figure_manifest_sha256": sha256(path), "architecture_caption": note}, panel(
        root, stats, exports, note
    )
