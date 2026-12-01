"""Audited downstream summaries embedded only in the local report."""

from __future__ import annotations
import base64
import importlib.metadata
import inspect
import json
from pathlib import Path

from asp_core.artifacts import sha256

from .downstream import analyze
from .downstream_figures import FIGURES, make_figures
from .outlier_figures import LABELS
from .sources import write_json


def build_downstream(root):
    stats, pairs, exports = analyze(root)
    return render_downstream(root, stats, exports, pairs=pairs)


def render_downstream(root, stats, exports, *, pairs=None):
    from .report import download, html_table

    if pairs is not None:
        files = make_figures(root, stats, pairs)
        style = json.loads((root / "manifests/noveltree_figures.json").read_text())
        from asp_core import cohort
        from aspergillus_bioutility.lib import tm_scores

        manifest = dict(
            schema_version=1,
            inputs=stats["inputs"],
            stats_sha256=sha256(root / "stats/downstream.json"),
            code={
                name: sha256(root / "src" / name)
                for name in (
                    "downstream.py",
                    "downstream_figures.py",
                    "downstream_report.py",
                    "noveltree_figures.py",
                    "style.py",
                    "plot_export.py",
                    "sources.py",
                    "case_sources.py",
                    "outliers.py",
                    "outlier_figures.py",
                    "observation_summary.py",
                )
            },
            shared_code={
                name: sha256(Path(inspect.getfile(module)))
                for name, module in (("tm_scores", tm_scores), ("cohort", cohort))
            },
            environment={
                **style["environment"],
                **{name: importlib.metadata.version(name) for name in ("pandas", "scipy")},
            },
            font_sha256=style["font_sha256"],
            shared_style_sha256=style["shared_style_sha256"],
            style_assets=style["style_assets"],
            figure_files={p.name: dict(sha256=sha256(p), bytes=p.stat().st_size) for p in files},
            exports={n: sha256(root / "exports" / n) for n in exports},
        )
        write_json(root / "manifests/downstream_figures.json", manifest)
    panel = '<section id="downstream"><h2>Family contents and cross-level comparisons</h2>'
    panel += "<p>The family summary accounts for every inferred OG. Pair comparisons use only "
    panel += "the four previously selected examples; they are an exploratory extension, not a "
    panel += (
        "cohort-wide test of function or convergence. No functional labels enter "
        "these comparisons.</p>"
    )
    cfg = stats["rules"]
    readout = stats["observation_summary"]
    panel += "<details><summary>Counting units and raw effects behind the interpretation</summary>"
    panel += html_table(
        ["Screen", "Flagged / scored member-domains", "Flagged (%)"],
        [
            [
                LABELS[s],
                f"{r['flagged']:,} / {r['scored']:,}",
                "NA" if r["flagged_percent"] is None else f"{r['flagged_percent']:.2f}",
            ]
            for s, r in readout["screening"]["screens"].items()
        ],
    )
    panel += html_table(
        [
            "Pair rule",
            "Passing pairs / sequence-structure eligible pairs",
            "Distinct member-domains",
            "Families",
            "Median absolute GRAVY / pI difference",
        ],
        [
            [
                "Similar sequences, larger property differences"
                if k == "divergent_properties"
                else "Divergent sequences, smaller property differences",
                f"{r['pairs']:,} / {r['eligible_sequence_structure_pairs']:,}",
                r["member_domains"],
                r["families"],
                " / ".join(
                    "NA" if (v := r["absolute_differences"][p]["median"]) is None else f"{v:.3f}"
                    for p in ("gravy_kyte_doolittle", "isoelectric_point")
                ),
            ]
            for k, r in readout["pair_patterns"].items()
        ],
    )
    panel += "<p>Pair-rule counts refer only to the four selected cohorts. The denominator "
    panel += "passes the sequence and structure criteria before the property rule is applied. "
    panel += "Raw-effect medians weight pairs, including repeated proteins; they are not "
    panel += "independent measurements. A zero eligible denominator means unavailable, not "
    panel += "a measured zero rate.</p></details>"
    captions = [
        "All original families are partitioned into exclusive states at left. The UpSet "
        "matrix gives exact combinations of domain-group contents, counting each OG once. "
        "Each flag set requires a member-domain flagged in that screen. The final set "
        "requires a domain group with at least one jointly scored member and no recorded "
        "flag in any member. Sets can describe different domains or proteins. Missing "
        "scores are not negative tests. The zero combination is accounted for below.",
        "Each point is a pair of quality-checked domains. Identity is matches in the saved "
        "domain MSA divided by the shorter ungapped length; TM averages both chain "
        "normalizations. Color is mean absolute midrank difference across six properties; "
        "darker points are more different. "
        f"Red squares: identity ≥{cfg['similar_sequence_min']} and TM ≥"
        f"{cfg['similar_structure_min']}, with positive property distance at or above "
        f"quantile {cfg['property_far_quantile']}. Blue diamonds: identity ≤"
        f"{cfg['divergent_sequence_max']} and TM ≥{cfg['similar_structure_min']}, "
        f"with distance at or below quantile {cfg['property_close_quantile']}. "
        "These exploratory rules are not significance tests; pairs share proteins and "
        "are not independent observations. Raw differences and pair IDs are downloadable.",
    ]
    for name, caption in zip(FIGURES, captions, strict=True):
        encoded = base64.b64encode((root / "figures" / f"{name}.svg").read_bytes()).decode()
        panel += (
            f'<figure style="margin:24px 0"><img alt="{name}" style="width:100%;height:auto" '
            f'src="data:image/svg+xml;base64,{encoded}"><figcaption>{caption}'
            "</figcaption></figure><p>"
        )
        for suffix, mime in [
            ("svg", "image/svg+xml"),
            ("pdf", "application/pdf"),
            ("png", "image/png"),
        ]:
            p = root / "figures" / f"{name}.{suffix}"
            panel += download(p.name, p.read_bytes(), mime, suffix.upper()) + " · "
        panel += "</p>"
    panel += html_table(
        [
            "Cohort",
            "Quality-checked members",
            "Pairs",
            "Similar sequence/structure; different properties",
            "Divergent sequences; similar structure and smaller property differences",
        ],
        [
            [
                c["og"] + " / " + c["domain"],
                c["eligible_members"],
                c["eligible_pairs"],
                c["divergent_properties"],
                c["retained_properties"],
            ]
            for c in stats["cases"]
        ],
    )
    panel += "<details><summary>Highest-ranked example pairs and raw property differences</summary>"
    for case in stats["cases"]:
        for kind, examples in case["examples"].items():
            label = (
                "Similar sequences, larger property differences"
                if kind == "divergent_properties"
                else "Divergent sequences, smaller property differences"
            )
            panel += f'<h3>{case["og"]} · {label}</h3>'
            panel += html_table(
                [
                    "Pair",
                    "Identity",
                    "TM",
                    "Property rank distance",
                    "Absolute GRAVY difference",
                    "Absolute pI difference",
                ],
                [
                    [
                        e["acc_a"] + " / " + e["acc_b"],
                        f"{e['shorter_identity']:.3f}",
                        f"{e['tm_avg']:.3f}",
                        f"{e['property_rank_distance']:.3f}",
                        f"{e['gravy_kyte_doolittle_abs_difference']:.3f}",
                        f"{e['isoelectric_point_abs_difference']:.3f}",
                    ]
                    for e in examples
                ],
            )
    panel += "<h3>TM-threshold sensitivity (other criteria fixed)</h3>"
    panel += html_table(
        [
            "OG",
            "Minimum TM",
            "Similar sequences, larger property differences",
            "Divergent sequences, smaller property differences",
        ],
        [
            [c["og"], row["tm_min"], row["divergent_properties"], row["retained_properties"]]
            for c in stats["cases"]
            for row in c["sensitivity"]
        ],
    )
    panel += (
        "</details><p>Property distance uses sequence GRAVY, pI, confidence-restricted surface "
    )
    panel += "GRAVY and charged fraction, cysteine fraction and N-glycosylation sequon density. "
    panel += "It is a descriptive rank distance, not a learned functional metric. Constant "
    panel += "properties contribute zero; missing values exclude a pair rather than being imputed. "
    panel += (
        "All members pass the previously declared case quality rules, including "
        "full-model confidence.</p><p>"
    )
    for name in exports:
        p = root / "exports" / name
        panel += download(name, p.read_bytes(), "application/gzip", name) + " · "
    for name, directory in [("downstream.json", "stats"), ("downstream_figures.json", "manifests")]:
        p = root / directory / name
        panel += download(name, p.read_bytes(), "application/json", name) + " · "
    return {
        "figure_manifest_sha256": sha256(root / "manifests/downstream_figures.json")
    }, panel + "</p></section>"
