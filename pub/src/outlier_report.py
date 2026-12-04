"""Offline outlier figures and local-only report assembly."""

from __future__ import annotations
import base64
import gzip
import html
import importlib.metadata
import inspect
import json
import re
from pathlib import Path

import pandas as pd
import yaml
from asp_core import artifacts, features, thresholds
from asp_core.artifacts import sha256
from aspergillus_bioutility.lib import patristic_peripherality, structural_peripherality, triage

from .analysis_provenance import analysis_fingerprints
from .coverage_figures import LABELS
from .coverage_sources import read_lock as coverage_lock
from .outlier_figures import FIGURES, make_outlier_figures
from .outlier_sources import offline_outliers
from .outliers import MODALITIES, summarize, summarize_drivers, validate_sources
from .plot_export import figure_provenance
from .sources import cache_path, verify, write_json


def analyze(root: Path, base: dict) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    config = json.loads((root / "config/outliers.json").read_text())
    saved = yaml.safe_load(base["pipeline_config"].read_text())
    cutoffs = saved["analysis"]["thresholds"]
    if any(cutoffs[k] != config["primary_threshold"] for k in ("peripherality_z", "iforest_mad_k")):
        raise ValueError("Publication threshold differs from saved pipeline configuration")
    _, inputs = offline_outliers(root)
    driver_counts = pd.Series(
        [k.split("_", 1)[0] for k in inputs if k.startswith("OG")]
    ).value_counts()
    expected_counts = pd.read_csv(base["domain_properties"]).set_index("orthogroup")[
        "n_domains_with_outliers_run"
    ]
    if (
        not driver_counts.index.isin(expected_counts.index).all()
        or not (
            driver_counts.reindex(expected_counts.index, fill_value=0).eq(expected_counts)
        ).all()
    ):
        raise ValueError("Domain driver inventory disagrees with saved model-run counts")
    cross = pd.read_csv(inputs["cross"], low_memory=False)
    if not cross.score_basis.eq("z_rescaled").all():
        raise ValueError("Unexpected saved triage score basis")
    stats, ledger = summarize(cross, config)
    _, records = coverage_lock(root)
    paths = {m: {} for m in MODALITIES}
    for record in records:
        if record["kind"] in paths:
            path = cache_path(root, record)
            verify(path, record)
            paths[record["kind"]][record["og"]] = path
    stats["validation"] = validate_sources(cross, paths, config["primary_threshold"])
    coverage = json.loads((root / "stats/coverage.json").read_text())
    for m in MODALITIES:
        if stats["modalities"][m]["scored"]["memberships"] != coverage["availability"][m]["scored"]:
            raise ValueError("Scored counts disagree with audited domain coverage")
    stats["annotated_memberships_without_triage_row"] = coverage["counts"][
        "parent_domain_memberships"
    ] - len(cross)
    if stats["annotated_memberships_without_triage_row"] < 0:
        raise ValueError("Triage exceeds annotated membership universe")
    summary = inputs["summary"].read_text()
    for m in MODALITIES:
        match = re.search(rf"{m}\s+outliers \(z >= 3.5\):\s+(\d+)", summary)
        if not match or int(match[1]) != stats["modalities"][m]["flagged"]["memberships"]:
            raise ValueError("Saved summary outlier count does not reconcile")
    for pattern, n in [
        (r"At least two modalities flagged:\s+(\d+)", stats["multi_flag"]["collapsed_memberships"]),
        (r"All three modalities flagged:\s+(\d+)", stats["complete_case_flags"]["111"]),
    ]:
        match = re.search(pattern, summary)
        if not match or int(match[1]) != n:
            raise ValueError("Saved summary agreement count does not reconcile")
    stats["drivers"] = summarize_drivers(inputs, cross, config["primary_threshold"])
    stats["definitions"] = {
        "primary_screen": (
            "finite saved rescaled modified z >=3.5; " "physicochemical rescaled equals original"
        ),
        "effect": (
            "raw statistic minus within-group median; sign reversed for mean TM; "
            "original-score source copy"
        ),
        "low_dispersion": (
            "saved group MAD on rescaled input basis <1% of modality-wide "
            "median group MAD; not an exclusion"
        ),
        "properties": (
            "domain model-input z=(value-mean)/population SD after median imputation; "
            "no full-protein comparison here"
        ),
        "attribution": (
            "feature share of positive IsolationForest path-length attribution, "
            "not a share of anomaly score or causation"
        ),
        "inference": (
            "descriptive screens, not significance tests; "
            "related members and features are not independent"
        ),
    }
    return stats, ledger, cross


def build_outliers(root: Path, base: dict) -> tuple[dict, str]:
    stats, ledger, cross = analyze(root, base)
    write_json(root / "stats/outliers.json", stats)
    export = root / "exports/outlier-memberships.csv.gz"
    export.parent.mkdir(parents=True, exist_ok=True)
    export.write_bytes(
        gzip.compress(ledger.to_csv(index=False, lineterminator="\n").encode(), mtime=0)
    )
    return render_outliers(root, stats, cross=cross)


def render_outliers(root, stats, *, cross=None):
    export = root / "exports/outlier-memberships.csv.gz"
    if cross is not None:
        files = make_outlier_figures(root / "figures", stats, cross)
        style = figure_provenance()
        manifest = {
            "schema_version": 1,
            "source_lock_sha256": sha256(root / "manifests/outlier_sources.json"),
            "coverage_source_lock_sha256": sha256(root / "manifests/coverage_sources.json"),
            "stats_sha256": sha256(root / "stats/outliers.json"),
            "analysis_functions": analysis_fingerprints("outliers"),
            "ledger_sha256": sha256(export),
            "code": {
                name: sha256(root / "src" / name)
                for name in (
                    "outliers.py",
                    "outlier_sources.py",
                    "outlier_figures.py",
                    "outlier_report.py",
                    "noveltree_figures.py",
                    "coverage_figures.py",
                    "style.py",
                    "plot_export.py",
                    "sources.py",
                )
            },
            "shared_code": {
                m.__name__: sha256(Path(inspect.getfile(m)))
                for m in (
                    artifacts,
                    features,
                    thresholds,
                    triage,
                    patristic_peripherality,
                    structural_peripherality,
                )
            },
            "environment": {**style["environment"], "pandas": importlib.metadata.version("pandas")},
            "shared_style_sha256": style["shared_style_sha256"],
            "style_assets": style["style_assets"],
            "font_sha256": style["font_sha256"],
            "figure_files": {
                p.name: {"sha256": sha256(p), "bytes": p.stat().st_size} for p in files
            },
            "units": stats["definitions"],
        }
        write_json(root / "manifests/outlier_figures.json", manifest)
    from .report import download, html_table

    panel = '<section id="outliers"><h2>Outlier landscape</h2>'
    panel += (
        "<p>These are descriptive screens for unusual domains, not significance tests "
        "or validated biochemical differences. A flag means a finite modified z ≥3.5. "
        "Evolutionary and structural scores use the saved rescaled basis; physicochemical "
        "scores are unchanged by this choice. Each screen has its own eligible population.</p>"
    )
    panel += html_table(
        [
            "Screen",
            "Flagged / scored domain memberships",
            "Flagged / scored OGs",
            "Flagged / scored domain groups",
            "Parents with flag / score",
        ],
        [
            [
                LABELS[m],
                *[
                    f"{stats['modalities'][m]['flagged'][unit]:,} / "
                    f"{stats['modalities'][m]['scored'][unit]:,}"
                    for unit in ("memberships", "families", "domain_groups", "parent_memberships")
                ],
            ]
            for m in MODALITIES
        ],
    )
    panel += (
        f'<p><strong>{stats["any_flagged"]["memberships"]:,} memberships '
        'have at least one flag</strong>, '
        f'across {stats["any_flagged"]["families"]:,} OGs and '
        f'{stats["any_flagged"]["parent_memberships"]:,} parent-protein memberships. '
        'A parent is counted within its OG, and may contribute several domains. '
        f'All three screens score {stats["jointly_scored"]["memberships"]:,} memberships; '
        f'{stats["partially_scored"]["memberships"]:,} have only one or two scores. '
        f'Another {stats["annotated_memberships_without_triage_row"]:,} annotated memberships '
        'are absent from triage; the coverage section retains their upstream states. '
        'Missing scores never count as negative tests.</p>'
        '<p>Two or more screens flag '
        f'{stats["multi_flag"]["collapsed_memberships"]:,} memberships. '
        f'Of these, {stats["multi_flag"]["same_copy"]:,} name the same domain copy in all '
        f'flagging screens; {stats["multi_flag"]["different_copies"]:,} combine different copies. '
        'The exclusive overlap plot uses only jointly scored memberships.</p>'
    )
    captions = [
        "Score availability and flag-rate dependence on group size. A, every membership in the "
        "triage table by which screens produced a finite score (P/E/S order); missing scores "
        "are not negative results. B, flagged / scored memberships pooled within bins of scored "
        "group size; bins differ by screen and exact denominators are listed below.",
        "Scores and raw effects. Curves are empirical CDFs sampled at up to 2,001 ranks including "
        "both endpoints. Symlog score axes retain extreme tails. Raw effects compare each member "
        "with its scoring-group median: higher IsolationForest anomaly score, greater mean "
        "tree distance, or lower mean TM-score. The three units are not interchangeable. Effects "
        "are shown only where original and rescaled winners name the same copy.",
        "Robustness of screening designations. The scale comparison uses members scored on both "
        "bases. Threshold sensitivity uses rescaled scores, with cutoffs 3.0, 3.5 and 4.0. "
        "Low dispersion means the group MAD on the transformed input scale is below 1% of the "
        "modality-wide median group MAD. These flags are retained; "
        "statistics also give sensitivity "
        "counts with those groups excluded. Small changes in tight groups "
        "can have very large z.",
        "IsolationForest attribution for physicochemically scored domains. Bars give the share "
        "of domains in which a feature carries at least 15% of the positive path-length "
        "attribution, among complete finite attribution vectors. Attribution explains the "
        "detector, not biochemical causation.",
        "A, flagged / scored member-domains for each screen (modified z ≥3.5; rescaled basis for "
        "evolutionary and structural scores). B, exclusive flag combinations among the "
        "member-domains scored by all three screens; P, physicochemical; E, evolutionary "
        "distance; S, structural. C, among physicochemically flagged domains, the percentage "
        "with each standardized model-input feature at z ≤ −2 (left) or z ≥ 2 (right) relative "
        "to the domain group, after median imputation; denominators exclude unavailable or "
        "constant features. Brackets group related properties. Each bar represents "
        "a single feature. Motif density, cysteine content and the instability index are "
        "computational proxies.",
    ]
    for name, caption in zip(FIGURES, captions, strict=True):
        svg = root / "figures" / f"{name}.svg"
        encoded = base64.b64encode(svg.read_bytes()).decode()
        panel += (
            f'<figure style="margin:24px 0"><img style="width:100%;height:auto" alt="{name}" '
            f'src="data:image/svg+xml;base64,{encoded}">'
            f"<figcaption>{html.escape(caption)}</figcaption></figure><p>"
        )
        for suffix, mime in [
            ("svg", "image/svg+xml"),
            ("pdf", "application/pdf"),
            ("png", "image/png"),
        ]:
            p = root / "figures" / f"{name}.{suffix}"
            panel += download(p.name, p.read_bytes(), mime, suffix.upper()) + " · "
        panel += "</p>"
    panel += "<details><summary>Overlap and eligible group-size denominators</summary>"
    panel += html_table(
        ["P/E/S flags", "Jointly scored", "Partially scored (missing ≠ negative)"],
        [
            [p, f"{n:,}", f'{stats["partial_case_flags"][p]:,}']
            for p, n in stats["complete_case_flags"].items()
        ],
    )
    panel += html_table(
        ["Screen", "Scored members/group", "Groups", "Flagged / scored memberships"],
        [
            [LABELS[m], b["label"], f'{b["groups"]:,}', f'{b["flagged"]:,} / {b["scored"]:,}']
            for m in MODALITIES
            for b in stats["modalities"][m]["group_size_bins"]
        ],
    )
    panel += "</details><p>Alignment difficulty and tree-topology discordance are contextual "
    panel += "outputs, not additional member-level modalities. The top-500 RF export is not a "
    panel += (
        "cohort-wide discordance count. Domain/full-protein comparisons "
        "and worked examples follow separately.</p>"
    )
    panel += "<p>" + download(
        export.name, export.read_bytes(), "application/gzip", "Membership flag ledger (CSV.gz)"
    )
    for name, directory, label in [
        ("outliers.json", "stats", "Full statistics"),
        ("outlier_figures.json", "manifests", "Figure provenance"),
        ("outlier_sources.json", "manifests", "Source snapshot"),
    ]:
        p = root / directory / name
        panel += " · " + download(name, p.read_bytes(), "application/json", label)
    panel += "</p></section>"
    return {"figure_manifest_sha256": sha256(root / "manifests/outlier_figures.json")}, panel
