"""Render publication panels and figures from verified saved analysis."""

from __future__ import annotations
import json
from pathlib import Path

from asp_core.artifacts import sha256

from . import report
from .analysis_provenance import analysis_fingerprints, shared_analysis_path
from .sources import cache_path, species_tree_evidence, supplement_lock, validate_lock, verify

# Configuration stem, figure manifest stem, statistics stem, build record key.
STAGES = (
    ("noveltree", "noveltree", "noveltree", "noveltree_overview"),
    ("coverage", "coverage", "coverage", "domain_coverage"),
    ("outliers", "outlier", "outliers", "outlier_landscape"),
    ("cases", "case", "cases", "worked_examples"),
    ("downstream", "downstream", "downstream", "downstream_comparisons"),
    ("cohort", "cohort", "cohort", "cohort_comparisons"),
    ("pairs", "pair", "pairs", "checked_pairs"),
    ("contextsummary", "contextsummary", "contextsummary", "context_summary"),
    ("fullcontext", "fullcontext", "fullcontext", "fullcontext"),
    ("repeated_taxa", "repeatedtaxa", "repeatedtaxa", "repeated_taxa"),
)

# These contain presentation code. The analysis-only modules remain pinned.
PRESENTATION_FILES = {
    "__init__.py",
    "__main__.py",
    "assembly.py",
    "figure_bundle.py",
    "overview_figure.py",
    "plot_export.py",
    "report.py",
    "saved_render.py",
    "style.py",
}


def read_json(path):
    return json.loads(path.read_bytes())


def require_digest(root, name, digest):
    relative = Path(name)
    if relative.is_absolute() or ".." in relative.parts:
        raise ValueError(f"Invalid publication artifact path: {name}")
    path = root / relative
    if not path.is_file() or sha256(path) != digest:
        raise ValueError(f"Saved publication input changed or is missing: {name}. Run build first.")
    return path


def stage_data(root, stage, manifest_name, statistics, *, redraw=False):
    manifest = read_json(root / f"manifests/{manifest_name}_figures.json")
    stats = read_json(require_digest(root, f"stats/{statistics}.json", manifest["stats_sha256"]))
    exports = list(manifest.get("exports", {}))
    for name, digest in manifest.get("exports", {}).items():
        require_digest(root, f"exports/{name}", digest)

    for name, digest in manifest["code"].items():
        if name not in PRESENTATION_FILES and not name.endswith(("_report.py", "_figures.py")):
            require_digest(root, f"src/{name}", digest)
    for name, digest in manifest.get("shared_code", {}).items():
        require_digest(root.parent, shared_analysis_path(name), digest)
    fingerprints = analysis_fingerprints(stage)
    if fingerprints:
        if "analysis_functions" not in manifest:
            name = f"{manifest_name}_report.py"
            require_digest(root, f"src/{name}", manifest["code"][name])
        elif manifest["analysis_functions"] != fingerprints:
            raise ValueError(
                f"Saved publication analysis code changed for {stage}. Run build first."
            )

    if not redraw:
        for name, metadata in manifest.get("figure_files", {}).items():
            require_digest(root, f"figures/{name}", metadata["sha256"])

    if "config_sha256" in manifest:
        require_digest(root, f"config/{stage}.json", manifest["config_sha256"])
    if "source_lock_sha256" in manifest:
        relative = f"manifests/{manifest_name}_sources.json"
        source_lock = read_json(require_digest(root, relative, manifest["source_lock_sha256"]))
        if "config_sha256" in source_lock:
            require_digest(root, f"config/{stage}.json", source_lock["config_sha256"])

    for key, filename in {
        "base_source_lock_sha256": "manifests/sources.json",
        "coverage_source_lock_sha256": "manifests/coverage_sources.json",
        "noveltree_source_lock_sha256": "manifests/noveltree_sources.json",
        "species_tree_evidence_lock_sha256": "manifests/species_tree_evidence_sources.json",
        "species_tree_evidence_config_sha256": "config/species_tree_evidence.json",
        "species_annotations_sha256": "config/species_annotations.json",
        "baseline_sha256": "stats/cohortbaseline.json",
        "context_stats_sha256": "stats/context.json",
        "context_config_sha256": "config/context.json",
    }.items():
        if key in manifest:
            require_digest(root, filename, manifest[key])
    for name, digest in manifest.get("overview_inputs", {}).items():
        require_digest(root, name, digest)
    aliases = {
        "candidate_export": "exports/cohort-examples.csv.gz",
        "context_source_lock": "manifests/context_sources.json",
        "context_stats": "stats/context.json",
        "cohort_config": "config/cohort.json",
        "og_ledger": "exports/og-ledger.csv.gz",
        "pairs_stats": "stats/pairs.json",
        "source_lock": "manifests/pair_sources.json",
    }
    for key, digest in manifest.get("inputs", {}).items():
        if key in aliases:
            name = aliases[key]
        elif "/" in key:
            name = key
        else:
            name = f"manifests/{key.removesuffix('.json')}.json"
        require_digest(root, name, digest)

    for stage_name, filename in {
        "coverage": "coverage-og-ledger.csv.gz",
        "outliers": "outlier-memberships.csv.gz",
    }.items():
        if stage == stage_name:
            require_digest(root, f"exports/{filename}", manifest["ledger_sha256"])
    return stats, exports


def overview(root, stats, redraw):
    from .noveltree import species_tree
    from .noveltree_report import quartet_support, render_overview, reroot_for_display

    annotations = read_json(root / "config/species_annotations.json")
    lock = supplement_lock(root)
    plot_inputs = None
    if redraw:
        calibration, paths = species_tree_evidence(root)
        record = lock["sources"]["species_tree"]
        path = cache_path(root, record)
        verify(path, record)
        tree = species_tree(path, [r["species"] for r in stats["per_species"]])
        config = {"tree_unit_note": calibration["tree_unit_note"]}
        data = {
            "tree": tree,
            "per_species": stats["per_species"],
            "display_tree": reroot_for_display(tree, annotations, calibration, stats["species"]),
            "quartet_support": quartet_support(tree, paths["quartet_support"], stats["species"]),
            "weak_support_threshold": calibration["weak_support_threshold"],
        }
        plot_inputs = config, data
    return render_overview(root, stats, annotations, lock, plot_inputs=plot_inputs)


def outlier_plot_table(root):
    import pandas as pd

    from .outlier_sources import read_lock
    from .outliers import MODALITIES

    _, records = read_lock(root)
    record = next(r for r in records if r["key"] == "cross")
    path = cache_path(root, record)
    verify(path, record)
    columns = [
        f"{m}_{field}"
        for m in MODALITIES
        for field in ("z_rescaled", "source_domain", "rescaled_source_domain", "effect")
    ]
    return pd.read_csv(path, usecols=columns, low_memory=False)


def case_plot_inputs(root):
    from .case_evidence import validate_evidence

    datasets = read_json(root / "exports/case-all-cohort.json")["datasets"]
    records = read_json(root / "manifests/case_sources.json")["objects"]
    evidence = {}
    for dataset in datasets:
        og, domain = dataset["og"], dataset["domain"]
        paths = {}
        for name in ("alignment", "tree", "distances", "tm_pairs"):
            record = records[f"{name}:{og}:{domain}"]
            path = cache_path(root, record)
            verify(path, record)
            paths[name] = path
        evidence[og], _ = validate_evidence(paths, dataset["records"], og, domain)
    return datasets, evidence


def stage_panel(root, stage, stats, exports, audit, redraw):
    # Import only the renderers needed by the configured report.
    if stage == "noveltree":
        return overview(root, stats, redraw)
    if stage == "coverage":
        from .coverage_report import render_coverage

        inputs = None
        if redraw:
            import pandas as pd

            ledger = pd.read_csv(root / "exports/coverage-og-ledger.csv.gz").to_dict("records")
            inputs = ledger, read_json(root / "manifests/coverage_sources.json")
        return render_coverage(root, stats, audit, plot_inputs=inputs)
    if stage == "outliers":
        from .outlier_report import render_outliers

        return render_outliers(root, stats, cross=outlier_plot_table(root) if redraw else None)
    if stage == "cases":
        from .case_report import render_cases

        return render_cases(
            root, stats, exports, plot_inputs=case_plot_inputs(root) if redraw else None
        )
    if stage == "downstream":
        from .downstream_report import render_downstream

        pairs = None
        if redraw:
            import pandas as pd

            pairs = pd.read_csv(
                root / "exports/case-pair-patterns.csv.gz", float_precision="round_trip"
            )
        return render_downstream(root, stats, exports, pairs=pairs)
    if stage == "cohort":
        from .cohort_report import render_cohort

        return render_cohort(root, stats, exports, redraw=redraw)
    if stage == "pairs":
        from .pair_report import render_pairs

        examples = read_json(root / "exports/pair-checked-examples.json")["examples"]
        context = read_json(root / "stats/context.json")
        example = read_json(root / "exports/context-checked-example.json")
        return render_pairs(root, stats, examples, context, example, exports, redraw=redraw)
    if stage == "contextsummary":
        from .context_summary_report import render_context_summary

        return render_context_summary(root, stats, exports, redraw=redraw)
    if stage == "repeated_taxa":
        from .repeated_taxa_report import render_repeated_taxa

        return render_repeated_taxa(root, stats, redraw=redraw)

    from .fullcontext_report import load_members, render_fullcontext

    return render_fullcontext(
        root,
        stats,
        exports,
        members=load_members(root) if redraw else None,
    )


def render(root: Path, figure_stages=()):
    """Assemble the private HTML, optionally redrawing selected figure stages."""
    config, lock = validate_lock(root)
    receipt_path = root / "private/build.json"
    if not receipt_path.is_file():
        raise ValueError(
            "No local publication build record. Run build once to prepare saved analysis."
        )
    receipt = read_json(receipt_path)
    require_digest(root, "manifests/sources.json", receipt["source_lock_sha256"])
    audit = read_json(require_digest(root, "stats/audit.json", receipt["stats_sha256"]))
    ledger = require_digest(root, "exports/og-ledger.csv.gz", receipt["ledger_sha256"]).read_bytes()
    css = report.arcadia_css()
    configured = {stage for stage, *_ in STAGES if (root / f"config/{stage}.json").exists()}
    requested = set(figure_stages)
    if requested == {"all"}:
        requested = configured
    if not requested <= configured:
        raise ValueError(f"Unavailable figure stages: {', '.join(sorted(requested - configured))}")

    # Validate all inputs before writing any figures or HTML.
    saved = {
        stage: stage_data(root, stage, manifest, stats, redraw=stage in requested)
        for stage, manifest, stats, _ in STAGES
        if stage in configured
    }
    panels = {
        key: stage_panel(root, stage, *saved[stage], audit, redraw=stage in requested)
        if stage in configured
        else (None, "")
        for stage, _, _, key in STAGES
    }
    return report.assemble(root, config, lock, audit, ledger, panels, css)
