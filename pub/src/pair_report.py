"""Preserve the checked-pair evidence used in the domain/full-protein figure."""

from __future__ import annotations
import importlib.metadata
import inspect
import platform

from asp_core.artifacts import sha256

from .case_sources import explorer_module
from .pairs import analyze_pairs
from .sources import write_json


def build_pairs(root):
    from .context import analyze_context

    stats, examples, exports = analyze_pairs(root)
    context_stats, context_example, context_exports = analyze_context(root, examples)
    exports += context_exports
    write_pair_evidence(root, stats, context_stats, exports)
    return render_pairs(root, examples, context_example, exports)


def write_pair_evidence(root, stats, context_stats, exports):
    from aspergillus_bioutility.lib import domain_properties, structure_properties, tm_scores

    environment = {"python": platform.python_version()}
    environment.update(
        {
            name: importlib.metadata.version(name)
            for name in ("numpy", "pandas", "scipy", "biopython")
        }
    )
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
            name: sha256(root / "src" / name)
            for name in (
                "pairs.py",
                "context.py",
                "pair_selection.py",
                "pair_sources.py",
                "case_sources.py",
                "cohort.py",
                "cohort_sources.py",
                "coverage.py",
                "coverage_sources.py",
                "sources.py",
                "outliers.py",
            )
        },
        shared_code={
            module.__name__: sha256(inspect.getfile(module))
            for module in (explorer_module(), domain_properties, structure_properties, tm_scores)
        },
        environment=environment,
        exports={name: sha256(root / "exports" / name) for name in exports},
    )
    write_json(root / "manifests/pair_evidence.json", manifest)


def render_pairs(root, examples, context_example, exports):
    from .report import download, html_table

    pi_example = next(example for example in examples if example["role"] == "pi_contrast")
    shown = (
        ("pI contrast", pi_example, "isoelectric_point", 2),
        ("GRAVY contrast", context_example, "gravy_kyte_doolittle", 3),
    )
    panel = (
        '<section id="checked-pairs"><h2>Pair selection for the domain and full-protein figure</h2>'
    )
    panel += (
        "<p>The two pairs were selected from ranked candidates after sequence, model confidence, "
        "length and alignment checks. The source snapshots and selection records include "
        "the candidate cohorts and the reasons each attempted pair passed or failed.</p>"
    )
    panel += html_table(
        [
            "Example",
            "OG / domain",
            "Protein accessions",
            "Sequence identity",
            "TM-score",
            "Absolute domain difference",
            "Absolute full-protein difference",
        ],
        [
            [
                label,
                f"{example['og']} / {example['domain']}",
                " / ".join(record["accession"] for record in example["records"]),
                f"{example['evidence']['shorter_identity']:.1%}",
                f"{example['evidence']['tm_avg']:.3f}",
                f"{example['absolute_differences']['domain'][property_key]:.{precision}f}",
                f"{example['absolute_differences']['full'][property_key]:.{precision}f}",
            ]
            for label, example, property_key, precision in shown
        ],
    )
    panel += "<p>"
    for name in exports:
        mime = (
            "application/gzip"
            if name.endswith(".gz")
            else "application/json"
            if name.endswith(".json")
            else "text/plain"
        )
        panel += download(name, (root / "exports" / name).read_bytes(), mime, name) + " · "
    for name, directory in (
        ("pairs.json", "stats"),
        ("context.json", "stats"),
        ("pair_evidence.json", "manifests"),
        ("pair_sources.json", "manifests"),
        ("context_sources.json", "manifests"),
    ):
        panel += (
            download(name, (root / directory / name).read_bytes(), "application/json", name) + " · "
        )
    return {
        "evidence_manifest_sha256": sha256(root / "manifests/pair_evidence.json")
    }, panel + "</p></section>"
