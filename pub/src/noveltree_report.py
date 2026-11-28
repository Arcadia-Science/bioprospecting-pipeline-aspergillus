"""Embed standalone figure exports into the ignored local report."""

from __future__ import annotations
import base64
import csv
import hashlib
import html
import importlib.metadata
import inspect
import io
import json
import platform
from pathlib import Path

from asp_core.artifacts import sha256

from .noveltree import analyze
from .noveltree_figures import FIGURE_IDS, make_figures
from .selection import audit_selection
from .sources import offline_noveltree, write_json


def build_overview(root: Path, base: dict[str, Path]) -> tuple[dict, str]:
    config, lock, paths = offline_noveltree(root)
    stats, data = analyze(base, paths)
    selection = stats["family_selection"] = audit_selection(base, paths, config)
    rendered = make_figures(root / "figures", config, stats, data)
    source_names = list(paths)
    write_json(root / "stats/noveltree.json", stats)
    environment = {
        name: importlib.metadata.version(name)
        for name in ("matplotlib", "numpy", "biopython", "arcadia-pycolor")
    }
    environment["python"] = platform.python_version()
    from aspergillus_bioutility.lib.figures import style as shared_style
    from matplotlib import font_manager

    manifest = {
        "schema_version": 1,
        "unit": "OG for family figures; species for tree/protein-ID tracks",
        "base_source_lock_sha256": lock["base_source_lock_sha256"],
        "noveltree_source_lock_sha256": sha256(root / "manifests/noveltree_sources.json"),
        "stats_sha256": sha256(root / "stats/noveltree.json"),
        "code": {
            name: sha256(root / "src" / name)
            for name in (
                "noveltree.py",
                "noveltree_figures.py",
                "noveltree_report.py",
                "style.py",
                "sources.py",
                "audit.py",
                "selection.py",
            )
        },
        "environment": environment,
        "shared_style_sha256": sha256(Path(inspect.getfile(shared_style))),
        "font_sha256": {
            f"{family} ({slant})": sha256(
                Path(
                    font_manager.findfont(
                        font_manager.FontProperties(family=family, style=slant),
                        fallback_to_default=False,
                    )
                )
            )
            for family in ("Atkinson Hyperlegible Next", "Atkinson Hyperlegible Mono")
            for slant in ("normal", "italic")
        },
        "figure_files": {
            p.name: {"sha256": sha256(p), "bytes": p.stat().st_size} for p in rendered["files"]
        },
        "hexbin_observations": rendered["hexbin_observations"],
        "tree_tip_order": rendered["tree_tip_order"],
        "source_ids": {"base": ["families", "samples", "submitted"], "noveltree": source_names},
        "time_unit_note": config["tree_unit_note"],
        "statistics": {
            FIGURE_IDS[0]: "cohorts.*.families and original per-OG matrix counts",
            FIGURE_IDS[1]: "cohorts.*.occupancy_counts and copy_categories",
            FIGURE_IDS[2]: "per_species and species_tree source branch lengths",
        },
    }
    write_json(root / "manifests/noveltree_figures.json", manifest)
    # Raw figure provenance never includes the manuscript template or report itself.
    from .report import download, html_table

    panel = '<section id="noveltree"><h2>NovelTree overview</h2>'
    panel += (
        f'<p>The OrthoFinder membership tables contain <strong>{stats["input_protein_ids"]:,} '
        f'distinct protein IDs across {stats["species"]} species</strong>. '
        f'{stats["assigned_protein_ids"]:,} IDs belong to '
        f'{stats["cohorts"]["all_families"]["families"]:,} inferred families; '
        f'{stats["unassigned_protein_ids"]:,} remain unassigned. These are retained input IDs, '
        'not counts of distinct amino-acid sequences or experimentally observed proteins. '
        'Every membership cell matches the gene-count matrix, family-level counts match the '
        'saved NovelTree summaries, and the species-tree tips match the validated samplesheet.</p>'
    )
    panel += (
        f'<p><strong>All {stats["cohorts"]["all_families"]["families"]:,} families were inferred '
        'by OrthoFinder.</strong> The bioprospecting subset contains '
        f'{stats["cohorts"]["submitted"]["families"]:,} of those same families, submitted for '
        'downstream analysis; it is not a second family-inference result. The cohort audit '
        'below reconciles the saved core lists and alignment-size exclusions.</p>'
    )
    thresholds = selection["thresholds"]
    panel += (
        '<h3>Why were some families not analysed?</h3><p>The recovered NovelTree task command '
        f'required at least <strong>{thresholds["minimum_sequences"]} proteins across '
        f'{thresholds["minimum_species"]} species</strong> before alignment and tree analysis. '
        f'{selection["excluded_fewer_than_minimum_sequences"]:,} families had too few proteins; '
        f'another {selection["excluded_enough_sequences_but_too_few_species"]:,} had enough '
        'proteins but too few species. This reproduces every ID in the saved '
        f'{selection["reconstructed_eligible_families"]:,}-family core-list union. '
        'Bioprospecting selected its inputs from those available alignments, then applied its '
        '700-member alignment limit (see cohort audit). These exclusions precede domain '
        'eligibility checks and do not indicate failed outlier analyses.</p>'
        '<p>Within the eligible set, families represented in at least '
        f'{selection["species_tree_minimum_species"]} species with mean copy number no greater '
        f'than {thresholds["species_tree_maximum_mean_copies_in_present_species"]:g} '
        'among represented species were routed to species-tree inference; the remaining '
        'eligible families went to gene-tree inference. Both groups supplied bioprospecting '
        'inputs. The historical filtering script and command are pinned alongside the data.</p>'
    )
    captions = [
        "A–B. Species represented versus protein count per family, for all inferred families "
        "and submitted OGs. Hexagons use identical bin geometry, axes and color normalization. "
        "Protein count and color scales are logarithmic; marginals show family counts. "
        "The dashed line marks one member per represented species. Unassigned IDs are excluded "
        "from both family panels. Submitted membership uses original NovelTree counts, before "
        "bioprospecting member-level filtering.",
        "C–E. Discrete species-occupancy bars and copy-number composition, as percentages of each "
        "cohort's families. Single copy means one member per represented species; universal "
        "single-copy additionally requires every sampled species. Family count denominators "
        "are shown in panel titles. Missing species and within-species duplicates are separate.",
        "F–G. Saved species-tree topology and branch lengths, with input protein IDs assigned "
        "to families or unassigned for each species. Leaf rotation is only for display. "
        "Names are abbreviated A. = Aspergillus. Internal support values are not shown. "
        + config["tree_unit_note"],
    ]
    for index, (name, caption) in enumerate(zip(FIGURE_IDS, captions, strict=True)):
        if index == 2:
            panel += (
                "<details><summary>Species tree and protein representation (all species)</summary>"
            )
        svg = root / "figures" / f"{name}.svg"
        encoded = base64.b64encode(svg.read_bytes()).decode()
        panel += (
            f'<figure style="margin:24px 0"><img alt="{html.escape(name)}" '
            f'style="width:100%;height:auto" src="data:image/svg+xml;base64,{encoded}">'
            f"<figcaption>{html.escape(caption)}</figcaption></figure><p>"
        )
        for suffix, mime in [
            ("svg", "image/svg+xml"),
            ("pdf", "application/pdf"),
            ("png", "image/png"),
        ]:
            path = root / "figures" / f"{name}.{suffix}"
            panel += download(path.name, path.read_bytes(), mime, suffix.upper()) + " · "
        panel += "</p>"
        if index == 2:
            panel += "</details>"
    panel += "<h3>Family summaries</h3>" + html_table(
        [
            "Cohort",
            "Families",
            "Median species / family",
            "Median proteins / family",
            "Universal single-copy families",
        ],
        [
            [
                "All inferred families" if name == "all_families" else "Bioprospecting subset",
                f'{c["families"]:,}',
                c["species_per_family"]["median"],
                c["proteins_per_family"]["median"],
                f'{c["copy_categories"]["single_copy_all_species"]:,}',
            ]
            for name, c in stats["cohorts"].items()
        ],
    )
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(stats["per_species"][0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(stats["per_species"])
    panel += "<p>" + download(
        "species-summary.csv", stream.getvalue().encode(), "text/csv", "Per-species counts (CSV)"
    )
    panel += " · " + download(
        "noveltree-statistics.json",
        json.dumps(stats, indent=2).encode(),
        "application/json",
        "NovelTree statistics (JSON)",
    )
    panel += " · " + download(
        "noveltree-sources.json",
        json.dumps(lock, indent=2).encode(),
        "application/json",
        "NovelTree input lock (JSON)",
    )
    panel += (
        " · "
        + download(
            "noveltree-figures.json",
            json.dumps(manifest, indent=2).encode(),
            "application/json",
            "Figure provenance (JSON)",
        )
        + "</p>"
    )
    panel += (
        "<h3>Scope and provenance</h3><p>Counts are reconstructed from assigned and unassigned "
        "OrthoFinder tables; preprocessing losses and original download sizes are not estimated. "
        "Structure coverage belongs to the next domain-coverage analysis. Family-selection "
        "thresholds were recovered from the executed task command, and the staged historical "
        "script's rules reproduce both saved core lists exactly. The calibrated "
        "tree is retained without assuming a time unit or interpreting internal node labels "
        "as calibrated support probabilities.</p></section>"
    )
    # Used only in the ignored report build manifest to bind the embedded panel.
    return {
        "source_lock_sha256": sha256(root / "manifests/noveltree_sources.json"),
        "figure_manifest_sha256": sha256(root / "manifests/noveltree_figures.json"),
        "panel_sha256": hashlib.sha256(panel.encode()).hexdigest(),
    }, panel
