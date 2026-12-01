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

import numpy as np
from asp_core.artifacts import sha256

from .noveltree import analyze
from .noveltree_figures import FIGURE_IDS, make_figures
from .selection import audit_selection
from .sources import offline_noveltree, species_tree_evidence, write_json


def build_overview(root: Path, base: dict[str, Path]) -> tuple[dict, str]:
    config, lock, paths = offline_noveltree(root)
    stats, data = analyze(base, paths)
    stats["family_selection"] = audit_selection(base, paths, config)
    annotations = json.loads((root / "config/species_annotations.json").read_text())
    proteomes = annotations["proteomes"]
    tips = {t.name for t in data["tree"].get_terminals()}
    if set(proteomes) != tips or set(annotations["sections"]) != tips:
        raise ValueError("Species annotations must cover exactly the species-tree tips")
    for row in stats["per_species"]:
        record = proteomes[row["species"]]
        if row["input_data"].startswith("UP") and record["uniprot_proteome"] != row["input_data"]:
            raise ValueError(f"UniProt proteome differs from the samplesheet: {row['species']}")
        if record["section"] != annotations["sections"][row["species"]]["section"]:
            raise ValueError(f"Identity and section records disagree: {row['species']}")
    reidentified = sorted(k for k, r in proteomes.items() if r["identity"] != r["label"])
    stats["species_identity"] = {
        "proteomes": len(proteomes),
        "from_uniprot": sum(r["uniprot_proteome"] is not None for r in proteomes.values()),
        "identity_differs_from_label": len(reidentified),
        "reidentified": reidentified,
    }
    import re
    from collections import Counter

    from Bio import Phylo

    calibration, calibration_paths = species_tree_evidence(root)
    config = {**config, "tree_unit_note": calibration["tree_unit_note"]}
    log = paths["calibration_log"].read_text()
    reference = Phylo.read(calibration_paths["reference_chronogram"], "newick")
    reference_depths = reference.depths()

    def logged(pattern):
        match = re.search(pattern, log)
        if not match:
            raise ValueError(f"Calibration log lacks expected line: {pattern}")
        return float(match[1])

    stats["calibration"] = {
        "method": "treePL",
        "reference": "TimeTree.org pairwise divergence times (millions of years)",
        "reference_species": len(reference.get_terminals()),
        "shared_species": int(logged(r"Number of shared species: (\d+)")),
        "calibrations_used": int(logged(r"Calibrations after conflict resolution: (\d+)")),
        "age_bracket": logged(r"age bracket: ([0-9.]+)"),
        "reference_root_age": round(max(reference_depths.values()), 2),
        "calibrated_root_age": round(stats["tree"]["maximum_root_tip_distance"], 2),
    }
    support = quartet_support(data["tree"], calibration_paths["quartet_support"], stats["species"])
    threshold = calibration["weak_support_threshold"]
    sections = annotations["sections"]
    crowns = {}
    for name in {r["section"] for r in sections.values() if r["section"]}:
        members = frozenset(k for k, r in sections.items() if r["section"] == name)
        if len(members) > 1:
            crowns[name] = support[members]
    multi_section = [v for k, v in support.items() if len({sections[t]["section"] for t in k}) > 1]
    values = sorted(support.values())
    stats["species_tree_support"] = {
        "measure": "SpeciesRax quartet support",
        "internal_nodes": len(values),
        "median": round(float(np.median(values)), 3),
        "weak_threshold": threshold,
        "weak_nodes": sum(v < threshold for v in values),
        "section_crown_min": round(min(crowns.values()), 3),
        "section_crowns": len(crowns),
        "between_section_nodes": len(multi_section),
        "between_section_weak": sum(v < threshold for v in multi_section),
    }
    data["quartet_support"] = support
    data["weak_support_threshold"] = threshold
    # The log alone states no unit; the pinned reference chronogram is in TimeTree years.
    stats["tree"]["absolute_time_unit_verified"] = True
    stats["tree"]["time_unit"] = "millions of years (TimeTree.org reference chronogram)"
    per_section = Counter(
        r["section"] for r in annotations["sections"].values() if r["section"] is not None
    )
    per_species = stats["per_species"]
    stats["species_annotation"] = {
        "sections": len(per_section),
        "species_per_section": dict(sorted(per_section.items())),
        "species_without_section": sum(
            r["section"] is None for r in annotations["sections"].values()
        ),
        "input_protein_ids_min": min(r["input_protein_ids"] for r in per_species),
        "input_protein_ids_max": max(r["input_protein_ids"] for r in per_species),
        "families_present_min": min(r["families_present"] for r in per_species),
        "families_present_max": max(r["families_present"] for r in per_species),
    }
    data["display_tree"] = reroot_for_display(
        data["tree"], annotations, calibration, stats["species"]
    )
    # Compact per-family sizes for the dataset overview drawn after domain coverage.
    import gzip

    import pandas as pd

    sizes = pd.DataFrame(
        {
            "species": data["species_count"],
            "proteins": data["protein_count"],
            "submitted": data["masks"]["submitted"],
        }
    )
    (root / "exports").mkdir(parents=True, exist_ok=True)
    (root / "exports/noveltree-family-sizes.csv.gz").write_bytes(
        gzip.compress(sizes.to_csv(index=False, lineterminator="\n").encode(), mtime=0)
    )
    write_json(root / "stats/noveltree.json", stats)
    return render_overview(root, stats, annotations, lock, plot_inputs=(config, data))


def reroot_for_display(tree, annotations, calibration, n_tips):
    # SpeciesRax had no outgroup; outgroup-rooted phylogenomic trees root Aspergillus at
    # section Polypaecilum, so the figure shows a re-rooted copy without ages.
    import copy

    display = copy.deepcopy(tree)
    outgroup = [
        k
        for k, r in annotations["sections"].items()
        if r["section"] == calibration["outgroup_section"]
    ]
    display.root_with_outgroup(display.common_ancestor(*outgroup))
    # Bio.Phylo leaves a multi-tip outgroup as separate root children; regroup it.
    tips_out = [c for c in display.root.clades if c.is_terminal() and c.name in outgroup]
    if len(tips_out) > 1:
        from Bio.Phylo.BaseTree import Clade

        display.root.clades = [c for c in display.root.clades if c not in tips_out] + [
            Clade(clades=tips_out)
        ]
    if sorted(len(c.get_terminals()) for c in display.root.clades) != sorted(
        [len(outgroup), n_tips - len(outgroup)]
    ):
        raise ValueError("Outgroup re-rooting did not split the tree into outgroup and ingroup")
    display.ladderize(reverse=True)
    return display


def quartet_support(tree, path, n_tips):
    # Quartet support (fraction of gene-tree quartets agreeing; 1/3 is no signal) by tip set.
    from Bio import Phylo

    quartet_tree = Phylo.read(path, "newick")
    support = {}
    for clade in quartet_tree.get_nonterminals():
        value = clade.confidence if clade.confidence is not None else clade.name
        if value is not None and len(clade.get_terminals()) < n_tips:
            support[frozenset(t.name for t in clade.get_terminals())] = float(value)
    tree_sets = {
        frozenset(t.name for t in c.get_terminals())
        for c in tree.get_nonterminals()
        if len(c.get_terminals()) < n_tips
    }
    if tree_sets != set(support):
        raise ValueError("Quartet-support tree topology differs from the calibrated species tree")
    return support


def render_overview(root, stats, annotations, lock, *, plot_inputs=None):
    manifest_path = root / "manifests/noveltree_figures.json"
    if plot_inputs is not None:
        config, data = plot_inputs
        rendered = make_figures(root / "figures", config, stats, data, annotations)
        source_names = list(lock["sources"])
        environment = {
            name: importlib.metadata.version(name)
            for name in ("matplotlib", "numpy", "biopython", "fonttools")
        }
        environment["python"] = platform.python_version()
        from . import style as shared_style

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
                    "plot_export.py",
                    "sources.py",
                    "audit.py",
                    "selection.py",
                )
            },
            "environment": environment,
            "shared_style_sha256": sha256(Path(inspect.getfile(shared_style))),
            "style_assets": shared_style.asset_hashes(),
            "font_sha256": {
                p.name: sha256(p) for p in (shared_style.ASSETS / "fonts").glob("*.ttf")
            },
            "figure_files": {
                p.name: {"sha256": sha256(p), "bytes": p.stat().st_size} for p in rendered["files"]
            },
            "hexbin_observations": rendered["hexbin_observations"],
            "tree_tip_order": rendered["tree_tip_order"],
            "source_ids": {"base": ["families", "samples", "submitted"], "noveltree": source_names},
            "species_annotations_sha256": sha256(root / "config/species_annotations.json"),
            "species_tree_evidence_lock_sha256": sha256(
                root / "manifests/species_tree_evidence_sources.json"
            ),
            "species_tree_evidence_config_sha256": sha256(
                root / "config/species_tree_evidence.json"
            ),
            "time_unit_note": config["tree_unit_note"],
            "statistics": {
                FIGURE_IDS[0]: "cohorts.*.occupancy_counts",
                FIGURE_IDS[1]: "per_species and species_tree source branch lengths",
            },
        }
        write_json(manifest_path, manifest)
    else:
        manifest = json.loads(manifest_path.read_text())
    selection = stats["family_selection"]
    proteomes = annotations["proteomes"]
    # Raw figure provenance never includes the manuscript template or report itself.
    from .report import download, html_table

    panel = '<section id="noveltree"><h2>NovelTree overview</h2>'
    panel += (
        f'<p>The OrthoFinder membership tables contain <strong>{stats["input_protein_ids"]:,} '
        f'distinct protein IDs across {stats["species"]} input proteomes</strong>. '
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
        f'{thresholds["minimum_species"]} input proteomes</strong> before alignment '
        'and tree analysis. '
        f'{selection["excluded_fewer_than_minimum_sequences"]:,} families had too few proteins; '
        f'another {selection["excluded_enough_sequences_but_too_few_species"]:,} had enough '
        'proteins but too few input proteomes. This reproduces every ID in the saved '
        f'{selection["reconstructed_eligible_families"]:,}-family core-list union. '
        'Bioprospecting selected its inputs from those available alignments, then applied its '
        '700-member alignment limit (see cohort audit). These exclusions precede domain '
        'eligibility checks and do not indicate failed outlier analyses.</p>'
        '<p>Within the eligible set, families represented in at least '
        f'{selection["species_tree_minimum_species"]} input proteomes with mean copy number '
        'no greater '
        f'than {thresholds["species_tree_maximum_mean_copies_in_present_species"]:g} '
        'among represented proteomes were routed to species-tree inference; the remaining '
        'eligible families went to gene-tree inference. Both groups supplied bioprospecting '
        'inputs. The historical filtering script and command are pinned alongside the data.</p>'
    )
    captions = [
        "A–B. Number of input proteomes represented in each family, as a percentage of all "
        "inferred families (A) and of the bioprospecting subset (B). Family-count denominators are "
        "in the "
        "panel titles; family size and copy-number composition are in the dataset overview.",
        f"Species tree of the {stats['species']} Aspergillus proteomes inferred by NovelTree "
        "(SpeciesRax). Left, the tree as delivered: NovelTree's root, its treePL ages and the "
        "input proteome names; asterisks mark the "
        f"{stats['species_identity']['identity_differs_from_label']} proteomes whose input label "
        "was updated for display (Table S1). The run had no outgroup, which limits confidence "
        "in this root and its ages. "
        "Right, the same tree re-rooted on section Polypaecilum, as in outgroup-rooted "
        "phylogenomic "
        "trees, and drawn as a cladogram (branch lengths not to scale). Re-identified genomes "
        "show the identity used, with the input label in parentheses. Section brackets follow "
        "Houbraken et al. (2020), with later sources for species it does not list; every "
        "section is a single clade. Open circles mark nodes where fewer than half of gene-tree "
        "quartets support the split (SpeciesRax quartet support; one-third is no signal). "
        "Shading alternates between sections. Bold names carry a short note on why the "
        "species is well known. Bars show input protein IDs per proteome, split into IDs "
        "assigned to an inferred family and unassigned IDs, and the number of the "
        f"{stats['cohorts']['all_families']['families']:,} inferred families in which each "
        "proteome has at least one protein. A. = Aspergillus.",
    ]
    for name, caption in zip(FIGURE_IDS, captions, strict=True):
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
    ordered = sorted(proteomes.items(), key=lambda kv: (kv[1]["section"], kv[0]))

    def source(r):
        return [
            r["label"],
            r["uniprot_proteome"] or "Not in UniProt (NCBI assembly)",
            r["uniprot_name"] or r.get("ncbi_name", ""),
            r["strain"] or "",
            r["assembly"],
        ]

    base_headers = ["Tree label", "UniProt proteome", "UniProt organism", "Strain", "Assembly"]
    updated = [r for _, r in ordered if r["identity"] != r["label"]]
    unchanged = [r for _, r in ordered if r["identity"] == r["label"]]
    updated_headers = [*base_headers, "Identity used here", "Section", "Evidence"]
    updated_rows = [
        [
            *source(r),
            r["identity"],
            r["section"],
            " ".join([r["evidence"], *(f"doi:{d}" for d in r["evidence_dois"])]),
        ]
        for r in updated
    ]
    unchanged_headers = [*base_headers, "Section"]
    unchanged_rows = [[*source(r), r["section"]] for r in unchanged]
    stream = io.StringIO(newline="")
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(
        [*base_headers, "Input label updated", "Identity used here", "Section", "Evidence"]
    )
    for r, row in zip(updated, updated_rows, strict=True):
        writer.writerow([*source(r), "yes", r["identity"], r["section"], row[-1]])
    for r in unchanged:
        writer.writerow([*source(r), "no", r["identity"], r["section"], ""])
    panel += (
        '<section id="table-species-identities"><h3>Table S1. Proteome sources and species '
        "identities</h3><p>Every species-tree tip with its UniProt proteome, the organism name "
        "and strain UniProt gives it, and the genome assembly behind it. Sections follow "
        "Houbraken et al. 2020 (doi:10.1016/j.simyco.2020.05.002) unless the section record "
        "cites another source. UniProt records were retrieved 2026-12-01.</p>"
        f"<h4>Input labels updated for display ({len(updated)})</h4><p>Updates reflect "
        "published re-identifications, synonyms or an uncertain or previously unnamed label.</p>"
        + html_table(updated_headers, updated_rows)
        + f"<h4>Input labels retained ({len(unchanged)})</h4>"
        + html_table(unchanged_headers, unchanged_rows)
        + "<p>"
        + download("species-identities.csv", stream.getvalue().encode(), "text/csv", "CSV")
        + "</p></section>"
    )
    panel += "<h3>Family summaries</h3>" + html_table(
        [
            "Cohort",
            "Families",
            "Median input proteomes / family",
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
        "species-summary.csv", stream.getvalue().encode(), "text/csv", "Per-proteome counts (CSV)"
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
        "tree retains its saved ages. Quartet support values are descriptive and are "
        "not calibrated probabilities.</p></section>"
    )
    # Used only in the ignored report build manifest to bind the embedded panel.
    return {
        "source_lock_sha256": sha256(root / "manifests/noveltree_sources.json"),
        "figure_manifest_sha256": sha256(root / "manifests/noveltree_figures.json"),
        "panel_sha256": hashlib.sha256(panel.encode()).hexdigest(),
    }, panel
