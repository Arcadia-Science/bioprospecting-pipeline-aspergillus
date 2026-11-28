"""Reconcile upstream membership, count matrices and tree before plotting families."""

from __future__ import annotations
import csv
import math
from collections import Counter
from pathlib import Path

import numpy as np
from Bio import Phylo

from .audit import exact, integer, table


def matrix(path: Path, species: list[str]) -> tuple[list[str], np.ndarray]:
    ids, values = [], []
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        columns = reader.fieldnames or []
        if len(columns) != len(set(columns)) or set(columns) != {*species, "Orthogroup", "Total"}:
            raise ValueError("Gene-count columns do not match the validated species")
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError("Malformed gene-count row")
            og = row["Orthogroup"]
            counts = [integer(row[s], f"{og}/{s}") for s in species]
            if sum(counts) != integer(row["Total"], og):
                raise ValueError(f"Gene-count total mismatch: {og}")
            ids.append(og)
            values.append(counts)
    if not ids or any(not og for og in ids) or len(ids) != len(set(ids)):
        raise ValueError("Empty or duplicate OG identifiers in gene-count matrix")
    return ids, np.asarray(values, dtype=np.int64)


def check_memberships(
    path: Path,
    species: list[str],
    seen: set[str],
    expected: dict[str, np.ndarray] | None = None,
) -> tuple[np.ndarray, set[str]]:
    """Check every cell, not just column totals; sequence IDs cannot occur twice."""
    totals = np.zeros(len(species), dtype=np.int64)
    groups = set()
    csv.field_size_limit(100_000_000)
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        columns = reader.fieldnames or []
        if len(columns) != len(set(columns)) or set(columns) != {*species, "Orthogroup"}:
            raise ValueError("Membership columns do not match the validated species")
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError("Malformed membership row")
            og = row["Orthogroup"]
            if not og or og in groups or (expected is not None and og not in expected):
                raise ValueError(f"Duplicate or unexpected membership row: {og}")
            groups.add(og)
            counts = []
            for s in species:
                members = [x.strip() for x in row[s].split(",")] if row[s].strip() else []
                for member in members:
                    if not member.startswith(s + "_"):
                        raise ValueError(f"Sequence ID does not match its species column: {og}/{s}")
                    if member in seen:
                        raise ValueError(f"Duplicate sequence ID in membership tables: {member}")
                    seen.add(member)
                counts.append(len(members))
            if sum(counts) == 0:
                raise ValueError(f"Empty membership row: {og}")
            if expected is not None and not np.array_equal(counts, expected[og]):
                raise ValueError(f"Membership/count-matrix cell disagreement: {og}")
            totals += counts
    if expected is not None:
        exact(groups, set(expected), "Membership vs gene-count OGs")
    return totals, groups


def depths_from_root(tree) -> dict:
    """A Newick root stem, if present, is not distance from the root itself."""
    depths = tree.depths()
    root_depth = depths[tree.root]
    return {node: value - root_depth for node, value in depths.items()}


def species_tree(path: Path, species: list[str]):
    tree = Phylo.read(path, "newick")
    tips = [tip.name for tip in tree.get_terminals()]
    if len(tips) != len(set(tips)) or any(not s for s in tips):
        raise ValueError("Missing or duplicate species-tree tips")
    exact(set(tips), set(species), "Species tree vs validated samplesheet")
    for clade in tree.find_clades():
        length = clade.branch_length
        if clade is tree.root and length is None:
            continue
        if length is None or not math.isfinite(length) or length < 0:
            raise ValueError("Missing, negative or nonfinite tree branch length")
    if max(depths_from_root(tree).values()) <= 0:
        raise ValueError("Species tree has no positive branch lengths")
    tree.ladderize()
    return tree


def distribution(values) -> dict:
    values = np.asarray(values)
    if not len(values):
        raise ValueError("Cannot summarize an empty cohort")
    return {
        "min": int(values.min()),
        "median": float(np.median(values)),
        "max": int(values.max()),
        "mean": float(values.mean()),
        "q25": float(np.quantile(values, 0.25)),
        "q75": float(np.quantile(values, 0.75)),
    }


def analyze(base: dict[str, Path], inputs: dict[str, Path]) -> tuple[dict, dict]:
    families = table(base["families"])
    samples = table(base["samples"], "species")
    species = sorted(samples)
    ids, counts = matrix(inputs["gene_counts"], species)
    exact(set(ids), set(families), "Gene-count matrix vs family summary")
    occupied, totals = (counts > 0).sum(axis=1), counts.sum(axis=1)
    for i, og in enumerate(ids):
        if (int(occupied[i]), int(totals[i])) != (
            integer(families[og]["num_spp"], og),
            integer(families[og]["total_copy_num"], og),
        ):
            raise ValueError(f"Family summary disagrees with count matrix: {og}")
    seen = set()
    assigned, _ = check_memberships(
        inputs["memberships"], species, seen, dict(zip(ids, counts, strict=True))
    )
    unassigned, orphan_ids = check_memberships(inputs["unassigned"], species, seen)
    if orphan_ids & set(ids):
        raise ValueError("Unassigned row IDs overlap the inferred family IDs")
    if len(seen) != int(assigned.sum() + unassigned.sum()):
        raise ValueError("Unique sequence IDs disagree with membership totals")
    del seen
    tree = species_tree(inputs["species_tree"], species)
    depths = depths_from_root(tree)
    tip_depths = [depths[t] for t in tree.get_terminals()]
    single = (counts <= 1).all(axis=1)
    universal = (counts > 0).all(axis=1)
    sc_lines = inputs["universal_single_copy"].read_text().splitlines()
    if len(sc_lines) != len(set(sc_lines)) or any(not x.strip() for x in sc_lines):
        raise ValueError("Duplicate or blank IDs in universal single-copy list")
    exact(
        set(sc_lines),
        {og for i, og in enumerate(ids) if single[i] and universal[i]},
        "OrthoFinder single-copy list vs count matrix",
    )
    submitted = set(base["submitted"].read_text().splitlines())
    if not submitted <= set(ids):
        raise ValueError("Submitted cohort contains unknown OGs")
    masks = {
        "all_families": np.ones(len(ids), dtype=bool),
        "submitted": np.array([og in submitted for og in ids]),
    }
    cohorts = {}
    for name, mask in masks.items():
        cohorts[name] = {
            "families": int(mask.sum()),
            "protein_ids": int(totals[mask].sum()),
            "species_per_family": distribution(occupied[mask]),
            "proteins_per_family": distribution(totals[mask]),
            "occupancy_counts": {
                str(k): int(v) for k, v in sorted(Counter(occupied[mask]).items())
            },
            "copy_categories": {
                "single_copy_all_species": int((mask & single & universal).sum()),
                "single_copy_subset": int((mask & single & ~universal).sum()),
                "multicopy_all_species": int((mask & ~single & universal).sum()),
                "multicopy_subset": int((mask & ~single & ~universal).sum()),
            },
        }
    per_species = [
        {
            "species": s,
            "input_data": samples[s].get("input_data", ""),
            "assigned_protein_ids": int(assigned[i]),
            "unassigned_protein_ids": int(unassigned[i]),
            "input_protein_ids": int(assigned[i] + unassigned[i]),
            "families_present": int((counts[:, i] > 0).sum()),
            "submitted_protein_ids": int(counts[masks["submitted"], i].sum()),
        }
        for i, s in enumerate(species)
    ]
    stats = {
        "schema_version": 1,
        "species": len(species),
        "assigned_protein_ids": int(assigned.sum()),
        "unassigned_protein_ids": int(unassigned.sum()),
        "input_protein_ids": int(assigned.sum() + unassigned.sum()),
        "unassigned_table_rows": len(orphan_ids),
        "cohorts": cohorts,
        "per_species": per_species,
        "tree": {
            "tips": len(tip_depths),
            "minimum_root_tip_distance": min(tip_depths),
            "maximum_root_tip_distance": max(tip_depths),
            "ultrametric_within_1e_minus_4": max(tip_depths) - min(tip_depths) <= 1e-4,
            "absolute_time_unit_verified": False,
        },
        "definitions": {
            "input_protein_ids": "Distinct species-prefixed sequence IDs in the OrthoFinder "
            "assigned and unassigned tables; not deduplicated amino-acid sequences.",
            "family_universe": "Assigned OGs only; unassigned sequence rows are not families.",
            "single_copy": "Exactly one member in each represented species; missing species "
            "are allowed only in the subset category.",
            "submitted_protein_ids": "Original NovelTree memberships in submitted OGs, before "
            "bioprospecting member-level filtering.",
        },
    }
    data = {
        "ids": ids,
        "species_count": occupied,
        "protein_count": totals,
        "masks": masks,
        "tree": tree,
        "per_species": per_species,
    }
    return stats, data
