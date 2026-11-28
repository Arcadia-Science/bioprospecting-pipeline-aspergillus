"""Replay family routing from the recovered task command, without executing shell code."""

from __future__ import annotations
import csv
import math
import shlex
from pathlib import Path

from .audit import exact, integer, table


def command_thresholds(text: str) -> dict:
    commands = [
        shlex.split(line)
        for line in text.replace("\\\n", " ").splitlines()
        if line.strip().startswith("og_tax_summary.py ")
    ]
    if len(commands) != 1 or len(commands[0]) != 7:
        raise ValueError("Expected one historical og_tax_summary.py command with six arguments")
    args = commands[0]
    minimum_sequences, minimum_species = int(args[3]), int(args[4])
    proportion, max_copies = float(args[5]), float(args[6])
    if (
        minimum_sequences < 1
        or minimum_species < 1
        or not 0 < proportion <= 1
        or not math.isfinite(max_copies)
        or max_copies < 1
    ):
        raise ValueError("Invalid historical family-selection thresholds")
    return {
        "minimum_sequences": minimum_sequences,
        "minimum_species": minimum_species,
        "species_tree_minimum_species_proportion": proportion,
        "species_tree_maximum_mean_copies_in_present_species": max_copies,
    }


def reconstruct(families: dict, n_species: int, thresholds: dict) -> tuple[dict, dict]:
    """Match the recovered og_tax_summary.py, including Python's round semantics."""
    species_min = round(n_species * thresholds["species_tree_minimum_species_proportion"])
    groups = {name: set() for name in ("too_few_sequences", "one_species_only", "gene", "species")}
    for og, row in families.items():
        total, occupied = integer(row["total_copy_num"], og), integer(row["num_spp"], og)
        if total < thresholds["minimum_sequences"]:
            groups["too_few_sequences"].add(og)
        elif occupied < thresholds["minimum_species"]:
            groups["one_species_only"].add(og)
        elif (
            occupied >= species_min
            and total / occupied
            <= thresholds["species_tree_maximum_mean_copies_in_present_species"]
        ):
            groups["species"].add(og)
        else:
            groups["gene"].add(og)
    stats = {
        "thresholds": thresholds,
        "species_tree_minimum_species": species_min,
        "excluded_fewer_than_minimum_sequences": len(groups["too_few_sequences"]),
        "excluded_enough_sequences_but_too_few_species": len(groups["one_species_only"]),
        "reconstructed_gene_tree_families": len(groups["gene"]),
        "reconstructed_species_tree_families": len(groups["species"]),
        "reconstructed_eligible_families": len(groups["gene"] | groups["species"]),
        "exclusion_counting": "Disjoint: sequence-count failure first, then species-count failure.",
    }
    return stats, groups


def audit_selection(base: dict[str, Path], inputs: dict[str, Path], config: dict) -> dict:
    thresholds = command_thresholds(inputs["selection_command"].read_text())
    stats, groups = reconstruct(
        table(base["families"]), len(table(base["samples"], "species")), thresholds
    )
    for kind in ("gene", "species"):
        exact(groups[kind], set(table(base[f"{kind}_core"])), f"Reconstructed {kind}-tree core")
    with inputs["selection_trace"].open() as stream:
        tasks = [
            row
            for row in csv.DictReader(stream, delimiter="\t")
            if row["name"] == "NOVELTREE:INFER_ORTHOGROUPS:ORTHOFINDER_MCL_ALL (MCL clustering)"
            and row["status"] == "COMPLETED"
            and row["exit"] == "0"
        ]
    if (
        len(tasks) != 1
        or f'/workdir/{tasks[0]["hash"]}' not in config["sources"]["selection_command"]
    ):
        raise ValueError("Selection command is not linked to the completed trace task")
    script_uri = config["sources"]["selection_script"]
    if script_uri.rsplit("/", 1)[0] not in inputs["selection_wrapper"].read_text():
        raise ValueError("Selection script is not linked to the task wrapper")
    stats["task_hash"] = tasks[0]["hash"]
    stats["evidence"] = (
        "Completed task trace, expanded command and staged historical script; "
        "both core ID sets match exactly."
    )
    return stats
