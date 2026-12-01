"""Aggregate rescoring checks for a small pilot with saved structural pairs."""

from __future__ import annotations
from collections import Counter
from hashlib import sha256

import numpy as np
import pandas as pd
from aspergillus_bioutility.lib.peripherality_common import _mad_z
from aspergillus_bioutility.lib.structural_peripherality import _structural_z_input
from scipy.stats import rankdata

from .cohort import validate_pairs
from .cohort_sources import read_lock
from .outliers import booleans, quantiles
from .sources import cache_path, verify


def structural_scores(matrix, eligible, minimum):
    """Replay mean TM and rescaled z using the retained members with saved length status."""
    usable = matrix[:, eligible]
    n = np.sum(np.isfinite(usable), axis=1)
    means = np.divide(np.nansum(usable, axis=1), n, out=np.full(len(matrix), np.nan), where=n > 0)
    scored = eligible & np.isfinite(means)
    z = np.full(len(matrix), np.nan)
    if scored.sum() >= minimum:
        z[scored] = _mad_z(_structural_z_input(means[scored]))
    return means, z


def read_matrix(pairs, source, og, domain):
    validate_pairs(pairs, og, domain, set(source.accession))
    locations = pd.Index(source.accession)
    if not locations.is_unique:
        raise ValueError(f"Duplicate structural member in {og}/{domain}")
    indices = [locations.get_indexer(pairs[c]) for c in ("acc_a", "acc_b")]
    a, b = indices
    matrix = np.full((len(source), len(source)), np.nan)
    matrix[a, b] = matrix[b, a] = pairs.tm_avg.to_numpy(dtype=float)
    return matrix


def compare_scores(original, subsampled, retain, gate_open, threshold):
    """Partition original finite scores before calculating changes on shared members."""
    original_scored = np.isfinite(original)
    still_scored = np.isfinite(subsampled)
    original_kept = original_scored & retain
    shared = original_kept & still_scored
    initial = original[shared]
    final = subsampled[shared]
    initially_flagged = initial >= threshold
    finally_flagged = final >= threshold
    lost = int((original_kept & ~still_scored).sum())
    shift = (
        np.abs(rankdata(initial) - rankdata(final)) / (len(initial) - 1)
        if len(initial) > 1
        else np.zeros(len(initial))
    )
    counts = {
        "baseline_scored": int(original_scored.sum()),
        "removed": int((original_scored & ~retain).sum()),
        "gate_closed": 0 if gate_open else lost,
        "score_unavailable": lost if gate_open else 0,
        "comparable_scored": len(initial),
        "comparable_baseline_flags": int(initially_flagged.sum()),
        "flags_lost": int((initially_flagged & ~finally_flagged).sum()),
        "flags_gained": int((~initially_flagged & finally_flagged).sum()),
        "rank_changed": int((shift > 0).sum()),
        "sum_absolute_rank_shift": float(shift.sum()),
    }
    if counts["baseline_scored"] != (
        counts["removed"] + counts["gate_closed"] + counts["score_unavailable"] + len(initial)
    ) or np.any(still_scored & ~retain):
        raise ValueError("Scoring states do not partition the baseline")
    return counts


def pilot_groups(root, config, candidates, coverage, members, repeat_sets, threshold, minimum):
    """Pick distinct OGs with a seeded order within each prespecified size stratum."""
    _, cohort = read_lock(root)
    pair_sources = {(row["og"], row["domain"]): row for row in cohort if row["kind"] == "pairs"}
    score_sources = {row["og"]: row for row in coverage if row["kind"] == "structural"}
    bins = config["pilot_group_size_bins"]
    if bins != sorted(set(bins)) or len(bins) < 2 or config["pilot_families_per_size_bin"] < 1:
        raise ValueError("Invalid pilot size strata or group count")

    def read(record):
        path = cache_path(root, record)
        verify(path, record)
        return pd.read_csv(path, float_precision="round_trip")

    def order(key):
        return sha256(f"{config['seed']}:{key[0]}:{key[1]}".encode()).digest()

    used = set()
    group_counts = Counter()
    exclusions = Counter()
    audited = 0
    groups = []
    for lower, upper in zip(bins, bins[1:], strict=False):
        chosen = 0
        for og, domain in sorted(
            (key for key, n in candidates.items() if lower <= n < upper), key=order
        ):
            if og in used:
                continue
            if og not in score_sources or (og, domain) not in pair_sources:
                exclusions["missing_source"] += 1
                continue
            source = read(score_sources[og])
            source = source[source.domain.eq(domain)].reset_index(drop=True)
            if source.empty or not source.orthogroup.eq(og).all():
                raise ValueError(f"Structural scores do not match saved context: {og}/{domain}")
            expected = source.structural_peripherality_z_rescaled.to_numpy(dtype=float)
            present = {members[og][a] for a in source.loc[np.isfinite(expected), "accession"]}
            if not any(len(present & group) >= 2 for group in repeat_sets):
                exclusions["no_jointly_scored_repeat"] += 1
                continue
            length_ok = ~booleans(source.length_filtered).to_numpy()
            matrix = read_matrix(read(pair_sources[og, domain]), source, og, domain)
            means, z = structural_scores(matrix, length_ok, minimum)
            if (
                not np.allclose(means, source.mean_tm, rtol=1e-8, atol=1e-10, equal_nan=True)
                or not np.allclose(z, expected, rtol=1e-5, atol=1e-7, equal_nan=True)
                or not np.array_equal(
                    z >= threshold, booleans(source.is_structural_outlier_rescaled)
                )
            ):
                raise ValueError(f"Full-cohort structural scores do not replay for {og}/{domain}")
            groups.append((og, source.accession.to_list(), matrix, length_ok, z))
            audited += int(np.isfinite(z).sum())
            used.add(og)
            chosen += 1
            group_counts[f"{lower}–{upper - 1}_assigned_members"] += 1
            if chosen >= config["pilot_families_per_size_bin"]:
                break
    if not groups:
        raise ValueError("No pilot exact-domain groups passed the declared rules")
    return groups, dict(
        groups_by_size=group_counts, skipped_candidates=exclusions, scores_replayed=audited
    )


def structural_pilot(
    root,
    config,
    rules,
    members,
    labels,
    candidates,
    coverage,
    spans,
    baseline,
    choices,
    controls,
    trials,
    gate,
    repeat_sets,
):
    threshold = rules["analysis"]["thresholds"]["peripherality_z"]
    minimum = rules["analysis"]["filters"]["min_members"]["structural"]
    groups, audit = pilot_groups(
        root, config, candidates, coverage, members, repeat_sets, threshold, minimum
    )
    index = {label: i for i, label in enumerate(labels)}
    experiments = {"one_per_species": choices, "matched_removals": controls}
    totals = {name: [Counter() for _ in trials] for name in experiments}
    original_to_resolved = Counter()
    for og, accessions, matrix, length_ok, original in groups:
        columns = [index[members[og][acc]] for acc in accessions]
        baseline_keep = baseline[columns]
        retained_gate = bool((spans[og] @ baseline >= gate).any())
        resolved = (
            structural_scores(matrix, length_ok & baseline_keep, minimum)[1]
            if retained_gate
            else np.full(len(matrix), np.nan)
        )
        original_to_resolved.update(
            compare_scores(original, resolved, baseline_keep, retained_gate, threshold)
        )
        for name, design in experiments.items():
            gates = (spans[og] @ design.T >= gate).any(axis=0)
            for i, (retained, gate_open) in enumerate(zip(design[:, columns], gates, strict=True)):
                recalculated = (
                    structural_scores(matrix, retained & length_ok, minimum)[1]
                    if gate_open
                    else np.full(len(matrix), np.nan)
                )
                totals[name][i].update(
                    compare_scores(resolved, recalculated, retained, bool(gate_open), threshold)
                )
    result_rows = []
    for name, counts in totals.items():
        for trial, group in zip(trials, counts, strict=True):
            n = group["comparable_scored"]
            result_rows.append(
                {
                    "scenario": name,
                    "trial": trial,
                    **group,
                    "flag_change_fraction": (group["flags_gained"] + group["flags_lost"]) / n
                    if n
                    else np.nan,
                    "mean_absolute_rank_shift": group["sum_absolute_rank_shift"] / n
                    if n
                    else np.nan,
                }
            )
    frame = pd.DataFrame(result_rows)
    metrics = ["flag_change_fraction", "mean_absolute_rank_shift"]
    paired = frame.pivot(index="trial", columns="scenario", values=metrics)
    differences = {
        metric: quantiles(paired[metric].one_per_species - paired[metric].matched_removals)
        for metric in metrics
    }
    return {
        "groups_replayed": len(groups),
        "trials_per_arm": len(trials),
        "threshold": threshold,
        "minimum_scored_members": minimum,
        **audit,
        "original_to_resolved": original_to_resolved,
        "paired_one_per_species_minus_control": differences,
        "scenarios": {
            name: {c: quantiles(data[c]) for c in data.columns if c not in ("scenario", "trial")}
            for name, data in frame.groupby("scenario")
        },
    }, frame
