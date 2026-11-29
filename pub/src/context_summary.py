"""Describe domain/full sequence-property changes in three preselected cohorts."""

from __future__ import annotations
import gzip
import json

import numpy as np
import pandas as pd
from asp_core.artifacts import sha256

from .case_sources import explorer_module
from .pair_sources import PairBundle, PairSources
from .pairs import group_tables
from .sources import write_json

PROPERTIES = ("gravy_kyte_doolittle", "isoelectric_point")


def configuration(root):
    cfg = json.loads((root / "config/contextsummary.json").read_text())
    if (
        cfg["schema_version"] != 1
        or cfg["scope"] != "three_selected_pair_cohorts"
        or cfg["properties"] != list(PROPERTIES)
        or cfg["exclude_full_length_warnings"] is not True
        or isinstance(cfg["numerical_tolerance"], bool)
        or not np.isfinite(cfg["numerical_tolerance"])
        or cfg["numerical_tolerance"] != 1e-9
    ):
        raise ValueError("Invalid context-summary rules")
    return cfg


def summarize_values(table, tolerance):
    """Unsigned gap size and signed order reversal are distinct, nonexclusive views."""
    values = table[["domain_a", "domain_b", "full_a", "full_b"]].to_numpy(float)
    if not np.isfinite(values).all():
        raise ValueError("Summary requires finite endpoint values")
    domain = values[:, 0] - values[:, 1]
    full = values[:, 2] - values[:, 3]
    change = np.abs(full) - np.abs(domain)
    direction = np.where(
        change > tolerance, "larger", np.where(change < -tolerance, "smaller", "tied")
    )
    domain_tie, full_tie = np.abs(domain) <= tolerance, np.abs(full) <= tolerance
    untied = ~domain_tie & ~full_tie
    reversed_order = untied & (np.sign(domain) != np.sign(full))
    result = table.assign(
        domain_signed_difference=domain,
        full_signed_difference=full,
        change_in_absolute_difference=change,
        magnitude_change=direction,
        domain_tied=domain_tie,
        full_tied=full_tie,
        order_reversed=reversed_order,
    )

    def distribution(x):
        if not len(x):
            return dict(min=None, p05=None, median=None, p95=None, max=None)
        return dict(
            zip(
                ("min", "p05", "median", "p95", "max"),
                map(float, np.quantile(x, [0, 0.05, 0.5, 0.95, 1])),
                strict=True,
            )
        )

    counts = {k: int((direction == k).sum()) for k in ("smaller", "tied", "larger")}
    return result, dict(
        pairs=len(table),
        magnitude_counts=counts,
        magnitude_fractions={k: v / len(table) if len(table) else None for k, v in counts.items()},
        order_counts=dict(
            comparable=int(untied.sum()),
            reversed=int(reversed_order.sum()),
            same=int((untied & ~reversed_order).sum()),
            domain_tie_only=int((domain_tie & ~full_tie).sum()),
            full_tie_only=int((~domain_tie & full_tie).sum()),
            both_tied=int((domain_tie & full_tie).sum()),
        ),
        reversal_fraction_of_comparable=float(reversed_order.sum() / untied.sum())
        if untied.any()
        else None,
        absolute_domain_difference=distribution(np.abs(domain)),
        absolute_full_difference=distribution(np.abs(full)),
        change_in_absolute_difference=distribution(change),
    )


def analyze_group(eligible, pairs, valid, records, cfg):
    """Preserve missing pair/score states and exclude warnings before property availability."""
    by_id = {r["accession"]: r for r in records}
    if len(by_id) != len(records) or not set(eligible.index) <= by_id.keys():
        raise ValueError("Duplicate or missing original-sequence records")
    endpoints = pairs.acc_a.isin(eligible.index) & pairs.acc_b.isin(eligible.index)
    observed = pairs.loc[endpoints & valid].copy()
    expected = len(eligible) * (len(eligible) - 1) // 2
    counts = dict(
        eligible_members=len(eligible),
        possible_pairs=expected,
        absent_pairs=expected - int(endpoints.sum()),
        missing_similarity_pairs=int((endpoints & ~valid).sum()),
        observed_eligible_pairs=len(observed),
    )
    if counts["absent_pairs"] < 0:
        raise ValueError("More observed pairs than possible endpoint combinations")
    warned = {a for a in eligible.index if by_id[a]["full_length_outlier"]}
    counts["members_with_length_warning"] = len(warned)
    warning = observed.acc_a.isin(warned) | observed.acc_b.isin(warned)
    counts["pairs_excluded_length_warning"] = int(warning.sum())
    observed = observed.loc[~warning].copy()
    # Both properties use exactly the same finite endpoint cohort.
    finite = {
        a
        for a in eligible.index
        if all(
            by_id[a]["values"][s].get(k) is not None and np.isfinite(by_id[a]["values"][s][k])
            for s in ("domain", "full")
            for k in PROPERTIES
        )
    }
    available = observed.acc_a.isin(finite) & observed.acc_b.isin(finite)
    counts["pairs_excluded_missing_property"] = int((~available).sum())
    selected = observed.loc[available, ["acc_a", "acc_b"]].copy()
    counts["analyzed_pairs"] = len(selected)
    counts["represented_members"] = len(set(selected.acc_a) | set(selected.acc_b))
    result, tables = {}, []
    for key in PROPERTIES:
        table = selected.copy()
        for scope in ("domain", "full"):
            for side in ("a", "b"):
                table[scope + "_" + side] = [
                    by_id[a]["values"][scope][key] for a in table["acc_" + side]
                ]
        table["property"] = key
        table, result[key] = summarize_values(table, cfg["numerical_tolerance"])
        tables.append(table)
    excluded = pairs.loc[endpoints, ["acc_a", "acc_b"]].copy()
    excluded["status"] = "analyzed"
    excluded.loc[~valid.loc[excluded.index], "status"] = "missing_similarity"
    good = excluded.status.eq("analyzed")
    excluded.loc[good & (excluded.acc_a.isin(warned) | excluded.acc_b.isin(warned)), "status"] = (
        "length_warning"
    )
    good = excluded.status.eq("analyzed")
    excluded.loc[good & (~excluded.acc_a.isin(finite) | ~excluded.acc_b.isin(finite)), "status"] = (
        "missing_property"
    )
    return counts, result, pd.concat(tables, ignore_index=True), excluded


def analyze(root):
    cfg = configuration(root)
    sources = PairSources(root, stage="context")
    parent = json.loads((root / "manifests/pair_sources.json").read_text())
    selection = parent["selection"]
    if len(selection) != 3 or len({(r["og"], r["domain"]) for r in selection}) != 3:
        raise ValueError("Expected three distinct frozen example cohorts")
    groups, all_tables, exclusions = [], [], []
    for item in selection:
        og, domain = item["og"], item["domain"]
        member_counts, eligible, pairs, valid = group_tables(sources, og, domain)
        data = explorer_module().prepare(
            PairBundle(sources, og, domain, ()), domain, root / "cache/pair-properties"
        )
        counts, summary, table, excluded = analyze_group(
            eligible, pairs, valid, data["records"], cfg
        )
        groups.append(
            dict(
                og=og,
                domain=domain,
                selection_role=item["role"],
                member_eligibility=member_counts,
                counts=counts,
                properties=summary,
                full_length_bounds=data["length_bounds"],
            )
        )
        for frame, destination in ((table, all_tables), (excluded, exclusions)):
            frame.insert(0, "domain", domain)
            frame.insert(0, "og", og)
            destination.append(frame)
    stats = dict(
        schema_version=1,
        rules=cfg,
        groups=groups,
        inputs={
            n: sha256(root / "manifests" / n) for n in ("pair_sources.json", "context_sources.json")
        },
    )
    write_json(root / "stats/contextsummary.json", stats)
    exports = []
    for name, frames in (
        ("context-summary-pairs.csv.gz", all_tables),
        ("context-summary-pair-status.csv.gz", exclusions),
    ):
        payload = (
            pd.concat(frames, ignore_index=True).to_csv(index=False, lineterminator="\n").encode()
        )
        (root / "exports").mkdir(parents=True, exist_ok=True)
        (root / "exports" / name).write_bytes(gzip.compress(payload, mtime=0))
        exports.append(name)
    return stats, exports
