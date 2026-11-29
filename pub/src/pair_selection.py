"""Declare example rankings before inspecting sequences and models."""

from __future__ import annotations

import numpy as np
import pandas as pd

KEY = ["og", "domain", "pattern", "acc_a", "acc_b"]
EFFECTS = ("gravy_kyte_doolittle_abs_difference", "isoelectric_point_abs_difference")


def candidate_pools(examples, excluded_ogs, config):
    frame = examples.copy()
    if not frame.metric.isin(["six_properties", "sequence_only"]).all():
        raise ValueError("Unknown representative-pair metric")
    if frame.duplicated(["metric", *KEY]).any():
        raise ValueError("Duplicate representative pair")
    shared = frame[frame.metric.eq("six_properties")].merge(
        frame[frame.metric.eq("sequence_only")][KEY], on=KEY, validate="one_to_one"
    )
    shared = shared.loc[~shared.og.isin(excluded_ogs)].copy()
    if not np.isfinite(shared[["shorter_identity", "tm_avg", *EFFECTS]]).all().all():
        raise ValueError("Non-finite candidate evidence")
    retained = shared.loc[shared.pattern.eq("retention")]
    bounds = {k: float(retained[k].quantile(config["retention_effect_quantile"])) for k in EFFECTS}
    pools = {}
    for role in config["roles"]:
        subset = shared.loc[shared.pattern.eq(role["pattern"])].copy()
        if role["pattern"] == "retention":
            subset = subset.loc[(subset[list(EFFECTS)] <= pd.Series(bounds)).all(axis=1)]
        pools[role["id"]] = subset.sort_values(
            [role["rank_key"], "og", "domain", "acc_a", "acc_b"],
            ascending=[role["ascending"], True, True, True, True],
        ).reset_index(drop=True)
    return pools, dict(
        exported_rows=len(examples),
        shared_representatives=len(shared),
        excluded_ogs=sorted(excluded_ogs),
        retention_effect_bounds=bounds,
        role_candidates={k: len(v) for k, v in pools.items()},
    )


def quality_reasons(records, alignment, evidence, config):
    """Check both endpoints; no exemption for a large property effect."""
    reasons = []
    for r in records:
        acc = r["accession"]
        if r["end"] - r["start"] + 1 < config["minimum_domain_length"]:
            reasons.append(f"{acc}: short domain")
        if r["full_length_outlier"]:
            reasons.append(f"{acc}: full-length warning")
        if not r["structure_status"].startswith("Matched sequence;"):
            reasons.append(f"{acc}: saved/model property parity unavailable")
        for key, threshold in (
            ("domain_mean_plddt", "minimum_domain_mean_plddt"),
            ("full_mean_plddt", "minimum_full_mean_plddt"),
            ("domain_confident_fraction", "minimum_domain_confident_fraction"),
        ):
            value = r["confidence"].get(key)
            if value is None or not np.isfinite(value) or value < config[threshold]:
                reasons.append(f"{acc}: {key} below requirement or unavailable")
        if (
            alignment.get(acc, "").replace("-", "").replace(".", "")
            != r["sequence"][r["start"] - 1 : r["end"]]
        ):
            reasons.append(f"{acc}: alignment differs from domain slice")
    if evidence["aligned_fraction_of_longer"] < config["minimum_aligned_fraction_of_longer"]:
        reasons.append("Insufficient aligned coverage of the longer domain")
    return reasons
