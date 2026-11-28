"""Prespecified descriptive example selection; no functional labels enter ranking."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .outliers import MODALITIES, booleans


def candidate_pool(cross: pd.DataFrame, family_sizes: pd.Series, config: dict):
    frame = cross.copy()
    scores = frame[[m + "_z_rescaled" for m in MODALITIES]]
    finite = np.isfinite(scores)
    frame["pattern"] = scores.ge(config["primary_threshold"]).to_numpy(dtype=int) @ [4, 2, 1]
    frame["physchem_group_n"] = (
        np.isfinite(frame.physchem_z).groupby([frame.orthogroup, frame.domain]).transform("sum")
    )
    frame["original_og_n"] = frame.orthogroup.map(family_sizes)
    if frame.original_og_n.isna().any():
        raise ValueError("Candidate family absent from audited NovelTree counts")
    checks = {
        "all_three_scores": finite.all(axis=1),
        "all_three_same_copy": frame.physchem_rescaled_source_domain.eq(
            frame.patristic_rescaled_source_domain
        )
        & frame.physchem_rescaled_source_domain.eq(frame.structural_rescaled_source_domain),
        "no_original_rescaled_copy_change": pd.concat(
            [
                frame[m + "_source_domain"].eq(frame[m + "_rescaled_source_domain"])
                for m in MODALITIES
            ],
            axis=1,
        ).all(axis=1),
        "no_low_dispersion": ~pd.concat(
            [booleans(frame[m + "_degenerate_scale"]) for m in MODALITIES], axis=1
        ).any(axis=1),
        "structure_recorded": booleans(frame.has_structure),
        "not_structural_length_filtered": ~booleans(frame.length_filtered),
        "alignment_difficulty_known_not_high": np.isfinite(frame.composite_zscore)
        & ~booleans(frame.in_high_difficulty_alignment),
        "declared_group_size": frame.physchem_group_n.between(
            config["minimum_group_members"], config["maximum_group_members"]
        ),
        "declared_og_size": frame.original_og_n.le(config["maximum_original_og_members"]),
    }
    keep = pd.Series(True, index=frame.index)
    funnel = []
    for name, mask in checks.items():
        removed = int((keep & ~mask).sum())
        keep &= mask
        funnel.append({"criterion": name, "removed": removed, "remaining": int(keep.sum())})
    pools = {}
    for role in config["roles"]:
        subset = frame[keep & frame.pattern.eq(role["pattern"])].copy()
        subset["priority"] = subset[[m + "_effect_pct" for m in role["effects"]]].min(axis=1)
        subset = subset[
            np.isfinite(subset[[m + "_effect_pct" for m in role["effects"]]]).all(axis=1)
            & subset.priority.ge(config["minimum_effect_percentile"])
        ]
        pools[role["id"]] = subset.sort_values(
            ["priority", "orthogroup", "domain", "accession"], ascending=[False, True, True, True]
        ).reset_index(drop=True)
    return pools, {
        "triage_memberships": len(frame),
        "sequential_funnel": funnel,
        "role_candidates": {k: len(v) for k, v in pools.items()},
    }


def focal_quality(record: dict, confidence: dict, config: dict) -> list[str]:
    reasons = []
    if record["full_length_outlier"]:
        reasons.append("Full-length warning in the saved-score comparison cohort")
    if confidence.get("domain_mean_plddt") is None:
        reasons.append("No sequence-matched full model for confidence assessment")
    else:
        if confidence["domain_mean_plddt"] < config["minimum_focal_domain_plddt"]:
            reasons.append("Domain mean pLDDT below declared minimum")
        if confidence["domain_confident_fraction"] < config["minimum_focal_confident_fraction"]:
            reasons.append("Domain fraction pLDDT >=70 below declared minimum")
    return reasons
