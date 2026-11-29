"""Counting units and raw effects for a reader-facing interpretation of existing results."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .outliers import booleans

SCREENS = ("physchem", "patristic", "structural")
PATTERNS = ("divergent_properties", "retained_properties")


def fraction_percent(numerator, denominator):
    return 100 * numerator / denominator if denominator else None


def screen_summary(members):
    scored = pd.DataFrame({s: booleans(members[s + "_scored"]) for s in SCREENS})
    flags = pd.DataFrame({s: booleans(members[s + "_flagged"]) for s in SCREENS})
    if (flags & ~scored).any().any():
        raise ValueError("A flag requires a score")
    if members.duplicated(["orthogroup", "domain", "accession"]).any():
        raise ValueError("Duplicate member-domain")
    joint = scored.all(axis=1)
    count = flags.sum(axis=1)
    joint_flagged = int((joint & count.gt(0)).sum())
    single = int((joint & count.eq(1)).sum())
    return {
        "screens": {
            s: {
                "scored": int(scored[s].sum()),
                "flagged": int(flags[s].sum()),
                "flagged_percent": fraction_percent(int(flags[s].sum()), int(scored[s].sum())),
            }
            for s in SCREENS
        },
        "jointly_scored_flagged": joint_flagged,
        "jointly_scored_single_flag": single,
        "single_flag_percent": fraction_percent(single, joint_flagged),
    }


def pair_summary(pairs, config):
    """Summarize selected pairs without calling each comparison a separate protein."""
    context = ["orthogroup", "domain_label"]
    keys = [
        (*row[:2], *sorted(row[2:]))
        for row in pairs[context + ["acc_a", "acc_b"]].itertuples(index=False, name=None)
    ]
    if len(set(keys)) != len(keys) or pairs.acc_a.eq(pairs.acc_b).any():
        raise ValueError("Duplicate or self comparison")
    output = {}
    for pattern in PATTERNS:
        mask = booleans(pairs[pattern])
        subset = pairs[mask]
        endpoints = pd.concat(
            [
                subset[context + [key]].rename(columns={key: "accession"})
                for key in ("acc_a", "acc_b")
            ],
            ignore_index=True,
        ).drop_duplicates()
        eligible = pairs.tm_avg.ge(config["similar_structure_min"]) & (
            pairs.shorter_identity.ge(config["similar_sequence_min"])
            if pattern == "divergent_properties"
            else pairs.shorter_identity.le(config["divergent_sequence_max"])
        )
        if (mask & ~eligible).any():
            raise ValueError("Pattern outside its sequence/structure eligibility set")
        differences = {}
        for key in config["property_keys"]:
            values = subset[key + "_abs_difference"]
            if not np.isfinite(values).all() or values.lt(0).any():
                raise ValueError("Raw absolute differences must be finite and nonnegative")
            differences[key] = {
                "min": float(values.min()) if len(values) else None,
                "median": float(values.median()) if len(values) else None,
                "max": float(values.max()) if len(values) else None,
            }
        output[pattern] = {
            "pairs": len(subset),
            "eligible_sequence_structure_pairs": int(eligible.sum()),
            "member_domains": len(endpoints),
            "families": int(subset.orthogroup.nunique()),
            "absolute_differences": differences,
        }
    return output


def summarize(members, pairs, config):
    return {
        "screening": screen_summary(members),
        "pair_patterns": pair_summary(pairs, config),
        "units": {
            "screening": (
                "Protein/base-domain memberships; each screen uses its own scored denominator. "
                "Single-screen overlap uses only jointly scored flagged memberships."
            ),
            "pairs": (
                "Comparisons within the four selected cohorts, not independent discoveries "
                "or population prevalence. Member-domains count distinct OG/domain/accession "
                "endpoints. Sequence/structure eligibility is evaluated before the "
                "property-rank rule."
            ),
            "differences": (
                "Absolute raw domain-property differences among selected pairs. Summary "
                "distributions remain pair-weighted, with repeated proteins; these are "
                "not independent measurements."
            ),
        },
    }
