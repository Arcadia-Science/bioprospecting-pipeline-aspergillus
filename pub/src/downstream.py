"""Family accounting and exploratory pairwise cross-level comparisons."""

from __future__ import annotations
import gzip
import json

import numpy as np
import pandas as pd
from asp_core.artifacts import sha256
from asp_core.cohort import validate
from scipy.stats import rankdata

from .case_sources import CaseSources
from .observation_summary import summarize
from .outliers import booleans
from .sources import write_json

MODALITIES = ("physchem", "patristic", "structural")


def family_states(ogs, members):
    if (
        ogs.orthogroup.duplicated().any()
        or members.duplicated(["orthogroup", "domain", "accession"]).any()
    ):
        raise ValueError("Duplicate family or membership key")
    if not members.orthogroup.isin(ogs.orthogroup).all():
        raise ValueError("Outlier membership outside original family universe")
    m = members.copy()
    for screen in MODALITIES:
        for suffix in ("scored", "flagged"):
            m[screen + "_" + suffix] = booleans(m[screen + "_" + suffix])
        if (m[screen + "_flagged"] & ~m[screen + "_scored"]).any():
            raise ValueError("Unscored membership cannot be flagged")
    m["any_scored"] = m[[s + "_scored" for s in MODALITIES]].any(axis=1)
    m["jointly_scored"] = m[[s + "_scored" for s in MODALITIES]].all(axis=1)
    domains = m.groupby(["orthogroup", "domain"])[
        [s + "_flagged" for s in MODALITIES] + ["jointly_scored", "any_scored"]
    ].any()
    domains["unflagged_domain"] = domains.jointly_scored & ~domains[
        [s + "_flagged" for s in MODALITIES]
    ].any(axis=1)
    keys = [s + "_flagged" for s in MODALITIES] + ["unflagged_domain"]
    grouped = domains.groupby("orthogroup")[keys + ["any_scored"]].any()
    frame = ogs[["orthogroup", "cohort"]].merge(
        grouped, on="orthogroup", how="left", validate="one_to_one"
    )
    for k in keys + ["any_scored"]:
        frame[k] = frame[k].fillna(False).astype(bool)
    if (frame.any_scored & ~frame.cohort.eq("gate_passed")).any():
        raise ValueError("Scored family outside passed domain gate")
    frame["pattern"] = frame[keys].astype(int).astype(str).agg("".join, axis=1)
    frame["state"] = np.select(
        [
            frame.cohort.eq("outside_core"),
            frame.cohort.eq("excluded_oversized"),
            frame.cohort.eq("gate_excluded"),
            ~frame.any_scored,
            frame[keys[:3]].any(axis=1),
        ],
        ["not_eligible", "oversized", "gate_excluded", "passed_no_scores", "has_flags"],
        default="scored_no_flags",
    )
    if not frame.cohort.isin(
        ["outside_core", "excluded_oversized", "gate_excluded", "gate_passed"]
    ).all():
        raise ValueError("Unknown family cohort")
    stats = dict(
        total=len(frame),
        states={k: int(v) for k, v in frame.state.value_counts().items()},
        patterns={k: int(v) for k, v in frame.pattern.value_counts().items()},
        set_sizes={k: int(frame[k].sum()) for k in keys},
        zero_pattern_states={
            k: int(v)
            for k, v in frame.loc[frame.pattern.eq("0000"), "state"].value_counts().items()
        },
    )
    assert sum(stats["states"].values()) == sum(stats["patterns"].values()) == stats["total"]
    return stats, frame


def pair_patterns(pairs, records, config):
    pair_ids = [tuple(sorted((a, b))) for a, b in zip(pairs.acc_a, pairs.acc_b, strict=True)]
    if len(set(pair_ids)) != len(pair_ids) or pairs.acc_a.eq(pairs.acc_b).any():
        raise ValueError("Duplicate or self pair")
    if len({r["accession"] for r in records}) != len(records):
        raise ValueError("Duplicate cohort member")
    eligible = {
        r["accession"]: r
        for r in records
        if r["quality_pass"]
        and all(
            r["values"]["domain"].get(k) is not None and np.isfinite(r["values"]["domain"][k])
            for k in config["property_keys"]
        )
    }
    ids = sorted(eligible)
    ranks = {a: [] for a in ids}
    for k in config["property_keys"]:
        values = [eligible[a]["values"]["domain"][k] for a in ids]
        scaled = (
            (rankdata(values, method="average") - 1) / (len(ids) - 1)
            if len(ids) > 1
            else np.full(len(ids), 0.5)
        )
        for a, v in zip(ids, scaled, strict=True):
            ranks[a].append(v)
    result = pairs[pairs.acc_a.isin(ids) & pairs.acc_b.isin(ids)].copy()
    if result.empty:
        for key in ("divergent_properties", "retained_properties"):
            result[key] = pd.Series(dtype=bool)
        for key in (
            "property_rank_distance",
            "tree_distance",
            *[k + "_abs_difference" for k in config["property_keys"]],
        ):
            result[key] = pd.Series(dtype=float)
        result.attrs = {}
        return dict(
            eligible_members=len(ids),
            eligible_pairs=0,
            property_far_cutoff=None,
            property_close_cutoff=None,
            divergent_properties=0,
            retained_properties=0,
        ), result
    for column in ("shorter_identity", "tm_avg"):
        if not np.isfinite(result[column]).all() or not result[column].between(0, 1).all():
            raise ValueError("Invalid pair similarity")
    result["property_rank_distance"] = [
        float(np.abs(np.array(ranks[a]) - ranks[b]).mean())
        for a, b in zip(result.acc_a, result.acc_b, strict=True)
    ]
    for k in config["property_keys"]:
        result[k + "_abs_difference"] = [
            abs(eligible[a]["values"]["domain"][k] - eligible[b]["values"]["domain"][k])
            for a, b in zip(result.acc_a, result.acc_b, strict=True)
        ]
    far = float(result.property_rank_distance.quantile(config["property_far_quantile"]))
    close = float(result.property_rank_distance.quantile(config["property_close_quantile"]))
    result["divergent_properties"] = (
        (result.shorter_identity >= config["similar_sequence_min"])
        & (result.tm_avg >= config["similar_structure_min"])
        & (result.property_rank_distance >= far)
        & (result.property_rank_distance > 0)
    )
    result["retained_properties"] = (
        (result.shorter_identity <= config["divergent_sequence_max"])
        & (result.tm_avg >= config["similar_structure_min"])
        & (result.property_rank_distance <= close)
    )
    result["tree_distance"] = (
        [
            float(pairs.attrs["distances"].loc[a, b])
            for a, b in zip(result.acc_a, result.acc_b, strict=True)
        ]
        if "distances" in pairs.attrs
        else np.nan
    )
    result.attrs = {}
    stats = dict(
        eligible_members=len(ids),
        eligible_pairs=len(result),
        property_far_cutoff=far,
        property_close_cutoff=close,
        divergent_properties=int(result.divergent_properties.sum()),
        retained_properties=int(result.retained_properties.sum()),
    )
    return stats, result


def analyze(root):
    config = json.loads((root / "config/downstream.json").read_text())
    if (
        config["schema_version"] != 1
        or not config["property_keys"]
        or len(set(config["property_keys"])) != len(config["property_keys"])
    ):
        raise ValueError("Invalid downstream configuration")
    for key in (
        "similar_sequence_min",
        "divergent_sequence_max",
        "similar_structure_min",
        "property_far_quantile",
        "property_close_quantile",
    ):
        if not 0 <= config[key] <= 1:
            raise ValueError("Downstream thresholds must be between zero and one")
    if (
        config["divergent_sequence_max"] >= config["similar_sequence_min"]
        or config["property_close_quantile"] >= config["property_far_quantile"]
    ):
        raise ValueError("Downstream contrast and retention thresholds overlap")
    if (
        not isinstance(config["maximum_examples_per_pattern"], int)
        or config["maximum_examples_per_pattern"] < 1
    ):
        raise ValueError("At least one example per pattern is required")
    ogs = pd.read_csv(root / "exports/og-ledger.csv.gz")
    members = pd.read_csv(root / "exports/outlier-memberships.csv.gz")
    families, family_ledger = family_states(ogs, members)
    cohort = json.loads((root / "exports/case-all-cohort.json").read_text())
    validate(cohort)
    sources = CaseSources(root)
    cases = []
    tables = []
    for dataset in cohort["datasets"]:
        og, domain = dataset["og"], dataset["domain"]
        paths = {
            k: sources.existing(sources.data["objects"][f"{k}:{og}:{domain}"])
            for k in ("tm_pairs", "distances")
        }
        pairs = pd.read_csv(paths["tm_pairs"], float_precision="round_trip")
        if not pairs.orthogroup.eq(og).all() or not pairs.domain_label.eq(domain).all():
            raise ValueError("Pair table has wrong cohort context")
        from aspergillus_bioutility.lib.tm_scores import pairwise_similarity
        from Bio import SeqIO

        alignment_path = sources.existing(sources.data["objects"][f"alignment:{og}:{domain}"])
        alignment = {r.id: str(r.seq) for r in SeqIO.parse(alignment_path, "fasta")}
        for row in pairs.itertuples():
            calculated = pairwise_similarity(alignment[row.acc_a], alignment[row.acc_b])
            if not np.isclose(
                calculated["shorter_identity"], row.shorter_identity, rtol=1e-10, atol=1e-10
            ):
                raise ValueError("Pair identity differs from saved domain alignment")
        pairs.attrs["distances"] = pd.read_csv(
            paths["distances"], index_col=0, float_precision="round_trip"
        )
        summary, table = pair_patterns(pairs, dataset["records"], config)
        summary.update(og=og, domain=domain, source_pairs=len(pairs), examples={}, sensitivity=[])
        for cutoff in (0.7, 0.8, 0.9):
            summary["sensitivity"].append(
                dict(
                    tm_min=cutoff,
                    divergent_properties=int(
                        (
                            (table.shorter_identity >= config["similar_sequence_min"])
                            & (table.tm_avg >= cutoff)
                            & (table.property_rank_distance >= summary["property_far_cutoff"])
                            & (table.property_rank_distance > 0)
                        ).sum()
                    )
                    if len(table)
                    else 0,
                    retained_properties=int(
                        (
                            (table.shorter_identity <= config["divergent_sequence_max"])
                            & (table.tm_avg >= cutoff)
                            & (table.property_rank_distance <= summary["property_close_cutoff"])
                        ).sum()
                    )
                    if len(table)
                    else 0,
                )
            )
        for key in ("divergent_properties", "retained_properties"):
            chosen = (
                table[table[key]]
                .sort_values(
                    ["property_rank_distance", "shorter_identity", "acc_a", "acc_b"],
                    ascending=[key == "retained_properties", True, True, True],
                )
                .head(config["maximum_examples_per_pattern"])
            )
            summary["examples"][key] = chosen[
                [
                    "acc_a",
                    "acc_b",
                    "shorter_identity",
                    "tm_avg",
                    "property_rank_distance",
                    "tree_distance",
                    *[k + "_abs_difference" for k in config["property_keys"]],
                ]
            ].to_dict("records")
        cases.append(summary)
        tables.append(table)
    ledger = pd.concat(tables, ignore_index=True)
    outputs = {"family-states.csv.gz": family_ledger, "case-pair-patterns.csv.gz": ledger}
    for name, table in outputs.items():
        (root / "exports" / name).write_bytes(
            gzip.compress(table.to_csv(index=False, lineterminator="\n").encode(), mtime=0)
        )
    stats = dict(
        schema_version=1,
        families=families,
        cases=cases,
        observation_summary=summarize(members, ledger, config),
        rules=config,
        units=dict(
            families=(
                "Every original OG, once. A flag set requires a flagged member-domain. "
                "The unflagged-domain set requires a domain group with at least one "
                "jointly scored member and no recorded flag in any member. Missing "
                "scores are not negative tests. Sets can refer to different domains "
                "or proteins; they do not imply same-protein agreement."
            ),
            pairs=(
                "Within the four previously selected exact-domain cohorts, pairs of "
                "quality-checked members with all six finite properties. Shared "
                "proteins make pairs non-independent. No p-values or cohort-wide "
                "prevalence."
            ),
            distance=(
                "Mean absolute difference in six domain-property midrank "
                "percentiles divided by 100; ties averaged, no imputation. Cutoffs "
                "are within-case pair quantiles; raw differences are exported."
            ),
            interpretation=(
                "Exploratory cross-level patterns, not demonstrated discrete "
                "function or functional conservation/convergence. Selection and "
                "thresholds are descriptive; family ancestry alone cannot establish "
                "convergence."
            ),
        ),
        inputs={
            name: sha256(root / name)
            for name in [
                "config/downstream.json",
                "exports/og-ledger.csv.gz",
                "exports/outlier-memberships.csv.gz",
                "exports/case-all-cohort.json",
                "manifests/case_sources.json",
            ]
        },
    )
    write_json(root / "stats/downstream.json", stats)
    return stats, ledger, list(outputs)
