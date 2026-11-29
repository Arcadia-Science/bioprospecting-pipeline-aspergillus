"""Bounded opposite-direction search inside the three checked pair cohorts."""

from __future__ import annotations
import gzip
import json

import numpy as np
import pandas as pd
from asp_core.artifacts import sha256
from aspergillus_bioutility.lib.structure_properties import _KD

from .case_sources import explorer_module
from .cohort import configuration as cohort_configuration
from .pair_sources import PairBundle, PairSources
from .pairs import check_pair, group_comparisons
from .pairs import configuration as pair_configuration
from .sources import write_json


def context_pool(sources, examples, config):
    """All eligible pairs in the three preselected contexts, not the whole run."""
    cfg = cohort_configuration(sources.root)
    tables, cohorts = [], []
    for ex in examples:
        og, domain = ex["og"], ex["domain"]
        data = explorer_module().prepare(
            PairBundle(sources, og, domain, ()), domain, sources.root / "cache/pair-properties"
        )
        records = {r["accession"]: r for r in data["records"] if not r["full_length_outlier"]}
        _, summary, pairs = group_comparisons(sources, og, domain)
        keep = pairs.shorter_identity.ge(cfg["similar_sequence_min"]) & pairs.tm_avg.ge(
            cfg["similar_structure_min"]
        )
        for metric, row in summary.items():
            keep &= pairs[metric + "_distance"].le(row["close_cutoff"])
        keep &= pairs.acc_a.isin(records) & pairs.acc_b.isin(records)
        selected = pairs.loc[keep].copy()
        key = config["rank_property"]
        selected["full_abs_difference"] = [
            abs(records[a]["values"]["full"][key] - records[b]["values"]["full"][key])
            for a, b in zip(selected.acc_a, selected.acc_b, strict=True)
        ]
        selected["amplification"] = selected.full_abs_difference - selected[key + "_abs_difference"]
        selected["og"], selected["domain"], selected["pattern"] = og, domain, "context_contrast"
        tables.append(selected)
        cohorts.append(
            dict(
                og=og, domain=domain, eligible_pairs=len(pairs), similar_domain_pairs=len(selected)
            )
        )
    pool = pd.concat(tables, ignore_index=True)
    pool[["acc_a", "acc_b"]] = np.sort(pool[["acc_a", "acc_b"]].to_numpy(), axis=1)
    pool = (
        pool[pool.amplification.gt(0)]
        .sort_values(
            ["amplification", "og", "domain", "acc_a", "acc_b"],
            ascending=[False, True, True, True, True],
        )
        .reset_index(drop=True)
    )
    return pool, cohorts


def outside_domain(record):
    seq = record["sequence"]
    start, end = record["start"], record["end"]
    outside = seq[: start - 1] + seq[end:]
    n = end - start + 1
    mean = float(np.mean([_KD[a] for a in outside])) if outside else None
    domain = record["values"]["domain"]["gravy_kyte_doolittle"]
    full = record["values"]["full"]["gravy_kyte_doolittle"]
    reconstructed = (n * domain + (len(outside) * mean if outside else 0)) / len(seq)
    if not np.isclose(reconstructed, full, rtol=1e-10, atol=1e-12):
        raise ValueError("Domain/outside composition does not reconstruct full GRAVY")
    return dict(
        residues=len(outside),
        fraction=len(outside) / len(seq),
        gravy=mean,
        reconstructed_full_gravy=reconstructed,
        mean_plddt=(
            len(seq) * record["confidence"]["full_mean_plddt"]
            - n * record["confidence"]["domain_mean_plddt"]
        )
        / len(outside)
        if outside
        else None,
    )


def analyze_context(root, base_examples, client=None):
    cfg = json.loads((root / "config/context.json").read_text())
    if (
        cfg["schema_version"] != 1
        or cfg["rank_property"] != "gravy_kyte_doolittle"
        or cfg["scope"] != "three_selected_pair_cohorts"
        or not isinstance(cfg["maximum_attempts"], int)
        or cfg["maximum_attempts"] < 1
    ):
        raise ValueError("Invalid context search configuration")
    sources = PairSources(root, client, stage="context")
    parent = json.loads((root / "manifests/pair_sources.json").read_text())
    expected = {(r["role"], r["og"], r["domain"]) for r in parent["selection"]}
    if {(r["role"], r["og"], r["domain"]) for r in base_examples} != expected:
        raise ValueError("Context search cohorts differ from the frozen parent selection")
    if len(base_examples) != 3 or len({(e["og"], e["domain"]) for e in base_examples}) != 3:
        raise ValueError("Context search requires the three distinct checked cohorts")
    pool, cohorts = context_pool(sources, base_examples, cfg)
    attempts = []
    for i, row in pool.iloc[: cfg["maximum_attempts"]].iterrows():
        ex = check_pair(sources, row.to_dict(), pair_configuration(root))
        attempt = dict(
            rank=int(i + 1),
            og=row.og,
            domain=row.domain,
            acc_a=row.acc_a,
            acc_b=row.acc_b,
            amplification=float(row.amplification),
            reasons=ex["reasons"],
        )
        attempts.append(attempt)
        print(
            f"context contrast #{i+1}: {row.og}/{row.domain}: {ex['reasons'] or 'Selected'}",
            flush=True,
        )
        if ex["reasons"]:
            continue
        ex.update(
            role="context_contrast",
            pattern="context_contrast",
            selection_rank=int(i + 1),
            amplification=float(row.amplification),
        )
        for r in ex["records"]:
            r["outside_domain"] = outside_domain(r)
        break
    else:
        raise ValueError("No opposite-direction pair passed the declared checks")
    sources.freeze([{k: v for k, v in attempts[-1].items() if k != "reasons"}])
    stats = dict(
        schema_version=1,
        rules=cfg,
        cohorts=cohorts,
        candidate_pairs=len(pool),
        attempts=attempts,
        example=json.loads(json.dumps(ex)),
        inputs=dict(
            source_lock=sha256(root / "manifests/context_sources.json"),
            pair_source_lock=sha256(root / "manifests/pair_sources.json"),
        ),
    )
    for r in stats["example"]["records"]:
        import hashlib

        r["full_length"] = len(r["sequence"])
        r["sequence_sha256"] = hashlib.sha256(r.pop("sequence").encode()).hexdigest()
        r.pop("stats", None)
    del stats["example"]["alignment"]
    write_json(root / "stats/context.json", stats)
    write_json(root / "exports/context-checked-example.json", ex)
    for scope in ("domain", "full"):
        text = "".join(
            f">{ex['og']}|{ex['domain']}|{r['accession']}|{scope}\n"
            + (r["sequence"][r["start"] - 1 : r["end"]] if scope == "domain" else r["sequence"])
            + "\n"
            for r in ex["records"]
        )
        (root / "exports" / f"context-checked-{scope}.fasta").write_text(text)
    rows = [
        dict(
            accession=r["accession"],
            og=ex["og"],
            domain=ex["domain"],
            start=r["start"],
            end=r["end"],
            **{
                f"{scope}_{k}": v
                for scope, values in r["values"].items()
                for k, v in values.items()
            },
            **r["confidence"],
            **{f"outside_{k}": v for k, v in r["outside_domain"].items()},
        )
        for r in ex["records"]
    ]
    (root / "exports/context-checked-properties.csv.gz").write_bytes(
        gzip.compress(pd.DataFrame(rows).to_csv(index=False, lineterminator="\n").encode(), mtime=0)
    )
    return (
        stats,
        ex,
        [
            "context-checked-example.json",
            "context-checked-domain.fasta",
            "context-checked-full.fasta",
            "context-checked-properties.csv.gz",
        ],
    )
