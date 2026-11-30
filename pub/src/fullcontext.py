"""Run-wide domain versus full-protein sequence properties for the cohort groups.

Uses the run-wide cohort member rules, the original NovelTree FASTAs and the saved
domain spans. Every domain slice must reproduce the saved domain value before the
full-protein value is used. Descriptive; no significance tests or functional claims.
"""

from __future__ import annotations
import gzip
import json
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from asp_core.artifacts import sha256
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.stats import rankdata, spearmanr

from . import cohort_sources, coverage_sources, fullcontext_sources
from .cohort import configuration as cohort_configuration
from .cohort import members
from .outliers import quantiles
from .sources import cache_path, verify, write_json

PROPERTIES = ("gravy_kyte_doolittle", "isoelectric_point")
STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
MIN_LENGTH = 10  # matches the pipeline's ProtParam minimum


def configuration(root):
    cfg = json.loads((root / "config/fullcontext.json").read_text())
    bins = cfg["coverage_bins"]
    if (
        cfg["schema_version"] != 1
        or cfg["scope"] != "run_wide_cohort_groups"
        or cfg["properties"] != list(PROPERTIES)
        or not 0 < cfg["tail_fraction"] < 0.5
        or cfg["minimum_members"] < 3
        or bins != sorted(bins)
        or bins[0] != 0
        or bins[-1] <= 1
    ):
        raise ValueError("Invalid full-context configuration")
    return cfg


def clean(sequence):
    """The pipeline's cleaning rule: uppercase, drop gaps/stops and non-standard residues."""
    sequence = sequence.upper().replace("-", "").replace(".", "").replace("*", "")
    return "".join(a for a in sequence if a in STANDARD_AA)


def sequence_values(sequence):
    sequence = clean(sequence)
    if len(sequence) < MIN_LENGTH:
        return None
    analysis = ProteinAnalysis(sequence)
    return {
        "gravy_kyte_doolittle": analysis.gravy(),
        "isoelectric_point": analysis.isoelectric_point(),
    }


def read_fasta(path):
    result = {}
    for record in SeqIO.parse(path, "fasta"):
        accession = record.id.split("|")[1] if "|" in record.id else record.id
        if accession in result:
            raise ValueError("Duplicate FASTA accession")
        result[accession] = str(record.seq)
    return result


def percentiles(values):
    if len(values) < 2:
        raise ValueError("Percentiles need at least two members")
    return (rankdata(values, method="average") - 1) / (len(values) - 1)


def length_bounds(lengths, cfg):
    mean, sd = float(np.mean(lengths)), float(np.std(lengths, ddof=1))
    margin = cfg["length_warning_sd"] * sd + cfg["length_warning_residues"]
    return round(mean - margin, 1), round(mean + margin, 1)


def gap_summary(domain, full, tolerance):
    """All within-group pairs: change in absolute gap from domain to full protein."""
    a, b = np.triu_indices(len(domain), k=1)
    change = np.abs(full[a] - full[b]) - np.abs(domain[a] - domain[b])
    return dict(
        pairs=len(change),
        smaller=int((change < -tolerance).sum()),
        tied=int((np.abs(change) <= tolerance).sum()),
        larger=int((change > tolerance).sum()),
        median_change=float(np.median(change)),
    )


def analyze_group(eligible, sequences, flagged, cfg):
    """Return exclusion counts, per-member rows and per-property summaries."""
    counts = Counter(eligible_members=len(eligible))
    rows = []
    for accession, item in eligible.iterrows():
        if accession not in sequences:
            counts["missing_full_sequence"] += 1
            continue
        start, end = (int(x) for x in item.protein_id.rsplit("|", 1)[1].split("-"))
        full_raw = sequences[accession]
        if end > len(full_raw):
            counts["span_beyond_sequence"] += 1
            continue
        domain_values = sequence_values(full_raw[start - 1 : end])
        full_values = sequence_values(full_raw)
        if domain_values is None or full_values is None:
            counts["too_short"] += 1
            continue
        if any(
            abs(domain_values[k] - float(item[k])) > cfg["parity_tolerance"] for k in PROPERTIES
        ):
            counts["domain_parity_failed"] += 1
            continue
        rows.append(
            dict(
                accession=accession,
                domain_length=end - start + 1,
                full_length=len(full_raw),
                coverage=(end - start + 1) / len(full_raw),
                physchem_flag=accession in flagged,
                **{f"domain_{k}": float(item[k]) for k in PROPERTIES},
                **{f"full_{k}": full_values[k] for k in PROPERTIES},
            )
        )
    table = pd.DataFrame(rows)
    if len(table) >= 2:
        low, high = length_bounds(table.full_length.to_numpy(float), cfg)
        warned = ~table.full_length.between(low, high)
        counts["full_length_warning"] = int(warned.sum())
        table = table.loc[~warned].reset_index(drop=True)
    counts["members_after_exclusions"] = len(table)
    if len(table) < cfg["minimum_members"]:
        return dict(counts), None, None
    tail = cfg["tail_fraction"]
    summary = dict(median_coverage=float(table.coverage.median()))
    for k in PROPERTIES:
        domain, full = table[f"domain_{k}"].to_numpy(float), table[f"full_{k}"].to_numpy(float)
        table[f"domain_{k}_percentile"] = pd_ = percentiles(domain)
        table[f"full_{k}_percentile"] = pf = percentiles(full)
        constant = np.ptp(domain) == 0 or np.ptp(full) == 0
        in_tail = (pd_ <= tail) | (pd_ >= 1 - tail)
        kept = ((pd_ <= tail) & (pf <= tail)) | ((pd_ >= 1 - tail) & (pf >= 1 - tail))
        table[f"{k}_domain_tail"] = in_tail
        table[f"{k}_tail_retained"] = in_tail & kept
        summary[k] = dict(
            spearman=None if constant else float(spearmanr(domain, full).statistic),
            domain_tail_members=int(in_tail.sum()),
            tail_retained=int((in_tail & kept).sum()),
            gaps=gap_summary(domain, full, cfg["numerical_tolerance"]),
        )
    return dict(counts), summary, table


def contexts(root):
    """Exact-domain contexts with the same frozen inputs the cohort comparison uses."""
    _, records = cohort_sources.read_lock(root)
    _, coverage_records = coverage_sources.read_lock(root)
    coverage = {(r["kind"], r["og"]): r for r in coverage_records}
    by_og = defaultdict(dict)
    for r in records:
        if r["kind"] == "properties":
            by_og[r["og"]][r["domain"]] = r
    return by_og, coverage


def binned(values, weights_true, weights_total, bins):
    edges = np.asarray(bins, dtype=float)
    labels = [f"{edges[i]:g}-{min(edges[i + 1], 1):g}" for i in range(len(edges) - 1)]
    index = np.digitize(values, edges[1:-1], right=False)
    rows = []
    for i, label in enumerate(labels):
        mask = index == i
        total = int(np.asarray(weights_total)[mask].sum())
        rows.append(
            dict(
                bin=label,
                total=total,
                retained=int(np.asarray(weights_true)[mask].sum()),
                fraction=float(np.asarray(weights_true)[mask].sum() / total) if total else None,
            )
        )
    return rows


def analyze(root):
    cfg = configuration(root)
    cohort_cfg = cohort_configuration(root)
    _, fasta_records = fullcontext_sources.read_lock(root)
    fastas = {r["og"]: r for r in fasta_records}
    by_og, coverage = contexts(root)
    groups, member_frames = [], []
    for index, og in enumerate(sorted(by_og)):
        frames = {}
        for kind in ("manifest", "physchem", "structural"):
            r = coverage.get((kind, og))
            if r:
                path = cache_path(root, r)
                verify(path, r)
                frames[kind] = pd.read_csv(
                    path, sep="\t" if kind == "manifest" else ",", float_precision="round_trip"
                )
        fasta = cache_path(root, fastas[og])
        verify(fasta, fastas[og])
        sequences = read_fasta(fasta)
        for domain, record in sorted(by_og[og].items()):
            row = dict(og=og, domain=domain)
            if len(frames) != 3:
                row["status"] = "missing_eligibility_table"
                groups.append(row)
                continue
            raw_path = cache_path(root, record)
            verify(raw_path, record)
            raw = pd.read_csv(raw_path, sep="\t", float_precision="round_trip")
            eligible, _ = members(raw, **frames, og=og, domain=domain, cfg=cohort_cfg)
            phys = frames["physchem"]
            phys = phys.loc[phys.domain.eq(domain)]
            flagged = set(
                phys.loc[phys.physchem_peripherality_z >= cfg["flag_threshold"], "parent_protein"]
            )
            counts, summary, table = analyze_group(eligible, sequences, flagged, cfg)
            row.update(counts)
            if summary is None:
                row["status"] = "too_few_members"
            else:
                row["status"] = "analyzed"
                row.update(summary)
                table.insert(0, "domain", domain)
                table.insert(0, "og", og)
                member_frames.append(table)
            groups.append(row)
        if (index + 1) % 1000 == 0:
            print(f"Full-context {index + 1:,}/{len(by_og):,} OGs", flush=True)
    analyzed = [g for g in groups if g["status"] == "analyzed"]
    if not member_frames:
        raise ValueError("No domain groups remain after full-context eligibility checks")
    allm = pd.concat(member_frames, ignore_index=True)
    stats = dict(
        schema_version=1,
        rules=cfg,
        inputs=dict(
            fullcontext_sources=sha256(root / fullcontext_sources.LOCK),
            cohort_sources=sha256(root / "manifests/cohort_sources.json"),
            coverage_sources=sha256(root / "manifests/coverage_sources.json"),
            cohort_config=sha256(root / "config/cohort.json"),
        ),
        statuses=dict(Counter(g["status"] for g in groups)),
        exclusions={
            k: sum(g.get(k, 0) for g in groups)
            for k in (
                "eligible_members",
                "missing_full_sequence",
                "span_beyond_sequence",
                "too_short",
                "domain_parity_failed",
                "full_length_warning",
                "members_after_exclusions",
            )
        },
        analyzed=dict(
            groups=len(analyzed),
            ogs=len({g["og"] for g in analyzed}),
            members=len(allm),
            physchem_flagged_members=int(allm.physchem_flag.sum()),
            member_coverage=quantiles(allm.coverage),
            group_median_coverage=quantiles([g["median_coverage"] for g in analyzed]),
        ),
        properties={},
    )
    for k in PROPERTIES:
        rho = np.array(
            [g[k]["spearman"] for g in analyzed if g[k]["spearman"] is not None], dtype=float
        )
        cov = np.array(
            [g["median_coverage"] for g in analyzed if g[k]["spearman"] is not None], dtype=float
        )
        edges = np.asarray(cfg["coverage_bins"], dtype=float)
        idx = np.digitize(cov, edges[1:-1])
        by_bin = []
        for i in range(len(edges) - 1):
            values = rho[idx == i]
            by_bin.append(
                dict(
                    bin=f"{edges[i]:g}-{min(edges[i + 1], 1):g}",
                    groups=int(len(values)),
                    spearman=quantiles(values),
                )
            )
        gaps = Counter()
        for g in analyzed:
            gaps.update({x: g[k]["gaps"][x] for x in ("pairs", "smaller", "tied", "larger")})
        tail_all = allm[f"{k}_domain_tail"].to_numpy(bool)
        kept = allm[f"{k}_tail_retained"].to_numpy(bool)
        flag = allm.physchem_flag.to_numpy(bool)
        stats["properties"][k] = dict(
            evaluable_groups=int(len(rho)),
            constant_groups=len(analyzed) - int(len(rho)),
            spearman=quantiles(rho),
            spearman_below_half=int((rho < 0.5).sum()),
            spearman_by_coverage=by_bin,
            tail=dict(
                members=int(tail_all.sum()),
                retained=int((tail_all & kept).sum()),
                fraction=float((tail_all & kept).sum() / tail_all.sum())
                if tail_all.any()
                else None,
                flagged_members=int((tail_all & flag).sum()),
                flagged_retained=int((tail_all & kept & flag).sum()),
                flagged_fraction=float((tail_all & kept & flag).sum() / (tail_all & flag).sum())
                if (tail_all & flag).any()
                else None,
                by_member_coverage=binned(
                    allm.coverage.to_numpy(float)[tail_all],
                    kept[tail_all],
                    np.ones(int(tail_all.sum())),
                    cfg["coverage_bins"],
                ),
            ),
            gaps=dict(
                **gaps,
                larger_fraction=gaps["larger"] / gaps["pairs"],
                smaller_fraction=gaps["smaller"] / gaps["pairs"],
                group_median_change=quantiles([g[k]["gaps"]["median_change"] for g in analyzed]),
            ),
        )
    exports = ["fullcontext-groups.jsonl.gz", "fullcontext-members.csv.gz"]
    (root / "exports").mkdir(parents=True, exist_ok=True)
    (root / "exports" / exports[0]).write_bytes(
        gzip.compress(
            "".join(json.dumps(g, sort_keys=True, allow_nan=False) + "\n" for g in groups).encode(),
            mtime=0,
        )
    )
    (root / "exports" / exports[1]).write_bytes(
        gzip.compress(allm.to_csv(index=False, lineterminator="\n").encode(), mtime=0)
    )
    write_json(root / "stats/fullcontext.json", stats)
    return stats, groups, allm, exports
