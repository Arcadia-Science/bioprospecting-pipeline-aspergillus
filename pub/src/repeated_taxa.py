"""Audit agreement and sampling sensitivity with the saved assignments held fixed."""

from __future__ import annotations
import itertools
import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from asp_core.artifacts import sha256

from .audit import boolean, integer, table
from .coverage import base_domain, manifest_rows, members_by_species
from .coverage_sources import read_lock as coverage_lock
from .outliers import MODALITIES, booleans, quantiles
from .sources import cache_path, offline_inputs, offline_noveltree, verify, write_json

PROPERTIES = (
    "domain_gravy_kyte_doolittle",
    "domain_isoelectric_point",
    "full_gravy_kyte_doolittle",
    "full_isoelectric_point",
)
GROUP = ["og", "domain"]
LENGTH_MEASURES = ("full_length", "domain_length", "flank_length")
PROPERTY_TAIL_QUANTILE = 0.95
LENGTH_DIFFERENCE = 10
EXPORTS = tuple(
    f"repeated-taxa-{name}.csv.gz" for name in ("coverage", "agreement", "structural-pilot")
)


def checked_export(root, manifest, name, digest_key=None):
    record = json.loads((root / f"manifests/{manifest}_figures.json").read_text())
    digest = record[digest_key] if digest_key else record["exports"][name]
    path = root / "exports" / name
    if sha256(path) != digest:
        raise ValueError(f"Saved publication export differs from its manifest: {name}")
    return path


def taxon_groups(proteomes, excluded=()):
    groups = defaultdict(list)
    for label, record in sorted(proteomes.items()):
        if label not in excluded:
            groups[record["identity"]].append(label)
    for taxon, labels in groups.items():
        if len({proteomes[label]["section"] for label in labels}) != 1:
            raise ValueError(f"Assemblies assigned to different sections for {taxon}")
    return dict(sorted(groups.items()))


def representative_schedule(proteomes, excluded=()):
    """Enumerate the choices of one representative for every resolved taxon."""
    groups = taxon_groups(proteomes, excluded)
    labels = sorted(proteomes)
    index = {label: i for i, label in enumerate(labels)}
    choices = list(itertools.product(*groups.values()))
    keep = np.zeros((len(choices), len(labels)), dtype=bool)
    for row, kept in zip(keep, choices, strict=True):
        row[[index[label] for label in kept]] = True
    return keep


def matched_controls(keep, baseline, sections, rng):
    """Draw the same number of removals separately within each section and trial."""
    controls = np.broadcast_to(baseline, keep.shape).copy()
    section_indices = defaultdict(list)
    for i, section in enumerate(sections):
        if baseline[i]:
            section_indices[section].append(i)
    for row, expected in zip(controls, keep, strict=True):
        for indices in section_indices.values():
            remove = len(indices) - int(expected[indices].sum())
            row[rng.choice(indices, size=remove, replace=False)] = False
    return controls


def read_carriers(root, index, members, labels, records, repeats, gate):
    """Count unambiguous parent carriers, deduplicated across copies for each base domain."""
    pinned = {(r["kind"], r["og"]): r for r in records}
    carriers, boundaries, ogs = [], [], []
    trial_groups = {}
    exact_counts = Counter()
    assigned_assemblies = set()
    unique_flags = set()
    candidate_pairs = {}
    repeated_sets = tuple(map(set, repeats.values()))
    for og, summary in sorted(index.items()):
        record = pinned.get(("manifest", og))
        path = cache_path(root, record) if record else None
        if record:
            verify(path, record)
        manifest = manifest_rows(path, og)
        if len(manifest) != integer(summary["n_domain_rows"], og):
            raise ValueError(f"Assignment counts disagree with the saved summary for {og}")

        bases = defaultdict(set)
        copies = defaultdict(list)
        parent_base_counts = Counter((acc, base_domain(domain)) for acc, domain in manifest)
        for (acc, domain), row in manifest.items():
            assigned_assemblies.add(members[og][acc])
            if not row["ambiguous"]:
                bases[base_domain(domain)].add(acc)
                copies[domain].append(acc)
        passes = max(map(len, bases.values()), default=0) >= gate
        if passes != boolean(summary["gate_open"]):
            raise ValueError(f"Saved gate does not replay for {og}")
        if bases:
            boundaries.append(len(carriers))
            ogs.append(og)
            for group in bases.values():
                counts = Counter(members[og][acc] for acc in group)
                carriers.append([counts[label] for label in labels])

        for domain, accessions in copies.items():
            counts = Counter(members[og][acc] for acc in accessions)
            represented = set(counts)
            exact_counts["with_unambiguous_assignment"] += 1
            repeat_present = any(len(repeated & represented) >= 2 for repeated in repeated_sets)
            if not repeat_present:
                continue
            exact_counts["with_confirmed_repeated_species"] += 1
            exact_counts["with_confirmed_repeated_species_in_gate_passed_family"] += passes
            trial_groups[og, domain] = len(accessions)
            if not passes:
                continue
            eligible = {acc for acc in accessions if counts[members[og][acc]] == 1}
            candidate_pairs[og, domain] = {
                acc: (manifest[acc, domain]["start"], manifest[acc, domain]["end"])
                for acc in eligible
            }
            base = base_domain(domain)
            unique_flags.update(
                (og, base, acc) for acc in eligible if parent_base_counts[acc, base] == 1
            )
    return (
        np.asarray(carriers, dtype=np.int16),
        np.asarray(boundaries, dtype=int),
        ogs,
        dict(exact_counts),
        candidate_pairs,
        unique_flags,
        trial_groups,
        assigned_assemblies,
    )


def retained_coverage(carriers, boundaries, keep, gate):
    """Return gate counts per trial without modifying assignments or trees."""
    eligible = carriers @ keep.T.astype(np.int16) >= gate
    return pd.DataFrame(
        {
            "proteomes": keep.sum(axis=1),
            "gate_passing_base_groups": eligible.sum(axis=0),
            "gate_passing_orthogroups": np.logical_or.reduceat(eligible, boundaries).sum(axis=0),
        }
    )


def describe_trials(frame):
    return {
        str(column): {
            "min": int(frame[column].min()),
            "median": float(frame[column].median()),
            "max": int(frame[column].max()),
        }
        for column in frame
    }


def length_differences(pairs):
    """Count length changes above each species' upper property-gap quantile."""
    results = {}
    for prop in PROPERTIES:
        cutoff = pairs.groupby("taxon")[prop].transform("quantile", q=PROPERTY_TAIL_QUANTILE)
        tail = pairs[prop].gt(cutoff)
        results[prop] = {
            name: {
                "pairs": int(mask.sum()),
                **{
                    key: int(pairs.loc[mask, key].ge(LENGTH_DIFFERENCE).sum())
                    for key in LENGTH_MEASURES
                },
            }
            for name, mask in (("upper_tail", tail), ("other", ~tail))
        }
    return results


def paired_agreement(members, flags, taxon, pairs, unique_flags, *, check_lengths=False):
    """Match within/between comparisons in the same exact-domain group and section."""
    eligible = members[members["proteome"].isin(taxon)]
    if not np.isfinite(eligible[list(PROPERTIES)].to_numpy(dtype=float)).all():
        raise ValueError("Full-context export contains nonfinite properties")
    grouped = eligible.groupby(GROUP)[list(PROPERTIES)]
    group_spans = grouped.max() - grouped.min()
    present = eligible[
        [
            (og, d) in pairs and acc in pairs[og, d]
            for og, d, acc in eligible[GROUP + ["accession"]].itertuples(index=False, name=None)
        ]
    ].copy()
    present["identity"] = present["proteome"].map(lambda label: taxon[label]["identity"])
    present["section"] = present["proteome"].map(lambda label: taxon[label]["section"])
    present["base"] = present.domain.map(base_domain)
    present = present.merge(
        flags.rename(columns={"orthogroup": "og", "domain": "base"}),
        on=["og", "base", "accession"],
        how="left",
        validate="many_to_one",
    )
    one_copy = np.array(
        [
            tuple(row) in unique_flags
            for row in present[["og", "base", "accession"]].itertuples(index=False, name=None)
        ]
    )
    counts = Counter()
    comparisons = Counter()
    section_counts = Counter()
    within_proteins, between_proteins, proteomes = set(), set(), set()
    taxon_counts = defaultdict(Counter)
    within_only_by_taxon = defaultdict(Counter)
    taxon_proteins = defaultdict(set)
    taxon_assemblies = defaultdict(set)
    taxon_effects = defaultdict(lambda: defaultdict(list))
    effects = {
        p: {"within": [], "between": [], "within_range": [], "group_range": [], "strata": []}
        for p in PROPERTIES
    }
    flag_counts = {m: {"within": Counter(), "between": Counter()} for m in MODALITIES}
    within_length_gaps = []
    present["flag_identity_resolved"] = one_copy
    for (og, domain, section), subset in present.groupby([*GROUP, "section"], sort=True):
        labels = subset.identity.to_numpy()
        a, b = np.triu_indices(len(labels), k=1)
        same = labels[a] == labels[b]
        if not same.any():
            continue
        if same.all():
            pair_count = int(same.sum())
            counts["within_only_strata"] += 1
            counts["within_only_pairs"] += pair_count
            within_only_by_taxon[labels[0]].update(groups=1, pairs=pair_count)
            continue
        counts["strata"] += 1
        comparisons[og, domain] += 1
        section_counts[section] += 1
        within_proteins.update(subset.accession.iloc[np.unique(np.r_[a[same], b[same]])])
        # Every member of a stratum with at least two species has a between-species partner.
        between_proteins.update(subset.accession)
        proteomes.update(subset.proteome)
        comparable = {"within": same, "between": ~same}
        for kind, mask in comparable.items():
            counts[f"{kind}_pairs"] += int(mask.sum())
        if check_lengths:
            starts, ends = np.asarray([pairs[og, domain][acc] for acc in subset.accession]).T
            if not (subset.domain_length.eq(ends - starts + 1) & subset.full_length.ge(ends)).all():
                raise ValueError(f"Saved full-protein or domain lengths disagree for {og}/{domain}")
            measures = subset[[*PROPERTIES, "full_length", "domain_length"]].assign(
                n_flank=starts - 1, c_flank=subset.full_length - ends
            )
            values = measures.to_numpy(dtype=float)
            gap = pd.DataFrame(np.abs(values[a[same]] - values[b[same]]), columns=measures.columns)
            gap["flank_length"] = gap[["n_flank", "c_flank"]].max(axis=1)
            within_length_gaps.append(gap.assign(taxon=labels[a[same]]))
        anchored = {}
        for identity in np.unique(labels[a[same]]):
            within = same & (labels[a] == identity)
            between = ~same & ((labels[a] == identity) | (labels[b] == identity))
            anchored[identity] = within, between
            taxon_members = subset.loc[labels == identity]
            taxon_proteins[identity].update(taxon_members.accession)
            taxon_assemblies[identity].update(taxon_members.proteome)
            taxon_counts[identity].update(
                strata=1,
                within_pairs=int(within.sum()),
                between_pair_contributions=int(between.sum()),
            )
        for prop, group_range in zip(PROPERTIES, group_spans.loc[(og, domain)], strict=True):
            values = subset[prop].to_numpy(dtype=float)
            gaps = np.abs(values[a] - values[b])
            for kind, mask in comparable.items():
                effects[prop][kind].append(float(np.median(gaps[mask])))
            effects[prop]["group_range"].append(float(group_range))
            effects[prop]["strata"].append((og, domain, section))
            spans = []
            for identity, (within, between) in anchored.items():
                span = float(gaps[within].max())
                spans.append(span)
                summary = taxon_effects[identity]
                summary[prop].append(float(np.median(gaps[within])))
                summary[prop + "_between"].append(float(np.median(gaps[between])))
                summary[prop + "_within_range"].append(span)
                summary[prop + "_group_range"].append(float(group_range))
            effects[prop]["within_range"].append(float(np.median(spans)))
        resolved = subset.flag_identity_resolved.to_numpy(dtype=bool)
        for modality in MODALITIES:
            scored = subset[f"{modality}_scored"].eq(True).to_numpy(dtype=bool)
            flagged = subset[f"{modality}_flagged"].eq(True).to_numpy(dtype=bool)
            joint = resolved[a] & resolved[b] & scored[a] & scored[b]
            if not (joint & same).any() or not (joint & ~same).any():
                continue
            for kind, mask in comparable.items():
                matched = joint & mask
                summary = flag_counts[modality][kind]
                summary["matched_strata"] += 1
                summary["jointly_scored"] += int(matched.sum())
                summary["both_flagged"] += int((matched & flagged[a] & flagged[b]).sum())
                summary["one_flagged"] += int((matched & (flagged[a] ^ flagged[b])).sum())
    counts["domain_groups"] = len(comparisons)
    counts["orthogroups"] = len({og for og, _ in comparisons})
    counts["within_proteins"] = len(within_proteins)
    counts["between_proteins"] = len(between_proteins)
    counts["proteomes"] = len(proteomes)
    matched_members = eligible.merge(
        pd.DataFrame(comparisons.keys(), columns=GROUP), on=GROUP, validate="many_to_one"
    )
    counts["whole_group_proteins"] = int(matched_members.accession.nunique())
    counts["whole_group_proteomes"] = int(matched_members.proteome.nunique())
    table_rows = []
    properties = {}
    for name, data in effects.items():
        a, b = data["within"], data["between"]
        difference = np.asarray(a) - np.asarray(b)
        properties[name] = {
            "within_stratum_median": quantiles(a),
            "between_stratum_median": quantiles(b),
            "within_minus_between": quantiles(difference),
            "within_smaller_strata": int((difference < 0).sum()),
            "within_species_range": quantiles(data["within_range"]),
            "whole_group_range": quantiles(data["group_range"]),
        }
        table_rows.extend(
            dict(
                og=og,
                domain=domain,
                section=section,
                property=name,
                within=within,
                between=between,
                within_range=within_range,
                group_range=group_range,
            )
            for (og, domain, section), within, between, within_range, group_range in zip(
                data["strata"], a, b, data["within_range"], data["group_range"], strict=True
            )
        )
    matched = pd.DataFrame(table_rows)
    if not matched.empty:
        by_og = matched.groupby(["property", "og"])[["within", "between"]].median()
        for name in PROPERTIES:
            matched_ogs = by_og.loc[name]
            properties[name]["equal_og_median_within"] = float(matched_ogs.within.median())
            properties[name]["equal_og_median_between"] = float(matched_ogs.between.median())
    stats = {
        "counts": counts,
        "strata_by_section": section_counts,
        "properties": properties,
        "flags": flag_counts,
        "within_only_by_taxon": within_only_by_taxon,
        "by_taxon": {
            identity: {
                **taxon_counts[identity],
                "within_proteins": len(taxon_proteins[identity]),
                "within_assemblies": len(taxon_assemblies[identity]),
                "within_medians": {p: float(np.median(data[p])) for p in PROPERTIES},
                "anchored_between_medians": {
                    p: float(np.median(data[p + "_between"])) for p in PROPERTIES
                },
                "within_ranges": {
                    p: float(np.median(data[p + "_within_range"])) for p in PROPERTIES
                },
                "whole_group_ranges": {
                    p: float(np.median(data[p + "_group_range"])) for p in PROPERTIES
                },
            }
            for identity, data in taxon_effects.items()
        },
    }
    if within_length_gaps:
        length_pairs = pd.concat(within_length_gaps, ignore_index=True)
        if len(length_pairs) != counts["within_pairs"]:
            raise ValueError(
                "Length comparison does not account for the matched within-species pairs"
            )
        stats["length_differences"] = {
            "property_gap_quantile": PROPERTY_TAIL_QUANTILE,
            "minimum_residues": LENGTH_DIFFERENCE,
            "properties": length_differences(length_pairs),
        }
    return stats, matched


def analyze(root: Path):
    from .repeated_taxa_pilot import structural_pilot

    config_path = root / "config/repeated_taxa.json"
    config = json.loads(config_path.read_text())
    if config["schema_version"] != 1 or not 1 <= config["pilot_trials"]:
        raise ValueError("Invalid repeated-taxa configuration")
    taxa_path = root / "config/species_annotations.json"
    proteomes = json.loads(taxa_path.read_text())["proteomes"]
    unresolved = config["unresolved_proteome"]
    if sorted(config["alternative_identities"]) != sorted(
        proteomes[unresolved]["identity"].split(" or ")
    ):
        raise ValueError("Unresolved alternatives disagree with the curated taxonomy records")
    labels = sorted(proteomes)
    sections = [proteomes[label]["section"] for label in labels]
    baseline = np.array([label != unresolved for label in labels])
    resolved = {name: proteomes[name] for name in labels if name != unresolved}
    groups = taxon_groups(resolved)
    repeats = {name: group for name, group in groups.items() if len(group) >= 2}
    if not repeats:
        raise ValueError("No confirmed repeated taxa")

    _, _, base = offline_inputs(root)
    if set(proteomes) != set(table(base["samples"], "species")):
        raise ValueError("Curated taxonomy and validated sample sheet disagree")
    _, _, novel = offline_noveltree(root)
    index = table(base["domains"])
    members = members_by_species(novel["memberships"], set(index))
    rules = yaml.safe_load(base["pipeline_config"].read_text())
    gate = rules["run"]["gating"]["min_domain_members"]
    _, coverage = coverage_lock(root)
    (
        carriers,
        boundaries,
        ogs,
        assignments,
        pairs,
        unique_flags,
        candidates,
        assigned_assemblies,
    ) = read_carriers(root, index, members, labels, coverage, repeats, gate)
    keep = representative_schedule(proteomes, excluded=[unresolved])
    rng = np.random.default_rng(config["seed"])
    controls = matched_controls(keep, baseline, sections, rng)
    scenarios = {
        "as_run": np.ones((1, len(labels)), dtype=bool),
        "resolved_baseline": baseline[None, :],
        "one_per_species": keep,
        "matched_removals": controls,
    }
    for alternative in config["alternative_identities"]:
        alternate = {**proteomes, unresolved: {**proteomes[unresolved], "identity": alternative}}
        scenarios[f"unresolved_as_{alternative}"] = representative_schedule(alternate)
    trials = {
        name: retained_coverage(carriers, boundaries, keep, gate)
        for name, keep in scenarios.items()
    }

    member_path = checked_export(root, "fullcontext", "fullcontext-members.csv.gz")
    flag_path = checked_export(root, "outlier", "outlier-memberships.csv.gz", "ledger_sha256")
    annotated = pd.read_csv(
        member_path,
        usecols=[*GROUP, "accession", *PROPERTIES, "full_length", "domain_length"],
        float_precision="round_trip",
    )
    annotated["proteome"] = [
        members[og][acc]
        for og, acc in annotated[["og", "accession"]].itertuples(index=False, name=None)
    ]
    flag_columns = [f"{m}_{col}" for m in MODALITIES for col in ("scored", "flagged")]
    flags = pd.read_csv(flag_path, usecols=["orthogroup", "domain", "accession", *flag_columns])
    for col in flag_columns:
        flags[col] = booleans(flags[col])
    agreement, matched = paired_agreement(
        annotated, flags, resolved, pairs, unique_flags, check_lengths=True
    )
    if matched.empty:
        raise ValueError("No exact-domain and section strata with both pair classes")
    chosen = sorted(
        rng.choice(len(keep), size=min(len(keep), config["pilot_trials"]), replace=False)
    )
    spans = dict(zip(ogs, np.split(carriers, boundaries[1:]), strict=True))
    pilot, pilot_rows = structural_pilot(
        root,
        config,
        rules,
        members,
        labels,
        candidates,
        coverage,
        spans,
        baseline,
        keep[chosen],
        controls[chosen],
        chosen,
        gate,
        tuple(map(set, repeats.values())),
    )
    inputs = [
        config_path,
        taxa_path,
        member_path,
        flag_path,
        *[
            root / "manifests" / f"{stage}_sources.json"
            for stage in ("noveltree", "coverage", "cohort")
        ],
        root / "manifests/sources.json",
    ]
    species_by_section = defaultdict(set)
    for record in resolved.values():
        species_by_section[record["section"]].add(record["identity"])
    stats = {
        "schema_version": 1,
        "inputs": {str(path.relative_to(root)): sha256(path) for path in inputs},
        "taxonomy": {
            "input_proteomes": len(proteomes),
            "resolved_taxa": len(groups),
            "repeated_taxa": {name: len(group) for name, group in repeats.items()},
            "repeated_species_eligibility": {
                name: {
                    "assigned_assemblies": len(assigned_assemblies.intersection(group)),
                    "section": resolved[group[0]]["section"],
                    "other_species_in_section": len(
                        species_by_section[resolved[group[0]]["section"]]
                    )
                    - 1,
                }
                for name, group in repeats.items()
            },
            "unresolved_proteomes": 1,
        },
        "assignments": assignments,
        "coverage": {
            name: {"trials": len(frame), **describe_trials(frame)} for name, frame in trials.items()
        },
        "agreement": agreement,
        "structural_pilot": pilot,
    }
    frames = (pd.concat(trials, names=["scenario", "trial"]).reset_index(), matched, pilot_rows)
    stats["exports"] = {}
    for name, frame in zip(EXPORTS, frames, strict=True):
        export = root / "exports" / name
        frame.to_csv(
            export,
            index=False,
            compression={"method": "gzip", "mtime": 0},
        )
        stats["exports"][name] = sha256(export)
    write_json(root / "stats/repeatedtaxa.json", stats)
    return stats
