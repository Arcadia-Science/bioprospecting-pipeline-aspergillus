"""Reconcile domain records and actual scores; never turn absent records into negatives."""

from __future__ import annotations
import csv
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from asp_core.context import DomainId

from .audit import boolean, exact, integer, table

LABELS = {
    "physchem": "Physicochemical",
    "patristic": "Evolutionary distance",
    "structural": "Structural",
}


MODALITIES = ("physchem", "patristic", "structural")
STATES = (
    "scored",
    "length_filtered",
    "reported_unscored",
    "absent_from_score_table",
    "score_table_missing",
    "no_scoring_group",
    "ambiguous_only",
    "gate_closed",
)


def base_domain(label: str) -> str:
    return f"domain{DomainId.parse(label).number}"


def rows(path: Path, delimiter: str = "\t") -> list[dict]:
    with path.open(newline="") as stream:
        reader = csv.DictReader(
            (line for line in stream if not line.startswith("#")), delimiter=delimiter
        )
        if reader.fieldnames and len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"Duplicate columns: {path}")
        result = list(reader)
    if any(None in r or any(v is None for v in r.values()) for r in result):
        raise ValueError(f"Malformed table: {path}")
    return result


def members_by_species(path: Path, submitted: set[str]) -> dict:
    """Match the run's accession parser, retaining non-UniProt full identifiers."""
    result = {}
    with path.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            og = row.pop("Orthogroup")
            if og not in submitted:
                continue
            mapping = {}
            for species, cell in row.items():
                for member in cell.split(",") if cell.strip() else []:
                    member = member.strip()
                    accession = member.split("|")[1] if "|" in member else member
                    if accession in mapping and mapping[accession] != species:
                        raise ValueError(f"Accession maps to multiple species: {og}/{accession}")
                    mapping[accession] = species
            result[og] = mapping
    exact(set(result), submitted, "Membership species mapping")
    return result


def manifest_rows(path: Path | None, og: str) -> dict:
    data = {} if path is None else rows(path)
    result = {}
    for row in data:
        accession, label = row["accession"], row["domain_label"]
        DomainId.parse(label)
        key = accession, label
        if key in result:
            raise ValueError(f"Duplicate domain instance: {og}/{key}")
        start, end, length = (integer(row[k], og) for k in ("start", "end", "length"))
        if not accession or start < 1 or end < start or length != end - start + 1:
            raise ValueError(f"Invalid domain coordinates: {og}/{key}")
        result[key] = {
            **row,
            "start": start,
            "end": end,
            "length": length,
            "ambiguous": boolean(row["ambiguous"]),
            "has_structure": boolean(row["has_structure"]),
        }
    return result


def union_length(intervals: list[tuple[int, int]]) -> int:
    total, last = 0, 0
    for start, end in sorted(intervals):
        total += max(0, end - max(last, start - 1))
        last = max(last, end)
    return total


def model_lengths(path: Path | None, needed: set[str]) -> dict:
    if path is None or not needed:
        return {}
    found = {}
    # Read only the required columns; qlen is in the PDB-chain frame, unlike OG FASTAs.
    for frame in pd.read_csv(
        path, sep="\t", compression="gzip", usecols=["accession", "qlen"], chunksize=100000
    ):
        frame = frame[frame.accession.isin(needed)].drop_duplicates()
        for accession, length in frame[["accession", "qlen"]].itertuples(index=False, name=None):
            n = integer(str(length), accession)
            if n <= 0 or (accession in found and found[accession] != n):
                raise ValueError(f"Inconsistent full-chain length: {accession}")
            found[accession] = n
    return found


def finite(value: str) -> bool:
    if value.strip().lower() in {"", "nan", "na"}:
        return False
    number = float(value)
    if math.isinf(number):
        raise ValueError("Infinite score in saved score table")
    return math.isfinite(number)


def score_rows(path: Path | None, modality: str, og: str, manifest: dict) -> dict:
    """Availability at parent/base-domain level; multiple copies are not extra parents."""
    result = {}
    seen = set()
    bases = {(a, base_domain(d)) for a, d in manifest}
    for row in rows(path, ",") if path is not None else []:
        if row["orthogroup"] != og:
            raise ValueError(f"Score table contains another OG: {og}")
        domain = row["domain"]
        if modality == "physchem":
            accession = row["parent_protein"]
            fields = row["protein_id"].split("|")
            if len(fields) < 4 or fields[0] != accession or base_domain(fields[1]) != domain:
                raise ValueError(f"Unresolved physicochemical copy identity: {og}")
            exact_key = accession, fields[1]
            if exact_key not in manifest or fields[-1] != (
                f'{manifest[exact_key]["start"]}-{manifest[exact_key]["end"]}'
            ):
                raise ValueError(f"Physicochemical slice differs from manifest: {og}/{exact_key}")
        else:
            accession = row["leaf" if modality == "patristic" else "accession"]
            exact_key = accession, domain
        key = accession, base_domain(domain)
        if key not in bases or (modality != "patristic" and exact_key not in manifest):
            raise ValueError(f"Score member absent from manifest: {og}/{modality}/{key}")
        if exact_key in seen:
            raise ValueError(f"Duplicate score record: {og}/{modality}/{exact_key}")
        seen.add(exact_key)
        if modality != "patristic" and manifest[exact_key]["ambiguous"]:
            raise ValueError(f"Ambiguous copy in score table: {og}/{modality}/{exact_key}")
        z = f"{modality}_peripherality_z"
        original = finite(row[z])
        selected = original if modality == "physchem" else finite(row[z + "_rescaled"])
        filtered = modality == "structural" and boolean(row["length_filtered"])
        if filtered and (selected or original):
            raise ValueError(f"Length-filtered row has a score: {og}")
        out = result.setdefault(
            key, {"selected": False, "original": False, "all_length_filtered": True, "rows": 0}
        )
        out["selected"] |= selected
        out["original"] |= original
        out["all_length_filtered"] &= filtered
        out["rows"] += 1
    return result


def analyze_coverage(base: dict, novel: dict, inputs: dict) -> tuple[dict, list[dict]]:
    index, families = table(base["domains"]), table(base["families"])
    submitted = set(index)
    species_map = members_by_species(novel["memberships"], submitted)
    saved = yaml.safe_load(base["pipeline_config"].read_text())
    whole_properties = table(base["whole_protein_properties"])
    property_models = table(base["domain_properties"])
    gate_min = saved["run"]["gating"]["min_domain_members"]
    expected_nonempty = {o for o, r in index.items() if r["status"] in {"ok", "exists"}}
    expected_empty = {o for o, r in index.items() if r["status"] in {"no_hits", "no_clusters"}}
    passed = {o for o, r in index.items() if boolean(r["gate_open"])}
    exact(set(inputs["manifest"]), expected_nonempty | expected_empty, "Manifest inventory")
    exact(set(inputs["gate"]), expected_nonempty, "Gate inventory")
    exact(set(inputs["complete"]), expected_nonempty, "Complete-members inventory")
    for modality in MODALITIES:
        if not set(inputs[modality]) <= passed:
            raise ValueError(f"Score table outside gate-passed cohort: {modality}")
    counters = Counter()
    hist = {
        name: Counter()
        for name in (
            "domains_per_annotated_protein",
            "unambiguous_domains_per_annotated_protein",
            "repeat_domains_per_annotated_protein",
            "members_per_base_domain",
            "cath_labels",
            "base_domains_per_og",
            "base_domains_per_screened_og",
            "comparable_domains_per_og",
        )
    }
    coverage = {k: np.zeros(20, dtype=int) for k in ("all_domains", "unambiguous_domains")}
    availability = {m: Counter() for m in MODALITIES}
    original_scores = Counter()
    per_species = {s: Counter() for s in table(base["samples"], "species")}
    per_og = []
    for i, (og, summary) in enumerate(sorted(index.items())):
        manifest = manifest_rows(inputs["manifest"].get(og), og)
        if len(manifest) != integer(summary["n_domain_rows"], og):
            raise ValueError(f"Manifest row count differs from summary: {og}")
        if og in expected_nonempty and not manifest:
            raise ValueError(f"Expected nonempty manifest: {og}")
        by_parent, by_base = defaultdict(list), defaultdict(set)
        for (acc, domain), r in manifest.items():
            if acc not in species_map[og]:
                raise ValueError(f"Manifest accession absent from original membership: {og}/{acc}")
            if not r["has_structure"]:
                raise ValueError(f"Unexpected structureless fold-CATH assignment: {og}")
            by_parent[acc].append(r)
            if not r["ambiguous"]:
                by_base[base_domain(domain)].add(acc)
            hist["cath_labels"][r["cath"]] += 1
        ambiguous = sum(r["ambiguous"] for r in manifest.values())
        if summary["status"] == "ok" and ambiguous != integer(summary["n_ambiguous"], og):
            raise ValueError(f"Ambiguity count differs from summary: {og}")
        if og in expected_nonempty:
            gate = json.loads(inputs["gate"][og].read_text())
            counts = {d: len(members) for d, members in by_base.items()}
            maximum = max(counts.values(), default=0)
            if (
                gate["orthogroup"] != og
                or gate["per_domain_members"] != counts
                or gate["min_members"] != gate_min
                or gate["max_domain_members"] != maximum
                or gate["gate_open"] != (og in passed)
                or maximum != integer(summary["max_domain_members"], og)
            ):
                raise ValueError(f"Recomputed domain gate mismatch: {og}")
            hist["members_per_base_domain"].update(counts.values())
            # Distinct base domains per family, and those meeting the comparison gate.
            hist["comparable_domains_per_og"][sum(v >= gate_min for v in counts.values())] += 1
        assigned_domains = len({base_domain(d) for _, d in manifest})
        hist["base_domains_per_og"][assigned_domains] += 1
        if og in passed:
            hist["base_domains_per_screened_og"][assigned_domains] += 1
        complete = rows(inputs["complete"][og]) if og in inputs["complete"] else []
        complete_ids = set()
        for row in complete:
            acc = row["accession"]
            if row["orthogroup"] != og or acc in complete_ids or acc not in by_parent:
                raise ValueError(f"Invalid complete-member record: {og}/{acc}")
            complete_ids.add(acc)
            for domain in by_base:
                labels = row.get(domain + "_copy_labels", "").split(",")
                if not labels or any(
                    (acc, d) not in manifest or manifest[(acc, d)]["ambiguous"] for d in labels
                ):
                    raise ValueError(
                        f"Complete member lacks non-ambiguous domain: {og}/{acc}/{domain}"
                    )
                if integer(row[domain + "_n_copies"], og) != len(labels):
                    raise ValueError(f"Complete-member copy count mismatch: {og}")
        if og in whole_properties and len(complete_ids) != integer(
            whole_properties[og]["n_complete_members"], og
        ):
            raise ValueError(f"Complete-member count differs from property summary: {og}")
        lengths = model_lengths(inputs["hits"].get(og), set(by_parent))
        if set(lengths) - set(by_parent):
            raise ValueError("Unexpected length records")
        for acc, domains in by_parent.items():
            species = species_map[og][acc]
            n_good = sum(not r["ambiguous"] for r in domains)
            hist["domains_per_annotated_protein"][len(domains)] += 1
            # Proteins in which one CATH superfamily label occurs in more than one domain.
            if len({r["cath"] for r in domains}) < len(domains):
                hist["repeat_domains_per_annotated_protein"][len(domains)] += 1
            hist["unambiguous_domains_per_annotated_protein"][n_good] += 1
            per_species[species]["annotated_parent_memberships"] += 1
            per_species[species]["unambiguous_parent_memberships"] += n_good > 0
            if acc not in lengths:
                counters["annotated_parents_missing_model_length"] += 1
                continue
            if any(r["end"] > lengths[acc] for r in domains):
                raise ValueError(f"Domain exceeds saved model length: {og}/{acc}")
            for name, intervals in [
                ("all_domains", [(r["start"], r["end"]) for r in domains]),
                (
                    "unambiguous_domains",
                    [(r["start"], r["end"]) for r in domains if not r["ambiguous"]],
                ),
            ]:
                fraction = union_length(intervals) / lengths[acc]
                coverage[name][min(19, int(fraction * 20))] += 1
        scores = {m: score_rows(inputs[m].get(og), m, og, manifest) for m in MODALITIES}
        base_members = defaultdict(list)
        for (a, d), r in manifest.items():
            base_members[(a, base_domain(d))].append(r)
        scored_parents = {m: set() for m in MODALITIES}
        scored_members = Counter()
        for key, copies in base_members.items():
            ambiguous_only = all(r["ambiguous"] for r in copies)
            for modality in MODALITIES:
                row = scores[modality].get(key)
                if ambiguous_only:
                    if row:
                        raise ValueError(f"Score row for entirely ambiguous domain: {og}/{key}")
                    state = "ambiguous_only"
                elif og not in passed:
                    state = "gate_closed"
                elif row and row["selected"]:
                    state = "scored"
                    scored_parents[modality].add(key[0])
                    scored_members[modality] += 1
                elif row:
                    state = "length_filtered" if row["all_length_filtered"] else "reported_unscored"
                else:
                    state = (
                        "absent_from_score_table"
                        if og in inputs[modality]
                        else "score_table_missing"
                    )
                    if (
                        modality == "physchem"
                        and og not in inputs[modality]
                        and integer(property_models[og]["n_domains_with_outliers_run"], og) == 0
                    ):
                        state = "no_scoring_group"
                availability[modality][state] += 1
                original_scores[modality] += bool(row and row["original"])
        for modality in MODALITIES:
            for acc in scored_parents[modality]:
                per_species[species_map[og][acc]][modality + "_scored_parent_memberships"] += 1
        for species in species_map[og].values():
            per_species[species]["original_parent_memberships"] += 1
        full_counts_known = summary["status"] == "ok"
        if full_counts_known:
            n = integer(summary["n_members"], og)
            structured = integer(summary["n_with_structure"], og)
            missing = integer(summary["n_structureless"], og)
            if structured + missing != n or len(by_parent) > structured:
                raise ValueError(f"Inconsistent recorded structure counts: {og}")
            counters["structure_counts_known_ogs"] += 1
            counters["members_in_structure_count_known_ogs"] += n
            counters["with_structure_in_count_known_ogs"] += structured
            counters["without_structure_in_count_known_ogs"] += missing
        counters.update(
            {
                "domain_instances": len(manifest),
                "ambiguous_instances": ambiguous,
                "parent_domain_memberships": len(base_members),
                "annotated_parent_memberships": len(by_parent),
                "complete_parent_memberships": len(complete_ids),
                "base_domain_groups": len({base_domain(d) for _, d in manifest}),
                "additional_copies_within_base_membership": len(manifest) - len(base_members),
            }
        )
        per_og.append(
            {
                "orthogroup": og,
                "original_proteins": int(families[og]["total_copy_num"]),
                "species": int(families[og]["num_spp"]),
                "gate_open": og in passed,
                "status": summary["status"],
                "annotated_parents": len(by_parent),
                "domain_instances": len(manifest),
                "ambiguous_instances": ambiguous,
                "base_domain_memberships": len(base_members),
                "complete_members": len(complete_ids),
                **{m + "_scored_memberships": scored_members[m] for m in MODALITIES},
                **{m + "_scored_parents": len(scored_parents[m]) for m in MODALITIES},
            }
        )
        if (i + 1) % 1000 == 0:
            print(f"Audited coverage for {i + 1:,}/{len(index):,} OGs", flush=True)
    for m in MODALITIES:
        if sum(availability[m].values()) != counters["parent_domain_memberships"]:
            raise ValueError("Modality states do not partition domain memberships")
    stats = {
        "schema_version": 1,
        "counts": dict(counters),
        "submitted_ogs": len(index),
        "gate_passed_ogs": len(passed),
        # Family-domain units: each distinct base domain assigned within a family counts once.
        "family_domains": {
            "assigned": sum(k * v for k, v in hist["base_domains_per_og"].items()),
            "with_unambiguous_members": sum(hist["members_per_base_domain"].values()),
            "screenable": sum(
                v for k, v in hist["members_per_base_domain"].items() if k >= gate_min
            ),
        },
        "gate_minimum_members": gate_min,
        "distinct_cath_assignment_labels": len(hist["cath_labels"]),
        "distinct_cath_superfamily_components": len(
            {component for label in hist["cath_labels"] for component in label.split("-")}
        ),
        "domain_statuses": dict(sorted(Counter(r["status"] for r in index.values()).items())),
        "histograms": {k: {str(a): b for a, b in sorted(v.items())} for k, v in hist.items()},
        "residue_coverage": {
            "bin_edges": np.linspace(0, 1, 21).tolist(),
            **{k: v.tolist() for k, v in coverage.items()},
        },
        "availability": {m: {s: availability[m][s] for s in STATES} for m in MODALITIES},
        "original_score_memberships": dict(original_scores),
        "per_species": [{"species": s, **dict(c)} for s, c in sorted(per_species.items())],
        "definitions": {
            "domain_instances": "One manifest (OG, accession, exact domain/copy label) row; "
            "includes ambiguous assignments.",
            "parent_domain_memberships": "Distinct (OG, accession, base domain); repeated copies "
            "share one membership.",
            "scored": "Finite saved score: rescaled z for patristic/structural; original z for "
            "physicochemical. Any copy suffices; modalities may score different copies.",
            "residue_coverage": "Union of domain intervals / saved Foldseek query length, both "
            "in structure-chain coordinates; annotated proteins with known lengths only.",
            "structure_counts": "Only status=ok summaries preserve full input/structure counts. "
            "Early-stop zeros and exists-path counts are not full-cohort absence evidence.",
            "complete": "Saved complete-member subset: a length-compatible, unambiguous domain "
            "of every base type with a sliced structure. Not a synonym for all scored proteins.",
        },
    }
    return stats, per_og
