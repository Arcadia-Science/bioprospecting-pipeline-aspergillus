"""Reproducible worked-example cohorts and validation-ready comparators."""

from __future__ import annotations
import json
from pathlib import Path

import pandas as pd
from asp_core import layout

from .case_selection import candidate_pool, focal_quality
from .case_sources import CaseBundle, CaseSources, explorer_module, model_confidence
from .sources import write_json


def select_cases(root: Path, client=None):
    sources = CaseSources(root, client)
    config = json.loads((root / "config/cases.json").read_text())
    cross = pd.read_csv(
        sources.existing(sources.outliers["cross"]), low_memory=False, float_precision="round_trip"
    )
    families = pd.read_csv(sources.base["families"]).set_index("orthogroup").total_copy_num
    pools, audit = candidate_pool(cross, families, config)
    shared = explorer_module()
    attempts, selected, datasets, visited = [], [], {}, set()
    for role in config["roles"]:
        role_id = role["id"]
        for rank, row in pools[role_id].iterrows():
            og, domain, accession = row.orthogroup, row.domain, row.accession
            attempt = {
                "role": role_id,
                "rank": int(rank + 1),
                "og": og,
                "domain": domain,
                "accession": accession,
                "priority": float(row.priority),
            }
            if og in visited:
                attempts.append({**attempt, "outcome": "Already represented by another example"})
                continue
            key = og, domain
            if key not in datasets:
                bundle = CaseBundle(sources, og, domain)
                datasets[key] = shared.prepare(bundle, domain, root / "cache/case-properties")
            data = datasets[key]
            record = next((r for r in data["records"] if r["accession"] == accession), None)
            if record is None:
                raise ValueError("Ranked example absent from the exact saved-score cohort")
            species = CaseBundle(sources, og, domain).species[accession]
            model = sources.model(og, accession, species)
            try:
                confidence = model_confidence(
                    model, record["sequence"], record["start"], record["end"]
                )
                reasons = focal_quality(record, confidence, config)
            except ValueError as exc:
                confidence = {}
                reasons = [str(exc)]
            attempt["confidence"] = confidence
            attempt["outcome"] = "; ".join(reasons) if reasons else "Selected"
            attempts.append(attempt)
            print(
                f"{role_id} #{rank+1}: {og}/{domain}/{accession}: {attempt['outcome']}", flush=True
            )
            if reasons:
                continue
            visited.add(og)
            selected.append(attempt)
            break
        else:
            raise ValueError(f"No example meets declared criteria for {role_id}")
    audit["attempts"] = attempts
    audit["selected"] = selected
    export = root / "exports/case-candidate-pool.csv.gz"
    export.parent.mkdir(parents=True, exist_ok=True)
    pd.concat([p.assign(role=k) for k, p in pools.items()]).to_csv(
        export, index=False, compression={"method": "gzip", "mtime": 0}
    )
    write_json(root / "cache/case-selection.json", audit)
    return sources, audit, datasets


def fetch_cases(root: Path, client):
    sources, audit, _ = select_cases(root, client)
    for case in audit["selected"]:
        og, domain = case["og"], case["domain"]
        bundle = CaseBundle(sources, og, domain, structures=True)
        for score in bundle.scores:
            if explorer_module().identity(score)[1] == domain:
                bundle.model_paths(score["parent_protein"])
        for name, relative in [
            ("alignment", layout.domain_alignment_key(og, domain)),
            ("tree", layout.domain_tree_key(og, domain)),
            ("distances", layout.domain_patristic_matrix_key(og, domain)),
            ("tm_pairs", layout.domain_tm_pairs_key(og, domain)),
        ]:
            sources.run_file(f"{name}:{og}:{domain}", relative)
    sources.freeze(audit["selected"])
    return audit


def analyze_cases(root: Path):
    """Replay selection, verify saved evidence and export paired property cohorts offline."""
    import copy
    import hashlib
    from collections import Counter
    from concurrent.futures import ThreadPoolExecutor

    import numpy as np
    from asp_core import cohort

    from .case_comparisons import choose_comparators, compare_ranks
    from .case_evidence import validate_evidence
    from .outliers import MODALITIES

    sources, audit, _ = select_cases(root)
    sources.freeze(audit["selected"])
    config = json.loads((root / "config/cases.json").read_text())
    cross = pd.read_csv(
        sources.existing(sources.outliers["cross"]), low_memory=False, float_precision="round_trip"
    )
    cross = cross.set_index(["orthogroup", "domain", "accession"], verify_integrity=True)
    shared = explorer_module()
    bundles = [
        CaseBundle(sources, c["og"], c["domain"], structures=True) for c in audit["selected"]
    ]

    def prepare(b):
        return shared.prepare(b, b.domain, root / "cache/case-properties")

    with ThreadPoolExecutor(max_workers=4) as pool:
        datasets = list(pool.map(prepare, bundles))
    cases, all_refs, selected_refs, ledger, evidence = [], [], [], [], {}
    for choice, bundle, dataset in zip(audit["selected"], bundles, datasets, strict=True):
        og, domain = choice["og"], choice["domain"]
        records = dataset["records"]
        for r in records:
            row = cross.loc[(og, domain, r["accession"])]
            # Collapsed triage cannot silently assign another copy's score to these sequences.
            for m in MODALITIES:
                if (
                    np.isfinite(row[m + "_z_rescaled"])
                    and row[m + "_rescaled_source_domain"] != domain
                ):
                    raise ValueError("Triage source copy differs from case sequence")
                if np.isfinite(row[m + "_raw"]) and row[m + "_source_domain"] != domain:
                    raise ValueError("Raw-score source copy differs from case sequence")
            number = shared.number
            r["screen_z"] = {m: number(row[m + "_z_rescaled"]) for m in MODALITIES}
            r["raw"] = {m: number(row[m + "_raw"]) for m in MODALITIES}
            r["raw_effect"] = {m: number(row[m + "_effect"]) for m in MODALITIES}
            r["screen_flags"] = {
                m: v is not None and v >= config["primary_threshold"]
                for m, v in r["screen_z"].items()
            }
            if r["screen_flags"]["physchem"] != r["pipeline_outlier"] or not np.isclose(
                r["screen_z"]["physchem"], r["physchem_z"]
            ):
                raise ValueError("Shared explorer flag or score differs from saved triage")
            paths = bundle.model_paths(r["accession"])
            try:
                confidence = model_confidence(
                    paths[0] if paths else None, r["sequence"], r["start"], r["end"]
                )
                reasons = focal_quality(r, confidence, config)
                # Full-protein comparison sensitivity additionally checks the full model.
                if confidence["full_mean_plddt"] is not None and confidence["full_mean_plddt"] < 70:
                    reasons.append("Full mean pLDDT below 70")
            except ValueError as exc:
                confidence = dict(
                    domain_mean_plddt=None, full_mean_plddt=None, domain_confident_fraction=None
                )
                reasons = [str(exc)]
            if not r["structure_status"].startswith("Matched sequence;"):
                reasons.append(
                    "New structure-derived values not verified against saved domain values"
                )
            r["confidence"], r["quality_warnings"], r["quality_pass"] = (
                confidence,
                reasons,
                not reasons,
            )
            r["architecture"] = [a for a in bundle.assignments if a["accession"] == r["accession"]]
            r["comparison_role"] = "background"
        focal = next(r for r in records if r["accession"] == choice["accession"])
        selected = choose_comparators(records, focal, config["primary_threshold"])
        for r in records:
            r["comparison_role"] = next(
                (role for role, acc in selected.items() if acc == r["accession"]), "background"
            )
            ref = {k: dataset[k] for k in ("run", "og", "domain")}
            ref["protein_id"] = r["protein_id"]
            all_refs.append(ref)
            if r["comparison_role"] != "background":
                selected_refs.append(ref)
            ledger.append(
                dict(
                    og=og,
                    domain=domain,
                    accession=r["accession"],
                    comparison_role=r["comparison_role"],
                    organism=r["organism"],
                    start=r["start"],
                    end=r["end"],
                    full_length=len(r["sequence"]),
                    full_length_warning=r["full_length_outlier"],
                    quality_pass=r["quality_pass"],
                    quality_warnings="; ".join(r["quality_warnings"]),
                    **r["confidence"],
                    **{m + "_z": v for m, v in r["screen_z"].items()},
                    **{m + "_raw": v for m, v in r["raw"].items()},
                )
            )
        comparisons = {}
        for feature in dataset["features"]:
            key = feature["key"]
            comparisons[key] = {}
            for subset, rs in [
                ("all", records),
                ("quality_checked", [r for r in records if r["quality_pass"]]),
            ]:
                result = compare_ranks(
                    [
                        dict(
                            accession=r["accession"],
                            domain=r["values"]["domain"][key],
                            full=r["values"]["full"][key],
                        )
                        for r in rs
                    ],
                    config["tail_percent"],
                )
                entries = result.pop("entries")
                comparisons[key][subset] = dict(
                    n=len(entries),
                    **result,
                    focal=next((e for e in entries if e["accession"] == choice["accession"]), None),
                )
        paths = {
            name: sources.existing(sources.data["objects"][f"{name}:{og}:{domain}"])
            for name in ("alignment", "tree", "distances", "tm_pairs")
        }
        evidence[og], evidence_counts = validate_evidence(paths, records, og, domain)
        # Stable, location-independent identity; retain every scientific input hash.
        provenance = dataset["provenance"]
        provenance["created_utc"] = sources.data["captured_utc"]
        for m in provenance["models"].values():
            m.pop("path", None)
        provenance["fingerprint"] = hashlib.sha256(
            json.dumps(
                {k: v for k, v in provenance.items() if k not in ("fingerprint", "created_utc")},
                sort_keys=True,
            ).encode()
        ).hexdigest()
        case = dict(
            **choice,
            cohort_n=len(records),
            quality_checked_n=sum(r["quality_pass"] for r in records),
            original_og_n=len(bundle.members),
            selected=selected,
            length_bounds=dataset["length_bounds"],
            structure_status_counts=dict(Counter(r["structure_status"] for r in records)),
            comparison=comparisons,
            **evidence_counts,
            members=[],
        )
        for r in records:
            if r["comparison_role"] != "background":
                compact = {
                    k: copy.deepcopy(v) for k, v in r.items() if k not in ("sequence", "stats")
                }
                compact["full_length"] = len(r["sequence"])
                compact["sequence_sha256"] = cohort.sequence_hash(r["sequence"])
                compact["domain_sequence_sha256"] = cohort.sequence_hash(
                    r["sequence"][r["start"] - 1 : r["end"]]
                )
                candidates = [
                    f
                    for f in dataset["features"]
                    if r["stats"]["domain"].get(f["key"], {}).get("z") is not None
                ]
                candidates.sort(key=lambda f: (-abs(r["stats"]["domain"][f["key"]]["z"]), f["key"]))
                compact["largest_raw_property_deviations"] = [
                    dict(
                        key=f["key"],
                        label=f["label"],
                        unit=f["unit"],
                        domain_value=r["values"]["domain"][f["key"]],
                        full_value=r["values"]["full"][f["key"]],
                        domain_z=r["stats"]["domain"][f["key"]]["z"],
                    )
                    for f in candidates[:3]
                ]
                case["members"].append(compact)
        cases.append(case)
    export = root / "exports"
    export.mkdir(exist_ok=True, parents=True)
    outputs = {}
    for name, refs in [("all", all_refs), ("selected", selected_refs)]:
        saved = cohort.create(datasets, core=refs)
        saved["created_utc"] = sources.data["captured_utc"]
        outputs[f"case-{name}-cohort.json"] = (
            json.dumps(saved, sort_keys=True, allow_nan=False) + "\n"
        )
        rows = cohort.property_rows(saved)
        # The generic contract's pipeline flag is physicochemical-only; explicitly name it.
        for row in rows:
            row["pipeline_physicochemical_outlier"] = row.pop("pipeline_domain_outlier")
        outputs[f"case-{name}-properties.csv"] = cohort.csv_text(rows)
        if name == "selected":
            for scale in ("full", "domain"):
                outputs[f"case-selected-{scale}.fasta"] = cohort.fasta(saved, scale)
    outputs["case-members.csv"] = cohort.csv_text(ledger)
    for name, content in outputs.items():
        (export / name).write_text(content)
    stats = dict(
        schema_version=1,
        selection=audit,
        cases=cases,
        perspective=config["perspective"],
        definitions=dict(
            cohort=(
                "Exact-domain members with finite saved physicochemical "
                "score; other screen scores may be missing."
            ),
            selection=(
                "Exact screen patterns, run-wide raw-effect percentile ≥0.95, "
                "declared small-group and quality criteria; first "
                "eligible by priority then OG/domain/accession. "
                "Illustrative, not representative."
            ),
            comparators=(
                "Among quality-checked members unflagged in all three "
                "screens, central minimizes summed distance from median "
                "raw-score ranks; contrast maximizes absolute domain "
                "GRAVY difference from focal, excluding central; ties "
                "use accession."
            ),
            quality=(
                "No full-length warning, sequence-matched model, domain "
                "mean pLDDT ≥70 and fraction ≥70 at least 0.7; full mean "
                "pLDDT ≥70 and saved domain structure properties "
                "reproduced. Sensitivity only; background points retained."
            ),
            length=(
                "Mean ± (2 sample SD + 5 aa), bounds rounded to 0.1 aa, "
                "within the exact-domain finite physicochemical score "
                "cohort."
            ),
            rank=(
                "Paired finite values, average tied ranks; tails ≤10th or "
                "≥90th percentile on either axis; pair weight is sum of member "
                "weights (5 tail, 1 middle); weighted tie-aware tau, no "
                "p-value."
            ),
            scope=(
                "Saved domain properties; new whole-protein and "
                "confidence-restricted values from untrimmed FASTA and pinned "
                "intact models. Surface domain values use intact-model "
                "exposure, not an excised-domain model."
            ),
            interpretation=(
                "Candidate-finding, particularly perspective "
                "indicator 1. Agreement or discordance does not "
                "establish functional novelty, conservation, "
                "convergence, or bio-utility. No phylogenetically "
                "corrected significance tests."
            ),
        ),
    )
    return stats, datasets, evidence, [*outputs, "case-candidate-pool.csv.gz"]
