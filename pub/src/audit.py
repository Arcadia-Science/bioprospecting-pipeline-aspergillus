"""OG-level accounting only: stage status is not a per-protein scoring claim."""

from __future__ import annotations
import csv
import json
from collections import Counter
from pathlib import Path

import yaml

SPECIES_OPEN_ITEM = (
    "Species-tree leaf reconciliation and full protein membership are deferred to PR 2."
)
SELECTION_OPEN_ITEM = (
    "Original NovelTree core-family inclusion thresholds have not yet been recovered. "
    "Core membership is reproduced from saved lists, not inferred from file names."
)


def table(path: Path, key: str = "orthogroup", delimiter: str = ",") -> dict[str, dict]:
    csv.field_size_limit(100_000_000)  # domain-index paths_written can be large
    result = {}
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter=delimiter)
        if key not in (reader.fieldnames or []):
            raise ValueError(f"Missing {key} column: {path}")
        for row in reader:
            value = row[key]
            if not value or value in result or None in row or any(v is None for v in row.values()):
                raise ValueError(f"Duplicate, empty, or malformed row: {path}: {value}")
            # Do not retain potentially enormous lists of output paths in memory.
            result[value] = {k: v for k, v in row.items() if k != "paths_written"}
    return result


def integer(value: str, context: str) -> int:
    try:
        n = int(value)
    except (ValueError, TypeError) as exc:
        raise ValueError(f"Invalid integer for {context}: {value!r}") from exc
    if n < 0:
        raise ValueError(f"Negative count for {context}")
    return n


def boolean(value: str) -> bool:
    if value.lower() not in {"true", "false"}:
        raise ValueError(f"Invalid boolean: {value!r}")
    return value.lower() == "true"


def exact(actual: set, expected: set, label: str) -> None:
    if actual != expected:
        raise ValueError(
            f"{label}: missing={sorted(expected - actual)[:10]}, "
            f"unexpected={sorted(actual - expected)[:10]}"
        )


def audit(config: dict, paths: dict[str, Path]) -> tuple[dict, list[dict]]:
    families = table(paths["families"])
    gene_core, species_core = table(paths["gene_core"]), table(paths["species_core"])
    samples = table(paths["samples"], "species")
    excluded = table(paths["excluded"], delimiter="\t")
    lines = paths["submitted"].read_text().splitlines()
    if not lines or any(not x or x != x.strip() for x in lines) or len(lines) != len(set(lines)):
        raise ValueError("Submitted OG list is empty or contains duplicate/invalid IDs")
    submitted = set(lines)
    core = set(gene_core) | set(species_core)
    if not core <= families.keys() or not excluded.keys() <= core:
        raise ValueError("Core/exclusion lists contain unexpected families")
    exact(submitted, core - excluded.keys(), "Core minus exclusions vs submitted")
    for rows in (gene_core, species_core):
        for og, row in rows.items():
            if row != families[og]:
                raise ValueError(f"Core membership counts disagree with all families: {og}")
    for og, row in families.items():
        species = integer(row["num_spp"], og)
        proteins = integer(row["total_copy_num"], og)
        if not 0 < species <= len(samples) or proteins < species:
            raise ValueError(f"Impossible species/protein counts: {og}")

    saved = yaml.safe_load(paths["pipeline_config"].read_text())
    gate_min = saved["run"]["gating"]["min_domain_members"]
    size_max = saved["run"]["gating"]["max_og_members"]
    for og, row in excluded.items():
        if integer(row["members"], og) <= size_max:
            raise ValueError(f"Oversized exclusion does not exceed saved limit: {og}")
    nt = config["noveltree_root"].rstrip("/") + "/"
    upstream = saved["noveltree"]
    uris = [upstream[k] for k in ("msa_prefix", "tree_prefix", "properties_prefix")]
    uris += upstream["og_fasta_prefixes"] + [upstream["species_tree_uri"]]
    if not all(uri.startswith(nt) for uri in uris):
        raise ValueError("Saved NovelTree inputs differ from the configured source run")
    manifest = json.loads(paths["run_manifest"].read_text())
    validation = json.loads(paths["run_validation"].read_text())
    supervisor = json.loads(paths["supervisor"].read_text())
    commit = paths["pipeline_commit"].read_text().strip()
    if commit != config["expected_pipeline_commit"] or manifest["commit"] != commit:
        raise ValueError("Pipeline source revision mismatch")
    if manifest.get("code_changes") is not False:
        raise ValueError("Run includes unreviewed code changes beyond its recorded commit")
    run_id = config["bioprospecting_root"].rstrip("/").rsplit("/", 1)[1]
    if manifest["run_id"] != run_id or validation["run_id"] != run_id:
        raise ValueError("Run ID mismatch")
    if supervisor["stage"] != run_id or supervisor["status"] != "completed":
        raise ValueError("Supervisor does not report this run as complete")
    if paths["exit_code"].read_text().strip() != "0" or validation["verified"] is not True:
        raise ValueError("Run does not report successful completion")
    from asp_core.artifacts import sha256

    for name, file in {
        "submitted": "ogs.txt",
        "excluded": "excluded_ogs.tsv",
        "pipeline_config": "pipeline.yaml",
        "pipeline_commit": "git-commit.txt",
    }.items():
        if sha256(paths[name]) != manifest["sha256"][file]:
            raise ValueError(f"Run manifest checksum mismatch: {file}")

    domains = table(paths["domains"])
    exact(set(domains), submitted, "Domain index vs submitted")
    passed, reasons = set(), {}
    for og, row in domains.items():
        gate = boolean(row["gate_open"])
        max_members = integer(row["max_domain_members"], og)
        if gate != (max_members >= gate_min):
            raise ValueError(f"Gate disagrees with maximum domain-member count: {og}")
        if gate:
            passed.add(og)
            reasons[og] = "passed"
        elif row["status"] in {"ok", "exists"}:
            reasons[og] = "below_domain_member_threshold"
        else:
            # Keep actual status, rather than inventing a cause for unknown codes.
            reasons[og] = row["status"] or "reason_not_recorded"
    expected_counts = {
        "requested": len(submitted),
        "gate_passed": len(passed),
        "gate_excluded": len(submitted - passed),
    }
    if manifest["og_count"] != len(submitted):
        raise ValueError("Run manifest OG count disagrees with submitted IDs")
    if any(validation[k] != n for k, n in expected_counts.items()):
        raise ValueError("Run validation counts disagree with recomputed gate partition")

    stages, stage_stats = {}, {}
    gaps = [
        SELECTION_OPEN_ITEM,
        SPECIES_OPEN_ITEM,
        "Per-protein and exact-domain score availability is deferred to PRs 3–4. "
        "An OG summary row or status=ok does not establish a usable score for every member.",
        "Completion is supported by saved supervisor/exit/validation records and aggregate "
        "coverage; execution traces and retry/resource accounting are not re-audited here.",
    ]
    for name in config["summary_tables"]:
        rows = table(paths[name])
        if not rows.keys() <= passed:
            raise ValueError(f"Downstream summary contains non-gate-passed OGs: {name}")
        stages[name] = rows
        status_counts = Counter(row.get("status") or "status_not_recorded" for row in rows.values())
        skipped_counts = Counter(str(boolean(row["skipped"])).lower() for row in rows.values())
        stage_stats[name] = {
            "expected_ogs": len(passed),
            "observed_ogs": len(rows),
            "missing_ogs": len(passed - rows.keys()),
            "status_counts": dict(sorted(status_counts.items())),
            "skipped_counts": dict(sorted(skipped_counts.items())),
        }
        if passed - rows.keys():
            gaps.append(f"{name}: {len(passed - rows.keys())} gate-passed OGs lack summary rows.")
    ledger = []
    for og in sorted(families):
        cohort = (
            "outside_core"
            if og not in core
            else "excluded_oversized"
            if og in excluded
            else "gate_passed"
            if og in passed
            else "gate_excluded"
        )
        row = {
            "orthogroup": og,
            "cohort": cohort,
            "gene_core": og in gene_core,
            "species_core": og in species_core,
            "noveltree_species": families[og]["num_spp"],
            "noveltree_proteins": families[og]["total_copy_num"],
            "presubmission_members": excluded.get(og, {}).get("members", ""),
            "domain_split_status": domains.get(og, {}).get("status", "not_submitted"),
            "gate_reason": reasons.get(og, "not_submitted"),
            "max_domain_members": domains.get(og, {}).get("max_domain_members", ""),
        }
        for name, rows in stages.items():
            row[name + "_status"] = (
                rows[og].get("status") or "status_not_recorded"
                if og in rows
                else "missing_summary"
                if og in passed
                else "not_scheduled"
            )
            row[name + "_skipped"] = rows.get(og, {}).get("skipped", "")
        ledger.append(row)
    counts = {
        "species_entries": len(samples),
        "noveltree_families": len(families),
        "gene_core": len(gene_core),
        "species_core": len(species_core),
        "core_overlap": len(gene_core.keys() & species_core.keys()),
        "core_union": len(core),
        "outside_core": len(families.keys() - core),
        "excluded_oversized": len(excluded),
        "submitted": len(submitted),
        "gate_passed": len(passed),
        "gate_excluded": len(submitted - passed),
    }
    return {
        "schema_version": 1,
        "unit": "orthogroup unless explicitly labeled species",
        "counts": counts,
        "pipeline_commit": commit,
        "run_id": run_id,
        "thresholds": {"min_domain_members": gate_min, "max_og_members": size_max},
        "gate_exclusion_reasons": dict(
            sorted(Counter(reasons[og] for og in submitted - passed).items())
        ),
        "domain_split_status_counts": dict(
            sorted(Counter(row["status"] for row in domains.values()).items())
        ),
        "stages": stage_stats,
        "open_items": gaps,
    }, ledger
