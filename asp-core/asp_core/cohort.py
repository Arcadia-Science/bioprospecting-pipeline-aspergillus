"""Portable validation cohorts and deterministic exports. Standard library only."""

from __future__ import annotations
import argparse
import copy
import csv
import hashlib
import io
import json
import math
import re
from datetime import datetime, timezone
from pathlib import Path
from urllib.parse import quote

from .context import DomainId, RunContext
from .properties import KEYS, PROPERTY_SCHEMA_VERSION

COLUMNS = (
    "run og domain accession protein_id organism domain_start domain_end scale property unit "
    "value percentile z property_unusual additional_outlier pipeline_domain_outlier "
    "saved_physchem_score score_basis score_field pipeline_threshold full_length "
    "full_length_warning length_lower length_upper structure_status data_fingerprint "
    "sequence_sha256 domain_sequence_sha256 cohort_schema_version"
).split()
CONTRACT = dict(
    kind="asp.validation-cohort",
    schema_version=1,
    property_keys=KEYS,
    property_schema_version=PROPERTY_SCHEMA_VERSION,
    csv_columns=COLUMNS,
)


def context_key(value):
    return value["run"], value["og"], value["domain"]


def sequence_hash(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


def _require(condition, message):
    if not condition:
        raise ValueError("Invalid cohort: " + message)


def _finite(value):
    return isinstance(value, int | float) and not isinstance(value, bool) and math.isfinite(value)


def validate(cohort):
    """Check internal consistency, not authenticity of scientific results or sources."""
    try:
        _require(
            cohort["kind"] == CONTRACT["kind"]
            and isinstance(cohort["schema_version"], int)
            and not isinstance(cohort["schema_version"], bool)
            and cohort["schema_version"] == 1,
            "unsupported kind or schema version",
        )
        _require(
            all(isinstance(cohort[k], list) for k in ("datasets", "core", "avoid")),
            "collection fields",
        )
        contexts, full_sequences = {}, {}
        for d in cohort["datasets"]:
            key = context_key(d)
            _require(key not in contexts, "duplicate dataset context")
            _require(RunContext.from_value(d["run"]).run_root == d["run"], "noncanonical run")
            _require(re.fullmatch(r"OG\d{7}", d["og"]), "invalid OG")
            _require(DomainId.parse(d["domain"]).label == d["domain"], "invalid domain")
            p = d["provenance"]
            _require(re.fullmatch(r"[a-f0-9]{64}", p["fingerprint"]), "missing data fingerprint")
            _require(
                not isinstance(p["property_schema_version"], bool)
                and p["property_schema_version"] == CONTRACT["property_schema_version"],
                "property schema",
            )
            _require(
                p["score_basis"] == "z" and p["score_field"] == "physchem_peripherality_z",
                "score basis",
            )
            run = RunContext.from_value(d["run"])
            _require(
                p["run_context"]["run_root"] == d["run"]
                and p["run_context"]["run_id"] == run.run_id
                and not isinstance(p["run_context"]["schema_version"], bool)
                and p["run_context"]["schema_version"] == 1,
                "run provenance disagrees",
            )
            for name in ("surface_rel_sasa", "salt_bridge_cutoff"):
                _require(_finite(p[name]), "missing method setting")
            for name in ("lower", "upper", "n_sd", "pad_aa"):
                _require(
                    d["length_bounds"][name] is None or _finite(d["length_bounds"][name]),
                    "length bounds",
                )
            for scale in ("domain", "full"):
                for feature in KEYS:
                    summary = d["summaries"][scale][feature]
                    for name in ("min", "max", "median"):
                        _require(
                            summary[name] is None or _finite(summary[name]), "comparison summary"
                        )
            _require(isinstance(p["note"], str), "provenance note")
            _require(_finite(p["pipeline_threshold"]), "pipeline threshold")
            _require([f["key"] for f in d["features"]] == list(KEYS), "property definitions")
            _require(
                isinstance(d["membership_audit"], list) and isinstance(d["summaries"], dict),
                "comparison context",
            )
            for f in d["features"]:
                _require(
                    all(isinstance(f[name], str) for name in ("label", "unit", "description")),
                    "property labels",
                )
            records, accessions = {}, set()
            for r in d["records"]:
                _require(
                    r["protein_id"] not in records and r["accession"] not in accessions,
                    "duplicate protein",
                )
                _require(
                    all(
                        isinstance(r[name], str)
                        for name in (
                            "sequence",
                            "organism",
                            "structure_status",
                            "accession",
                            "protein_id",
                        )
                    ),
                    "protein text fields",
                )
                seq, start, end = r["sequence"], r["start"], r["end"]
                _require(
                    isinstance(start, int)
                    and not isinstance(start, bool)
                    and isinstance(end, int)
                    and not isinstance(end, bool)
                    and 1 <= start <= end <= len(seq),
                    "residue coordinates",
                )
                _require(re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", seq), "nonstandard sequence")
                parts = r["protein_id"].split("|")
                _require(
                    len(parts) == 4
                    and parts[0] == r["accession"]
                    and parts[1] == d["domain"]
                    and parts[3] == f"{start}-{end}"
                    and r["domain"] == d["domain"],
                    "protein/domain identity",
                )
                _require(
                    sequence_hash(seq) == r["sequence_sha256"]
                    and sequence_hash(seq[start - 1 : end]) == r["domain_sequence_sha256"],
                    "sequence checksum",
                )
                protein = (d["run"], d["og"], r["accession"])
                _require(
                    full_sequences.get(protein, seq) == seq,
                    "conflicting full sequences for one protein",
                )
                full_sequences[protein] = seq
                _require(
                    _finite(r["physchem_z"])
                    and isinstance(r["pipeline_outlier"], bool)
                    and r["pipeline_outlier"] == (r["physchem_z"] > p["pipeline_threshold"]),
                    "pipeline flag",
                )
                _require(isinstance(r["full_length_outlier"], bool), "length warning")
                for scale in ("domain", "full"):
                    for feature in KEYS:
                        value = r["values"][scale][feature]
                        _require(value is None or _finite(value), "property must be finite or null")
                        stat = r["stats"][scale].get(feature, {})
                        for field in ("z", "percentile"):
                            _require(
                                stat.get(field) is None or _finite(stat[field]),
                                "invalid property statistic",
                            )
                        _require(isinstance(stat.get("unusual", False), bool), "property flag")
                records[r["protein_id"]] = r
                accessions.add(r["accession"])
            contexts[key] = (d, records)
        _require(bool(contexts), "no datasets")
        _require(context_key(cohort["active"]) in contexts, "active dataset absent")
        avoid, selected = set(), set()
        for item in cohort["avoid"]:
            d, records = contexts[context_key(item)]
            _require(
                item["data_fingerprint"] == d["provenance"]["fingerprint"], "stale avoid reference"
            )
            _require(
                item["accession"] in {r["accession"] for r in records.values()},
                "unknown avoided protein",
            )
            key = (item["run"], item["og"], item["accession"])
            _require(key not in avoid, "duplicate avoid flag")
            avoid.add(key)
        for item in cohort["core"]:
            d, records = contexts[context_key(item)]
            r = records[item["protein_id"]]
            _require(
                item["data_fingerprint"] == d["provenance"]["fingerprint"],
                "stale selection reference",
            )
            key = (*context_key(item), item["protein_id"])
            _require(key not in selected, "duplicate selection")
            _require(
                (d["run"], d["og"], r["accession"]) not in avoid,
                "protein is both selected and avoided",
            )
            selected.add(key)
        return cohort
    except (KeyError, TypeError, AttributeError, IndexError) as exc:
        raise ValueError(f"Invalid cohort: missing or malformed field {exc}") from exc


def create(datasets, core=(), avoid=(), *, active=None, controls=None):
    _require(bool(datasets), "no datasets")
    datasets = copy.deepcopy(datasets)
    for d in datasets:
        for model in d["provenance"].get("models", {}).values():
            if "path" in model:
                model["file_name"] = Path(model.pop("path")).name
        for r in d["records"]:
            r["sequence_sha256"] = sequence_hash(r["sequence"])
            r["domain_sequence_sha256"] = sequence_hash(r["sequence"][r["start"] - 1 : r["end"]])
    contexts = {context_key(d): d for d in datasets}

    def references(items):
        return [
            {
                **copy.deepcopy(item),
                "data_fingerprint": item.get(
                    "data_fingerprint", contexts[context_key(item)]["provenance"]["fingerprint"]
                ),
            }
            for item in items
        ]

    result = dict(
        kind=CONTRACT["kind"],
        schema_version=1,
        created_utc=datetime.now(timezone.utc).isoformat(),  # noqa: UP017 — Python 3.10
        datasets=datasets,
        core=references(core),
        avoid=references(avoid),
        active=active or {k: datasets[0][k] for k in ("run", "og", "domain")},
        controls=copy.deepcopy(controls or {}),
    )
    return validate(result)


def selected_items(cohort):
    validate(cohort)
    contexts = {context_key(d): d for d in cohort["datasets"]}
    for item in cohort["core"]:
        d = contexts[context_key(item)]
        yield d, next(r for r in d["records"] if r["protein_id"] == item["protein_id"])


def property_rows(cohort):
    rows = []
    for d, r in selected_items(cohort):
        for scale in ("domain", "full"):
            for f in d["features"]:
                stat = r["stats"][scale].get(f["key"], {})
                rows.append(
                    dict(
                        run=d["run"],
                        og=d["og"],
                        domain=d["domain"],
                        accession=r["accession"],
                        protein_id=r["protein_id"],
                        organism=r["organism"],
                        domain_start=r["start"],
                        domain_end=r["end"],
                        scale=scale,
                        property=f["key"],
                        unit=f["unit"],
                        value=r["values"][scale][f["key"]],
                        percentile=stat.get("percentile"),
                        z=stat.get("z"),
                        property_unusual=stat.get("unusual", False),
                        additional_outlier=not r["pipeline_outlier"] and stat.get("unusual", False),
                        pipeline_domain_outlier=r["pipeline_outlier"],
                        saved_physchem_score=r["physchem_z"],
                        score_basis=d["provenance"]["score_basis"],
                        score_field=d["provenance"]["score_field"],
                        pipeline_threshold=d["provenance"]["pipeline_threshold"],
                        full_length=len(r["sequence"]),
                        full_length_warning=r["full_length_outlier"],
                        length_lower=d["length_bounds"]["lower"],
                        length_upper=d["length_bounds"]["upper"],
                        structure_status=r["structure_status"],
                        data_fingerprint=d["provenance"]["fingerprint"],
                        sequence_sha256=r["sequence_sha256"],
                        domain_sequence_sha256=r["domain_sequence_sha256"],
                        cohort_schema_version=1,
                    )
                )
    return rows


def csv_text(rows, columns=None):
    columns = columns or list(dict.fromkeys(k for row in rows for k in row))
    output = io.StringIO(newline="")
    writer = csv.DictWriter(
        output, fieldnames=columns, quoting=csv.QUOTE_ALL, lineterminator="\r\n"
    )
    writer.writeheader()
    for row in rows:
        writer.writerow({k: str(v).lower() if isinstance(v, bool) else v for k, v in row.items()})
    return output.getvalue()


def fasta(cohort, scale="full"):
    if scale not in {"full", "domain"}:
        raise ValueError("FASTA scale must be full or domain")
    seen, entries = set(), []
    for d, r in selected_items(cohort):
        domain = scale == "domain"
        label = d["domain"] if domain else "full"
        key = (d["run"], d["og"], r["accession"], label)
        if key in seen:
            continue
        seen.add(key)
        sequence = r["sequence"][r["start"] - 1 : r["end"]] if domain else r["sequence"]
        identifier = "|".join(
            quote(part, safe="") for part in (r["accession"], d["og"], label, d["run"])
        )
        organism = " ".join(r["organism"].split())
        detail = f"residues={r['start']}-{r['end']}" if domain else "full_length"
        checksum = r["domain_sequence_sha256"] if domain else r["sequence_sha256"]
        entries.append(
            f">{identifier} {detail} sha256={checksum} {organism}".rstrip()
            + "\n"
            + "\n".join(sequence[i : i + 80] for i in range(0, len(sequence), 80))
        )
    return "\n".join(entries) + ("\n" if entries else "")


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Export saved cohort JSON without AWS or pipeline dependencies"
    )
    parser.add_argument("cohort", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="New output directory")
    args = parser.parse_args(argv)
    cohort = validate(json.loads(args.cohort.read_text()))
    outputs = {
        "selected_properties.csv": csv_text(property_rows(cohort), COLUMNS),
        "selected_full_proteins.fasta": fasta(cohort),
        "selected_domains.fasta": fasta(cohort, "domain"),
        "avoid_flags.csv": csv_text(cohort["avoid"]),
    }
    args.out.mkdir(parents=True, exist_ok=False)
    for name, content in outputs.items():
        (args.out / name).write_bytes(content.encode())
    print(f"Exported {len(cohort['core'])} domain selections to {args.out}")


if __name__ == "__main__":
    main()
