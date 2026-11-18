"""Saved validation evidence for MCP and report writers; no network or recalculation."""

from __future__ import annotations
import argparse
import copy
import json
import math
from html import escape
from pathlib import Path

from .cohort import context_key, validate
from .context import DomainId, RunContext


def load(path):
    return validate(json.loads(Path(path).read_text()))


def summary(cohort, *, offset=0, limit=20):
    """Bounded context index; full sequences and background records stay on disk."""
    validate(cohort)
    if offset < 0 or not 1 <= limit <= 100:
        raise ValueError("Use offset >= 0 and limit between 1 and 100")
    contexts = []
    for d in cohort["datasets"][offset : offset + limit]:
        key = context_key(d)
        contexts.append(
            {
                **{k: d[k] for k in ("run", "og", "domain")},
                "n_background": len(d["records"]),
                "n_selected": sum(context_key(r) == key for r in cohort["core"]),
                "n_avoid_flags_recorded_here": sum(context_key(r) == key for r in cohort["avoid"]),
                "data_fingerprint": d["provenance"]["fingerprint"],
            }
        )
    return {
        "kind": cohort["kind"],
        "schema_version": cohort["schema_version"],
        "created_utc": cohort["created_utc"],
        "n_contexts": len(cohort["datasets"]),
        "n_selected": len(cohort["core"]),
        "n_avoid": len(cohort["avoid"]),
        "offset": offset,
        "contexts": contexts,
    }


def members(cohort, run, og, domain, *, offset=0, limit=50):
    """Bounded member identities and selection status for one exact saved context."""
    validate(cohort)
    if offset < 0 or not 1 <= limit <= 100:
        raise ValueError("Use offset >= 0 and limit between 1 and 100")
    key = (RunContext.from_value(run).run_root, og, DomainId.parse(domain).label)
    d = next((d for d in cohort["datasets"] if context_key(d) == key), None)
    if d is None:
        raise ValueError("Requested run/OG/exact domain is absent from the saved cohort")
    selected = {a["protein_id"] for a in cohort["core"] if context_key(a) == key}
    avoided = {a["accession"] for a in cohort["avoid"] if (a["run"], a["og"]) == key[:2]}
    return {
        "run": key[0],
        "og": og,
        "domain": key[2],
        "n_members": len(d["records"]),
        "offset": offset,
        "members": [
            {
                "accession": r["accession"],
                "protein_id": r["protein_id"],
                "organism": r["organism"],
                "selected": r["protein_id"] in selected,
                "avoid": r["accession"] in avoided,
            }
            for r in d["records"][offset : offset + limit]
        ],
    }


def candidate(cohort, run, og, domain, accession):
    """Exact saved context, including copy, with property-specific background statistics.

    Does not substitute the server's current run or join a collapsed triage row.
    Avoid status applies to the protein across domains within its run and OG.
    """
    validate(cohort)
    root, label = RunContext.from_value(run).run_root, DomainId.parse(domain).label
    datasets = [d for d in cohort["datasets"] if context_key(d) == (root, og, label)]
    if not datasets:
        raise ValueError("Requested run/OG/exact domain is absent from the saved cohort")
    d = datasets[0]
    records = [r for r in d["records"] if r["accession"] == accession]
    if len(records) != 1:
        raise ValueError("Requested accession must identify exactly one saved domain member")
    return _packet(cohort, d, records[0])


def _packet(cohort, d, r):
    root, og, label = context_key(d)
    accession = r["accession"]
    selected = any(
        context_key(a) == context_key(d) and a["protein_id"] == r["protein_id"]
        for a in cohort["core"]
    )
    avoided = next(
        (
            a
            for a in cohort["avoid"]
            if (a["run"], a["og"], a["accession"]) == (root, og, accession)
        ),
        None,
    )
    properties = []
    for f in d["features"]:
        k = f["key"]
        scales = {}
        for scale in ("domain", "full"):
            scales[scale] = {
                "value": r["values"][scale][k],
                **r["stats"][scale].get(k, {}),
                "background": {
                    **d["summaries"][scale][k],
                    "n_values": sum(x["values"][scale][k] is not None for x in d["records"]),
                },
            }
        properties.append(
            {
                "key": k,
                "label": f["label"],
                "unit": f["unit"],
                "description": f.get("description", ""),
                **scales,
            }
        )
    return copy.deepcopy(
        {
            "run": root,
            "og": og,
            "domain": label,
            "accession": accession,
            "protein_id": r["protein_id"],
            "organism": r["organism"],
            "domain_span": [r["start"], r["end"]],
            "full_length": len(r["sequence"]),
            "selected": selected,
            "avoid": avoided,
            "pipeline_domain_outlier": r["pipeline_outlier"],
            "saved_physchem_score": r["physchem_z"],
            "full_length_warning": r["full_length_outlier"],
            "length_bounds": d["length_bounds"],
            "structure_status": r["structure_status"],
            "sequence_sha256": r["sequence_sha256"],
            "domain_sequence_sha256": r["domain_sequence_sha256"],
            "provenance": {
                **{k: v for k, v in d["provenance"].items() if k not in {"models", "sources"}},
                "model": d["provenance"].get("models", {}).get(accession),
                "n_source_artifacts": len(d["provenance"].get("sources", {})),
                "comparison_sources": [
                    v
                    for k, v in d["provenance"].get("sources", {}).items()
                    if not k.startswith("shared/structures/")
                ],
            },
            "properties": properties,
            "n_background": len(d["records"]),
        }
    )


def reference(packet):
    """The stable saved-evidence identity stored in a candidate brief."""
    return {
        **{
            k: packet[k]
            for k in (
                "run",
                "og",
                "domain",
                "accession",
                "sequence_sha256",
                "domain_sequence_sha256",
            )
        },
        "data_fingerprint": packet["provenance"]["fingerprint"],
    }


def require_report_evidence(brief, detail):
    """Reject missing/wrong pinned evidence and incompatible original-score context.

    Rescaled presentation scores are deliberately not compared with original z.
    Older briefs without a reference or a cohort packet keep their existing behavior.
    """
    packet = (detail or {}).get("validation_cohort")
    if "validation_reference" in brief:
        if packet is None:
            raise ValueError("Saved brief requires validation cohort evidence")
        try:
            matches = brief["validation_reference"] == reference(packet)
        except (KeyError, TypeError) as exc:
            raise ValueError("Malformed validation cohort reference") from exc
        if not matches:
            raise ValueError(
                "Saved brief validation reference differs from supplied cohort evidence"
            )
    if packet is None:
        return
    for key in ("og", "domain", "accession"):
        if detail.get(key) != packet[key]:
            raise ValueError(f"Current report {key} differs from saved cohort evidence")
    for context in (brief.get("run_context"), detail.get("run_context")):
        if context and context.get("run_root") != packet["run"]:
            raise ValueError("Current report run differs from saved cohort evidence")
    if brief.get("candidate") and brief["candidate"] != {
        k: packet[k] for k in ("og", "domain", "accession")
    }:
        raise ValueError("Saved brief candidate differs from supplied cohort evidence")
    span = detail.get("domain_span") or {}
    if [span.get("start"), span.get("end")] != packet["domain_span"]:
        raise ValueError("Current report span differs from saved cohort evidence")
    source_domain = detail.get("physchem_source_domain")
    source_id = detail.get("physchem_source_protein_id")
    if (source_domain and source_domain != packet["domain"]) or (
        source_id and source_id != packet["protein_id"]
    ):
        raise ValueError("Original physchem source copy differs from saved cohort evidence")
    provenance = packet["provenance"]
    if (provenance.get("score_basis"), provenance.get("score_field")) != (
        "z",
        "physchem_peripherality_z",
    ):
        raise ValueError("Expected original physchem score provenance in saved cohort")
    axis = detail.get("axes", {}).get("physchem", {})
    original = axis.get("z_original")
    if original is None and detail.get("score_basis", "z") == "z":
        original = axis.get("z")  # Older original-z detail packets.
    saved = packet["saved_physchem_score"]
    try:
        if isinstance(original, bool) or isinstance(saved, bool):
            raise ValueError("boolean score")
        current, recorded = float(original), float(saved)
        matches = (
            math.isfinite(current)
            and math.isfinite(recorded)
            and math.isclose(current, recorded, rel_tol=1e-9, abs_tol=1e-12)
        )
    except (TypeError, ValueError):
        matches = False
    if not matches:
        raise ValueError(
            "Current original physchem score differs from saved cohort evidence "
            f"(current={original}, saved={saved}); use matching source revisions"
        )


def require_comparison_sources(packet, store):
    """Verify recorded non-model comparison inputs before mixing saved and live evidence.

    Older/local-only cohorts may lack remotely addressable source records. The
    exact identity and original-score checks still apply to those cohorts.
    """
    for source in packet["provenance"].get("comparison_sources", []):
        if not source.get("uri"):
            continue
        _, current = store.get(source["uri"])
        if current["sha256"] != source["sha256"]:
            raise ValueError("Comparison source differs from saved cohort: " + source["uri"])


def _value(value):
    return (
        "unavailable"
        if value is None
        else (f"{value:.5g}" if isinstance(value, float) else str(value))
    )


def _cell(scale):
    b = scale["background"]
    return (
        f"{_value(scale['value'])}; percentile {_value(scale.get('percentile'))}; "
        f"z {_value(scale.get('z'))}; background {_value(b['min'])}–{_value(b['max'])} "
        f"(median {_value(b['median'])}, n={b['n_values']})"
        + ("; ≥2 SD" if scale.get("unusual") else "")
    )


def property_table(packet):
    """Escaped HTML fragment used by the existing candidate brief renderer."""
    rows = "".join(
        f'<tr><th scope="row" title="{escape(p["description"])}">'
        + escape(f"{p['label']} ({p['unit']})")
        + "</th>"
        + "".join(f"<td>{escape(_cell(p[scale]))}</td>" for scale in ("domain", "full"))
        + "</tr>"
        for p in packet["properties"]
    )
    identity = f"{packet['run']} / {packet['og']} / {packet['domain']} / {packet['accession']}"
    prov = packet["provenance"]
    status = (
        f"Selected: {packet['selected']}; marked to avoid: {bool(packet['avoid'])}. "
        f"Pipeline domain outlier: {packet['pipeline_domain_outlier']} "
        f"({prov['score_field']}, basis {prov['score_basis']}, "
        f"score {_value(packet['saved_physchem_score'])}, cutoff {prov['pipeline_threshold']}). "
        f"Full-length warning: {packet['full_length_warning']} "
        f"(bounds {packet['length_bounds']['lower']}–{packet['length_bounds']['upper']} aa). "
        f"Structure: {packet['structure_status']}."
    )
    return (
        '<h3 class="sec-label sub">Saved validation cohort</h3>'
        '<div class="panel" style="overflow-x:auto;overflow-wrap:anywhere"><p>'
        + escape(identity)
        + "</p><p>"
        + escape(status)
        + "</p><p>Saved domain and full-protein values; percentiles and z-scores use "
        "the saved eligible background for each property. Unavailable values are not zero. "
        "These descriptive flags are not significance tests.</p>"
        '<table class="ev"><thead><tr>'
        '<th scope="col">Property</th><th scope="col">Domain</th>'
        '<th scope="col">Full protein</th></tr></thead><tbody>'
        + rows
        + "</tbody></table><p>Data fingerprint: "
        + escape(prov["fingerprint"])
        + "</p></div>"
    )


def markdown(cohort):
    """Report-writing evidence for selected exact domains, without authored conclusions."""
    validate(cohort)

    def safe(value):
        return escape(str(value)).replace("|", "&#124;").replace("\n", " ").replace("\r", " ")

    lines = [
        "# Validation cohort evidence",
        "",
        f"Saved {safe(cohort['created_utc'])}. {len(cohort['core'])} selected domain members; "
        f"{len(cohort['avoid'])} proteins marked to avoid.",
        "",
        "Values and background statistics come from the saved cohort, without recalculation. "
        "Pipeline flags use the recorded multivariate score and cutoff. Per-property ≥2 SD "
        "flags are descriptive, not significance tests. Missing values are unavailable, not zero.",
        "",
    ]
    contexts = {context_key(d): d for d in cohort["datasets"]}
    for ref in cohort["core"]:
        d = contexts[context_key(ref)]
        r = next(r for r in d["records"] if r["protein_id"] == ref["protein_id"])
        p = _packet(cohort, d, r)
        prov = p["provenance"]
        lines.extend(
            [
                f"## {safe(p['accession'])} · {safe(p['og'])} · {safe(p['domain'])}",
                "",
                f"Run: {safe(p['run'])}. Domain span: {p['domain_span']}; "
                f"full length: {p['full_length']}. "
                f"Background: {p['n_background']} eligible members.",
                "",
                f"Pipeline domain outlier: {p['pipeline_domain_outlier']} "
                f"({safe(prov['score_field'])}, basis {safe(prov['score_basis'])}, "
                f"score {_value(p['saved_physchem_score'])}, cutoff {prov['pipeline_threshold']}). "
                f"Full-length warning: {p['full_length_warning']} "
                f"(bounds {safe(p['length_bounds'])}). "
                f"Structure: {safe(p['structure_status'])}.",
                "",
                f"Data fingerprint: `{prov['fingerprint']}`. "
                f"Full sequence SHA-256: `{p['sequence_sha256']}`; "
                f"domain sequence SHA-256: `{p['domain_sequence_sha256']}`.",
                "",
                "| Property | Domain | Full protein |",
                "|---|---|---|",
            ]
        )
        lines.extend(
            f"| {safe(x['label'])} ({safe(x['unit'])}) | {safe(_cell(x['domain']))} | "
            f"{safe(_cell(x['full']))} |"
            for x in p["properties"]
        )
        lines.append("")
    if cohort["avoid"]:
        lines.extend(
            [
                "## Proteins marked to avoid",
                "",
                "Avoid status applies across domains in the same run and OG.",
                "",
            ]
        )
        lines.extend(
            f"- {safe(a['run'])} / {safe(a['og'])} / {safe(a['accession'])}: "
            f"{safe(a.get('reason', 'manual'))}; recorded in {safe(a['domain'])}."
            for a in cohort["avoid"]
        )
    return "\n".join(lines) + "\n"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cohort")
    parser.add_argument("--out", required=True, help="New Markdown evidence file")
    args = parser.parse_args(argv)
    report = markdown(load(args.cohort))
    with Path(args.out).open("x") as stream:
        stream.write(report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
