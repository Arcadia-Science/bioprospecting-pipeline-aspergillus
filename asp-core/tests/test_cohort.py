"""Portable cohort round trips, export parity and exact identity without pipeline dependencies."""

from __future__ import annotations
import copy
import csv
import io
import json
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from asp_core import cohort as c
from asp_core.context import RunContext
from asp_core.properties import FEATURES, KEYS

ROOT = Path(__file__).resolve().parents[2]
JS = ROOT / "scripts/validation_og_explorer/assets/cohort.js"


def dataset(domain="domain1", start=1, run="s3://example/run1"):
    records = []
    for acc in ("P1", "P2"):
        records.append(
            dict(
                accession=acc,
                protein_id=f"{acc}|{domain}|test|{start}-{start+1}",
                domain=domain,
                start=start,
                end=start + 1,
                sequence="ACDE",
                organism='Aspergillus, "test"',
                physchem_z=0.0,
                pipeline_outlier=False,
                full_length_outlier=False,
                structure_status="Full model unavailable",
                values={
                    s: {k: 0.0 if k == "gravy_kyte_doolittle" else None for k in KEYS}
                    for s in ("domain", "full")
                },
                stats={
                    s: {"gravy_kyte_doolittle": dict(z=0.0, percentile=50.0, unusual=False)}
                    for s in ("domain", "full")
                },
            )
        )
    return dict(
        run=run,
        og="OG0000001",
        domain=domain,
        records=records,
        features=copy.deepcopy(FEATURES),
        membership_audit=[
            dict(accession=r["accession"], included=True, reason="scored") for r in records
        ],
        summaries={
            s: {k: dict(min=None, max=None, median=None) for k in KEYS} for s in ("domain", "full")
        },
        length_bounds=dict(lower=1, upper=10, n_sd=2, pad_aa=5),
        provenance=dict(
            fingerprint=("a" if domain == "domain1" else "b") * 64,
            property_schema_version=1,
            run_context=RunContext.from_value(run).to_dict(),
            score_basis="z",
            score_field="physchem_peripherality_z",
            pipeline_threshold=3.5,
            surface_rel_sasa=0.25,
            salt_bridge_cutoff=4.0,
            note="Synthetic fixture",
            models={"P1": dict(path="/private/models/P1.pdb", sha256="c" * 64)},
        ),
    )


@pytest.fixture
def saved():
    ds = [dataset(), dataset("domain1_copy2", 3)]
    refs = [
        dict(run=d["run"], og=d["og"], domain=d["domain"], protein_id=d["records"][0]["protein_id"])
        for d in ds
    ]
    avoid = [
        dict(
            run=ds[0]["run"],
            og=ds[0]["og"],
            domain="domain1",
            accession="P2",
            reason="manual",
            property="gravy_kyte_doolittle",
        )
    ]
    return c.create(ds, refs, avoid)


def browser(payload, expression):
    node = shutil.which("node")
    if not node:
        pytest.skip("Node is required for browser/Python contract parity")
    source = "globalThis.COHORT_CONTRACT=" + json.dumps(c.CONTRACT) + ";\n" + JS.read_text()
    source += "\nconst input=JSON.parse(require('fs').readFileSync(0,'utf8'));\n"
    source += (
        "(async()=>{try{console.log(JSON.stringify("
        + expression
        + "));}catch(e){console.log(JSON.stringify({error:e.message}));}})();"
    )
    result = subprocess.run(
        [node, "-e", source], input=json.dumps(payload), text=True, capture_output=True, check=True
    )
    return json.loads(result.stdout)


def test_roundtrip_preserves_cohort_and_comparison_context(saved):
    restored = c.validate(json.loads(json.dumps(saved)))
    assert restored == saved

    assert len(restored["datasets"][0]["records"]) == 2  # background is retained, not just P1
    assert restored["datasets"][0]["provenance"]["models"]["P1"]["file_name"] == "P1.pdb"
    assert "/private/models" not in json.dumps(saved)
    assert len(c.property_rows(saved)) == 2 * 2 * len(KEYS)
    assert c.fasta(saved).count(">") == 1
    assert c.fasta(saved, "domain").count(">") == 2
    assert "\nAC\n" in c.fasta(saved, "domain") and "\nDE\n" in c.fasta(saved, "domain")
    assert "P2" not in c.fasta(saved)


@pytest.mark.parametrize("collection", ["core", "avoid"])
def test_create_rejects_stale_references(saved, collection):
    saved[collection][0]["data_fingerprint"] = "f" * 64
    with pytest.raises(ValueError, match="stale"):
        c.create(saved["datasets"], saved["core"], saved["avoid"])
    result = browser(
        saved,
        "await ValidationCohort.create(input.datasets,input.core,input.avoid,input.active)",
    )
    assert "stale" in result["error"]


def test_browser_and_python_exports_match(saved):
    result = browser(
        saved,
        "(await ValidationCohort.verify(input), {rows:ValidationCohort.rows(input),"
        "csv:ValidationCohort.csv(ValidationCohort.rows(input),COHORT_CONTRACT.csv_columns),"
        "full:ValidationCohort.fasta(input),domains:ValidationCohort.fasta(input,'domain')})",
    )
    assert "error" not in result, result
    assert result["rows"] == c.property_rows(saved)
    assert result["full"] == c.fasta(saved)
    assert result["domains"] == c.fasta(saved, "domain")
    rows = list(csv.DictReader(io.StringIO(result["csv"])))
    assert len(rows) == 84
    assert rows[0]["organism"] == 'Aspergillus, "test"'
    assert float(rows[0]["value"]) == 0
    assert rows[1]["value"] == ""  # missing is not zero
    python_rows = list(csv.DictReader(io.StringIO(c.csv_text(c.property_rows(saved), c.COLUMNS))))
    for a, b in zip(rows, python_rows, strict=True):
        for key in a:
            if key in {"value", "z", "percentile", "saved_physchem_score"} and a[key]:
                assert float(a[key]) == float(b[key])
            else:
                assert a[key] == b[key]


def test_browser_created_json_is_readable_by_python(saved):
    result = browser(
        saved,
        "await ValidationCohort.create(input.datasets,input.core,input.avoid,"
        "input.active,input.controls)",
    )
    assert c.validate(result)["core"] == saved["core"]
    assert result["datasets"] == saved["datasets"]


@pytest.mark.parametrize(
    "change",
    [
        "schema",
        "checksum",
        "coordinates",
        "copy",
        "stale",
        "duplicate",
        "avoid",
        "nonfinite",
        "context",
        "run_context",
        "missing_summary",
        "property_schema",
        "property_flag",
        "collection",
    ],
)
def test_invalid_imports_rejected_in_both_runtimes(saved, change):
    d, r = saved["datasets"][0], saved["datasets"][0]["records"][0]
    if change == "schema":
        saved["schema_version"] = 2
    elif change == "checksum":
        r["sequence"] = "AAAA"
    elif change == "coordinates":
        r["start"] = 0
    elif change == "copy":
        r["domain"] = "domain12"
    elif change == "stale":
        saved["core"][0]["data_fingerprint"] = "f" * 64
    elif change == "duplicate":
        saved["core"].append(copy.deepcopy(saved["core"][0]))
    elif change == "avoid":
        saved["avoid"][0]["accession"] = "P1"
    elif change == "nonfinite":
        r["values"]["full"]["isoelectric_point"] = "NaN"
    elif change == "context":
        saved["datasets"].append(copy.deepcopy(d))
    elif change == "run_context":
        d["provenance"]["run_context"]["run_id"] = "another"
    elif change == "property_schema":
        d["provenance"]["property_schema_version"] = True
    elif change == "property_flag":
        r["stats"]["full"]["gravy_kyte_doolittle"]["unusual"] = None
    elif change == "collection":
        saved["core"] = {}
    elif change == "missing_summary":
        del d["summaries"]["full"]
    with pytest.raises(ValueError):
        c.validate(saved)
    assert "Invalid cohort:" in browser(saved, "await ValidationCohort.verify(input)")["error"]


def test_full_sequences_cannot_conflict_across_domain_snapshots(saved):
    r = saved["datasets"][1]["records"][0]
    r["sequence"] = "AAAA"
    r["sequence_sha256"] = c.sequence_hash("AAAA")
    r["domain_sequence_sha256"] = c.sequence_hash("AA")
    with pytest.raises(ValueError, match="conflicting full sequences"):
        c.validate(saved)
    assert (
        "conflicting full sequences"
        in browser(saved, "await ValidationCohort.verify(input)")["error"]
    )


def test_same_accession_across_runs_has_distinct_fasta_identifier():
    ds = [dataset(), dataset(run="s3://other/run1")]
    refs = [
        dict(run=d["run"], og=d["og"], domain=d["domain"], protein_id=d["records"][0]["protein_id"])
        for d in ds
    ]
    value = c.create(ds, refs)
    headers = [line.split()[0] for line in c.fasta(value).splitlines() if line.startswith(">")]
    assert len(set(headers)) == 2
    assert browser(value, "ValidationCohort.fasta(input)") == c.fasta(value)


def test_empty_core_with_avoid_flags_is_valid(saved):
    saved["core"] = []
    assert c.property_rows(saved) == []
    assert c.fasta(saved) == ""
    assert (
        browser(saved, "(await ValidationCohort.verify(input),ValidationCohort.fasta(input))") == ""
    )


def test_cli_exports_without_site_packages(saved, tmp_path):
    source = tmp_path / "cohort.json"
    source.write_text(json.dumps(saved))
    output = tmp_path / "export"
    command = (
        "import sys; sys.path.insert(0,"
        + repr(str(ROOT / "asp-core"))
        + "); from asp_core.cohort import main; main()"
    )
    subprocess.run(
        [sys.executable, "-S", "-c", command, str(source), "--out", str(output)],
        check=True,
        capture_output=True,
    )
    assert (output / "selected_domains.fasta").read_text() == c.fasta(saved, "domain")
    assert list(csv.DictReader((output / "avoid_flags.csv").open()))[0]["accession"] == "P2"
