"""Run-backed explorer: provenance, exact domain cohorts and missing-data behavior."""

from __future__ import annotations
import csv
import io
import json
import sys
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts"), str(ROOT / "pipeline"), str(ROOT / "asp-core")]
from validation_og_explorer import data  # noqa: E402
from validation_og_explorer.server import Application, run_root  # noqa: E402

OG = "OG0000001"


def rows_text(rows, separator=","):
    text = io.StringIO()
    writer = csv.DictWriter(text, fieldnames=list(rows[0]), delimiter=separator)
    writer.writeheader()
    writer.writerows(rows)
    return text.getvalue()


def seal(root):
    files = [
        dict(path=str(p.relative_to(root)), sha256=data.digest(p), bytes=p.stat().st_size)
        for p in root.rglob("*")
        if p.is_file() and p.name != "manifest.json"
    ]
    (root / "manifest.json").write_text(
        json.dumps(
            dict(
                schema_version=1,
                complete=True,
                orthogroups=[OG],
                run_root="s3://example/run-1",
                files=files,
            )
        )
    )


@pytest.fixture
def bundle(tmp_path):
    root = tmp_path / "bundle"

    def write(name, text):
        p = root / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text)

    config = dict(
        analysis=dict(
            thresholds=dict(peripherality_z=3.5, surface_rel_sasa=0.25, salt_bridge_cutoff=4),
            filters=dict(length_sd=2, length_pad_aa=5),
        )
    )
    write("shared/run/provenance/pipeline.yaml", yaml.safe_dump(config))
    members, assignments, scores, props, fasta = [], [], [], [], []
    for i in range(8):
        acc = f"P{i}"
        sequence = "ACDEFGHIKLMNPQRSTVWY" * (30 if i == 7 else 3)
        fasta.append(f">{acc}\n{sequence}\n")
        members.append(dict(accession=acc, fasta_header=acc, full_structure_paths=""))
        for domain, start, end in [("domain1", 1, 19), ("domain1_copy2", 20, 38)]:
            pid = f"{acc}|{domain}|test|{start}-{end}"
            assignments.append(dict(accession=acc, domain_label=domain, start=start, end=end))
            scores.append(
                dict(
                    domain="domain1",
                    protein_id=pid,
                    parent_protein=acc,
                    physchem_peripherality_z="" if i == 6 else i,
                )
            )
            props.append(data.dp.compute_properties(pid, sequence[start - 1 : end]))
    write(f"{OG}/members.csv", rows_text(members))
    write(f"{OG}/inputs/full_proteins.fa", "".join(fasta))
    write(f"{OG}/run/domain_splitting/manifests/{OG}_domains.tsv", rows_text(assignments, "\t"))
    write(
        f"{OG}/run/domain_properties/{OG}_physchem_peripherality_by_domain.csv", rows_text(scores)
    )
    write(f"{OG}/run/domain_properties/{OG}_domain1_properties.tsv", rows_text(props, "\t"))
    seal(root)
    return root


def build(root, tmp_path, domain="domain1", **kwargs):
    return data.prepare(data.Bundle(root, OG), domain, tmp_path / "cache", **kwargs)


def test_exact_copy_cohorts_and_full_sequence_flags(bundle, tmp_path):
    b = data.Bundle(bundle, OG)
    assert b.catalog()["domains"] == [
        dict(id="domain1", eligible=7),
        dict(id="domain1_copy2", eligible=7),
    ]
    first, copy = build(bundle, tmp_path), build(bundle, tmp_path, "domain1_copy2")
    assert first["provenance"]["score_field"] == "physchem_peripherality_z"
    assert first["provenance"]["score_basis"] == "z"
    assert first["provenance"]["run_context"]["run_root"] == "s3://example/run-1"
    assert [r["accession"] for r in first["records"]] == ["P0", "P1", "P2", "P3", "P4", "P5", "P7"]
    assert all(r["start"] == 20 and r["domain"] == "domain1_copy2" for r in copy["records"])
    assert all(r["values"]["domain"]["length"] == 19 for r in first["records"])
    assert first["records"][-1]["full_length_outlier"]
    assert len(first["records"][-1]["sequence"]) == 600
    assert sum(r["pipeline_outlier"] for r in first["records"]) == 3
    assert not first["membership_audit"][6]["included"]
    assert first["provenance"]["fingerprint"] != copy["provenance"]["fingerprint"]
    assert "meeting" not in json.dumps(first)


def test_missing_structure_does_not_remove_sequence_values(bundle, tmp_path):
    d = build(bundle, tmp_path)
    for r in d["records"]:
        assert r["values"]["full"]["isoelectric_point"] is not None
        assert r["values"]["full"]["surface_gravy"] is None
        assert r["values"]["domain"]["confident_surface_gravy"] is None
    assert d["summaries"]["full"]["surface_gravy"]["n"] == 0
    assert d["records"][0]["stats"]["domain"]["length"] == dict(
        z=None, percentile=50.0, unusual=False
    )


def test_cache_reuse_and_source_change(bundle, tmp_path, monkeypatch):
    first = build(bundle, tmp_path)
    monkeypatch.setattr(
        data, "structure_values", lambda *args: pytest.fail("Unexpected model work")
    )
    assert build(bundle, tmp_path) == first
    config = bundle / "shared/run/provenance/pipeline.yaml"
    cfg = yaml.safe_load(config.read_text())
    cfg["analysis"]["thresholds"]["peripherality_z"] = 6.5
    config.write_text(yaml.safe_dump(cfg))
    seal(bundle)
    updated = build(bundle, tmp_path)
    assert updated["provenance"]["fingerprint"] != first["provenance"]["fingerprint"]
    assert sum(r["pipeline_outlier"] for r in updated["records"]) == 1


def test_corrupt_files_and_mismatched_coordinates_fail(bundle, tmp_path):
    path = bundle / f"{OG}/run/domain_splitting/manifests/{OG}_domains.tsv"
    path.write_text(path.read_text().replace("P0\tdomain1\t1\t19", "P0\tdomain1\t2\t19"))
    with pytest.raises(ValueError, match="checksum"):
        build(bundle, tmp_path)
    seal(bundle)
    with pytest.raises(ValueError, match="coordinates disagree"):
        build(bundle, tmp_path)


def test_saved_domain_properties_are_not_silently_recalculated(bundle, tmp_path):
    path = bundle / f"{OG}/run/domain_properties/{OG}_domain1_properties.tsv"
    rows = data.table(path, "\t")
    rows[0]["isoelectric_point"] = 99
    path.write_text(rows_text(rows, "\t"))
    seal(bundle)
    with pytest.raises(ValueError, match="does not match"):
        build(bundle, tmp_path)


def test_empty_cohort_is_explicit(bundle, tmp_path):
    path = bundle / f"{OG}/run/domain_properties/{OG}_physchem_peripherality_by_domain.csv"
    rows = data.table(path)
    for r in rows:
        r["physchem_peripherality_z"] = ""
    path.write_text(rows_text(rows))
    seal(bundle)
    d = build(bundle, tmp_path)
    assert d["records"] == []
    assert d["length_bounds"]["lower"] is None
    assert d["summaries"]["full"]["length"]["n"] == 0


def test_model_mismatch_retains_saved_domain_values(bundle, tmp_path, monkeypatch):
    path = bundle / f"{OG}/run/domain_properties/{OG}_domain1_properties.tsv"
    rows = data.table(path, "\t")
    for r in rows:
        r["surface_gravy"] = 1.0
    path.write_text(rows_text(rows, "\t"))
    seal(bundle)
    models = tmp_path / "models"
    models.mkdir()
    (models / "P0.pdb").write_text("fixture")

    def values(*args, **kwargs):
        return {
            s: dict(
                surface_gravy=2.0,
                surface_charge_at_pH7=0.0,
                frac_charged_surface=0.0,
                n_salt_bridges_per100=0.0,
                confident_surface_gravy=2.0,
            )
            for s in ("domain", "full")
        }

    monkeypatch.setattr(data, "structure_values", values)
    d = build(bundle, tmp_path, models_dir=models)
    assert d["records"][0]["values"]["domain"]["surface_gravy"] == 1.0
    assert d["records"][0]["values"]["full"]["surface_gravy"] is None
    assert "does not reproduce" in d["records"][0]["structure_status"]


@pytest.mark.parametrize("run", ["latest", "auto", "../run", "s3://bucket", "s3://bucket/../run"])
def test_run_requires_explicit_safe_identity(run):
    with pytest.raises(ValueError):
        run_root(run)


def test_local_application_rejects_cross_run_requests(bundle, tmp_path):
    app = Application(tmp_path / "app", bundle=bundle)
    try:
        with pytest.raises(ValueError, match="restricted"):
            app.submit(dict(run="different", og=OG))
        with pytest.raises(ValueError):
            app.submit(dict(run=app.default_run, og="../../etc"))
        job = app.submit(dict(run=app.default_run, og=OG))
        app.executor.shutdown(wait=True)
        assert app.jobs[job]["status"] == "complete"
        assert app.jobs[job]["result"]["domains"][1]["id"] == "domain1_copy2"
    finally:
        app.executor.shutdown(wait=True)


@pytest.mark.parametrize("style", ["default", "arcadia", "arcadia_accessible"])
def test_report_theme_is_embedded_and_recorded(bundle, tmp_path, style):
    app = Application(tmp_path / "styled", bundle=bundle, style=style)
    try:
        page = app.page()
        assert "/* THEME_CSS */" not in page
        assert f'"style": "{style}"' in page
        assert "--sans:" in page
        if style.startswith("arcadia"):
            assert "--paper:#FDF8F2" in page
            assert "Atkinson Hyperlegible" in page
    finally:
        app.executor.shutdown(wait=True)


def test_static_collection_embeds_multiple_contexts_without_external_assets(bundle, tmp_path):
    import re

    from validation_og_explorer.static import render_static

    first = build(bundle, tmp_path)
    second = build(bundle, tmp_path, "domain1_copy2")
    html = render_static([first, second], style="arcadia_accessible")
    payload = json.loads(
        re.search(r'<script id="initial-data" type="application/json">(.*?)</script>', html, re.S)[
            1
        ]
    )
    assert payload["kind"] == "asp.validation-cohort" and payload["schema_version"] == 1
    assert len(payload["datasets"]) == 2
    assert payload["core"] == [] and payload["avoid"] == []
    assert 'src="/app.js"' not in html and 'src="/plotly.js"' not in html
    assert "/* THEME_CSS */" not in html
    assert "--paper:#FDF8F2" in html
    assert 'id="offline-og"' in html
    with pytest.raises(ValueError, match="unique"):
        render_static([first, first])


@pytest.fixture
def remote(bundle, monkeypatch):
    import boto3
    from moto import mock_aws
    from validation_og_explorer import server

    config_path = bundle / "shared/run/provenance/pipeline.yaml"
    config = yaml.safe_load(config_path.read_text())
    config["noveltree"] = {"og_fasta_prefixes": ["s3://example/inputs"]}
    config["afdb"] = {"bucket": "example", "structures_prefix": "models"}
    config_path.write_text(yaml.safe_dump(config))
    seal(bundle)
    with mock_aws():
        client = boto3.client("s3", region_name="us-east-1")
        client.create_bucket(Bucket="example")

        def put(key, body):
            client.put_object(Bucket="example", Key=key, Body=body)

        for path in bundle.rglob("*"):
            if not path.is_file():
                continue
            relative = str(path.relative_to(bundle))
            if relative.startswith((f"{OG}/run/", "shared/run/")):
                put("run-1/" + relative.split("/run/", 1)[1], path.read_bytes())
        put(f"inputs/{OG}.fa", (bundle / OG / "inputs/full_proteins.fa").read_bytes())
        put(f"run-1/figures/{OG}.png", b"not an explorer input")
        put("models/proteome/P0.pdb", b"invalid model; saved sequence values remain")
        put("models/proteome/P6.pdb", b"unscored, must never download")
        put("models/proteome/unrelated.pdb", b"unrelated, must never download")
        calls = []

        class CountingClient:
            def head_object(self, **kwargs):
                calls.append(("head", kwargs["Key"]))
                return client.head_object(**kwargs)

            def get_object(self, **kwargs):
                calls.append(("get", kwargs["Key"]))
                return client.get_object(**kwargs)

            def get_paginator(self, operation):
                class Pages:
                    def paginate(self, **kwargs):
                        calls.append(("list", kwargs["Prefix"]))
                        return client.get_paginator(operation).paginate(**kwargs)

                return Pages()

        counted = CountingClient()
        monkeypatch.setattr(server.boto3, "client", lambda *a, **kw: counted)
        yield counted, calls, put


def test_remote_catalog_and_domains_fetch_only_needed_artifacts(remote, bundle, tmp_path):
    _, calls, _ = remote
    app = Application(tmp_path / "app")
    try:
        for job, domain in [("catalog", None), ("domain", "domain1"), ("copy", "domain1_copy2")]:
            app.jobs[job] = {}
            app.work(job, "s3://example/run-1", OG, domain)
            assert app.jobs[job]["status"] == "complete", app.jobs[job]
            if domain is None:
                assert len([key for op, key in calls if op == "get"]) == 4
                assert not any(key.startswith("models/") for _, key in calls)
            else:
                offline = build(bundle, tmp_path, domain)
                actual = app.jobs[job]["result"]
                # Remote fixture deliberately contains an invalid model; scientific values
                # match the model-free bundle, while its diagnostic correctly differs.
                for live, saved in zip(actual["records"], offline["records"], strict=True):
                    assert {k: v for k, v in live.items() if k != "structure_status"} == {
                        k: v for k, v in saved.items() if k != "structure_status"
                    }
                assert "Model parsing" in actual["records"][0]["structure_status"]
                assert actual["membership_audit"] == offline["membership_audit"]
        downloaded = [key for op, key in calls if op == "get"]
        assert len(downloaded) == len(set(downloaded)) == 6
        assert "models/proteome/P0.pdb" in downloaded
        assert not any(
            "P6.pdb" in key or "unrelated" in key or "figures" in key for key in downloaded
        )
        assert [key for op, key in calls if op == "list"] == [
            f"run-1/domain_properties/{OG}_",
            "models/",
        ]
    finally:
        app.executor.shutdown(wait=True)


def test_remote_reads_detect_overwritten_scores(remote, tmp_path):
    _, calls, put = remote
    app = Application(tmp_path / "app", structures=False)
    try:
        for job in ("before", "after"):
            app.jobs[job] = {}
            app.work(job, "s3://example/run-1", OG, "domain1")
            assert app.jobs[job]["status"] == "complete", app.jobs[job]
            if job == "before":
                result = app.jobs[job]["result"]
                source = next(
                    v for k, v in result["provenance"]["sources"].items() if "by_domain.csv" in k
                )
                from asp_core.artifacts import ArtifactStore

                path, _ = ArtifactStore(remote[0], app.artifact_cache).get(source["uri"])
                text = path.read_text().replace("P0,0", "P0,9")
                assert text != path.read_text()
                put(source["uri"].split("s3://example/", 1)[1], text)
        before, after = (app.jobs[job]["result"] for job in ("before", "after"))
        assert not before["records"][0]["pipeline_outlier"]
        assert after["records"][0]["pipeline_outlier"]
        assert before["provenance"]["fingerprint"] != after["provenance"]["fingerprint"]
        assert not any(key.startswith("models/") for _, key in calls)
    finally:
        app.executor.shutdown(wait=True)


def test_sequence_calculations_are_reused_across_domains(bundle, tmp_path, monkeypatch):
    build(bundle, tmp_path)
    original = data.dp.compute_properties
    calls = []

    def calculate(identifier, sequence):
        calls.append(sequence)
        return original(identifier, sequence)

    monkeypatch.setattr(data.dp, "compute_properties", calculate)
    build(bundle, tmp_path, "domain1_copy2")
    assert len(calls) == 1  # only the distinct second-domain sequence, no repeated full proteins
