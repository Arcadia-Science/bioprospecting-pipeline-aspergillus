"""Tests for the brief builder's run resolution (scripts/build_candidate_brief.py).

The builder pulls most inputs from a run's S3 prefix keyed by `--run-id`, but read
the `outlier_summary.csv` — the source of the candidate's z-scores, driver
attributions and domain spans — from the local `data/figures/` tree
unconditionally. Naming a run whose table wasn't the one on disk therefore
produced a brief that MIXED runs, silently. These tests pin the fix.

Lives under `pipeline/tests/` (rather than an untested `scripts/` tree) so CI
picks it up; the module is imported by path like the other script consumers.
"""

from __future__ import annotations
import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import build_candidate_brief as bcb  # noqa: E402

CSV = (
    "og,domain,accession,domain_start,domain_end\n"
    "OG0001778,domain1,ACC1,10,90\n"
    "OG0001778,domain2,ACC1,120,200\n"
)
OTHER_RUN_CSV = "og,domain,accession,domain_start,domain_end\nOG0001778,domain1,ACC1,999,1099\n"
RUN_ROOT = bcb.layout.run_root("2026_08_trial40")
CUSTOM_ROOT = "s3://external-results/research/2026_08_trial40"
OTHER_ROOT = bcb.layout.run_root("2026_07_cleanroom")


@pytest.fixture(autouse=True)
def _clear_cache():
    bcb._summary_rows.cache_clear()
    yield
    bcb._summary_rows.cache_clear()


@pytest.fixture
def local_summary(tmp_path, monkeypatch):
    """Point the module's local-summary constants at a tmp copy."""

    def _write(run_root: str | None, csv_text: str = CSV, *, legacy_meta=False):
        csv = tmp_path / "outlier_summary.csv"
        csv.write_text(csv_text)
        monkeypatch.setattr(bcb, "_LOCAL_SUMMARY_CSV", str(csv))
        meta = tmp_path / "outlier_summary.meta.json"
        meta.unlink(missing_ok=True)
        if run_root is not None:
            record = {"run_id": bcb.RunContext.from_value(run_root).run_id}
            if not legacy_meta:
                record["run_root"] = run_root
                record["csv_sha256"] = hashlib.sha256(csv.read_bytes()).hexdigest()
            meta.write_text(json.dumps(record))
        monkeypatch.setattr(bcb, "_LOCAL_SUMMARY_META", str(meta))
        return csv

    return _write


@pytest.mark.parametrize("run_root", [RUN_ROOT, CUSTOM_ROOT])
def test_local_table_used_when_its_run_root_and_checksum_match(
    local_summary, monkeypatch, run_root
):
    local_summary(run_root)
    monkeypatch.setattr(
        bcb, "_s3_text", lambda uri: pytest.fail(f"must not read S3, asked for {uri}")
    )
    rows = bcb._summary_rows(run_root)
    assert [r["domain"] for r in rows] == ["domain1", "domain2"]


def test_summary_cache_and_local_copy_distinguish_same_run_id_in_two_buckets(
    local_summary, monkeypatch
):
    local_summary(RUN_ROOT, OTHER_RUN_CSV)
    requested = []

    def fetch(uri):
        requested.append(uri)
        assert uri == bcb.layout.join(CUSTOM_ROOT, bcb.layout.outlier_summary_key())
        return CSV

    monkeypatch.setattr(bcb, "_s3_text", fetch)
    local = bcb._spans_by_domain("OG0001778", RUN_ROOT)
    custom = bcb._spans_by_domain("OG0001778", CUSTOM_ROOT)
    assert local["domain1"]["ACC1"] == (999, 1099)
    assert custom["domain1"]["ACC1"] == (10, 90)
    assert bcb._spans_by_domain("OG0001778", CUSTOM_ROOT) == custom
    assert len(requested) == 1


def test_summary_row_selects_from_the_requested_run(local_summary, monkeypatch):
    local_summary(OTHER_ROOT, OTHER_RUN_CSV)
    monkeypatch.setattr(bcb, "_s3_text", lambda uri: CSV)
    row = bcb._summary_row("OG0001778", "domain2", "ACC1", RUN_ROOT)
    assert (row["domain_start"], row["domain_end"]) == ("120", "200")


def test_unreadable_run_table_names_requested_uri(local_summary, monkeypatch):
    csv = local_summary(OTHER_ROOT, OTHER_RUN_CSV)
    monkeypatch.setattr(bcb, "_s3_text", lambda uri: None)
    with pytest.raises(SystemExit) as exc:
        bcb._summary_rows(CUSTOM_ROOT)
    message = str(exc.value)
    assert bcb.layout.join(CUSTOM_ROOT, bcb.layout.outlier_summary_key()) in message
    assert str(csv) in message


def test_missing_candidate_names_the_run(local_summary):
    local_summary(RUN_ROOT)
    with pytest.raises(SystemExit, match="2026_08_trial40"):
        bcb._summary_row("OG0001778", "domain9", "ACC1", RUN_ROOT)


@pytest.mark.parametrize("local_run", [None, CUSTOM_ROOT])
def test_legacy_or_missing_metadata_reads_from_s3(local_summary, monkeypatch, local_run):
    local_summary(local_run, OTHER_RUN_CSV, legacy_meta=True)
    monkeypatch.setattr(bcb, "_s3_text", lambda uri: CSV)
    assert bcb._summary_rows(CUSTOM_ROOT)[0]["domain_start"] == "10"


def test_metadata_for_previous_csv_cannot_authorize_new_bytes(local_summary, monkeypatch):
    csv = local_summary(CUSTOM_ROOT)
    csv.write_text(OTHER_RUN_CSV)
    monkeypatch.setattr(bcb, "_s3_text", lambda uri: CSV)
    assert bcb._summary_rows(CUSTOM_ROOT)[0]["domain_start"] == "10"


# --------------------------------------------------------------------------- #
# run_id resolution order
# --------------------------------------------------------------------------- #
class _Args:
    def __init__(self, run_id=None):
        self.run_id = run_id


def test_explicit_run_id_wins(monkeypatch):
    monkeypatch.setenv("OUTLIER_RUN_ID", "from_env")
    assert bcb._resolve_run_id(_Args("from_flag")) == "from_flag"


def test_outlier_run_id_env_is_used_when_no_flag(monkeypatch):
    """The same variable that points the MCP at a run, so the tool you scope with
    and the tool you report with can't disagree."""
    monkeypatch.setenv("OUTLIER_RUN_ID", "2026_08_trial40")
    assert bcb._resolve_run_id(_Args()) == "2026_08_trial40"


def test_blank_env_is_ignored(monkeypatch, local_summary):
    monkeypatch.setenv("OUTLIER_RUN_ID", "   ")
    local_summary(OTHER_ROOT)
    monkeypatch.setattr(bcb, "_discover_run", lambda: "newest_published")
    assert bcb._resolve_run_id(_Args()) == "newest_published"


def test_detail_preserves_distinct_score_sources_without_combining_spans():
    row = {
        "og": "OG1",
        "domain": "domain1",
        "accession": "ACC1",
        "physchem_source_domain": "domain1_copy2",
        "physchem_rescaled_source_domain": "domain1_copy2",
        "physchem_source_protein_id": "ACC1|domain1_copy2|101-150",
        "physchem_rescaled_source_protein_id": "ACC1|domain1_copy2|101-150",
        "physchem_domain_start": "101",
        "physchem_domain_end": "150",
        "structural_source_domain": "domain1_copy1",
        "structural_rescaled_source_domain": "domain1_copy2",
        "structural_domain_start": "10",
        "structural_domain_end": "59",
        "aromaticity_z": "4.5",
    }
    detail = bcb.build_detail(row, [None, None], None)
    assert detail["domain_span"] == {"start": None, "end": None}
    assert detail["physchem_source_protein_id"] == row["physchem_source_protein_id"]
    assert (
        detail["physchem_rescaled_source_protein_id"] == row["physchem_rescaled_source_protein_id"]
    )
    assert detail["physchem_domain_start"] == 101
    assert detail["structural_domain_end"] == 59
    assert detail["structural_source_domain"] == "domain1_copy1"
    assert detail["structural_rescaled_source_domain"] == "domain1_copy2"
    assert detail["patristic_source_domain"] is None
    assert detail["phys_drivers"]["aromaticity"]["z"] == 4.5


def test_unknown_shared_span_does_not_compute_whole_chain_confidence():
    assert bcb._plddt_over_span("ATOM      1  CA  MET A   1", None, None) is None


def test_brief_rejects_unknown_or_more_inclusive_bounds():
    with pytest.raises(ValueError, match="generation bounds"):
        bcb.build_divergence([], "P1", "OG1", "domain1", 0.7, 10)
    metadata = [{"conservation_min": 0.7}]
    with pytest.raises(ValueError, match="precomputed floor"):
        bcb.build_divergence([], "P1", "OG1", "domain1", 0.6, 10, metadata=metadata)
    assert (
        bcb.build_divergence([], "P1", "OG1", "domain1", 0.7, 10, metadata=metadata)["positions"]
        == []
    )
    with pytest.raises(ValueError, match="generation bounds"):
        bcb.build_struct([], "P1", "OG1", "domain1")
    assert (
        bcb.build_struct([], "P1", "OG1", "domain1", metadata=[{"min_deviation": 2.0}])[
            "min_deviation"
        ]
        == 2.0
    )


def test_alignment_cache_separates_runs_and_exact_copies(tmp_path, monkeypatch):
    requested = []

    def fetch(uri):
        requested.append(uri)
        return ">ACC1\n" + ("AAAA" if "runA/" in uri else "CCCC")

    monkeypatch.setattr(bcb, "_s3_text", fetch)
    assert bcb._aln_rows("s3://b/runA", "OG1", "domain1_copy2", tmp_path) == {"ACC1": "AAAA"}
    assert bcb._aln_rows("s3://b/runB", "OG1", "domain1_copy2", tmp_path) == {"ACC1": "CCCC"}
    bcb._aln_rows("s3://b/runA", "OG1", "domain1_copy2", tmp_path)
    assert len(requested) == 3  # shared artifact reader revalidates before reusing bytes
    bcb._aln_rows("s3://b/runA", "OG1", "domain12", tmp_path)
    assert len(requested) == 4
    assert requested[0].endswith("OG1_domain1_copy2.aln")


def test_spans_keep_copy_identity(local_summary):
    local_summary(CUSTOM_ROOT, CSV + "OG0001778,domain1_copy2,ACC1,300,390\n")
    spans = bcb._spans_by_domain("OG0001778", CUSTOM_ROOT)
    assert spans["domain1"]["ACC1"] == (10, 90)
    assert spans["domain1_copy2"]["ACC1"] == (300, 390)
    assert "domain12" not in spans


def test_custom_s3_run_can_scaffold_and_render_a_brief(tmp_path, monkeypatch, local_summary):
    local_summary(RUN_ROOT, OTHER_RUN_CSV)
    monkeypatch.delenv("OUTLIER_RUN_ID", raising=False)
    monkeypatch.setattr(bcb, "_discover_run", lambda: pytest.fail("run is already pinned"))
    monkeypatch.setattr(bcb, "_uniprot_go", lambda accession: [])

    og, domain, accession = "OG0001778", "domain1", "ACC1"
    div_key = bcb.layout.domain_divergent_positions_key(og, domain)
    artifacts = {
        bcb.layout.outlier_summary_key(): CSV,
        bcb.layout.domain_alignment_key(og, domain): ">ACC1\nAC\n>ACC2\nDC\n",
        div_key: "accession,alignment_col,conservation,kind,consensus_aa,target_aa\n",
        div_key + ".meta.csv": "conservation_min\n0.7\n",
    }
    requested = []

    def fetch(uri):
        requested.append(uri)
        assert uri.startswith(CUSTOM_ROOT + "/"), uri
        return artifacts.get(uri.removeprefix(CUSTOM_ROOT + "/"))

    monkeypatch.setattr(bcb, "_s3_text", fetch)
    config = tmp_path / "pipeline.yaml"
    config.write_text("noveltree:\n  og_fasta_prefixes: []\n")

    class Store:
        def get(self, uri):
            assert uri == CUSTOM_ROOT + "/provenance/pipeline.yaml"
            return config, {}

    monkeypatch.setattr(bcb, "_artifact_store", lambda: Store())
    args = [
        "build_candidate_brief.py",
        "--og",
        og,
        "--domain",
        domain,
        "--accession",
        accession,
        "--no-structure",
        "--func-ref",
        "none",
        "--style",
        "default",
        "--cache-dir",
        str(tmp_path / "cache"),
    ]
    brief = tmp_path / "brief.json"
    monkeypatch.setattr(sys, "argv", [*args, "--run-id", CUSTOM_ROOT, "--init-brief", str(brief)])
    assert bcb.main() == 0
    saved = json.loads(brief.read_text())
    assert saved["run_context"]["run_root"] == CUSTOM_ROOT
    assert saved["candidate"] == {"og": og, "domain": domain, "accession": accession}
    saved["title"] = "Candidate from a custom bucket"
    saved["literature"] = []
    brief.write_text(json.dumps(saved))

    # A later invocation must render using the saved full URI without a CLI override.
    bcb._summary_rows.cache_clear()
    rendered = tmp_path / "brief.html"
    monkeypatch.setattr(sys, "argv", [*args, "--brief", str(brief), "--out", str(rendered)])
    assert bcb.main() == 0
    assert "Candidate from a custom bucket" in rendered.read_text()
    assert requested.count(CUSTOM_ROOT + "/" + bcb.layout.outlier_summary_key()) == 2


def test_scaffold_pins_run_and_candidate(tmp_path, monkeypatch):
    monkeypatch.delenv("OUTLIER_RUN_ID", raising=False)
    path = tmp_path / "brief.json"
    detail = dict(
        og="OG1",
        domain="domain1_copy2",
        accession="ACC1",
        run_context=bcb.RunContext.from_value("runA").to_dict(),
    )
    bcb._init_brief(detail, path)
    args = _Args()
    args.brief = str(path)
    args.og, args.domain, args.accession = "OG1", "domain1_copy2", "ACC1"
    monkeypatch.setattr(bcb, "_discover_run", lambda: pytest.fail("saved run must be pinned"))
    assert bcb._resolve_context(args).run_id == "runA"
    args.run_id = "runB"
    with pytest.raises(SystemExit, match="differs"):
        bcb._resolve_context(args)
    args.run_id, args.accession = None, "ACC2"
    with pytest.raises(SystemExit, match="candidate differs"):
        bcb._resolve_context(args)


@pytest.fixture
def cohort_file(tmp_path, monkeypatch):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2] / "asp-core/tests"))
    from asp_core.cohort import create
    from test_cohort import dataset

    d = dataset(run=bcb.RunContext.from_value("runA").run_root)
    path = tmp_path / "cohort.json"
    path.write_text(json.dumps(create([d])))
    return path


def test_cohort_pins_run_without_discovery(cohort_file, monkeypatch):
    args = _Args()
    args.cohort = str(cohort_file)
    args.og, args.domain, args.accession = "OG0000001", "domain1", "P1"
    monkeypatch.setenv("OUTLIER_RUN_ID", "unrelated-run")
    monkeypatch.setattr(bcb, "_discover_run", lambda: pytest.fail("do not discover a cohort run"))
    with pytest.raises(SystemExit, match="differs"):
        bcb._resolve_context(args)
    monkeypatch.delenv("OUTLIER_RUN_ID")
    assert bcb._resolve_context(args).run_id == "runA"
    args.run_id = "wrong"
    with pytest.raises(SystemExit, match="exactly one"):
        bcb._resolve_context(args)


def test_cohort_report_rejects_changed_artifacts(cohort_file, tmp_path):
    packet = bcb.handoff.candidate(
        bcb.handoff.load(cohort_file), "runA", "OG0000001", "domain1", "P1"
    )
    bcb._check_validation_artifacts(packet, [1, 2], ">P1\nA-C\n")
    with pytest.raises(ValueError, match="span differs"):
        bcb._check_validation_artifacts(packet, [3, 4], ">P1\nAC\n")
    with pytest.raises(ValueError, match="sequence differs"):
        bcb._check_validation_artifacts(packet, [1, 2], ">P1\nDE\n")
    model = tmp_path / "model.pdb"
    model.write_text("changed model")
    with pytest.raises(ValueError, match="model differs"):
        bcb._check_validation_artifacts(packet, [1, 2], ">P1\nAC\n", model)
    assert "Saved validation cohort" in bcb.rcb._validation_cohort({"validation_cohort": packet})


@pytest.mark.parametrize("score", ["0", "8"])
def test_cohort_scaffold_uses_saved_run_configuration(cohort_file, tmp_path, monkeypatch, score):
    out = tmp_path / "brief.json"
    config = Path(__file__).resolve().parents[2] / "pipeline/pipeline.yaml"

    class Store:
        def get(self, uri):
            assert uri == bcb.layout.uri("runA", "provenance/pipeline.yaml")
            return config, {}

    monkeypatch.setattr(bcb, "_artifact_store", lambda: Store())
    monkeypatch.setattr(
        bcb,
        "_summary_row",
        lambda *a: {
            "og": "OG0000001",
            "domain": "domain1",
            "accession": "P1",
            "domain_start": "1",
            "domain_end": "2",
            "physchem_z": score,
        },
    )
    monkeypatch.setattr(
        bcb, "_s3_text", lambda uri: ">P1\nAC\n" if uri.endswith(".aln") else "column\n"
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "build_candidate_brief.py",
            "--og",
            "OG0000001",
            "--domain",
            "domain1",
            "--accession",
            "P1",
            "--cohort",
            str(cohort_file),
            "--init-brief",
            str(out),
            "--no-structure",
            "--cache-dir",
            str(tmp_path / "cache"),
        ],
    )
    if score == "8":
        with pytest.raises(ValueError, match="original physchem score differs"):
            bcb.main()
        assert not out.exists()
        return
    assert bcb.main() == 0
    brief = json.loads(out.read_text())
    assert brief["run_context"]["run_id"] == "runA"
    assert brief["validation_reference"]["data_fingerprint"] == "a" * 64
    args = _Args()
    args.brief = str(out)
    args.og, args.domain, args.accession = "OG0000001", "domain1", "P1"
    with pytest.raises(SystemExit, match="requires --cohort"):
        bcb._resolve_context(args)


@pytest.fixture
def pinned_report(cohort_file):
    packet = bcb.handoff.candidate(
        bcb.handoff.load(cohort_file), "runA", "OG0000001", "domain1", "P1"
    )
    row = {
        "og": packet["og"],
        "domain": packet["domain"],
        "accession": packet["accession"],
        "physchem_z": 0,
        "physchem_source_domain": packet["domain"],
        "physchem_source_protein_id": packet["protein_id"],
    }
    detail = bcb.build_detail(row, packet["domain_span"], None)
    detail["validation_cohort"] = packet
    detail["run_context"] = bcb.RunContext.from_value("runA").to_dict()
    brief = {
        "title": "Pinned report",
        "run_context": detail["run_context"],
        "validation_reference": bcb._validation_reference(packet),
    }
    return brief, detail


@pytest.mark.parametrize(
    "field",
    [
        "run",
        "og",
        "domain",
        "accession",
        "sequence_sha256",
        "domain_sequence_sha256",
        "data_fingerprint",
    ],
)
def test_renderer_enforces_each_pinned_reference_field(pinned_report, field):
    brief, detail = pinned_report
    brief["validation_reference"][field] = "different"
    with pytest.raises(ValueError, match="reference differs"):
        bcb.rcb.build(brief, None, detail, 0.95, "grantham")


def test_standalone_renderer_refuses_missing_or_wrong_cohort(pinned_report, tmp_path):
    import subprocess

    brief, detail = pinned_report
    brief_path, detail_path, out = (tmp_path / n for n in ("brief.json", "detail.json", "out.html"))
    brief_path.write_text(json.dumps(brief))
    command = [sys.executable, str(Path(bcb.rcb.__file__)), str(brief_path), "--out", str(out)]
    result = subprocess.run(command, capture_output=True, text=True)
    assert result.returncode != 0 and "requires validation cohort evidence" in result.stderr
    assert not out.exists()
    detail["validation_cohort"]["run"] = bcb.RunContext.from_value("runB").run_root
    detail_path.write_text(json.dumps(detail))
    result = subprocess.run(
        [*command, "--detail", str(detail_path)], capture_output=True, text=True
    )
    assert result.returncode != 0 and "reference differs" in result.stderr
    assert not out.exists()


@pytest.mark.parametrize("score", [8, None, float("nan"), float("inf"), True])
def test_report_rejects_changed_or_missing_original_score(pinned_report, score):
    brief, detail = pinned_report
    detail["score_basis"] = "z_rescaled"
    detail["axes"]["physchem"].update(z_original=score, z=0)
    with pytest.raises(ValueError, match="original physchem score differs"):
        bcb.rcb.build(brief, None, detail, 0.95, "grantham")


def test_report_accepts_distinct_rescaled_display_score(pinned_report):
    brief, detail = pinned_report
    detail["score_basis"] = "z_rescaled"
    detail["axes"]["physchem"].update(z_original=0, z=8, z_rescaled=8, outlier_z=True)
    html = bcb.rcb.build(brief, None, detail, 0.95, "grantham")
    assert "Saved validation cohort" in html


@pytest.mark.parametrize(
    "field,value",
    [
        ("physchem_source_domain", "domain1_copy2"),
        ("physchem_source_protein_id", "P1|domain1|changed-source|1-2"),
    ],
)
def test_report_rejects_changed_original_source_copy(pinned_report, field, value):
    brief, detail = pinned_report
    detail[field] = value
    with pytest.raises(ValueError, match="source copy differs"):
        bcb.rcb.build(brief, None, detail, 0.95, "grantham")


def test_renderer_rejects_different_domain_span(pinned_report):
    brief, detail = pinned_report
    detail["domain_span"] = {"start": 3, "end": 4}
    with pytest.raises(ValueError, match="span differs"):
        bcb.rcb.build(brief, None, detail, 0.95, "grantham")
