"""Acceptance tests for the path-resolver module.

For each S3 resolver, assert the URI starts with the configured bucket/prefix
and ends with the expected filename. For each local resolver, assert the Path
falls under `cfg.local_results_dir/summaries/`.
"""

from __future__ import annotations
import inspect
from pathlib import Path

import pytest
from asp_core import layout
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import load_config

OG = "OG0001778"
ACC = "A0A1L9RJ34"


@pytest.fixture(scope="module")
def cfg():
    return load_config()


def _s3_root(cfg) -> str:
    return f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/"


# ----- domain splitting -----


def test_domain_fasta(cfg):
    u = paths.domain_fasta("OG0000001", 2, cfg=cfg)
    assert u == _s3_root(cfg) + "domain_splitting/domain_fastas/OG0000001_domain2.fa"


def test_domain_pdb(cfg):
    u = paths.domain_pdb("OG0000001", "A0A1L9WTK5", 2, cfg=cfg)
    assert u.endswith("domain_splitting/domain_pdbs/OG0000001_A0A1L9WTK5_domain2.pdb")


def test_domain_manifest(cfg):
    u = paths.domain_manifest("OG0000001", cfg=cfg)
    assert u.endswith("domain_splitting/manifests/OG0000001_domains.tsv")


def test_domain_hits(cfg):
    u = paths.domain_hits("OG0000001", cfg=cfg)
    assert u.endswith("domain_splitting/hits/OG0000001_cath50_hits.tsv.gz")


def test_complete_members(cfg):
    u = paths.complete_members("OG0000001", cfg=cfg)
    assert u.endswith("domain_splitting/complete_members/OG0000001_complete_members.tsv")


def test_domain_index_local(cfg):
    p = paths.domain_index_local(cfg=cfg)
    assert p == cfg.local_results_dir / "summaries" / "domain_index.csv"


# ----- domain properties -----


def test_domain_property_table(cfg):
    u = paths.domain_property_table("OG0000001", 1, cfg=cfg)
    assert u.endswith("domain_properties/OG0000001_domain1_properties.tsv")


def test_domain_outlier_table(cfg):
    u = paths.domain_outlier_table("OG0000001", 1, cfg=cfg)
    assert u.endswith("domain_properties/OG0000001_domain1_outliers.tsv")


def test_domain_fasta_dir(cfg):
    u = paths.domain_fasta_dir(cfg=cfg)
    assert u.endswith("domain_splitting/domain_fastas")
    assert u.startswith("s3://")


def test_domain_presence(cfg):
    u = paths.domain_presence("OG0001778", cfg=cfg)
    assert u.endswith("domain_properties/OG0001778_domain_presence.csv")


def test_domain_cross_outliers(cfg):
    u = paths.domain_cross_outliers("OG0001778", cfg=cfg)
    assert u.endswith("domain_properties/OG0001778_cross_domain_outliers.tsv")


def test_physchem_peripherality(cfg):
    parent = paths.physchem_peripherality("OG0001778", cfg=cfg)
    by_domain = paths.physchem_peripherality("OG0001778", by_domain=True, cfg=cfg)
    assert parent.endswith("domain_properties/OG0001778_physchem_peripherality.csv")
    assert by_domain.endswith("domain_properties/OG0001778_physchem_peripherality_by_domain.csv")
    assert parent != by_domain


def test_domain_consensus_outliers_local(cfg):
    p = paths.domain_consensus_outliers_local(cfg=cfg)
    assert p == cfg.local_results_dir / "summaries" / "domain_consensus_outliers.csv"


# ----- domain RF / trees -----


def test_domain_alignment(cfg):
    u = paths.domain_alignment("OG0000001", 3, cfg=cfg)
    assert u.endswith("domain_tree_analysis/domain_alignments/OG0000001_domain3.aln")


def test_domain_tree(cfg):
    u = paths.domain_tree("OG0000001", 3, cfg=cfg)
    assert u.endswith("domain_tree_analysis/domain_trees/OG0000001_domain3.nwk")


def test_domain_patristic_matrix(cfg):
    u = paths.domain_patristic_matrix("OG0000001", 3, cfg=cfg)
    assert u.endswith("domain_tree_analysis/domain_matrices/OG0000001_domain3_distmat.csv")


def test_domain_patristic_long(cfg):
    u = paths.domain_patristic_long("OG0000001", 3, cfg=cfg)
    assert u.endswith("domain_tree_analysis/domain_patristic/OG0000001_domain3_patristic.csv.gz")


def test_domain_rf_summary_is_per_og_not_per_domain(cfg):
    # Decision: per-OG fan-out — one summary file per OG, not per (OG, domain).
    u = paths.domain_rf_summary("OG0000001", cfg=cfg)
    assert u.endswith("domain_tree_analysis/domain_vs_og_rf/OG0000001_domain_rf_summary.csv")


def test_domain_rf_combined_local(cfg):
    p = paths.domain_rf_combined_local(cfg=cfg)
    assert p == cfg.local_results_dir / "summaries" / "domain_vs_og_rf.csv"


# ----- TM-score -----


def test_tm_pairs(cfg):
    u = paths.tm_pairs("OG0007031", cfg=cfg)
    assert u.endswith("tm_scores/results/OG0007031_pairs.csv")


def test_tm_plot(cfg):
    u = paths.tm_plot("OG0007031", cfg=cfg)
    assert u.endswith("tm_scores/plots/OG0007031_tm_vs_seqid.png")


def test_tm_run_summary_local(cfg):
    p = paths.tm_run_summary_local(cfg=cfg)
    assert p == cfg.local_results_dir / "summaries" / "tm_run_summary.csv"


# ----- patristic -----


def test_patristic_csv_per_tree_set(cfg):
    u = paths.patristic_csv("OG0000001", "original", cfg=cfg)
    assert u.endswith("patristic/original/OG0000001.csv.gz")
    u2 = paths.patristic_csv("OG0000001", "time_calibrated", cfg=cfg)
    assert u2.endswith("patristic/time_calibrated/OG0000001.csv.gz")
    assert u != u2


def test_patristic_combined(cfg):
    assert paths.patristic_combined("original", cfg=cfg).endswith("patristic/original_all.csv.gz")


def test_pair_discordance(cfg):
    assert paths.pair_discordance(cfg=cfg).endswith("patristic/pair_discordance.csv.gz")


def test_og_discordance_summary_local(cfg):
    p = paths.og_discordance_summary_local(cfg=cfg)
    assert p == cfg.local_results_dir / "summaries" / "og_discordance_summary.csv"


# ----- properties outliers -----


def test_properties_outlier_table(cfg):
    u = paths.properties_outlier_table("OG0001778", cfg=cfg)
    assert u.endswith("properties_outliers/OG0001778_outliers.tsv")


def test_properties_pca_plot(cfg):
    u = paths.properties_pca_plot("OG0001778", cfg=cfg)
    assert u.endswith("properties_outliers/plots/OG0001778_pca.png")


def test_properties_outlier_index_local(cfg):
    p = paths.properties_outlier_index_local(cfg=cfg)
    assert p == cfg.local_results_dir / "summaries" / "properties_outlier_index.csv"


# ----- invariants across all resolvers -----

S3_RESOLVERS = [
    (paths.domain_fasta, ("OG0000001", 1)),
    (paths.domain_pdb, ("OG0000001", "A0A1L9WTK5", 1)),
    (paths.domain_manifest, ("OG0000001",)),
    (paths.complete_members, ("OG0000001",)),
    (paths.domain_property_table, ("OG0000001", 1)),
    (paths.domain_outlier_table, ("OG0000001", 1)),
    (paths.domain_alignment, ("OG0000001", 1)),
    (paths.domain_tree, ("OG0000001", 1)),
    (paths.domain_patristic_matrix, ("OG0000001", 1)),
    (paths.domain_patristic_long, ("OG0000001", 1)),
    (paths.domain_rf_summary, ("OG0000001",)),
    (paths.tm_pairs, ("OG0000001",)),
    (paths.tm_plot, ("OG0000001",)),
    (paths.patristic_csv, ("OG0000001", "original")),
    (paths.patristic_combined, ("original",)),
    (paths.pair_discordance, ()),
    (paths.properties_outlier_table, ("OG0000001",)),
    (paths.properties_pca_plot, ("OG0000001",)),
]

LOCAL_RESOLVERS = [
    paths.domain_index_local,
    paths.domain_consensus_outliers_local,
    paths.domain_rf_combined_local,
    paths.tm_run_summary_local,
    paths.og_discordance_summary_local,
    paths.properties_outlier_index_local,
]


def test_every_s3_resolver_starts_with_bucket_prefix(cfg):
    root = _s3_root(cfg)
    for fn, args in S3_RESOLVERS:
        uri = fn(*args, cfg=cfg)
        assert uri.startswith(root), f"{fn.__name__} returned {uri!r}"
        assert paths.is_s3(uri)
        assert paths.storage_class(uri) == "s3"


def test_every_local_resolver_returns_path_under_results_dir(cfg):
    for fn in LOCAL_RESOLVERS:
        p = fn(cfg=cfg)
        assert isinstance(p, Path)
        assert cfg.local_results_dir in p.parents
        assert not paths.is_s3(str(p))
        assert paths.storage_class(str(p)) == "local"


def test_storage_class_dispatch():
    assert paths.is_s3("s3://foo/bar")
    assert not paths.is_s3("/tmp/foo")
    assert not paths.is_s3(Path("/tmp/foo"))
    assert paths.storage_class("s3://foo/bar") == "s3"
    assert paths.storage_class("/tmp/foo") == "local"


# --------------------------------------------------------------------------- #
# asp_core.layout parity.
#
# The layout used to be spelled out by hand in four places (paths.py, the MCP
# server, verify_divergence.py, build_candidate_brief.py). It now has ONE
# definition in `asp_core.layout`, which the MCP and the scripts read directly
# because they cannot import the pipeline package (separate conda env). These
# tests are the guard on that seam: every resolver must equal its layout key,
# and layout's defaults must match `pipeline.yaml`. If either drifts, the
# out-of-band readers silently resolve to objects that aren't there.
# --------------------------------------------------------------------------- #
#: (resolver, args, layout key builder, key args). Every S3 resolver appears here.
LAYOUT_PARITY = [
    (
        paths.result_s3,
        ("summaries", "domain_index.csv"),
        layout.result_key,
        ("summaries", "domain_index.csv"),
    ),
    (paths.domain_fasta, (OG, 2), layout.domain_fasta_key, (OG, 2)),
    (paths.domain_fasta_dir, (), layout.domain_fastas_dir_key, ()),
    (paths.domain_pdb, (OG, ACC, 2), layout.domain_pdb_key, (OG, ACC, 2)),
    (
        paths.domain_pdb,
        (OG, ACC, "domain3_copy1"),
        layout.domain_pdb_key,
        (OG, ACC, "domain3_copy1"),
    ),
    (paths.domain_manifest, (OG,), layout.domain_manifest_key, (OG,)),
    (paths.domain_hits, (OG,), layout.domain_hits_key, (OG,)),
    (paths.domain_gate, (OG,), layout.domain_gate_key, (OG,)),
    (paths.complete_members, (OG,), layout.complete_members_key, (OG,)),
    (paths.domain_property_table, (OG, 1), layout.domain_property_table_key, (OG, 1)),
    (paths.domain_outlier_table, (OG, 1), layout.domain_outlier_table_key, (OG, 1)),
    (paths.domain_presence, (OG,), layout.domain_presence_key, (OG,)),
    (paths.domain_cross_outliers, (OG,), layout.domain_cross_outliers_key, (OG,)),
    (paths.domain_conservation, (OG, 1), layout.domain_conservation_key, (OG, 1)),
    (paths.domain_divergent_positions, (OG, 1), layout.domain_divergent_positions_key, (OG, 1)),
    (
        paths.domain_structural_conservation,
        (OG, 1),
        layout.domain_structural_conservation_key,
        (OG, 1),
    ),
    (paths.domain_structural_divergent, (OG, 1), layout.domain_structural_divergent_key, (OG, 1)),
    (paths.msa_complexity, (OG,), layout.msa_complexity_key, (OG,)),
    (paths.patristic_peripherality, (OG,), layout.patristic_peripherality_key, (OG,)),
    (paths.structural_peripherality, (OG,), layout.structural_peripherality_key, (OG,)),
    (paths.domain_tm_pairs, (OG, 1), layout.domain_tm_pairs_key, (OG, 1)),
    (paths.domain_alignment, (OG, 1), layout.domain_alignment_key, (OG, 1)),
    (paths.domain_tree, (OG, 1), layout.domain_tree_key, (OG, 1)),
    (paths.domain_patristic_matrix, (OG, 1), layout.domain_patristic_matrix_key, (OG, 1)),
    (paths.domain_patristic_long, (OG, 1), layout.domain_patristic_long_key, (OG, 1)),
    (paths.domain_rf_summary, (OG,), layout.domain_rf_summary_key, (OG,)),
    (paths.tm_pairs, (OG,), layout.tm_pairs_key, (OG,)),
    (paths.tm_plot, (OG,), layout.tm_plot_key, (OG,)),
    (paths.og_structural_alignment, (OG,), layout.og_structural_alignment_key, (OG,)),
    (paths.og_superposed_bundle, (OG,), layout.og_superposed_bundle_key, (OG,)),
    (paths.patristic_csv, (OG, "original"), layout.patristic_csv_key, (OG, "original")),
    (paths.patristic_combined, ("original",), layout.patristic_combined_key, ("original",)),
    (paths.pair_discordance, (), layout.pair_discordance_key, ()),
    (paths.properties_outlier_table, (OG,), layout.properties_outlier_table_key, (OG,)),
    (paths.properties_pca_plot, (OG,), layout.properties_pca_plot_key, (OG,)),
    (paths.figure_aggregate, ("counts.png",), layout.figure_aggregate_key, ("counts.png",)),
    (paths.figure_per_og, (OG, "pca.png"), layout.figure_per_og_key, (OG, "pca.png")),
    (paths.uniprot_cache_s3, (), layout.uniprot_cache_key, ()),
    (
        paths.triage_table,
        ("cross_modality.csv",),
        layout.triage_key,
        ("cross_modality.csv",),
    ),
]


@pytest.mark.parametrize("resolver,args,key_fn,key_args", LAYOUT_PARITY)
def test_resolver_matches_layout_key(cfg, resolver, args, key_fn, key_args):
    assert resolver(*args, cfg=cfg) == layout.join(_s3_root(cfg).rstrip("/"), key_fn(*key_args))


def test_physchem_peripherality_matches_layout_key(cfg):
    """Keyword-only `by_domain`, so it can't ride the parametrized table."""
    root = _s3_root(cfg).rstrip("/")
    for by_domain in (False, True):
        assert paths.physchem_peripherality(OG, by_domain=by_domain, cfg=cfg) == layout.join(
            root, layout.physchem_peripherality_key(OG, by_domain=by_domain)
        )


def test_layout_parity_covers_every_s3_resolver():
    """No S3 resolver may exist without a parity assertion — otherwise a new
    artifact can drift from the layout module unnoticed."""
    covered = {fn.__name__ for fn, _, _, _ in LAYOUT_PARITY} | {"physchem_peripherality"}
    declared = {
        name
        for name in dir(paths)
        if not name.startswith("_")
        and callable(getattr(paths, name))
        and getattr(paths, name).__module__ == paths.__name__
        and "return _uri(" in inspect.getsource(getattr(paths, name))
    }
    assert declared - covered == set(), f"S3 resolvers missing layout parity: {declared - covered}"


def test_layout_defaults_match_pipeline_yaml(cfg):
    """`asp_core.layout.run_root` hardcodes the bucket/prefix so the MCP and the
    scripts can resolve a run without loading pipeline.yaml. If the YAML moves,
    those readers must move with it."""
    assert layout.DEFAULT_BUCKET == cfg.s3_bucket
    assert layout.PREFIX_TEMPLATE.format(run_id=cfg.run_id) == cfg.s3_prefix
    assert layout.run_root(cfg.run_id) == _s3_root(cfg).rstrip("/")


# --------------------------------------------------------------------------- #
# Triage output lives on S3.
#
# Triage runs as a Nextflow reduce (on Batch for a Batch run), so `data/triage/`
# is only the working copy of whichever run last ran on THIS machine. Reading it
# blind serves a previous run's shortlist — a different OG set, so different FDR
# and different candidates. `fetch_triage_table` resolves the run's own copy.
# --------------------------------------------------------------------------- #
TRIAGE_TABLES = [
    (paths.triage_cross_modality, "cross_modality.csv"),
    (paths.triage_physchem_top, "physchem_top.csv"),
    (paths.triage_patristic_top, "patristic_top.csv"),
    (paths.triage_structural_top, "structural_top.csv"),
    (paths.triage_rf_top, "rf_top.csv"),
    (paths.triage_summary, "summary.txt"),
]


@pytest.mark.parametrize("resolver,name", TRIAGE_TABLES)
def test_triage_tables_resolve_to_the_runs_s3_prefix(cfg, resolver, name):
    uri = resolver(cfg=cfg)
    assert uri == layout.join(_s3_root(cfg).rstrip("/"), layout.triage_key(name))
    assert paths.is_s3(uri)


def test_fetch_triage_table_reuses_the_local_copy_only_when_stamped(cfg, tmp_path, monkeypatch):
    import json
    from hashlib import sha256

    monkeypatch.setattr(paths, "triage_dir", lambda *, cfg=None: tmp_path)
    working = tmp_path / "cross_modality.csv"
    working.write_text("og\nOG1\n")

    def _boom(uri):
        raise AssertionError(f"must not touch S3 when stamped for this run: {uri}")

    # Unstamped -> the local file is NOT trusted (it belongs to some other run).
    from aspergillus_bioutility import io as bio_io

    def missing(uri, **kwargs):
        raise FileNotFoundError(uri)

    monkeypatch.setattr(bio_io, "open_for_read", missing)
    assert paths.fetch_triage_table("cross_modality.csv", cfg=cfg) is None

    # Stamped with a DIFFERENT run -> still not trusted.
    (tmp_path / ".run_id").write_text("some_other_run")
    assert paths.fetch_triage_table("cross_modality.csv", cfg=cfg) is None

    # A run-root manifest authorizes a stable projection of its verified bytes.
    (tmp_path / ".provenance.json").write_text(
        json.dumps(
            {
                "run_root": paths.run_root(cfg),
                "sha256": {working.name: sha256(working.read_bytes()).hexdigest()},
            }
        )
    )
    with monkeypatch.context() as patch:
        patch.setattr(bio_io, "open_for_read", _boom)
        got = paths.fetch_triage_table(working.name, cfg=cfg)
    assert got.read_text() == working.read_text()
    assert paths.fetch_triage_table(working.name, cfg=cfg, s3_only=True) is None
    working.write_text("og\nOG2\n")
    assert paths.fetch_triage_table(working.name, cfg=cfg) is None
    assert got.read_text() == "og\nOG1\n"


def test_fetch_triage_table_caches_per_run_without_touching_flat_files(cfg, tmp_path, monkeypatch):
    from dataclasses import replace
    from io import BytesIO

    monkeypatch.setattr(paths, "triage_dir", lambda *, cfg=None: tmp_path / "triage")
    from aspergillus_bioutility import io as bio_io

    other = replace(cfg, s3_bucket="different-bucket")
    objects = {
        paths.triage_cross_modality(cfg=cfg): b"og\nOG9\n",
        paths.triage_cross_modality(cfg=other): b"og\nOG8\n",
    }
    monkeypatch.setattr(bio_io, "open_for_read", lambda uri, mode="r": BytesIO(objects[uri]))
    got = paths.fetch_triage_table("cross_modality.csv", cfg=cfg)
    assert got is not None and got.read_text() == "og\nOG9\n"
    different = paths.fetch_triage_table("cross_modality.csv", cfg=other)
    assert different != got and different.read_text() == "og\nOG8\n"
    objects[paths.triage_cross_modality(cfg=cfg)] = b"og\nOG7\n"
    revised = paths.fetch_triage_table("cross_modality.csv", cfg=cfg, s3_only=True)
    assert revised != got and revised.read_text() == "og\nOG7\n"
    assert not (tmp_path / "triage" / "cross_modality.csv").exists()
