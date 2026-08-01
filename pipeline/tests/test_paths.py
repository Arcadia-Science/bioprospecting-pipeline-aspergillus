"""Acceptance tests for the path-resolver module.

For each S3 resolver, assert the URI starts with the configured bucket/prefix
and ends with the expected filename. For each local resolver, assert the Path
falls under `cfg.local_results_dir/summaries/`.
"""

from __future__ import annotations
from pathlib import Path

import pytest
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import load_config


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
