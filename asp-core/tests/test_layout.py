"""Literal assertions on the S3 layout key shapes.

Every key is pinned to its exact string. This is deliberately dumb: the point of
promoting the layout out of four hand-maintained copies is that *one* place says
what the tree looks like, so that place needs a test that fails loudly if a key
shape changes. `pipeline/tests/test_paths.py` asserts the pipeline's resolvers
agree with these keys; `mcp/test_server.py` keeps an independent literal oracle.
"""

from __future__ import annotations

from asp_core import layout

OG = "OG0001778"
ACC = "A0A1L9RJ34"
RUN = "2026_07_run1"


# --------------------------------------------------------------------------- #
# root + join
# --------------------------------------------------------------------------- #
def test_run_root_defaults():
    assert layout.run_root(RUN) == (
        "s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/2026_07_run1"
    )


def test_run_root_honours_overrides():
    assert (
        layout.run_root(RUN, bucket="b", prefix_template="p/{run_id}/x")
        == "s3://b/p/2026_07_run1/x"
    )


def test_join_tolerates_trailing_slash():
    assert layout.join("s3://b/p/", "a/b.txt") == "s3://b/p/a/b.txt"
    assert layout.join("s3://b/p", "a/b.txt") == "s3://b/p/a/b.txt"


def test_uri_composes_root_and_key():
    assert layout.uri(RUN, layout.domain_manifest_key(OG)) == (
        f"{layout.run_root(RUN)}/domain_splitting/manifests/{OG}_domains.tsv"
    )


def test_keys_are_relative():
    """No key may start with a slash or a scheme — `join` assumes relative."""
    for name in dir(layout):
        if not name.endswith("_key") or name == "result_key":
            continue
        fn = getattr(layout, name)
        n_args = fn.__code__.co_argcount
        args = {1: (OG,), 2: (OG, 1), 3: (OG, ACC, 1)}.get(n_args, ())
        if name == "domain_scoping_key":
            args = (OG, 1, "conservation")
        key = fn(*args) if n_args else fn()
        assert not key.startswith(("/", "s3://")), f"{name} -> {key}"


# --------------------------------------------------------------------------- #
# domain splitting
# --------------------------------------------------------------------------- #
def test_domain_splitting_keys():
    assert layout.domain_fasta_key(OG, 2) == f"domain_splitting/domain_fastas/{OG}_domain2.fa"
    assert layout.domain_fastas_dir_key() == "domain_splitting/domain_fastas"
    assert layout.domain_manifest_key(OG) == f"domain_splitting/manifests/{OG}_domains.tsv"
    assert layout.domain_hits_key(OG) == f"domain_splitting/hits/{OG}_cath50_hits.tsv.gz"
    assert layout.domain_gate_key(OG) == f"domain_splitting/gate/{OG}_gate.json"
    assert (
        layout.complete_members_key(OG)
        == f"domain_splitting/complete_members/{OG}_complete_members.tsv"
    )


def test_domain_pdb_key_accepts_int_or_label():
    assert (
        layout.domain_pdb_key(OG, ACC, 2) == f"domain_splitting/domain_pdbs/{OG}_{ACC}_domain2.pdb"
    )
    assert (
        layout.domain_pdb_key(OG, ACC, "domain3_copy1")
        == f"domain_splitting/domain_pdbs/{OG}_{ACC}_domain3_copy1.pdb"
    )


# --------------------------------------------------------------------------- #
# properties / scoping
# --------------------------------------------------------------------------- #
def test_domain_properties_keys():
    assert (
        layout.domain_property_table_key(OG, 1) == f"domain_properties/{OG}_domain1_properties.tsv"
    )
    assert layout.domain_outlier_table_key(OG, 1) == f"domain_properties/{OG}_domain1_outliers.tsv"
    assert layout.domain_presence_key(OG) == f"domain_properties/{OG}_domain_presence.csv"
    assert (
        layout.domain_cross_outliers_key(OG) == f"domain_properties/{OG}_cross_domain_outliers.tsv"
    )


def test_physchem_peripherality_by_domain_suffix():
    assert (
        layout.physchem_peripherality_key(OG)
        == f"domain_properties/{OG}_physchem_peripherality.csv"
    )
    assert (
        layout.physchem_peripherality_key(OG, by_domain=True)
        == f"domain_properties/{OG}_physchem_peripherality_by_domain.csv"
    )


def test_scoping_keys_cover_every_kind():
    for kind in layout.SCOPING_KINDS:
        assert layout.domain_scoping_key(OG, 2, kind) == f"domain_scoping/{OG}_domain2_{kind}.csv"
    # the four named aliases must agree with the generic builder
    assert layout.domain_conservation_key(OG, 2) == layout.domain_scoping_key(OG, 2, "conservation")
    assert layout.domain_divergent_positions_key(OG, 2) == layout.domain_scoping_key(
        OG, 2, "divergent"
    )
    assert layout.domain_structural_conservation_key(OG, 2) == layout.domain_scoping_key(
        OG, 2, "struct_conservation"
    )
    assert layout.domain_structural_divergent_key(OG, 2) == layout.domain_scoping_key(
        OG, 2, "struct_divergent"
    )


# --------------------------------------------------------------------------- #
# modalities, phylogenetics, structure
# --------------------------------------------------------------------------- #
def test_modality_keys():
    assert layout.msa_complexity_key(OG) == f"msa_complexity/{OG}_msa_complexity.csv"
    assert (
        layout.patristic_peripherality_key(OG)
        == f"patristic_peripherality/{OG}_patristic_peripherality.csv"
    )
    assert (
        layout.structural_peripherality_key(OG)
        == f"structural_peripherality/{OG}_structural_peripherality.csv"
    )
    assert (
        layout.domain_tm_pairs_key(OG, 1)
        == f"structural_peripherality/pairs/{OG}_domain1_pairs.csv"
    )


def test_phylogenetics_keys():
    assert (
        layout.domain_alignment_key(OG, 1)
        == f"domain_tree_analysis/domain_alignments/{OG}_domain1.aln"
    )
    assert layout.domain_tree_key(OG, 1) == f"domain_tree_analysis/domain_trees/{OG}_domain1.nwk"
    assert (
        layout.domain_patristic_matrix_key(OG, 1)
        == f"domain_tree_analysis/domain_matrices/{OG}_domain1_distmat.csv"
    )
    assert (
        layout.domain_patristic_long_key(OG, 1)
        == f"domain_tree_analysis/domain_patristic/{OG}_domain1_patristic.csv.gz"
    )
    assert (
        layout.domain_rf_summary_key(OG)
        == f"domain_tree_analysis/domain_vs_og_rf/{OG}_domain_rf_summary.csv"
    )


def test_structure_keys():
    assert layout.tm_pairs_key(OG) == f"tm_scores/results/{OG}_pairs.csv"
    assert layout.tm_plot_key(OG) == f"tm_scores/plots/{OG}_tm_vs_seqid.png"
    assert (
        layout.og_structural_alignment_key(OG)
        == f"structural_alignment/results/{OG}_alignment.json"
    )
    assert (
        layout.og_superposed_bundle_key(OG)
        == f"structural_alignment/bundles/{OG}_superposed.tar.gz"
    )


def test_patristic_and_properties_keys():
    assert layout.patristic_csv_key(OG, "original") == f"patristic/original/{OG}.csv.gz"
    assert (
        layout.patristic_combined_key("time_calibrated") == "patristic/time_calibrated_all.csv.gz"
    )
    assert layout.pair_discordance_key() == "patristic/pair_discordance.csv.gz"
    assert layout.properties_outlier_table_key(OG) == f"properties_outliers/{OG}_outliers.tsv"
    assert layout.properties_pca_plot_key(OG) == f"properties_outliers/plots/{OG}_pca.png"


# --------------------------------------------------------------------------- #
# figures + the MCP's Tier-1 handoff
# --------------------------------------------------------------------------- #
def test_figure_and_handoff_keys():
    assert (
        layout.figure_aggregate_key("signature_counts.png")
        == "figures/aggregate/signature_counts.png"
    )
    assert layout.figure_per_og_key(OG, f"{OG}_pca.png") == f"figures/per_og/{OG}/{OG}_pca.png"
    assert layout.figure_gallery_key() == "figures/index.html"
    assert layout.outlier_summary_key() == "figures/outlier_summary.csv"
    assert layout.outlier_summary_meta_key() == "figures/outlier_summary.meta.json"


def test_result_triage_summary_and_cache_keys():
    assert layout.result_key("triage", "cross_modality.csv") == "triage/cross_modality.csv"
    assert layout.triage_key("summary.txt") == "triage/summary.txt"
    assert layout.summary_key("domain_index.csv") == "summaries/domain_index.csv"
    assert layout.uniprot_cache_key() == "cache/uniprot_genes.json"


def test_meta_sidecar_is_the_summary_csv_sibling():
    """The MCP derives the sidecar by suffix-swapping the CSV path; keep them siblings."""
    assert layout.outlier_summary_meta_key() == layout.outlier_summary_key().replace(
        ".csv", ".meta.json"
    )
