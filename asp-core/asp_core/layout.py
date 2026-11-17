"""The S3 layout of a pipeline run — one definition, every consumer.

The pipeline writes every artifact under ``s3://<bucket>/<prefix>/`` where
``prefix`` resolves ``{run_id}``. Four separate places used to spell that tree
out by hand — ``mcp/server.py`` (two URI templates), ``scripts/verify_divergence.py``
(two more, under a comment reading "S3 layout, matching mcp/server.py"),
``scripts/build_candidate_brief.py`` (a root constant plus eight inline keys), and
``pipeline/aspergillus_bioutility/paths.py`` (the canonical resolvers). Comment-synced
copies drift; this module is the single definition they all read.

ROOT vs KEY — the split that makes this work
--------------------------------------------
This module owns the *shape* of the tree (the relative key under a run's prefix).
Each consumer owns its own *root*:

* the pipeline builds the root from `cfg.s3_bucket` / `cfg.s3_prefix`, so
  `pipeline.yaml` stays authoritative and a run can still be pointed elsewhere;
* out-of-band readers (the MCP server, the brief/verify scripts) know only a
  `run_id`, so they call :func:`run_root` and get the conventional location.

So `paths.py` keeps its config-driven behaviour while the key shapes live here.
:func:`run_root`'s defaults must match `pipeline.yaml`'s `s3.bucket` / `s3.prefix`;
`pipeline/tests/test_paths.py` asserts that, and asserts every `paths.*` resolver
equals ``join(run_root(run_id), <the matching key>)``.

Scope: **outputs this pipeline writes.** Upstream inputs (the NovelTree
prefixes, the AlphaFold PDB bucket) are configured in `pipeline.yaml` and are
deliberately not modelled here.

Stdlib only. Keys are relative POSIX paths with no leading
slash, so ``join`` is a plain string concatenation.
"""

from __future__ import annotations

#: Bucket holding every pipeline output. Matches `pipeline.yaml`'s `s3.bucket`.
DEFAULT_BUCKET = "alphafold-v6-aspergillus-structures"

#: Prefix template under that bucket. Matches `pipeline.yaml`'s `s3.prefix`.
PREFIX_TEMPLATE = "aspergillus_bioutility_pipeline/{run_id}"


def run_root(
    run_id: str,
    *,
    bucket: str = DEFAULT_BUCKET,
    prefix_template: str = PREFIX_TEMPLATE,
) -> str:
    """``s3://<bucket>/<prefix>`` for one run, with no trailing slash."""
    return f"s3://{bucket}/{prefix_template.format(run_id=run_id)}"


def join(root: str, key: str) -> str:
    """Join a root (from :func:`run_root` or a config) to a relative key."""
    return f"{root.rstrip('/')}/{key}"


def uri(run_id: str, key: str, **root_kwargs) -> str:
    """Convenience: ``join(run_root(run_id), key)`` in one call."""
    return join(run_root(run_id, **root_kwargs), key)


def domain_label(value: int | str) -> str:
    """Canonical exact domain/copy label; integer callers remain compatible."""
    from .context import DomainId

    return DomainId.parse(value).label


# ---------------------------------------------------------------------------
# Domain splitting (the gating step)
# ---------------------------------------------------------------------------


def domain_fastas_dir_key() -> str:
    """Directory holding every OG's per-domain FASTAs (flat layout)."""
    return "domain_splitting/domain_fastas"


def domain_fasta_key(og: str, domain: int | str) -> str:
    return f"{domain_fastas_dir_key()}/{og}_{domain_label(domain)}.fa"


def domain_pdb_key(og: str, accession: str, domain: int | str) -> str:
    """One sliced PDB per (OG, member, domain). `domain` takes an int or a full
    label like ``"domain3_copy2"``."""
    label = domain_label(domain)
    return f"domain_splitting/domain_pdbs/{og}_{accession}_{label}.pdb"


def domain_manifest_key(og: str) -> str:
    return f"domain_splitting/manifests/{og}_domains.tsv"


def domain_hits_key(og: str) -> str:
    return f"domain_splitting/hits/{og}_cath50_hits.tsv.gz"


def domain_gate_key(og: str) -> str:
    return f"domain_splitting/gate/{og}_gate.json"


def complete_members_key(og: str) -> str:
    return f"domain_splitting/complete_members/{og}_complete_members.tsv"


# ---------------------------------------------------------------------------
# Domain physicochemical properties
# ---------------------------------------------------------------------------


def domain_property_table_key(og: str, domain: int | str) -> str:
    return f"domain_properties/{og}_{domain_label(domain)}_properties.tsv"


def domain_outlier_table_key(og: str, domain: int | str) -> str:
    return f"domain_properties/{og}_{domain_label(domain)}_outliers.tsv"


def domain_presence_key(og: str) -> str:
    return f"domain_properties/{og}_domain_presence.csv"


def domain_cross_outliers_key(og: str) -> str:
    return f"domain_properties/{og}_cross_domain_outliers.tsv"


def physchem_peripherality_key(og: str, *, by_domain: bool = False) -> str:
    suffix = "_by_domain" if by_domain else ""
    return f"domain_properties/{og}_physchem_peripherality{suffix}.csv"


# ---------------------------------------------------------------------------
# Domain scoping precomputes (per-column conservation + divergent positions)
# ---------------------------------------------------------------------------

#: The four `domain_scoping` table kinds, as used in the file basename.
SCOPING_KINDS = ("conservation", "divergent", "struct_conservation", "struct_divergent")


def domain_scoping_key(og: str, domain: int | str, kind: str) -> str:
    """One scoping table. `kind` is one of :data:`SCOPING_KINDS`."""
    return f"domain_scoping/{og}_{domain_label(domain)}_{kind}.csv"


def domain_conservation_key(og: str, domain: int | str) -> str:
    return domain_scoping_key(og, domain, "conservation")


def domain_divergent_positions_key(og: str, domain: int | str) -> str:
    return domain_scoping_key(og, domain, "divergent")


def domain_structural_conservation_key(og: str, domain: int | str) -> str:
    return domain_scoping_key(og, domain, "struct_conservation")


def domain_structural_divergent_key(og: str, domain: int | str) -> str:
    return domain_scoping_key(og, domain, "struct_divergent")


# ---------------------------------------------------------------------------
# Peripherality modalities + MSA complexity
# ---------------------------------------------------------------------------


def msa_complexity_key(og: str) -> str:
    return f"msa_complexity/{og}_msa_complexity.csv"


def patristic_peripherality_key(og: str) -> str:
    return f"patristic_peripherality/{og}_patristic_peripherality.csv"


def structural_peripherality_key(og: str) -> str:
    return f"structural_peripherality/{og}_structural_peripherality.csv"


def domain_tm_pairs_key(og: str, domain: int | str) -> str:
    """Preserve full domain labels, including copy suffixes; integers stay compatible."""
    label = domain_label(domain)
    return f"structural_peripherality/pairs/{og}_{label}_pairs.csv"


# ---------------------------------------------------------------------------
# Domain phylogenetics (MAFFT + IQ-TREE + RF)
# ---------------------------------------------------------------------------


def domain_alignment_key(og: str, domain: int | str) -> str:
    return f"domain_tree_analysis/domain_alignments/{og}_{domain_label(domain)}.aln"


def domain_tree_key(og: str, domain: int | str) -> str:
    return f"domain_tree_analysis/domain_trees/{og}_{domain_label(domain)}.nwk"


def domain_patristic_matrix_key(og: str, domain: int | str) -> str:
    return f"domain_tree_analysis/domain_matrices/{og}_{domain_label(domain)}_distmat.csv"


def domain_patristic_long_key(og: str, domain: int | str) -> str:
    return f"domain_tree_analysis/domain_patristic/{og}_{domain_label(domain)}_patristic.csv.gz"


def domain_rf_summary_key(og: str) -> str:
    return f"domain_tree_analysis/domain_vs_og_rf/{og}_domain_rf_summary.csv"


# ---------------------------------------------------------------------------
# Whole-protein structure comparison
# ---------------------------------------------------------------------------


def tm_pairs_key(og: str) -> str:
    return f"tm_scores/results/{og}_pairs.csv"


def tm_plot_key(og: str) -> str:
    return f"tm_scores/plots/{og}_tm_vs_seqid.png"


def og_structural_alignment_key(og: str) -> str:
    return f"structural_alignment/results/{og}_alignment.json"


def og_superposed_bundle_key(og: str) -> str:
    return f"structural_alignment/bundles/{og}_superposed.tar.gz"


# ---------------------------------------------------------------------------
# Full-sequence patristic distances
# ---------------------------------------------------------------------------


def patristic_csv_key(og: str, tree_set: str) -> str:
    return f"patristic/{tree_set}/{og}.csv.gz"


def patristic_combined_key(tree_set: str) -> str:
    return f"patristic/{tree_set}_all.csv.gz"


def pair_discordance_key() -> str:
    return "patristic/pair_discordance.csv.gz"


# ---------------------------------------------------------------------------
# Whole-protein properties outliers
# ---------------------------------------------------------------------------


def properties_outlier_table_key(og: str) -> str:
    return f"properties_outliers/{og}_outliers.tsv"


def properties_pca_plot_key(og: str) -> str:
    return f"properties_outliers/plots/{og}_pca.png"


# ---------------------------------------------------------------------------
# Figures + the structured handoff the MCP server reads
# ---------------------------------------------------------------------------


def figure_aggregate_key(name: str) -> str:
    return f"figures/aggregate/{name}"


def figure_per_og_key(og: str, name: str) -> str:
    return f"figures/per_og/{og}/{name}"


def figure_gallery_key() -> str:
    """The browsable HTML gallery (Tier-1 fallback source for the MCP)."""
    return "figures/index.html"


def outlier_summary_key() -> str:
    """The flat per-domain CSV the MCP server reads as its Tier-1 source."""
    return "figures/outlier_summary.csv"


def outlier_summary_meta_key() -> str:
    """Sidecar recording the run_id / mode / row count of the summary CSV."""
    return "figures/outlier_summary.meta.json"


# ---------------------------------------------------------------------------
# Finishing-step results mirrored for durability, and the shared cache
# ---------------------------------------------------------------------------


def result_key(subdir: str, name: str) -> str:
    """A finishing-step result mirrored from ``<results_dir>/<subdir>/<name>``
    (summaries, triage, gallery). See `io.mirror_file`."""
    return f"{subdir}/{name}"


def triage_key(name: str) -> str:
    """One triage output, e.g. ``cross_modality.csv``."""
    return result_key("triage", name)


def summary_key(name: str) -> str:
    """One aggregated summary table, e.g. ``domain_index.csv``."""
    return result_key("summaries", name)


def uniprot_cache_key() -> str:
    return "cache/uniprot_genes.json"
