"""Canonical URIs for every pipeline artifact.

Every step reads and writes via these resolvers. No path string is constructed
anywhere else in the codebase — change a layout decision here and the whole
pipeline picks it up.

S3 resolvers return a string `s3://...` URI.
Local resolvers return a `pathlib.Path` (under `cfg.local_results_dir`).
"""

from __future__ import annotations
from pathlib import Path
from typing import Literal

from aspergillus_bioutility.config import Config, load_config


def _get_cfg(cfg: Config | None) -> Config:
    """Resolve the active config — explicit arg wins, otherwise lazy-load.

    No process-wide cache: a test or script that loads a non-default config
    must not be silently overridden by a stale singleton seeded earlier in
    the same process. The YAML read is cheap (microseconds), and callers in
    the hot path (orchestrator, lib steps) all pass `cfg=` explicitly.
    """
    if cfg is not None:
        return cfg
    return load_config()


def _s3(cfg: Config, *parts: str) -> str:
    return f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/" + "/".join(parts)


def _local(cfg: Config, *parts: str) -> Path:
    return cfg.local_results_dir.joinpath(*parts)


def result_s3(subdir: str, name: str, *, cfg: Config | None = None) -> str:
    """Durable S3 URI for a finishing-step result file: mirrors its local
    ``<results_dir>/<subdir>/<name>`` layout under the run's S3 prefix, so the
    summaries / triage / gallery survive the (ephemeral) head node they were
    written on. See `io.mirror_file`."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, subdir, name)


# ---------------------------------------------------------------------------
# Domain splitting (gating step)
# ---------------------------------------------------------------------------


def domain_fasta(og: str, domain: int, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_splitting", "domain_fastas", f"{og}_domain{domain}.fa")


def domain_pdb(og: str, accession: str, domain: int | str, *, cfg: Config | None = None) -> str:
    """One sliced PDB per (OG, member protein, domain).

    `domain` accepts either an integer (legacy / base-only) or a full label
    string like ``"domain3"`` or ``"domain3_copy2"`` for tandem copies after
    fold-redundancy detection.
    """
    cfg = _get_cfg(cfg)
    label = f"domain{domain}" if isinstance(domain, int) else str(domain)
    return _s3(cfg, "domain_splitting", "domain_pdbs", f"{og}_{accession}_{label}.pdb")


def domain_manifest(og: str, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_splitting", "manifests", f"{og}_domains.tsv")


def domain_hits(og: str, *, cfg: Config | None = None) -> str:
    """Raw foldseek-vs-CATH50 hit table for one OG (gzipped TSV), CATH-resolved.

    The tiler's only input, surfaced for audit: the search runs in a tempdir that
    is gone by the time anyone asks why a domain was (or wasn't) called."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_splitting", "hits", f"{og}_cath50_hits.tsv.gz")


def domain_gate(og: str, *, cfg: Config | None = None) -> str:
    """Durable per-OG early-stop decision written by domain_splitting: whether any
    single domain is shared by enough members for the OG to be worth analysing."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_splitting", "gate", f"{og}_gate.json")


def complete_members(og: str, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_splitting", "complete_members", f"{og}_complete_members.tsv")


def domain_index_local(*, cfg: Config | None = None) -> Path:
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "domain_index.csv")


# ---------------------------------------------------------------------------
# Domain physicochemical properties
# ---------------------------------------------------------------------------


def domain_fasta_dir(*, cfg: Config | None = None) -> str:
    """S3 prefix that holds every OG's domain FASTAs (flat layout)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_splitting", "domain_fastas")


def domain_property_table(og: str, domain: int, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_properties", f"{og}_domain{domain}_properties.tsv")


def domain_outlier_table(og: str, domain: int, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_properties", f"{og}_domain{domain}_outliers.tsv")


# ---------------------------------------------------------------------------
# Domain scoping precomputes (per-column conservation + divergent positions),
# consumed by the MCP scoping server / figure tools as cheap lookups instead
# of re-parsing the per-domain MSA. Written by lib/domain_scoping.py.
# ---------------------------------------------------------------------------


def domain_conservation(og: str, domain: int, *, cfg: Config | None = None) -> str:
    """Per-alignment-column consensus / conservation / occupancy / residue
    counts for one domain's MSA (computed over all members)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_scoping", f"{og}_domain{domain}_conservation.csv")


def domain_divergent_positions(og: str, domain: int, *, cfg: Config | None = None) -> str:
    """Per-member divergent-conserved positions for one domain: where each
    member breaks an otherwise-conserved column, at a few thresholds, with the
    member's own chain residue anchored."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_scoping", f"{og}_domain{domain}_divergent.csv")


def domain_scoping_index_local(*, cfg: Config | None = None) -> Path:
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "domain_scoping_index.csv")


def domain_structural_conservation(og: str, domain: int, *, cfg: Config | None = None) -> str:
    """Per-alignment-column structural conservation for one domain: Cα
    coordinate dispersion (RMSF) across the members' superposed sliced PDBs,
    on the same column index as domain_conservation. Plus per-column mean
    pLDDT. Written by lib/domain_scoping.py (best-effort: needs the sliced
    PDBs + numpy)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_scoping", f"{og}_domain{domain}_struct_conservation.csv")


def domain_structural_divergent(og: str, domain: int, *, cfg: Config | None = None) -> str:
    """Per-member structurally-divergent positions for one domain: columns where
    the other members' superposed Cα are tight but this member's Cα sits far
    from their centroid — the structural analogue of divergent-conserved
    sequence positions, on the same alignment-column index. Written by
    lib/domain_scoping.py (best-effort)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_scoping", f"{og}_domain{domain}_struct_divergent.csv")


def domain_presence(og: str, *, cfg: Config | None = None) -> str:
    """Per-OG table of `parent_protein -> n_domains_present + domain_poor` flag."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_properties", f"{og}_domain_presence.csv")


def domain_cross_outliers(og: str, *, cfg: Config | None = None) -> str:
    """Per-OG cross-domain consensus: one row per (parent, flagging-domain)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_properties", f"{og}_cross_domain_outliers.tsv")


def physchem_peripherality(og: str, *, by_domain: bool = False, cfg: Config | None = None) -> str:
    """Per-OG physicochemical-peripherality z-score.

    `by_domain=False`: one row per parent protein (rolled up).
    `by_domain=True`:  one row per (domain, protein) pre-rollup.
    """
    cfg = _get_cfg(cfg)
    suffix = "_by_domain" if by_domain else ""
    return _s3(cfg, "domain_properties", f"{og}_physchem_peripherality{suffix}.csv")


def domain_consensus_outliers_local(*, cfg: Config | None = None) -> Path:
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "domain_consensus_outliers.csv")


# ---------------------------------------------------------------------------
# Patristic peripherality (per-(OG, domain, leaf), derived from domain tree
# distance matrices). Sister modality to `physchem_peripherality`.
# ---------------------------------------------------------------------------


def msa_complexity(og: str, *, cfg: Config | None = None) -> str:
    """Per-OG MSA-complexity metrics (raw components; one row). The composite
    difficulty is added at aggregate time, not here — see lib/msa_complexity."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "msa_complexity", f"{og}_msa_complexity.csv")


def msa_complexity_index_local(*, cfg: Config | None = None) -> Path:
    """Aggregate (one row per OG) of MSA-complexity metrics + composite difficulty."""
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "msa_complexity_index.csv")


def patristic_peripherality(og: str, *, cfg: Config | None = None) -> str:
    """Per-OG patristic peripherality z-scores. One row per (domain, leaf)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "patristic_peripherality", f"{og}_patristic_peripherality.csv")


def patristic_peripherality_index_local(*, cfg: Config | None = None) -> Path:
    """Aggregate (one row per OG) of patristic-peripherality run summaries."""
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "patristic_peripherality_index.csv")


# ---------------------------------------------------------------------------
# Structural peripherality (per-(OG, domain, member), derived from sampled
# all-vs-reps TM-align across the sliced domain PDBs).
# ---------------------------------------------------------------------------


def structural_peripherality(og: str, *, cfg: Config | None = None) -> str:
    """Per-OG structural peripherality z-scores. One row per (domain, accession)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "structural_peripherality", f"{og}_structural_peripherality.csv")


def domain_tm_pairs(og: str, domain: int, *, cfg: Config | None = None) -> str:
    """Per-(OG, domain) all-vs-all TM-align + sequence-identity pair CSV.

    Mirrors the legacy notebook's `<og>_<base>_pairs.csv` shape so any
    TM-vs-sequence-divergence plotting code carries over. Written by the
    `structural_peripherality` step (one file per (OG, domain) alongside the
    per-OG peripherality summary)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "structural_peripherality", "pairs", f"{og}_domain{domain}_pairs.csv")


def structural_peripherality_index_local(*, cfg: Config | None = None) -> Path:
    """Aggregate (one row per OG) of structural-peripherality run summaries."""
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "structural_peripherality_index.csv")


# ---------------------------------------------------------------------------
# Domain phylogenetics (MAFFT + IQ-TREE + RF)
# ---------------------------------------------------------------------------


def domain_alignment(og: str, domain: int, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_tree_analysis", "domain_alignments", f"{og}_domain{domain}.aln")


def domain_tree(og: str, domain: int, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_tree_analysis", "domain_trees", f"{og}_domain{domain}.nwk")


def domain_patristic_matrix(og: str, domain: int, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(
        cfg,
        "domain_tree_analysis",
        "domain_matrices",
        f"{og}_domain{domain}_distmat.csv",
    )


def domain_patristic_long(og: str, domain: int, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(
        cfg,
        "domain_tree_analysis",
        "domain_patristic",
        f"{og}_domain{domain}_patristic.csv.gz",
    )


def domain_rf_summary(og: str, *, cfg: Config | None = None) -> str:
    """Per-OG RF summary (one file per OG; per-OG fan-out)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "domain_tree_analysis", "domain_vs_og_rf", f"{og}_domain_rf_summary.csv")


def domain_rf_combined_local(*, cfg: Config | None = None) -> Path:
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "domain_vs_og_rf.csv")


# ---------------------------------------------------------------------------
# TM-score (whole-protein structural similarity vs sequence identity)
# ---------------------------------------------------------------------------


def tm_pairs(og: str, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "tm_scores", "results", f"{og}_pairs.csv")


def tm_plot(og: str, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "tm_scores", "plots", f"{og}_tm_vs_seqid.png")


def og_structural_alignment(og: str, *, cfg: Config | None = None) -> str:
    """Per-OG whole-protein superposition record (JSON): reference accession +
    per-member 4x4 transform onto the reference frame + TM-to-reference + mean
    pLDDT + manifest domain spans. Drives the OG structural-alignment 3D viewer."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "structural_alignment", "results", f"{og}_alignment.json")


def og_superposed_bundle(og: str, *, cfg: Config | None = None) -> str:
    """Per-OG tar.gz of every member's pre-superposed full PDB + a view.pml —
    the download for inspecting all members together in PyMOL."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "structural_alignment", "bundles", f"{og}_superposed.tar.gz")


def tm_run_summary_local(*, cfg: Config | None = None) -> Path:
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "tm_run_summary.csv")


def og_structural_alignment_index_local(*, cfg: Config | None = None) -> Path:
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "og_structural_alignment_index.csv")


# ---------------------------------------------------------------------------
# Full-sequence patristic distances
# ---------------------------------------------------------------------------

TreeSet = Literal["original", "time_calibrated"]


def patristic_csv(og: str, tree_set: TreeSet, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "patristic", tree_set, f"{og}.csv.gz")


def patristic_combined(tree_set: TreeSet, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "patristic", f"{tree_set}_all.csv.gz")


def pair_discordance(*, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "patristic", "pair_discordance.csv.gz")


def og_discordance_summary_local(*, cfg: Config | None = None) -> Path:
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "og_discordance_summary.csv")


# ---------------------------------------------------------------------------
# Whole-protein properties outliers (PCA / IsolationForest)
# ---------------------------------------------------------------------------


def properties_outlier_table(og: str, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "properties_outliers", f"{og}_outliers.tsv")


def properties_pca_plot(og: str, *, cfg: Config | None = None) -> str:
    cfg = _get_cfg(cfg)
    return _s3(cfg, "properties_outliers", "plots", f"{og}_pca.png")


def properties_outlier_index_local(*, cfg: Config | None = None) -> Path:
    cfg = _get_cfg(cfg)
    return _local(cfg, "summaries", "properties_outlier_index.csv")


# ---------------------------------------------------------------------------
# Figures — `make figures` outputs (S3 by default; local only when opted out)
# ---------------------------------------------------------------------------


def figure_aggregate(name: str, *, cfg: Config | None = None) -> str:
    """S3 URI for one of the 6 corpus-level summary figures."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "figures", "aggregate", name)


def figure_per_og(og: str, name: str, *, cfg: Config | None = None) -> str:
    """S3 URI for a per-OG figure. `name` is the file basename (the caller
    is responsible for prefixing with the OG ID if the legacy notebook
    convention `<OG>_<plot>.png` is wanted)."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "figures", "per_og", og, name)


def figure_gallery_local(*, cfg: Config | None = None) -> Path:
    """The static HTML index page generated by `make figures`."""
    cfg = _get_cfg(cfg)
    return _local(cfg, "figures", "index.html")


# ---------------------------------------------------------------------------
# Triage — local-only post-processing outputs
# ---------------------------------------------------------------------------


def triage_dir(*, cfg: Config | None = None) -> Path:
    """Local directory for the post-pipeline triage step's outputs."""
    cfg = _get_cfg(cfg)
    return _local(cfg, "triage")


def triage_physchem_top_local(*, cfg: Config | None = None) -> Path:
    """Per-protein physchem peripherality, ranked + annotated with gene names."""
    return triage_dir(cfg=cfg) / "physchem_top.csv"


def triage_patristic_top_local(*, cfg: Config | None = None) -> Path:
    """Per-(OG, domain, leaf) patristic peripherality, ranked + annotated."""
    return triage_dir(cfg=cfg) / "patristic_top.csv"


def triage_structural_top_local(*, cfg: Config | None = None) -> Path:
    """Per-(OG, domain, member) structural peripherality, ranked + annotated."""
    return triage_dir(cfg=cfg) / "structural_top.csv"


def triage_rf_top_local(*, cfg: Config | None = None) -> Path:
    """Per-(OG, domain) RF discordance, ranked."""
    return triage_dir(cfg=cfg) / "rf_top.csv"


def triage_cross_modality_local(*, cfg: Config | None = None) -> Path:
    """The shortlist: proteins flagged by ≥2 modalities, ranked."""
    return triage_dir(cfg=cfg) / "cross_modality.csv"


def triage_summary_local(*, cfg: Config | None = None) -> Path:
    """Human-readable summary of triage counts + thresholds used."""
    return triage_dir(cfg=cfg) / "summary.txt"


def uniprot_cache_local(*, cfg: Config | None = None) -> Path:
    """Cached `{accession: {gene_primary, protein_name, organism}}` from UniProt."""
    cfg = _get_cfg(cfg)
    return cfg.local_cache_dir / "uniprot_genes.json"


def uniprot_cache_s3(*, cfg: Config | None = None) -> str:
    """S3 mirror of the UniProt gene-name cache. The local cache lives outside the
    results tree (`~/.cache/...`), so the Batch triage task starts cold; the step
    seeds it from here before the run and mirrors it back after, so the head node
    and Batch share one accumulating cache within a run."""
    cfg = _get_cfg(cfg)
    return _s3(cfg, "cache", "uniprot_genes.json")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def is_s3(uri: str | Path) -> bool:
    return isinstance(uri, str) and uri.startswith("s3://")


def storage_class(uri: str | Path) -> Literal["s3", "local"]:
    return "s3" if is_s3(uri) else "local"
