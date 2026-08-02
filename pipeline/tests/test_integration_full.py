"""End-to-end integration smoke for `--mode full`.

Chains all six steps on one small OG that has legacy TM-score outputs:

    domain_splitting   →   domain_properties
                       →   domain_rf
                       →   tm_scores
                       →   patristic_distances (both tree sets)
                       →   properties_outliers

The per-OG `paths.*` resolvers are monkey-patched at module level to a
tmp directory, so the test exercises the real chain of `paths.*` lookups
between steps without writing to production S3. Real inputs come from:

    * NovelTree S3 (MSAs, trees, property tables)
    * AFDB S3 (PDBs)
    * Reference data on disk (CATH50 foldseek DB, present_genes)
    * Real `foldseek`, `mafft`, `iqtree`, `tmtools`

Marked slow / legacy_data / s3. Run explicitly with::

    pytest pipeline/tests/test_integration_full.py \\
        -v -m "slow and legacy_data and s3"

Estimated runtime ~10-20 minutes per OG (the all-vs-all TM-align dominates).

Known gaps:
    * `domain_splitting` doesn't yet write the `complete_members` TSV that
      `properties_outliers` would otherwise use for a second "complete-only"
      outlier pass. The lib falls back to the single-pass mode when the file
      is absent — exercised by this test.
"""

from __future__ import annotations
import os
import shutil
from pathlib import Path

import pandas as pd
import pytest
import yaml

pytestmark = [
    pytest.mark.slow,
    pytest.mark.legacy_data,
    pytest.mark.s3,
]


def _have_aws_creds() -> bool:
    if os.environ.get("AWS_ACCESS_KEY_ID") and os.environ.get("AWS_SECRET_ACCESS_KEY"):
        return True
    return os.path.exists(os.path.expanduser("~/.aws/credentials"))


@pytest.fixture
def full_mode_cfg(tmp_path, monkeypatch):
    """Build a Config + monkey-patch every per-OG path resolver to a local file."""
    import s3fs

    for var in (
        "AWS_ACCESS_KEY_ID",
        "AWS_SECRET_ACCESS_KEY",
        "AWS_DEFAULT_REGION",
        "AWS_ENDPOINT_URL",
        "AWS_ENDPOINT_URL_S3",
    ):
        monkeypatch.delenv(var, raising=False)
    s3fs.S3FileSystem.clear_instance_cache()

    if not _have_aws_creds():
        pytest.skip("real AWS credentials required for NovelTree input reads")
    if shutil.which("foldseek") is None:
        pytest.skip("foldseek required for the CATH splitting step")

    repo_root = Path(__file__).parent.parent.parent
    cath_db = repo_root / "data" / "reference" / "cath50"
    cath_list = repo_root / "data" / "reference" / "cath-domain-list.txt"
    present = repo_root / "data" / "protein_structures" / "alphafold" / "pdb_accessions"
    if not (cath_db.exists() and cath_list.exists() and present.exists()):
        pytest.skip("CATH50 reference DB / present_genes not on disk (run `make stage-cath`)")

    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["afdb"]["present_genes_dir"] = str(present)
    base["cath"]["db_local"] = str(cath_db)
    base["cath"]["domain_list_local"] = str(cath_list)
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    base["local"]["results_dir"] = str(tmp_path / "data")
    cfg_path = tmp_path / "pipeline.yaml"
    cfg_path.write_text(yaml.safe_dump(base))

    from aspergillus_bioutility import paths as paths_mod
    from aspergillus_bioutility.config import load_config
    from aspergillus_bioutility.lib import domain_common as ds
    from aspergillus_bioutility.lib import domain_rf as drf

    out_root = tmp_path / "outputs"

    def _local(*parts) -> str:
        p = out_root
        for part in parts:
            p = p / part
        return str(p)

    # --- domain_splitting / shared ---
    monkeypatch.setattr(
        paths_mod,
        "domain_fasta",
        lambda og, d, *, cfg=None: _local("domain_fastas", f"{og}_domain{d}.fa"),
    )
    monkeypatch.setattr(paths_mod, "domain_fasta_dir", lambda *, cfg=None: _local("domain_fastas"))
    monkeypatch.setattr(
        paths_mod,
        "domain_pdb",
        lambda og, acc, d, *, cfg=None: _local(
            "domain_pdbs",
            f"{og}_{acc}_{'domain' + str(d) if isinstance(d, int) else d}.pdb",
        ),
    )
    monkeypatch.setattr(
        paths_mod,
        "domain_manifest",
        lambda og, *, cfg=None: _local("manifests", f"{og}_domains.tsv"),
    )
    monkeypatch.setattr(
        paths_mod,
        "complete_members",
        lambda og, *, cfg=None: _local("complete_members", f"{og}_complete_members.tsv"),
    )
    monkeypatch.setattr(
        paths_mod,
        "domain_hits",
        lambda og, *, cfg=None: _local("hits", f"{og}_cath50_hits.tsv.gz"),
    )

    # --- domain_properties ---
    monkeypatch.setattr(
        paths_mod,
        "domain_property_table",
        lambda og, d, *, cfg=None: _local("domain_properties", f"{og}_domain{d}_properties.tsv"),
    )
    monkeypatch.setattr(
        paths_mod,
        "domain_outlier_table",
        lambda og, d, *, cfg=None: _local("domain_properties", f"{og}_domain{d}_outliers.tsv"),
    )
    monkeypatch.setattr(
        paths_mod,
        "domain_presence",
        lambda og, *, cfg=None: _local("domain_properties", f"{og}_domain_presence.csv"),
    )
    monkeypatch.setattr(
        paths_mod,
        "domain_cross_outliers",
        lambda og, *, cfg=None: _local("domain_properties", f"{og}_cross_domain_outliers.tsv"),
    )
    monkeypatch.setattr(
        paths_mod,
        "physchem_peripherality",
        lambda og, *, by_domain=False, cfg=None: _local(
            "domain_properties",
            f"{og}_physchem_peripherality{'_by_domain' if by_domain else ''}.csv",
        ),
    )

    # --- domain_rf ---
    monkeypatch.setattr(
        paths_mod,
        "domain_alignment",
        lambda og, d, *, cfg=None: _local("domain_alignments", f"{og}_domain{d}.aln"),
    )
    monkeypatch.setattr(
        paths_mod,
        "domain_tree",
        lambda og, d, *, cfg=None: _local("domain_trees", f"{og}_domain{d}.nwk"),
    )
    monkeypatch.setattr(
        paths_mod,
        "domain_patristic_matrix",
        lambda og, d, *, cfg=None: _local("domain_matrices", f"{og}_domain{d}_distmat.csv"),
    )
    monkeypatch.setattr(
        paths_mod,
        "domain_patristic_long",
        lambda og, d, *, cfg=None: _local("domain_patristic", f"{og}_domain{d}_patristic.csv.gz"),
    )
    monkeypatch.setattr(
        paths_mod,
        "domain_rf_summary",
        lambda og, *, cfg=None: _local("domain_vs_og_rf", f"{og}_domain_rf_summary.csv"),
    )

    # --- whole-protein steps ---
    monkeypatch.setattr(
        paths_mod, "tm_pairs", lambda og, *, cfg=None: _local("tm_scores", f"{og}_pairs.csv")
    )
    monkeypatch.setattr(
        paths_mod, "tm_plot", lambda og, *, cfg=None: _local("tm_scores", "plots", f"{og}.png")
    )
    monkeypatch.setattr(
        paths_mod,
        "patristic_csv",
        lambda og, ts, *, cfg=None: _local("patristic", ts, f"{og}.csv.gz"),
    )
    monkeypatch.setattr(
        paths_mod,
        "patristic_combined",
        lambda ts, *, cfg=None: _local("patristic", f"{ts}_all.csv.gz"),
    )
    monkeypatch.setattr(
        paths_mod,
        "pair_discordance",
        lambda *, cfg=None: _local("patristic", "pair_discordance.csv.gz"),
    )
    monkeypatch.setattr(
        paths_mod,
        "properties_outlier_table",
        lambda og, *, cfg=None: _local("properties_outliers", f"{og}_outliers.tsv"),
    )

    # Clear in-process caches so the test starts cold
    ds._clear_caches_for_tests()
    drf._clear_ref_cache_for_tests()

    return load_config(cfg_path)


def test_full_mode_pipeline_end_to_end(full_mode_cfg, tmp_path):
    """All six steps in sequence on a small OG."""
    from aspergillus_bioutility import paths as paths_mod
    from aspergillus_bioutility.lib import cath_domain_splitting as cath
    from aspergillus_bioutility.lib import domain_properties as dp
    from aspergillus_bioutility.lib import domain_rf as drf
    from aspergillus_bioutility.lib import patristic_distances as pd_lib
    from aspergillus_bioutility.lib import properties_outliers as po
    from aspergillus_bioutility.lib import tm_scores as tm

    cfg = full_mode_cfg
    og = "OG0003085"  # small OG with structured members + tm_scores output

    # 1. domain_splitting (CATH)
    split = cath.process_orthogroup_cath(og, cfg=cfg)
    assert split["status"] == "ok"
    assert split["n_clusters"] >= 1
    for uri in split["paths_written"]:
        assert Path(uri).exists(), f"missing splitting output: {uri}"

    # 2. domain_properties
    props = dp.process_orthogroup(og, cfg=cfg, fasta_dir=Path(paths_mod.domain_fasta_dir()))
    assert props["skipped"] is False
    for d in range(1, props["n_domains"] + 1):
        assert Path(paths_mod.domain_property_table(og, d)).exists()

    # 3. domain_rf
    rf = drf.process_orthogroup(
        og, cfg=cfg, fasta_dir=Path(paths_mod.domain_fasta_dir()), threads=2
    )
    assert rf["skipped"] is False
    rf_df = pd.read_csv(paths_mod.domain_rf_summary(og))
    assert len(rf_df) == split["n_clusters"]

    # 4. tm_scores  (the slow one — ~6-10 minutes for ~10-100 pairs)
    tm_result = tm.process_orthogroup(og, cfg=cfg)
    assert tm_result["status"] == "ok"
    tm_csv = Path(paths_mod.tm_pairs(og))
    assert tm_csv.exists()
    tm_df = pd.read_csv(tm_csv)
    assert len(tm_df) >= 1
    assert {"acc_a", "acc_b", "tm_avg", "column_identity"} <= set(tm_df.columns)

    # 5. patristic_distances (both tree sets)
    pd_result = pd_lib.process_orthogroup(og, cfg=cfg)
    assert pd_result["status"] == "ok"
    for ts in ("original", "time_calibrated"):
        assert Path(paths_mod.patristic_csv(og, ts)).exists()

    # 6. properties_outliers
    po_result = po.process_orthogroup(og, cfg=cfg)
    assert po_result["status"] == "ok"
    po_csv = Path(paths_mod.properties_outlier_table(og))
    assert po_csv.exists()
    po_df = pd.read_csv(po_csv, sep="\t")
    assert {"id", "iso_outlier", "maha_outlier"} <= set(po_df.columns)
    assert len(po_df) >= cfg.analysis.filters.min_members.physchem
