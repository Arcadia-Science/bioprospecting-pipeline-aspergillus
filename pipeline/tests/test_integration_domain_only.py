"""End-to-end integration smoke for `--mode domain_only`.

Runs `domain_splitting → domain_properties → domain_rf` on a single small OG
and asserts that each step's canonical outputs exist and have sensible shape.
The per-OG S3 path resolvers are monkey-patched at module level to point at a
tmp directory, so the test exercises the real chain of `paths.*` lookups
between steps without touching production S3 on the output side. Inputs
(NovelTree MSAs, AFDB PDBs, the parent OG tree, the CATH50 foldseek DB, the
`present_genes` files) all come from real on-disk or real-S3 sources, so the
test needs:

    * AWS credentials with read access to `s3://arcadia-noveltree/`
    * The CATH50 reference DB on disk (see `make stage-cath`)
    * The `present_genes` files on disk under `data/`
    * `foldseek`, `mafft`, `iqtree`, `tmtools`

It is marked `@pytest.mark.slow` AND `@pytest.mark.legacy_data` AND
`@pytest.mark.s3` and is skipped by default. Run it explicitly with::

    pytest pipeline/tests/test_integration_domain_only.py \\
        -v -m "slow and legacy_data and s3"

End-to-end runtime is roughly 2-3 minutes per OG.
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
def integration_cfg(tmp_path, monkeypatch):
    """Build a Config + monkey-patch every per-OG S3 resolver to a local path."""
    import s3fs

    # Strip the conftest's fake moto creds + any moto endpoint so boto3 falls
    # back to ~/.aws/credentials and routes at real S3.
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

    # Redirect every per-OG S3 resolver to a local Path.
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
        "domain_hits",
        lambda og, *, cfg=None: _local("hits", f"{og}_cath50_hits.tsv.gz"),
    )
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

    # Clear in-process caches so the test starts cold
    ds._clear_caches_for_tests()
    drf._clear_ref_cache_for_tests()

    return load_config(cfg_path)


def test_domain_only_pipeline_end_to_end(integration_cfg, tmp_path):
    """Run domain_splitting → domain_properties → domain_rf for one small OG."""
    from aspergillus_bioutility.lib import cath_domain_splitting as cath
    from aspergillus_bioutility.lib import domain_properties as dp
    from aspergillus_bioutility.lib import domain_rf as drf

    cfg = integration_cfg
    og = "OG0002186"  # small OG with structured members

    # --- Step 1: domain_splitting (CATH) ---
    split_result = cath.process_orthogroup_cath(og, cfg=cfg)
    assert split_result["status"] == "ok"
    assert split_result["n_clusters"] >= 1
    # Every promised output file actually exists
    for uri in split_result["paths_written"]:
        assert Path(uri).exists(), f"missing splitting output: {uri}"

    # --- Step 2: domain_properties (consumes splitting outputs from local paths) ---
    from aspergillus_bioutility import paths as paths_mod

    props_result = dp.process_orthogroup(og, cfg=cfg, fasta_dir=Path(paths_mod.domain_fasta_dir()))
    assert props_result["skipped"] is False
    assert props_result["n_domains"] == split_result["n_clusters"]
    # Per-domain properties + outliers TSVs exist
    for d in range(1, props_result["n_domains"] + 1):
        prop_p = Path(paths_mod.domain_property_table(og, d))
        assert prop_p.exists(), f"missing per-domain properties: {prop_p}"
        df = pd.read_csv(prop_p, sep="\t")
        assert len(df) > 0
        assert "molecular_weight" in df.columns

    # --- Step 3: domain_rf (also consumes splitting outputs) ---
    rf_result = drf.process_orthogroup(
        og, cfg=cfg, fasta_dir=Path(paths_mod.domain_fasta_dir()), threads=2
    )
    assert rf_result["skipped"] is False
    rf_summary_p = Path(paths_mod.domain_rf_summary(og))
    assert rf_summary_p.exists()
    rf_df = pd.read_csv(rf_summary_p)
    assert len(rf_df) == split_result["n_clusters"]
    assert set(rf_df.columns) >= {
        "orthogroup",
        "domain",
        "n_shared",
        "rf",
        "max_rf",
        "norm_rf",
        "status",
    }
    assert (rf_df["status"] == "ok").all(), f"expected all rows ok, got {list(rf_df['status'])}"
