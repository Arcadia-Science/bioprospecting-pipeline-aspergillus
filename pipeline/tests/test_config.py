from pathlib import Path

import pytest
import yaml
from aspergillus_bioutility.config import RUN_ID_RE, Config, load_config


def test_load_shipped_config_populates_every_field():
    cfg = load_config()
    assert isinstance(cfg, Config)
    assert RUN_ID_RE.match(cfg.run_id), cfg.run_id
    assert cfg.mode in {"full", "domain_only"}
    assert cfg.s3_bucket
    assert cfg.s3_prefix.endswith(cfg.run_id)
    assert cfg.noveltree_msa_prefix.startswith("s3://")
    assert isinstance(cfg.noveltree_og_fasta_prefixes, tuple)
    assert len(cfg.noveltree_og_fasta_prefixes) >= 1
    assert all(p.startswith("s3://") for p in cfg.noveltree_og_fasta_prefixes)
    assert cfg.noveltree_tree_prefix.startswith("s3://")
    assert cfg.noveltree_properties_prefix.startswith("s3://")
    assert cfg.afdb_bucket
    assert isinstance(cfg.local_results_dir, Path)
    assert isinstance(cfg.local_cache_dir, Path)
    # ~/.cache should be expanded to an absolute path
    assert cfg.local_cache_dir.is_absolute()
    assert cfg.run.gating.min_domain_members == 10
    assert cfg.run.gating.max_og_members == 700
    assert cfg.analysis.filters.length_sd == 2.0
    assert cfg.analysis.filters.length_pad_aa == 5
    assert cfg.analysis.thresholds.high_difficulty_z == 1.0


def test_explicit_run_id_overrides_auto(tmp_path):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "2026_06_abc1234"
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    cfg = load_config(p)
    assert cfg.run_id == "2026_06_abc1234"
    assert cfg.s3_prefix.endswith("2026_06_abc1234")


def test_run_id_override_wins_over_yaml(tmp_path):
    """`run_id_override` (used by the orchestrator to thread `--run_id X`)
    wins over the YAML value, and resolves the S3 prefix accordingly."""
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "2026_06_abc1234"
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    cfg = load_config(p, run_id_override="2026_06_cli_pin")
    assert cfg.run_id == "2026_06_cli_pin"
    assert cfg.s3_prefix.endswith("2026_06_cli_pin")


def test_run_id_override_none_falls_through_to_yaml(tmp_path):
    """An empty `run_id_override` (e.g. when the Makefile omits the flag)
    must not stomp on the YAML value."""
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "2026_06_abc1234"
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    cfg = load_config(p, run_id_override=None)
    assert cfg.run_id == "2026_06_abc1234"


def test_invalid_mode_raises(tmp_path):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["mode"] = "halfway"
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    with pytest.raises(ValueError, match="mode"):
        load_config(p)


@pytest.mark.parametrize("value", [0, -1, 10.9, True])
@pytest.mark.parametrize("field", ["min_domain_members", "max_og_members"])
def test_invalid_gating_member_count_raises(tmp_path, field, value):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run"]["gating"][field] = value
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    with pytest.raises(ValueError, match=rf"run\.gating\.{field}"):
        load_config(p)


@pytest.mark.parametrize("value", [None, "z", "z_rescaled", "effect", "invalid"])
def test_triage_sort_config_defaults_and_validation(tmp_path, value):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    presentation = base["analysis"]["presentation"]
    if value is None:
        presentation.pop("triage_sort_by", None)  # older configs remain supported
    else:
        presentation["triage_sort_by"] = value
    config_file = tmp_path / "pipeline.yaml"
    config_file.write_text(yaml.safe_dump(base))
    if value == "invalid":
        with pytest.raises(ValueError, match="triage_sort_by"):
            load_config(config_file)
    else:
        assert load_config(config_file).analysis.presentation.triage_sort_by == (
            value or "z_rescaled"
        )


def test_invalid_run_id_raises(tmp_path):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "not-a-valid-id"
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    with pytest.raises(ValueError, match="run_id"):
        load_config(p)


@pytest.mark.parametrize("value", [0, -0.1, 1.01, float("nan")])
def test_invalid_reciprocal_overlap_raises(tmp_path, value):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["analysis"]["domain_splitting"]["min_reciprocal_overlap"] = value
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    with pytest.raises(ValueError, match="min_reciprocal_overlap"):
        load_config(p)


def test_auto_run_id_is_sticky_via_pipeline_lock(tmp_path):
    """`run_id: auto` should reuse a prior `pipeline.lock` value so a
    multi-commit analysis doesn't scatter outputs across S3 prefixes."""
    import json

    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "auto"
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))

    # Seed a pipeline.lock with a deterministic prior run_id.
    summaries = tmp_path / "data" / "summaries"
    summaries.mkdir(parents=True, exist_ok=True)
    (summaries / "pipeline.lock").write_text(
        json.dumps({"run_id": "2026_05_deadbeef", "mode": "full", "config_hash": "x"})
    )

    cfg = load_config(p)
    # `auto` resolved to the prior run_id, NOT the current git SHA.
    assert cfg.run_id == "2026_05_deadbeef"


def test_auto_run_id_falls_back_to_git_sha_without_lock(tmp_path):
    """Without a pipeline.lock, `auto` derives from git as before."""
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "auto"
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))

    cfg = load_config(p)
    # YYYY_MM_<7-12 hex chars>
    assert RUN_ID_RE.match(cfg.run_id), cfg.run_id


def test_corrupt_pipeline_lock_falls_back_to_auto(tmp_path):
    """A corrupt pipeline.lock shouldn't crash `load_config`; just ignore it."""
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "auto"
    base["local"]["results_dir"] = str(tmp_path / "data")
    base["local"]["cache_dir"] = str(tmp_path / "cache")
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))

    summaries = tmp_path / "data" / "summaries"
    summaries.mkdir(parents=True, exist_ok=True)
    (summaries / "pipeline.lock").write_text("not valid json")

    cfg = load_config(p)
    assert RUN_ID_RE.match(cfg.run_id), cfg.run_id


def _pinned_yaml(tmp_path: Path) -> Path:
    """Write a temp pipeline.yaml with a pinned run_id and the shipped
    (relative) reference/results paths."""
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "2026_06_abc1234"
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    return p


def test_base_dir_anchors_relative_reference_paths(tmp_path):
    """An explicit `base_dir` makes the config's relative local paths absolute
    and CWD-independent."""
    p = _pinned_yaml(tmp_path)
    anchor = tmp_path / "checkout"
    cfg = load_config(p, base_dir=anchor)
    assert cfg.cath_db_local == anchor / "data/reference/cath50"
    assert cfg.cath_domain_list_local == anchor / "data/reference/cath-domain-list.txt"
    assert cfg.afdb_present_genes_dir == anchor / (
        "data/protein_structures/alphafold/pdb_accessions"
    )
    assert cfg.local_results_dir == anchor / "data"
    assert cfg.cath_db_local.is_absolute()


def test_base_dir_unset_leaves_relative_paths_relative(tmp_path):
    """Without a base (arg or env), relative paths stay relative — the original
    behaviour, resolved against CWD at open time."""
    p = _pinned_yaml(tmp_path)
    cfg = load_config(p)
    assert cfg.cath_db_local == Path("data/reference/cath50")
    assert not cfg.cath_db_local.is_absolute()
    assert cfg.local_results_dir == Path("data")


def test_base_dir_reads_asp_base_dir_env(tmp_path, monkeypatch):
    """`ASP_BASE_DIR` anchors paths when no explicit `base_dir` is passed."""
    p = _pinned_yaml(tmp_path)
    anchor = tmp_path / "image_root"
    monkeypatch.setenv("ASP_BASE_DIR", str(anchor))
    cfg = load_config(p)
    assert cfg.cath_db_local == anchor / "data/reference/cath50"


def test_explicit_base_dir_wins_over_env(tmp_path, monkeypatch):
    """An explicit `base_dir` argument beats the `ASP_BASE_DIR` env var."""
    p = _pinned_yaml(tmp_path)
    monkeypatch.setenv("ASP_BASE_DIR", str(tmp_path / "from_env"))
    arg_anchor = tmp_path / "from_arg"
    cfg = load_config(p, base_dir=arg_anchor)
    assert cfg.cath_db_local == arg_anchor / "data/reference/cath50"


def test_base_dir_never_rewrites_absolute_paths(tmp_path):
    """Absolute paths in the config are left untouched regardless of base_dir."""
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "2026_06_abc1234"
    abs_results = tmp_path / "abs_data"
    base["local"]["results_dir"] = str(abs_results)
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    cfg = load_config(p, base_dir=tmp_path / "unused_anchor")
    assert cfg.local_results_dir == abs_results


def test_run_id_pattern():
    # Auto-generated values (git SHAs)
    assert RUN_ID_RE.match("2026_06_abc1234")
    assert RUN_ID_RE.match("2099_12_0123456789ab")
    # Operator-pinned values (human-readable labels are allowed)
    assert RUN_ID_RE.match("2026_06_consolidated")
    assert RUN_ID_RE.match("2026_06_my-run-v2")
    assert RUN_ID_RE.match("2026_06_FROZEN_FOR_PAPER")
    # Still requires the YYYY_MM_ prefix for date readability + alpha-sorting
    assert not RUN_ID_RE.match("2026_6_abc1234")  # month must be 2 digits
    assert not RUN_ID_RE.match("abc1234")
    assert not RUN_ID_RE.match("2026_06_")  # need a suffix
    assert not RUN_ID_RE.match("2026_06_has spaces")
