import re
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
    assert cfg.noveltree_tree_prefix.startswith("s3://")
    assert cfg.noveltree_properties_prefix.startswith("s3://")
    assert cfg.afdb_bucket
    assert isinstance(cfg.local_results_dir, Path)
    assert isinstance(cfg.local_cache_dir, Path)
    # ~/.cache should be expanded to an absolute path
    assert cfg.local_cache_dir.is_absolute()


def test_explicit_run_id_overrides_auto(tmp_path):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "2026_06_abc1234"
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    cfg = load_config(p)
    assert cfg.run_id == "2026_06_abc1234"
    assert cfg.s3_prefix.endswith("2026_06_abc1234")


def test_invalid_mode_raises(tmp_path):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["mode"] = "halfway"
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    with pytest.raises(ValueError, match="mode"):
        load_config(p)


def test_invalid_run_id_raises(tmp_path):
    base = yaml.safe_load((Path(__file__).parent.parent / "pipeline.yaml").read_text())
    base["run_id"] = "not-a-valid-id"
    p = tmp_path / "pipeline.yaml"
    p.write_text(yaml.safe_dump(base))
    with pytest.raises(ValueError, match="run_id"):
        load_config(p)


def test_run_id_pattern():
    assert RUN_ID_RE.match("2026_06_abc1234")
    assert RUN_ID_RE.match("2099_12_0123456789ab")
    assert not RUN_ID_RE.match("2026_6_abc1234")  # month must be 2 digits
    assert not RUN_ID_RE.match("2026_06_XYZ1234")  # non-hex
    assert not RUN_ID_RE.match("abc1234")
