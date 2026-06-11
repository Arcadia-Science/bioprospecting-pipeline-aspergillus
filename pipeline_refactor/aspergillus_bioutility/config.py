"""Run config loader.

The shipped `pipeline.yaml` is the canonical default. Callers may pass an
explicit path to override it.
"""

from __future__ import annotations

import re
import subprocess
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Literal

import yaml

VALID_MODES: set[str] = {"full", "domain_only"}
RUN_ID_RE = re.compile(r"^[0-9]{4}_[0-9]{2}_[0-9a-f]{7,40}$")

_DEFAULT_YAML = Path(__file__).resolve().parent.parent / "pipeline.yaml"


@dataclass(frozen=True)
class Config:
    run_id: str
    mode: Literal["full", "domain_only"]
    s3_bucket: str
    s3_prefix: str  # already has {run_id} resolved
    noveltree_msa_prefix: str
    noveltree_tree_prefix: str
    noveltree_properties_prefix: str
    afdb_bucket: str
    afdb_structures_prefix: str
    afdb_present_genes_dir: Path
    afdb_ted_lookup_pickle: Path
    afdb_pfam_hmm: Path
    local_results_dir: Path
    local_cache_dir: Path


def _git_short_sha() -> str:
    """Return the 7-char short SHA of HEAD. Raises if git is unavailable."""
    return (
        subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], text=True)
        .strip()
    )


def _auto_run_id() -> str:
    return f"{datetime.now(timezone.utc):%Y_%m}_{_git_short_sha()}"


def load_config(path: Path | str | None = None) -> Config:
    """Load and validate the pipeline config.

    Resolves the `{run_id}` template in `s3.prefix`, auto-fills `run_id`
    when set to `auto`, expands `~` in local paths, and validates `mode`.
    """
    yaml_path = Path(path) if path is not None else _DEFAULT_YAML
    raw = yaml.safe_load(yaml_path.read_text())

    run_id = raw.get("run_id", "auto")
    if run_id == "auto" or run_id is None:
        run_id = _auto_run_id()
    if not RUN_ID_RE.match(run_id):
        raise ValueError(
            f"run_id {run_id!r} doesn't match {RUN_ID_RE.pattern!r}; "
            "expected e.g. 2026_06_abc1234"
        )

    mode = raw.get("mode", "full")
    if mode not in VALID_MODES:
        raise ValueError(f"mode {mode!r} not in {sorted(VALID_MODES)}")

    s3 = raw["s3"]
    nt = raw["noveltree"]
    afdb = raw["afdb"]
    local = raw["local"]

    return Config(
        run_id=run_id,
        mode=mode,
        s3_bucket=s3["bucket"],
        s3_prefix=s3["prefix"].format(run_id=run_id),
        noveltree_msa_prefix=nt["msa_prefix"],
        noveltree_tree_prefix=nt["tree_prefix"],
        noveltree_properties_prefix=nt["properties_prefix"],
        afdb_bucket=afdb["bucket"],
        afdb_structures_prefix=afdb.get("structures_prefix", "alphafoldv6_structures"),
        afdb_present_genes_dir=Path(
            afdb.get("present_genes_dir", "data/protein_structures/alphafold/pdb_accessions/")
        ).expanduser(),
        afdb_ted_lookup_pickle=Path(
            afdb.get("ted_lookup_pickle", "data/protein_structures/alphafold/ted_lookup.pkl")
        ).expanduser(),
        afdb_pfam_hmm=Path(
            afdb.get("pfam_hmm", "data/domain_splitting/pfam_db/Pfam-A.hmm")
        ).expanduser(),
        local_results_dir=Path(local["results_dir"]).expanduser(),
        local_cache_dir=Path(local["cache_dir"]).expanduser(),
    )
