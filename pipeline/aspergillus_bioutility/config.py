"""Run config loader.

The shipped `pipeline.yaml` is the canonical default. Callers may pass an
explicit path to override it.
"""

from __future__ import annotations
import hashlib
import json
import os
import re
import subprocess
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Literal

import yaml

VALID_MODES: set[str] = {"full", "domain_only"}
# Auto-generated values are `YYYY_MM_<git_short_sha>` (e.g. `2026_06_abc1234`),
# but operators may also pin to a human-readable label like
# `2026_06_consolidated`. Require the YYYY_MM_ prefix for alpha-sortability +
# date readability, then allow any alphanumeric / underscore / dash suffix.
RUN_ID_RE = re.compile(r"^[0-9]{4}_[0-9]{2}_[A-Za-z0-9_\-]+$")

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
    noveltree_og_fasta_prefixes: tuple[str, ...]
    noveltree_species_tree_uri: str
    afdb_bucket: str
    afdb_structures_prefix: str
    afdb_present_genes_dir: Path
    cath_db_local: Path
    cath_domain_list_local: Path
    local_results_dir: Path
    local_cache_dir: Path

    def fingerprint(self) -> str:
        """Deterministic 12-char hash of the run-affecting fields.

        Excludes `run_id`, `mode`, and all LOCAL paths. `mode` is excluded
        because the orchestrator can override it at invocation time (`--mode ...`),
        which doesn't round-trip into `Config`; including it would make
        `pipeline.lock`'s `config_hash` disagree with the `mode` it records.
        Output paths are mode-agnostic (see ARCHITECTURE.md).
        Local paths (`local_*`, `afdb_present_genes_dir`, `cath_db_local`,
        `cath_domain_list_local`) are cache locations, not upstream sources — they
        shouldn't perturb the fingerprint just because one machine puts the
        reference data in a different directory.

        Includes every upstream URI + S3 layout, so a config swap that would
        actually change which bytes get written produces a different fingerprint.

        Use to detect "the summary CSVs on disk were produced by a
        different config than the one I just loaded".
        """
        # Convert to dict, drop volatile + local fields, stringify Paths.
        d = asdict(self)
        for k in (
            "run_id",
            "mode",
            "local_results_dir",
            "local_cache_dir",
            "afdb_present_genes_dir",
            "cath_db_local",
            "cath_domain_list_local",
        ):
            d.pop(k, None)
        for k, v in list(d.items()):
            if isinstance(v, Path):
                d[k] = str(v)
        canonical = json.dumps(d, sort_keys=True, separators=(",", ":"))
        return hashlib.sha256(canonical.encode("utf-8")).hexdigest()[:12]


def _git_short_sha() -> str:
    """Return the 7-char short SHA of HEAD. Raises if git is unavailable."""
    return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], text=True).strip()


def _auto_run_id() -> str:
    return f"{datetime.now(UTC):%Y_%m}_{_git_short_sha()}"


def _sticky_run_id_from_lock(local_results_dir: Path) -> str | None:
    """Return the run_id recorded in a previous run's `pipeline.lock`, if any.

    `auto` originally re-derived the run_id from the current git SHA on every
    invocation, which scatters S3 outputs across multiple prefixes whenever
    a multi-commit analysis spans more than one HEAD. To make `auto` STICKY,
    we check for a prior `pipeline.lock` (written by the orchestrator) and
    reuse the run_id it recorded. To start fresh: remove
    `data/summaries/pipeline.lock` (plus any leftover fragments) or pin
    `run_id:` explicitly in the YAML.
    """
    lock = local_results_dir / "summaries" / "pipeline.lock"
    if not lock.exists():
        return None
    try:
        prior = json.loads(lock.read_text())
    except (json.JSONDecodeError, OSError):
        return None
    rid = prior.get("run_id")
    if isinstance(rid, str) and RUN_ID_RE.match(rid):
        return rid
    return None


def load_config(
    path: Path | str | None = None,
    *,
    run_id_override: str | None = None,
    base_dir: Path | str | None = None,
) -> Config:
    """Load and validate the pipeline config.

    Resolves the `{run_id}` template in `s3.prefix`, auto-fills `run_id`
    when set to `auto`, expands `~` in local paths, and validates `mode`.

    `run_id: auto` is *sticky*: the first invocation resolves to
    `YYYY_MM_<git_short_sha>` and the orchestrator persists it in
    `pipeline.lock`. Subsequent invocations reuse that value so a
    multi-commit analysis doesn't scatter its outputs across multiple
    S3 prefixes. Removing `data/summaries/pipeline.lock` explicitly
    starts a new run.

    `run_id_override` (used by the orchestrator to thread `--config run_id=X`
    through to the resolved Config) wins over the YAML value when set.

    `base_dir` anchors the config's *relative* local paths (reference DB,
    present-genes dir, results/cache dirs) so they resolve independently of
    the process working directory — required under the Nextflow port, where
    each task runs in an isolated work dir. Precedence: explicit `base_dir`
    argument > the `ASP_BASE_DIR` environment variable > unset. When unset,
    relative paths are left relative (resolved against CWD at open time),
    preserving the original behaviour. Absolute paths are never rewritten.
    """
    yaml_path = Path(path) if path is not None else _DEFAULT_YAML
    raw = yaml.safe_load(yaml_path.read_text())

    _env_base = os.environ.get("ASP_BASE_DIR")
    if base_dir is not None:
        _base: Path | None = Path(base_dir).expanduser()
    elif _env_base:
        _base = Path(_env_base).expanduser()
    else:
        _base = None

    def _rel(raw_path: str) -> Path:
        """Resolve `raw_path` against `base_dir` when it is relative and a base is set."""
        p = Path(raw_path).expanduser()
        if p.is_absolute() or _base is None:
            return p
        return _base / p

    local_results_dir = _rel(raw["local"]["results_dir"])

    run_id = run_id_override if run_id_override else raw.get("run_id", "auto")
    if run_id == "auto" or run_id is None:
        run_id = _sticky_run_id_from_lock(local_results_dir) or _auto_run_id()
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
    cath = raw.get("cath", {})
    local = raw["local"]

    return Config(
        run_id=run_id,
        mode=mode,
        s3_bucket=s3["bucket"],
        s3_prefix=s3["prefix"].format(run_id=run_id),
        noveltree_msa_prefix=nt["msa_prefix"],
        noveltree_tree_prefix=nt["tree_prefix"],
        noveltree_properties_prefix=nt["properties_prefix"],
        noveltree_og_fasta_prefixes=tuple(nt["og_fasta_prefixes"]),
        noveltree_species_tree_uri=nt["species_tree_uri"],
        afdb_bucket=afdb["bucket"],
        afdb_structures_prefix=afdb.get("structures_prefix", "alphafoldv6_structures"),
        afdb_present_genes_dir=_rel(
            afdb.get("present_genes_dir", "data/protein_structures/alphafold/pdb_accessions/")
        ),
        cath_db_local=_rel(cath.get("db_local", "data/reference/cath50")),
        cath_domain_list_local=_rel(
            cath.get("domain_list_local", "data/reference/cath-domain-list.txt")
        ),
        local_results_dir=local_results_dir,
        local_cache_dir=_rel(local["cache_dir"]),
    )
