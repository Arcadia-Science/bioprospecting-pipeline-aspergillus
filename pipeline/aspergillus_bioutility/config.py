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


# ---------------------------------------------------------------------------
# Nested tunable config (the `run:` and `analysis:` YAML blocks). Every field is
# a former hardcoded constant / CLI flag / Nextflow param; see pipeline.yaml.
# Frozen so the whole Config stays hashable + immutable.
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class FoldseekConfig:
    evalue: float
    sensitivity: float
    max_evalue: float


@dataclass(frozen=True)
class DomainSplittingConfig:
    max_overlap: int
    min_hit_length: int
    min_target_coverage: float
    min_plddt: float
    tm_threshold: float
    ambig_margin: float
    foldseek: FoldseekConfig
    min_reciprocal_overlap: float = 0.80
    tiling_bits_window: float = 50.0
    tiling_min_seed_overlap: float = 0.80


@dataclass(frozen=True)
class MsaComplexityThresholds:
    conserved_entropy: float
    hypervariable_entropy: float
    high_gap_fraction: float


@dataclass(frozen=True)
class DomainScopingThresholds:
    conservation: tuple[float, ...]
    struct_bg_rmsf_max: float
    struct_dev_min: float


@dataclass(frozen=True)
class ThresholdsConfig:
    peripherality_z: float
    rf: float
    top_n: int
    min_shared_leaves: int
    iforest_mad_k: float
    maha_alpha: float
    surface_rel_sasa: float
    salt_bridge_cutoff: float
    high_difficulty_z: float
    msa_complexity: MsaComplexityThresholds
    domain_scoping: DomainScopingThresholds


@dataclass(frozen=True)
class ModelsConfig:
    mafft_args: tuple[str, ...]
    iqtree_model: str
    iqtree_extra: tuple[str, ...]
    pca_variance: float
    iforest_trees: int


@dataclass(frozen=True)
class MinMembersConfig:
    physchem: int
    structural: int
    patristic: int
    rf: int
    rf_shared: int
    msa_complexity: int
    with_structure: int


@dataclass(frozen=True)
class FiltersConfig:
    length_sd: float
    length_pad_aa: int
    max_pairs_identity: int
    min_pairs_regression: int
    min_members: MinMembersConfig


@dataclass(frozen=True)
class PresentationConfig:
    figure_style: str
    max_per_og: int | None
    triage_sort_by: str = "z_rescaled"


@dataclass(frozen=True)
class AnalysisConfig:
    domain_splitting: DomainSplittingConfig
    thresholds: ThresholdsConfig
    models: ModelsConfig
    filters: FiltersConfig
    presentation: PresentationConfig


@dataclass(frozen=True)
class GatingConfig:
    min_domain_members: int
    max_og_members: int


@dataclass(frozen=True)
class RunConfig:
    supersplit: bool
    gating: GatingConfig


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
    run: RunConfig
    analysis: AnalysisConfig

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
        # `analysis` and `run` recurse into nested dicts via asdict; every field
        # left in them (analysis.*, run.supersplit, run.gating) affects output, so
        # a tunable change registers as config drift.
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

    run_raw = raw["run"]
    a = raw["analysis"]
    dsr = a["domain_splitting"]
    th = a["thresholds"]
    md = a["models"]
    fl = a["filters"]
    mm = fl["min_members"]
    pr = a["presentation"]
    triage_sort_by = pr.get("triage_sort_by", "z_rescaled")
    if triage_sort_by not in ("z", "z_rescaled", "effect"):
        raise ValueError("analysis.presentation.triage_sort_by must be z, z_rescaled, or effect")
    max_per_og = None if pr["max_per_og"] is None else int(pr["max_per_og"])
    if max_per_og is not None and max_per_og < 0:
        raise ValueError("analysis.presentation.max_per_og must be nonnegative or null")
    min_reciprocal_overlap = float(dsr.get("min_reciprocal_overlap", 0.80))
    if not 0 < min_reciprocal_overlap <= 1:
        raise ValueError("analysis.domain_splitting.min_reciprocal_overlap must be in (0, 1]")
    tiling_bits_window = float(dsr.get("tiling_bits_window", 50.0))
    if not 0 <= tiling_bits_window < float("inf"):
        raise ValueError("analysis.domain_splitting.tiling_bits_window must be finite and >= 0")
    tiling_min_seed_overlap = float(dsr.get("tiling_min_seed_overlap", 0.80))
    if not 0 < tiling_min_seed_overlap <= 1:
        raise ValueError("analysis.domain_splitting.tiling_min_seed_overlap must be in (0, 1]")

    gating = {}
    for name in ("min_domain_members", "max_og_members"):
        error = f"run.gating.{name} must be a positive integer"
        try:
            count = int(str(run_raw["gating"][name]))
        except ValueError as exc:
            raise ValueError(error) from exc
        if count < 1:
            raise ValueError(error)
        gating[name] = count
    run_cfg = RunConfig(
        supersplit=bool(run_raw["supersplit"]),
        gating=GatingConfig(**gating),
    )
    analysis_cfg = AnalysisConfig(
        domain_splitting=DomainSplittingConfig(
            max_overlap=int(dsr["max_overlap"]),
            min_hit_length=int(dsr["min_hit_length"]),
            min_target_coverage=float(dsr["min_target_coverage"]),
            min_plddt=float(dsr["min_plddt"]),
            tm_threshold=float(dsr["tm_threshold"]),
            ambig_margin=float(dsr["ambig_margin"]),
            min_reciprocal_overlap=min_reciprocal_overlap,
            tiling_bits_window=tiling_bits_window,
            tiling_min_seed_overlap=tiling_min_seed_overlap,
            foldseek=FoldseekConfig(
                evalue=float(dsr["foldseek"]["evalue"]),
                sensitivity=float(dsr["foldseek"]["sensitivity"]),
                max_evalue=float(dsr["foldseek"]["max_evalue"]),
            ),
        ),
        thresholds=ThresholdsConfig(
            peripherality_z=float(th["peripherality_z"]),
            rf=float(th["rf"]),
            top_n=int(th["top_n"]),
            min_shared_leaves=int(th["min_shared_leaves"]),
            iforest_mad_k=float(th["iforest_mad_k"]),
            maha_alpha=float(th["maha_alpha"]),
            surface_rel_sasa=float(th["surface_rel_sasa"]),
            salt_bridge_cutoff=float(th["salt_bridge_cutoff"]),
            high_difficulty_z=float(th["high_difficulty_z"]),
            msa_complexity=MsaComplexityThresholds(
                conserved_entropy=float(th["msa_complexity"]["conserved_entropy"]),
                hypervariable_entropy=float(th["msa_complexity"]["hypervariable_entropy"]),
                high_gap_fraction=float(th["msa_complexity"]["high_gap_fraction"]),
            ),
            domain_scoping=DomainScopingThresholds(
                conservation=tuple(float(x) for x in th["domain_scoping"]["conservation"]),
                struct_bg_rmsf_max=float(th["domain_scoping"]["struct_bg_rmsf_max"]),
                struct_dev_min=float(th["domain_scoping"]["struct_dev_min"]),
            ),
        ),
        models=ModelsConfig(
            mafft_args=tuple(md["mafft_args"]),
            iqtree_model=str(md["iqtree_model"]),
            iqtree_extra=tuple(md["iqtree_extra"]),
            pca_variance=float(md["pca_variance"]),
            iforest_trees=int(md["iforest_trees"]),
        ),
        filters=FiltersConfig(
            length_sd=float(fl["length_sd"]),
            length_pad_aa=int(fl["length_pad_aa"]),
            max_pairs_identity=int(fl["max_pairs_identity"]),
            min_pairs_regression=int(fl["min_pairs_regression"]),
            min_members=MinMembersConfig(
                physchem=int(mm["physchem"]),
                structural=int(mm["structural"]),
                patristic=int(mm["patristic"]),
                rf=int(mm["rf"]),
                rf_shared=int(mm["rf_shared"]),
                msa_complexity=int(mm["msa_complexity"]),
                with_structure=int(mm["with_structure"]),
            ),
        ),
        presentation=PresentationConfig(
            figure_style=str(pr["figure_style"]),
            max_per_og=max_per_og,
            triage_sort_by=triage_sort_by,
        ),
    )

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
        run=run_cfg,
        analysis=analysis_cfg,
    )
