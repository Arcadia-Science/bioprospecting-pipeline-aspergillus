"""Per-(OG, domain, leaf) patristic peripherality from the domain trees.

Sister modality to `lib/domain_properties.compute_physchem_peripherality`
but derived from tree topology + branch lengths rather than sequence chemistry.

For each domain tree we already write (in `domain_rf`):

  * `paths.domain_patristic_matrix(og, domain)` — square distance matrix
  * `paths.domain_patristic_long(og, domain)` — long-form `(gene_a, gene_b, dist)`

Each leaf's `mean_dist = matrix.mean(axis=1)` is a per-protein "how far am I from
the rest of this domain's family" metric. We then MAD-z **`sqrt(mean_dist)`**
(Iglewicz-Hoaglin robust z-score) within the domain, mirroring
`domain_properties._mad_z`. High z (one-sided) = the leaf sits unusually far from
the cluster — a phylogenetic outlier.

**Why `sqrt(mean_dist)` and not `mean_dist`.** Unlike TM this statistic has no upper
bound to crowd against, so it never suffered structural's cap-crowding — but its
within-group distribution is right-skewed (median skew 1.21, 64% of groups asymmetric)
and it is less comparable across families than the physchem axis (A3 fan 1.81 against
1.40). A mild compression of the right tail moves every statistic toward the simulated
ideal from `testbed/diagnostics/null_reference.py`:

    scale        med max z   med skew   % of median group flagged   % groups flagging   fan
    TARGET            3.90       0.60                        1.5%               59.0%  1.40
    mean_dist         4.55       1.21                        2.6%               67.3%  1.81
    sqrt (adopted)    3.88       1.00                        1.3%               57.3%  1.73
    log               3.32       0.81                        0.0%               46.4%  1.66

**Why `sqrt` rather than `log`,** which is the direct analogue of what structural
adopted: `log` is better on symmetry and comparability but **overshoots the flag
rate** — under it the median family flags nothing at all, and only 46% of groups flag
against the ~59% the simulated ideal implies. That overshoot costs more here than it
would have for structural, because `triage.cross_modality` sorts on
`n_modalities_flagging` first, so every flag this axis loses moves a row down an
agreement tier. On mean relative distance from the five targets: `sqrt` 0.21, `log`
0.38, current 0.47. Established in `testbed/remediation/patristic_transform.py`.

Purely subtractive, like the structural rescale: 2,379 flags → 1,889, with 490 lost
and **none gained**, so it retracts over-flagging rather than discovering anything new.
None of the six written-up candidates changes status. It does NOT fix the degenerate
groups — `OG0001458 domain1` still reaches z = 26,065 (from 49,092), because a MAD of
3e-6 is not something a monotone rescale can repair; `triage`'s
`patristic_degenerate_scale` marks those. Revert with `PATRISTIC_Z_SCALE = "raw"`.

**Small-N behaviour.** Domains with fewer than the configured minimum number of
leaves (`cfg.analysis.filters.min_members.patristic`) get one row per leaf with
`z=NaN, is_patristic_outlier=False`, so the protein remains visible in the
cross-modality outer join.

**No length filter.** Unlike `domain_properties` (drops length outliers before
computing physchem) and `structural_peripherality` (excludes length outliers
from MAD-z, since TM-align is length-sensitive), patristic peripherality uses
every leaf in the domain tree. Branch lengths reflect evolutionary divergence,
not protein size, so a short or long member doesn't artificially inflate its
mean tree distance. The asymmetry with the sister modalities is intentional.

Used downstream by:
  * `make figures` cell 22 — per-(OG, domain) tree, first modality column
    coloured by `patristic_peripherality_z`.
  * `make triage` — joins this with physchem + structural peripherality into
    the per-(OG, protein, domain) cross-modality table.
"""

from __future__ import annotations
import io as _stdlib_io
import logging
import re as _re

import numpy as np
import pandas as pd

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib.peripherality_common import (
    DEFAULT_PERIPHERALITY_Z_THRESHOLD as _CANONICAL_THRESHOLD,
)
from aspergillus_bioutility.lib.peripherality_common import (
    _mad_z,
)

logger = logging.getLogger(__name__)

#: Modes this step runs in. Patristic matrices come from `domain_rf`, which is
#: in both modes — so peripherality runs in both too.
MODES: set[str] = {"full", "domain_only"}

#: z above which a leaf is flagged as patristic-peripheral (one-sided). Same convention
#: as the physchem and structural sister modalities.
#: Modality-specific alias of the canonical threshold (see peripherality_common).
DEFAULT_PATRISTIC_Z_THRESHOLD = _CANONICAL_THRESHOLD

#: Which quantity gets MAD-z'd. `"sqrt"` is the adopted scale (see the module
#: docstring for the evidence); `"raw"` is the pre-2026-09 behaviour, kept as a
#: one-line revert rather than deleted — mirrors `STRUCTURAL_Z_SCALE`.
PATRISTIC_Z_SCALE: str = "sqrt"

#: `mean_dist` is a patristic distance and cannot be negative, but a zero-length
#: tree can produce an exact 0.0, which `log` would send to -inf. Clipped so the
#: `"log"` option stays defined; at 1e-12 the clip binds only on genuine zeros,
#: which are degenerate groups the resolution gate marks anyway.
_DIST_EPS: float = 1e-12


def _patristic_z_input(mean_dist: np.ndarray, scale: str = PATRISTIC_Z_SCALE) -> np.ndarray:
    """The quantity to MAD-z. Peripheral is HIGH `mean_dist` on every scale here.

    All three options are monotone increasing in `mean_dist`, so they agree on the
    ORDER of leaves within a domain and differ only in spacing — which is the point,
    since the spacing is what the MAD divides by. NaNs pass through.
    """
    v = np.clip(np.asarray(mean_dist, dtype=float), _DIST_EPS, None)
    if scale == "raw":
        return v
    if scale == "sqrt":
        return np.sqrt(v)
    if scale == "log":
        return np.log(v)
    raise ValueError(f"unknown PATRISTIC_Z_SCALE {scale!r}; expected 'sqrt', 'log' or 'raw'")


#: Filename pattern for per-(OG, domain) patristic matrices written by
#: `domain_rf` — `{og}_domain<N>_distmat.csv`. Used for domain discovery
#: instead of probing fixed integer ranges.
_MATRIX_FILE_RE = _re.compile(r"^(OG\d+)_domain(\d+)_distmat\.csv$")


def _find_domain_matrix_numbers(og: str, *, cfg: Config) -> list[int]:
    """List the `domain_matrices/` S3 prefix and return the sorted domain
    numbers present for this OG.

    Replaces the previous probe-loop (`range(1, 25)` with one-slot peek-ahead),
    which silently truncated >24-domain OGs and dropped any domain whose
    matrix sat behind a multi-slot gap.

    Uncached on purpose — this is `domain_rf`'s OUTPUT directory and may be
    mutating during the pipeline run.
    """
    # The matrices live under `<run-prefix>/domain_tree_analysis/domain_matrices/`.
    # Derive the dir by stripping the filename from a known URI rather than
    # adding a new path helper.
    sample_uri = paths.domain_patristic_matrix(og, 1, cfg=cfg)
    prefix = sample_uri.rsplit("/", 1)[0]
    nums: list[int] = []
    try:
        for name in bio_io.listdir(prefix):
            m = _MATRIX_FILE_RE.match(name)
            if m and m.group(1) == og:
                nums.append(int(m.group(2)))
    except FileNotFoundError:
        return []
    return sorted(nums)


def _load_matrix(uri: str) -> pd.DataFrame | None:
    """Read a square patristic distance matrix CSV from S3.

    Returns None if the file doesn't exist (e.g. domain tree failed to build).
    """
    if not bio_io.exists(uri):
        return None
    try:
        with bio_io.open_for_read(uri, mode="rb") as fh:
            body = fh.read()
        # index_col=0 because the writer used `to_csv(matrix_df)` without index=False
        return pd.read_csv(_stdlib_io.BytesIO(body), index_col=0)
    except Exception as exc:  # noqa: BLE001 — best-effort per (OG, domain)
        logger.warning(
            "patristic_peripherality: couldn't read %s (%s); skipping", uri, type(exc).__name__
        )
        return None


def _domain_label(matrix_uri: str) -> str:
    """Extract `domain<N>` from a `.../{OG}_domain<N>_distmat.csv` path.

    We could also walk the manifest; pulling from the URI keeps this function
    independent of any external lookup.
    """
    name = matrix_uri.rsplit("/", 1)[-1]
    # `OG#######_domain<N>_distmat.csv` → strip `_distmat.csv`
    stem = name.replace("_distmat.csv", "")
    # `OG#######_domain<N>` → take the trailing `domain<N>`
    parts = stem.split("_", 1)
    return parts[1] if len(parts) == 2 else stem


def compute_for_og(og: str, *, cfg: Config) -> pd.DataFrame:
    """Aggregate all domains of one OG into a long-form peripherality frame.

    Returns columns:
        orthogroup, domain, leaf, mean_dist, median_dist, n_leaves,
        patristic_peripherality_z, is_patristic_outlier

    One row per (OG, domain, leaf). `is_patristic_outlier` uses
    `cfg.analysis.thresholds.peripherality_z`; downstream callers can re-threshold.
    """
    z_thr = cfg.analysis.thresholds.peripherality_z
    min_leaves = cfg.analysis.filters.min_members.patristic
    # Discover which domains this OG has matrices for by listing the
    # `domain_matrices/` prefix and pattern-matching `{og}_domain<N>_distmat.csv`.
    # This avoids the gap-detection edge case of the prior implementation
    # (which broke on two-or-more-slot gaps and had a hardcoded ceiling of 24
    # domains) and removes the 24-domain assumption entirely.
    domain_numbers = _find_domain_matrix_numbers(og, cfg=cfg)
    rows: list[dict] = []
    for d in domain_numbers:
        uri = paths.domain_patristic_matrix(og, d, cfg=cfg)
        matrix = _load_matrix(uri)
        if matrix is None or matrix.empty:
            continue

        n_leaves = int(matrix.shape[0])
        # Exclude the zero diagonal from the per-leaf summary so the persisted
        # `mean_dist` / `median_dist` columns are the actual mean / median of
        # distances TO OTHER LEAVES, not biased by the self-distance. The MAD-z
        # ranking is invariant under a constant offset and was unaffected by the
        # earlier diagonal-included calculation, but the raw values written to
        # disk were biased low by (N-1)/N and not cross-domain comparable.
        np_matrix = matrix.to_numpy(dtype=float).copy()
        if np_matrix.shape[0] == np_matrix.shape[1]:
            np.fill_diagonal(np_matrix, np.nan)
        with np.errstate(invalid="ignore"):
            mean_vals = np.nanmean(np_matrix, axis=1)
            median_vals = np.nanmedian(np_matrix, axis=1)
        mean_dist = pd.Series(mean_vals, index=matrix.index)
        median_dist = pd.Series(median_vals, index=matrix.index)

        if n_leaves < min_leaves:
            # Compute the metrics anyway but mark them with z=NaN — too few
            # leaves for MAD-z to be statistically meaningful.
            zs = np.full(n_leaves, np.nan)
        else:
            # `sqrt(mean_dist)` by default — see the module docstring. Monotone,
            # so the within-domain ordering is identical to the raw scale.
            zs = _mad_z(_patristic_z_input(mean_dist.to_numpy()))

        dom_label = f"domain{d}"
        for leaf, mdist, medd, z in zip(matrix.index, mean_dist, median_dist, zs, strict=True):
            rows.append(
                {
                    "orthogroup": og,
                    "domain": dom_label,
                    "leaf": str(leaf),
                    "mean_dist": float(mdist),
                    "median_dist": float(medd),
                    "n_leaves": n_leaves,
                    "patristic_peripherality_z": float(z) if pd.notna(z) else float("nan"),
                    "is_patristic_outlier": bool(pd.notna(z) and z >= z_thr),
                }
            )

    if not rows:
        return pd.DataFrame(
            columns=[
                "orthogroup",
                "domain",
                "leaf",
                "mean_dist",
                "median_dist",
                "n_leaves",
                "patristic_peripherality_z",
                "is_patristic_outlier",
            ]
        )
    return pd.DataFrame(rows)


def _write_csv(df: pd.DataFrame, uri: str) -> None:
    with bio_io.open_for_write(uri, mode="w") as fh:
        df.to_csv(fh, index=False)


def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    force: bool = False,
) -> dict:
    """Compute and persist per-(OG, domain, leaf) patristic peripherality.

    Writes `paths.patristic_peripherality(og)` on S3; returns a per-OG summary
    dict for the local aggregate.
    """
    cfg = cfg if cfg is not None else load_config()
    out_uri = paths.patristic_peripherality(og, cfg=cfg)
    if not force and bio_io.exists(out_uri):
        logger.info("%s: patristic peripherality already exists; skipping", og)
        return {
            "orthogroup": og,
            "skipped": True,
            "status": "already_done",
            "paths_written": [],
        }

    df = compute_for_og(og, cfg=cfg)
    if df.empty:
        logger.info("%s: no patristic matrices found; nothing to score", og)
        return {
            "orthogroup": og,
            "n_domains": 0,
            "n_leaves_total": 0,
            "n_outliers": 0,
            "skipped": False,
            "status": "no_trees",
            "paths_written": [],
        }

    _write_csv(df, out_uri)
    n_domains = int(df["domain"].nunique())
    n_leaves = int(len(df))
    n_outliers = int(df["is_patristic_outlier"].sum())
    return {
        "orthogroup": og,
        "n_domains": n_domains,
        "n_leaves_total": n_leaves,
        "n_outliers": n_outliers,
        "skipped": False,
        "status": "ok",
        "paths_written": [out_uri],
    }


# Re-export so the orchestrator (and tests) can find the threshold constant.
__all__ = [
    "MODES",
    "DEFAULT_PATRISTIC_Z_THRESHOLD",
    "compute_for_og",
    "process_orthogroup",
]
