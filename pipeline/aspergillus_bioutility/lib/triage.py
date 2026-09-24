"""Post-pipeline triage: rank per-modality outliers, flag cross-modality
candidates, annotate with UniProt gene names + species.

Runs after the per-modality steps have written their summaries + per-OG
artifacts. No external bioinformatics tools needed — just pandas + a UniProt
REST lookup.

Three primary modalities are joined per-(OG, domain, accession). The id-column
naming convention differs by modality at the source CSV level and is
normalized to `accession` inside `_load_modality_per_domain`:

  1. **Physchem peripherality** — `paths.physchem_peripherality(og, by_domain=True)`.
     One z-score per (protein, domain), from per-domain IsolationForest
     scores rolled up via MAD-z. The source CSV stores raw z only; the
     `is_physchem_outlier` flag is synthesized at read-time from
     `DEFAULT_PHYSCHEM_Z_THRESHOLD`. Id-column at source: `parent_protein`.

  2. **Patristic peripherality** — `paths.patristic_peripherality(og)`.
     One z-score per (leaf, domain), from MAD-z of mean patristic distance
     over the domain tree built by `domain_rf`. Source CSV carries the
     `is_patristic_outlier` flag at the per-step default; triage re-thresholds
     from raw z if the caller passes a different cutoff. Id-column: `leaf`.

  3. **Structural peripherality** — `paths.structural_peripherality(og)`.
     One z-score per (member, domain), from MAD-z of mean TM-score over the
     all-vs-all alignment of sliced domain PDBs. Source CSV carries the
     `is_structural_outlier` flag. Id-column: `accession`.

  Side table — **Robinson-Foulds discordance**: per-(OG, domain) at
  `paths.domain_rf_summary(og)`. Kept as `rf_top.csv` for drill-down but NOT
  joined into the cross-modality table (different granularity — per-domain
  rather than per-protein).

`cross_modality.csv` is the outer-join of all three modalities per
(OG, domain, accession), with `n_modalities_flagging ∈ {0, 1, 2, 3}`. It
is NOT pre-filtered — all rows are written, sorted so the strongest
candidates (3-of-3) sit at the top. Filter downstream on
`n_modalities_flagging >= 2` for the shortlist if you want a tighter view.
A `has_structure` column records whether the accession has an AlphaFold
model, so a NaN `structural_z` reads unambiguously: `False` = no model
exists (expected gap), `True` = model exists but the domain was too sparse
to score structurally (or the slice failed) — a "could-have-signal" gap.

All three modalities share the same one-sided outlier threshold via
`lib/peripherality_common.DEFAULT_PERIPHERALITY_Z_THRESHOLD` (= 3.5).
The modality-specific aliases — `DEFAULT_PHYSCHEM_Z_THRESHOLD`,
`DEFAULT_PATRISTIC_Z_THRESHOLD`, `DEFAULT_STRUCTURAL_Z_THRESHOLD` — are
imported from the same constant; if you ever want one modality to use a
different threshold, change the alias and the asymmetry becomes visible
at the call site.

UniProt annotation: `gene_primary`, `protein_name` pulled from
`rest.uniprot.org`, cached on disk so re-runs are free. `organism` comes
from the NovelTree MSA headers (more reliable than UniProt for non-model
Aspergillus accessions).
"""

from __future__ import annotations
import json
import logging
import re
import time
from collections.abc import Callable, Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from asp_core.modality import (
    CLEAN_GLYPH,
    OUTLIER_GLYPH,
    UNSCORED_GLYPH,
    build_sibling_context,
)
from asp_core.modality import (
    MODALITY_ORDER as MODALITY_GLYPH_ORDER,
)

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config
from aspergillus_bioutility.lib.patristic_peripherality import _patristic_z_input
from aspergillus_bioutility.lib.structural_peripherality import _structural_z_input

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Tuning knobs
# ---------------------------------------------------------------------------

#: One-sided outlier threshold: a protein with `z >= T` in any modality is
#: flagged. All three modalities share the same canonical value (see
#: `lib/peripherality_common.DEFAULT_PERIPHERALITY_Z_THRESHOLD`) — physchem
#: gets its own alias here because the source per-OG CSV stores raw z only;
#: patristic + structural import from their respective libs to avoid drift.
#: Under Gaussian-ish data at N≈30 leaves, z=3.5 corresponds to ~the top 0.05%.
# Late imports (placed by the z-threshold constants they define, to avoid drift).
from aspergillus_bioutility.lib.domain_common import base_domain, pdb_s3_key  # noqa: E402
from aspergillus_bioutility.lib.msa_complexity import (  # noqa: E402
    DEFAULT_HIGH_DIFFICULTY_ZSCORE,
)
from aspergillus_bioutility.lib.patristic_peripherality import (  # noqa: E402
    DEFAULT_PATRISTIC_Z_THRESHOLD,
)
from aspergillus_bioutility.lib.peripherality_common import (  # noqa: E402
    DEFAULT_PERIPHERALITY_Z_THRESHOLD as _CANONICAL_Z,
)
from aspergillus_bioutility.lib.structural_peripherality import (  # noqa: E402
    DEFAULT_STRUCTURAL_Z_THRESHOLD,
)

DEFAULT_PHYSCHEM_Z_THRESHOLD = _CANONICAL_Z

#: normalised Robinson-Foulds distance above which a (OG, domain) is "discordant".
#: Kept as a separate output table (rf_top.csv) — informational, not part of
#: the cross-modality protein-level join, which now uses per-domain
#: peripherality (patristic_z) as the tree-side signal.
DEFAULT_RF_THRESHOLD = 0.5

#: Threshold for the heuristic normal-tail/BH flag. MAD scores are not
#: calibrated standard-normal test statistics; q <= 0.05 does not establish
#: 5% FDR. Existing column names remain for compatibility.
DEFAULT_FDR_ALPHA = 0.05

#: z beyond which the p-value is CENSORED rather than reported — `p` is floored at
#: its value here and `<modality>_p_censored` is set.
#:
#: Rationale, and note it is about decisions, not about statistics. The smallest
#: p any decision in this corpus depends on is the Bonferroni bound alpha/N ~ 1.1e-6
#: (alpha = 0.05, N ~ 45,000 rows per modality). A floor at z = 8 is p ~ 6.2e-16 —
#: nine orders of magnitude below that, so censoring preserves FDR decisions and
#: uncensored rows' q-values. Censored rows' q-values increase and tie. The decision
#: bound is guarded in `_apply_fdr` and tested against the uncensored implementation.
#: What censoring removes is the reporting of numbers the
#: experiment cannot resolve, including the `p == 0.0` underflow above z ~ 39 (554
#: structural, 64 patristic rows in run 2026_08_human473) — that region lies
#: entirely above this threshold, and those rows were passing BH unconditionally.
#:
#: **Censored rows tie, and that is the intended behaviour.** Every row above
#: z = 8 shares one p and one q, so `p`/`q`/`min_q` cannot rank them; use `z` or
#: `<modality>_effect` for that (`cross_modality` already sorts on `max_z`). A
#: log-space p/BH implementation was tried in order to preserve that ordering and
#: removed again: censoring runs first, so the ordering it recovered was erased
#: one line later, and once p is floored the linear BH cannot underflow anyway.
#:
#: This does NOT make the retained p-values correct — the standard-normal null is
#: too narrow at every threshold we use. It stops us quoting precision we do not
#: have; it does not supply precision we lack.
P_CENSOR_Z: float = 8.0

#: Top-N kept per modality table (the cross-modality joins across these).
DEFAULT_TOP_N = 500

#: UniProt batch size. Each `accession:XXXXXX OR ` clause is ~21 chars
#: URL-encoded, so batch=200 produced ~16 KB URLs and got 400-rejected by
#: UniProt's REST endpoint (its undocumented URL-length cap is somewhere
#: between 6 and 8 KB). Batch=75 keeps the query string under ~1.6 KB and
#: the full URL under ~3 KB — comfortable headroom on every HTTP server.
#: If UniProt starts rejecting at this size too, drop to ~40 or switch the
#: fetch to POST (no URL-length limit, ~10× more code to rewrite).
_UNIPROT_BATCH = 75
_UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"
_UNIPROT_FIELDS = "accession,gene_primary,gene_names,protein_name,organism_name"
#: A UniProt `accession:<id>` query term must be a plain alphanumeric accession.
#: Members from taxa with no UniProt reference proteome carry genome ids with a
#: species prefix and separators (e.g. `Aspergillus-spHF37_RMJ20628`); the `-`/`_`
#: break the query so UniProt 400-rejects the WHOLE batch — poisoning every valid
#: accession batched with it, and retrying forever (the id never resolves). Skip
#: anything that isn't plain uppercase-alphanumeric (all real UniProt accessions
#: are; the placeholder/genome ids that break the query are not).
_UNIPROT_ACC_RE = re.compile(r"^[A-Z0-9]+$")


# ---------------------------------------------------------------------------
# FDR control
# ---------------------------------------------------------------------------


def _bh_qvalues(p_values: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values (= q-values) for a 1-D array.

    NaN p-values pass through as NaN (treated as untestable). Non-NaN entries
    are corrected as a single family; the BH rank is computed over them only,
    so missing modality data doesn't dilute the multiple-testing burden of
    the proteins we actually tested.

    The implementation is the standard step-up:
        sort p ascending → rank 1..n
        raw_q_i = p_i * n / rank_i
        enforce monotonicity from the right: q_i = min(raw_q_i, raw_q_{i+1}, ...)
        clamp to [0, 1]
    Equivalent to `scipy.stats.false_discovery_control(..., method='bh')` but
    avoids a scipy>=1.11 hard dependency.
    """
    out = np.full_like(p_values, np.nan, dtype=float)
    mask = np.isfinite(p_values)
    if not mask.any():
        return out
    p = p_values[mask]
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    raw = ranked * n / np.arange(1, n + 1)
    # Monotonicity from the right
    monotone = np.minimum.accumulate(raw[::-1])[::-1]
    q_sorted = np.minimum(monotone, 1.0)
    # Restore original order
    q = np.empty_like(q_sorted)
    q[order] = q_sorted
    out[mask] = q
    return out


def _apply_fdr(df: pd.DataFrame, z_col: str, alpha: float = DEFAULT_FDR_ALPHA) -> pd.DataFrame:
    """Add `<modality>_p`, `<modality>_p_censored`, `<modality>_q`, and
    `is_<modality>_outlier_fdr` columns to `df` based on `z_col`. The modality
    name is derived by stripping the trailing `_z` (e.g., `physchem_z` →
    `physchem`).

    This layer stays on the ORIGINAL z only. It belongs to the z-threshold
    approach, and the effect ordering does not use q, so there is no second FDR
    pass on `<modality>_z_rescaled`.

    Statistics:
      * `p`: one-sided upper-tail of the standard normal evaluated at z,
        FLOORED at `P_CENSOR_Z` (see that constant). Peripherality is
        directional — only HIGH z represents an outlier — so the test is
        one-sided.
      * `<modality>_p_censored`: True where z exceeded `P_CENSOR_Z` and the
        reported p is a floor rather than a computed value. Anything ranking or
        comparing rows must use `z` or `<modality>_effect` among these, NOT p or
        q — censoring makes them tie, deliberately, because the differences it
        erases are differences the standard-normal null cannot support.
      * `q`: Benjamini-Hochberg adjusted p across the whole modality column.
        These MAD scores are uncalibrated: q ≤ 0.05 does not establish 5% FDR.
        This is a heuristic ranking flag, not a calibrated error guarantee.
      * `is_<modality>_outlier_fdr`: `q ≤ alpha`. NaN q's flag False.
        Unchanged by the censoring — see `P_CENSOR_Z`, and the test that pins
        it against the pre-censoring implementation.

    Note the floor also repairs the `p == 0.0` underflow that the plain
    `erfc` upper tail hits above z ~ 39: that whole region sits above
    `P_CENSOR_Z`, so it is censored anyway and no log-space computation is
    needed.
    """
    from scipy.special import erfc

    if df.empty or z_col not in df.columns:
        return df
    modality = z_col[:-2] if z_col.endswith("_z") else z_col
    df = df.copy()
    z = pd.to_numeric(df[z_col], errors="coerce").to_numpy()
    # One-sided upper-tail p-value of the standard normal: 0.5 * erfc(z/√2).
    # scipy.special.erfc is vectorised in C; NaN inputs propagate to NaN
    # outputs, so no explicit mask is needed.
    with np.errstate(invalid="ignore"):
        raw_p = 0.5 * erfc(z / np.sqrt(2))

    floor = float(0.5 * erfc(P_CENSOR_Z / np.sqrt(2)))
    n_tests = int(np.isfinite(raw_p).sum())
    if n_tests and floor >= alpha / n_tests:
        # Would put the floor at or above the Bonferroni bound, where censoring
        # could change a decision. Never true for the shipped P_CENSOR_Z; guards
        # against someone lowering it without re-deriving the argument.
        raise ValueError(
            f"P_CENSOR_Z={P_CENSOR_Z} floors p at {floor:.3e}, which is not "
            f"safely below the Bonferroni bound alpha/N={alpha / n_tests:.3e} for "
            f"{modality} (N={n_tests}). Censoring there could change flags."
        )
    # Applied BEFORE BH so the adjusted values inherit the floor.
    with np.errstate(invalid="ignore"):
        p_values = np.maximum(raw_p, floor)
    censored = np.isfinite(raw_p) & (raw_p < floor)
    q_values = _bh_qvalues(p_values)
    df[f"{modality}_p"] = p_values
    df[f"{modality}_p_censored"] = censored
    df[f"{modality}_q"] = q_values
    df[f"is_{modality}_outlier_fdr"] = pd.Series(q_values, index=df.index).fillna(1.0) <= alpha
    return df


# ---------------------------------------------------------------------------
# Per-modality aggregation
# ---------------------------------------------------------------------------


def _read_csv_uri(uri: str, **kwargs) -> pd.DataFrame:
    """Read a CSV from local or S3, returning an empty DataFrame on FileNotFound."""
    try:
        with bio_io.open_for_read(uri, mode="r") as fh:
            return pd.read_csv(fh, **kwargs)
    except FileNotFoundError:
        return pd.DataFrame()


def _driver_summary_uri(cfg: Config, name: str, driver_source: str) -> str:
    """Locate a summary driver table (domain_index / domain_consensus_outliers /
    msa_complexity_index). ``local`` reads the head-node results tree; ``s3``
    reads the run's mirror written by aggregate_step — the Batch triage task has
    no local ``data/`` tree, so it reads the summaries from S3."""
    if driver_source == "s3":
        return paths.result_s3("summaries", name, cfg=cfg)
    if driver_source == "local":
        return str(cfg.local_results_dir / "summaries" / name)
    raise ValueError(f"driver_source must be 'local' or 's3', got {driver_source!r}")


def _candidate_ogs_for_physchem(cfg: Config, *, driver_source: str = "local") -> list[str]:
    """OGs whose domain-properties step flagged at least one protein.

    Pulled from the consensus CSV (one row per OG, includes the
    `n_parent_proteins_flagged` counter) — the head-node results tree or the run's
    S3 mirror per `driver_source`.

    NOT for anything that gets re-scored. This list is selected on the outcome of
    the fixed z >= 3.5 cut, so any OG whose best protein fell short is absent
    entirely — every member of it, not just the sub-threshold ones. Feeding it to a
    scoring family truncates that family non-randomly (see `gather`, which used to
    do exactly this). Only safe for a consumer that never looks below the same cut.

    The one remaining caller, `physchem_top`, does not strictly satisfy that: it
    takes `.head(n_top)` of the z-sorted frame, so it reads below 3.5 whenever fewer
    than `n_top` rows clear the cut. It is off the live path — `reduce` writes
    `physchem_top.csv` from the `gather` frame, not from `physchem_top()` — so this
    is latent, not active. Fix it (or delete the function) before putting it back on
    the live path or raising `n_top` past the number of rows above threshold.
    """
    consensus = _read_csv_uri(
        _driver_summary_uri(cfg, "domain_consensus_outliers.csv", driver_source)
    )
    if consensus.empty:
        logger.warning("No domain_consensus_outliers.csv found — has the pipeline run yet?")
        return []
    if "n_parent_proteins_flagged" in consensus.columns:
        flagged = consensus["n_parent_proteins_flagged"].fillna(0)
        return consensus.loc[flagged > 0, "orthogroup"].dropna().astype(str).unique().tolist()
    return consensus["orthogroup"].dropna().astype(str).unique().tolist()


def _candidate_ogs_for_tree_modalities(cfg: Config, *, driver_source: str = "local") -> list[str]:
    """Every OG with at least one successful splitting (i.e. in domain_index).
    Reads the domain_index summary from the head-node tree or S3 per `driver_source`."""
    idx = _read_csv_uri(_driver_summary_uri(cfg, "domain_index.csv", driver_source))
    if idx.empty or "orthogroup" not in idx.columns:
        logger.warning("No domain_index.csv found — has the pipeline run yet?")
        return []
    return idx["orthogroup"].dropna().astype(str).unique().tolist()


#: Per-modality raw statistic carried through alongside z, and whether HIGH values
#: mean peripheral. This is what `<modality>_effect` is derived from: the z alone
#: says a member is unusual for its family, never by how much, and on the structural
#: axis those two come apart badly — the raw TM gap barely moves as z climbs from
#: 3.5 to over 100. Reporting them side by side is the point.
_RAW_STATISTIC: dict[str, tuple[str, bool]] = {
    "physchem": ("iso_score", True),  # higher isolation-forest score = more anomalous
    "patristic": ("mean_dist", True),  # further from the rest of the tree
    "structural": ("mean_tm", False),  # LOWER mean TM = more structurally divergent
}


#: A family whose MAD falls below this fraction of the corpus median MAD for its
#: modality is marked `<modality>_degenerate_scale`. Its z is not comparable to
#: anything: patristic OG0001458 domain1 has 20 of its 42 leaves at an IDENTICAL
#: distance, giving a MAD of 2.6e-6 and a top z of 49,092 (26,065 after the sqrt
#: rescale — no monotone transform can create spread where there is none).
#:
#: MARKED, NEVER DROPPED. Dropping would silently shrink the BH denominator and so
#: loosen the threshold for every other row in the modality.
DEGENERATE_MAD_FRACTION: float = 0.01


def _identity_basis(s: pd.Series) -> pd.Series:
    """Physchem MAD-z's its raw statistic (`iso_score`) directly."""
    return pd.to_numeric(s, errors="coerce")


def _structural_basis(s: pd.Series) -> pd.Series:
    """Structural's RESCALED z MAD-z's `log(1 - mean_tm)`, not `mean_tm`."""
    vals = pd.to_numeric(s, errors="coerce").to_numpy()
    return pd.Series(_structural_z_input(vals), index=s.index)


def _patristic_basis(s: pd.Series) -> pd.Series:
    """Patristic's RESCALED z MAD-z's `sqrt(mean_dist)`, not `mean_dist`."""
    vals = pd.to_numeric(s, errors="coerce").to_numpy()
    return pd.Series(_patristic_z_input(vals), index=s.index)


#: The scale each modality's RESCALED z-score is actually computed on. A MAD only
#: means something on the scale it will be used as a divisor for, so the
#: `<modality>_degenerate_scale` test has to transform FIRST.
#:
#: WHICH z? The RESCALED one. There are two z columns per modality and this map
#: names the basis of the rescaled column, because that is the divisor whose
#: collapse the flag exists to detect. Calling `_structural_z_input` /
#: `_patristic_z_input` with no `scale=` argument gives exactly that — which is
#: why the dual-z scoring sites pass the OLD scale explicitly and leave the new
#: one implicit.
#:
#: **Keep this in step with whatever the modality libs actually feed to `_mad_z`.**
#: Getting it wrong is SILENT: the flag simply marks the wrong families. It has
#: already happened twice — structural was measured on raw TM until it was caught,
#: and patristic was then left on raw `mean_dist` when its own rescale landed hours
#: later. Concrete false positive on the raw basis: a family bunched at TM ~0.9985
#: has a raw MAD of 1.0e-4 (flagged degenerate) but a log-scale MAD of 0.067 and a
#: top z of 52.9 — perfectly ordinary. That is precisely the population the rescale
#: exists to rescue, being re-condemned by the flag.
_Z_BASIS: dict[str, Callable[[pd.Series], pd.Series]] = {
    "physchem": _identity_basis,
    "patristic": _patristic_basis,
    "structural": _structural_basis,
}


def _add_effect_and_scale_flags(
    df: pd.DataFrame, modalities: Iterable[str] | None = None
) -> pd.DataFrame:
    """Add `<modality>_effect` and `<modality>_effect_pct` per modality.

    `_effect` is the member's distance from its own family's median, in the raw
    statistic's own units, oriented so peripheral is POSITIVE. It answers "by how
    much?", which z cannot: a z of 400 in a very tight family and a z of 4 in a
    loose one can describe the same physical difference. Its units differ per
    modality — a TM gap, substitutions per site, isolation-forest units.

    `_effect_pct` is that effect's within-modality percentile. `_effect` is
    directly comparable BETWEEN families within a modality (a TM gap of 0.3 is
    0.3 anywhere) but NOT between modalities: a bare max() across them compares
    incommensurable quantities and is won by whichever has the largest numeric
    scale. The percentile is unit-free and monotone in the effect, so it combines
    across modalities without disturbing any within-modality ordering.

    `_degenerate_scale` marks groups whose internal spread is so small that the
    MAD divisor is not comparable to any other group's. It is measured on the
    scale the z-score divides by (`_Z_BASIS`), which for structural is
    `log(1 - mean_tm)` and NOT the raw TM — see that map for why this matters.

    All are reported, none filter anything. Where an interpretability floor
    should sit (e.g. the TM gap below which two structures are indistinguishable)
    is a domain judgement, not a statistical one.

    CONTRACT: any of these that cannot be computed — a modality whose source CSVs
    carry no raw statistic — is emitted as an all-NaN / all-False column rather
    than omitted, so a consumer sees "not measured" instead of a KeyError.

    `modalities` limits which modalities get columns; the default is all three.
    Pass a SINGLE modality when enriching one modality's own table, because those
    tables are later outer-joined by `cross_modality`: emitting all three
    everywhere makes the same nine columns collide on the join and pandas renames
    them `_x` / `_y`, which leaves a reader of the CSV no way to tell which copy is
    authoritative. Compute before collapsing copies and preserve through the join.
    """
    if df.empty or not {"orthogroup", "domain"} <= set(df.columns):
        return df
    wanted = set(_RAW_STATISTIC) if modalities is None else set(modalities)
    unknown = wanted - set(_RAW_STATISTIC)
    if unknown:
        raise ValueError(f"unknown modalities {sorted(unknown)}; expected {sorted(_RAW_STATISTIC)}")
    df = df.copy()
    for modality, (_src, raw_high) in _RAW_STATISTIC.items():
        if modality not in wanted:
            continue
        raw_col = f"{modality}_raw"
        if raw_col not in df.columns:
            for suffix in ("effect", "effect_pct"):
                df[f"{modality}_{suffix}"] = float("nan")
            df[f"{modality}_degenerate_scale"] = False
            continue
        raw = pd.to_numeric(df[raw_col], errors="coerce")
        z = pd.to_numeric(
            df.get(f"{modality}_z", pd.Series(np.nan, index=df.index)), errors="coerce"
        )
        scored = np.isfinite(z) & np.isfinite(raw)
        raw = raw.where(scored)
        # Group the COERCED series, not `df[raw_col]`. Grouping the raw column
        # defeats the coercion one line above: on an object/str dtype pandas
        # raises `TypeError: dtype 'str' does not support operation 'median'`,
        # breaking the all-NaN contract promised in the docstring.
        med = raw.groupby([df["orthogroup"], df["domain"]], dropna=False).transform("median")
        # Orient so that "more peripheral" is a larger positive number. Stays in
        # the RAW statistic's own units — that interpretability is the point.
        df[f"{modality}_effect"] = (raw - med) if raw_high else (med - raw)

        # Degenerate-scale detection. The MAD must be taken on the scale the
        # z-score actually divides by, which is NOT the raw statistic for every
        # modality — see `_Z_BASIS`. Measuring it on raw TM would re-introduce
        # exactly the cap-crowding artefact the structural rescale removes:
        # a family bunched at TM~0.9985 has a raw MAD ~1e-4 (degenerate by this
        # test) but a log-scale MAD of ~0.07 and an unremarkable top z.
        basis_col = raw.pipe(_Z_BASIS.get(modality, _identity_basis))
        mad = basis_col.groupby([df["orthogroup"], df["domain"]], dropna=False).transform(
            lambda x: (x - x.median()).abs().median()
        )
        corpus_median_mad = float(
            df.assign(_m=mad)
            .drop_duplicates(subset=["orthogroup", "domain"])["_m"]
            .median(skipna=True)
        )
        if np.isfinite(corpus_median_mad) and corpus_median_mad > 0:
            degenerate = mad < (DEGENERATE_MAD_FRACTION * corpus_median_mad)
            df[f"{modality}_degenerate_scale"] = (degenerate & scored).fillna(False).astype(bool)
            n_bad = int(
                df.loc[degenerate.fillna(False), ["orthogroup", "domain"]]
                .drop_duplicates()
                .shape[0]
            )
            if n_bad:
                logger.warning(
                    "%s: %d (OG, domain) group(s) have a MAD below %.0f%% of the corpus "
                    "median (%.3g) — their z-scores are not comparable to other groups' "
                    "and are marked %s_degenerate_scale",
                    modality,
                    n_bad,
                    100 * DEGENERATE_MAD_FRACTION,
                    corpus_median_mad,
                    modality,
                )
        else:
            df[f"{modality}_degenerate_scale"] = False

        df[f"{modality}_effect_pct"] = df[f"{modality}_effect"].rank(pct=True)
    return df


def _prepare_modality(df: pd.DataFrame, modality: str) -> pd.DataFrame:
    """Enrich original families, then collapse copies without mixing baselines.

    Raw/effect/length status follow the original-z winner. Rescaled z and its
    scale diagnostic follow the independently selected rescaled-z winner.
    Already prepared frames must retain their pre-collapse effects on joining.
    """
    enrichment = [f"{modality}_{s}" for s in ("effect", "effect_pct", "degenerate_scale")]
    if df.empty or all(c in df.columns for c in enrichment):
        return df.copy()
    out = _add_effect_and_scale_flags(df, [modality])
    out["_source_domain"] = out["domain"].astype(str)
    source_domain = f"{modality}_source_domain"
    source_id = f"{modality}_source_protein_id"
    out[source_domain] = out["_source_domain"]
    if source_id in out.columns:
        # Physchem scores copies together in a base-domain family. The header
        # identifies the individual slice; it must not change that baseline.
        labels = (
            out[source_id]
            .astype("string")
            .str.extract(r"(?:^|\|)(domain\d+(?:_copy\d+)?)(?:\||$)", expand=False)
        )
        out[source_domain] = labels.fillna(out[source_domain])
    provenance = [source_domain] + ([source_id] if source_id in out.columns else [])
    for col in provenance:
        res_source = col.replace("_source_", "_rescaled_source_")
        res_z = out.get(
            f"{modality}_z_rescaled",
            out[f"{modality}_z"] if modality == "physchem" else pd.Series(np.nan, index=out.index),
        )
        out[res_source] = out[col].where(np.isfinite(res_z))
    out["domain"] = out["_source_domain"].map(base_domain)
    key = ["orthogroup", "domain", "accession"]
    if out.duplicated(key).any():
        order = pd.MultiIndex.from_frame(out[key].drop_duplicates())

        def winners(z_col: str) -> pd.DataFrame:
            # Stable sorting keeps input order as the final tie-break. Selecting
            # whole rows also handles groups whose scores are all missing.
            return (
                out.sort_values("_source_domain", kind="stable")
                .sort_values(z_col, ascending=False, na_position="last", kind="stable")
                .drop_duplicates(key)
                .set_index(key)
                .reindex(order)
            )

        original = winners(f"{modality}_z")
        res_col = f"{modality}_z_rescaled"
        if res_col in out.columns:
            rescaled = winners(res_col)
            original[res_col] = rescaled[res_col]
            for col in provenance:
                res_source = col.replace("_source_", "_rescaled_source_")
                original[res_source] = rescaled[res_source]
            diagnostic = f"{modality}_degenerate_scale"
            # Older CSVs may lack rescaled z while still providing enough raw
            # data to diagnose its scale. Keep the original winner's diagnostic
            # when no rescaled winner exists, including in mixed-version runs.
            original[diagnostic] = rescaled[diagnostic].where(
                np.isfinite(rescaled[res_col]), original[diagnostic]
            )
            flag = f"is_{modality}_outlier_rescaled"
            if flag in out.columns:
                original[flag] = rescaled[flag]
        out = original.reset_index()
    out = out.drop(columns="_source_domain")
    out[f"{modality}_effect_pct"] = out[f"{modality}_effect"].rank(pct=True)
    return out


def _threshold_modality(df: pd.DataFrame, modality: str, threshold: float) -> pd.DataFrame:
    """Apply the caller's threshold to both score versions, including old CSVs."""
    out = df.copy()
    if out.empty:
        return out
    z = f"{modality}_z"
    res = f"{z}_rescaled"
    if modality == "physchem":
        out[res] = out[z]
    elif res not in out.columns:
        out[res] = np.nan
    for suffix in ("", "_rescaled"):
        out[f"is_{modality}_outlier{suffix}"] = (out[f"{z}{suffix}"] >= threshold).fillna(False)
    return out


def _load_modality_per_domain(
    cfg: Config,
    *,
    modality: str,
    candidate_ogs: list[str],
    path_resolver,
    z_col: str,
    flag_col: str,
    accession_col: str,
) -> pd.DataFrame:
    """Concatenate every OG's per-(OG, domain, accession) modality CSV from S3.

    Normalizes column names to:
        orthogroup, domain, accession, {modality}_z, is_{modality}_outlier

    The original sources use slightly different schemas (physchem calls it
    `parent_protein`, patristic uses `leaf`, structural uses `accession`).
    This standardizes them for the cross-modality join.

    Retains original domain labels, including `_copyN`: each copy has its own
    scoring baseline. `_prepare_modality` enriches these families before
    collapsing to base labels for the cross-modality join.
    """
    logger.info("%s: fetching per-OG peripherality CSVs for %d OG(s)", modality, len(candidate_ogs))
    rows: list[pd.DataFrame] = []
    for og in candidate_ogs:
        df = _read_csv_uri(path_resolver(og, cfg=cfg))
        if not df.empty:
            rows.append(df)
    if not rows:
        logger.warning("%s: every per-OG CSV was empty or missing", modality)
        return pd.DataFrame()

    combined = pd.concat(rows, ignore_index=True)
    # Loudly surface a malformed per-OG CSV that's missing its key columns —
    # silently dropping them lands as `KeyError` deep inside the groupby below
    # or as a confusingly empty triage table downstream.
    for req in (accession_col, z_col):
        if req not in combined.columns:
            logger.warning(
                "%s: source CSVs are missing the expected column %r (got %s); "
                "this modality will be missing from cross_modality",
                modality,
                req,
                sorted(combined.columns),
            )
    rename = {
        z_col: f"{modality}_z",
        flag_col: f"is_{modality}_outlier",
        accession_col: "accession",
    }
    raw_src, _raw_high = _RAW_STATISTIC.get(modality, (None, True))
    if raw_src and raw_src in combined.columns:
        rename[raw_src] = f"{modality}_raw"
    # The SECOND, additive z on the rescaled basis, and its own flag. The source
    # columns are the originals' names with `_rescaled` appended. Absent from
    # older per-OG CSVs (and from physchem, which has no rescale), so optional
    # throughout — `cross_modality` closes the set for whatever is missing.
    rename[f"{z_col}_rescaled"] = f"{modality}_z_rescaled"
    rename[f"{flag_col}_rescaled"] = f"is_{modality}_outlier_rescaled"
    if modality == "physchem" and "protein_id" in combined.columns:
        rename["protein_id"] = "physchem_source_protein_id"
    combined = combined.rename(columns={k: v for k, v in rename.items() if k in combined.columns})
    keep = ["orthogroup", "domain", "accession", f"{modality}_z", f"is_{modality}_outlier"]
    if "physchem_source_protein_id" in combined.columns:
        keep.append("physchem_source_protein_id")
    for c in (f"{modality}_z_rescaled", f"is_{modality}_outlier_rescaled"):
        if c in combined.columns:
            keep.append(c)
    # Raw statistic for the effect size. Absent from older per-OG CSVs, so its
    # presence is optional throughout and `_effect` simply comes out NaN.
    if f"{modality}_raw" in combined.columns:
        keep.append(f"{modality}_raw")
    # Structural emits a `length_filtered` flag so consumers can tell why a
    # structural z came back NaN (length-outlier exclusion vs. missing PDB
    # vs. tiny domain). Carry it through for that modality only.
    if modality == "structural" and "length_filtered" in combined.columns:
        keep.append("length_filtered")
    combined = combined[[c for c in keep if c in combined.columns]].copy()

    return combined


def physchem_top(
    cfg: Config,
    *,
    n_top: int = DEFAULT_TOP_N,
    z_threshold: float = DEFAULT_PHYSCHEM_Z_THRESHOLD,
) -> pd.DataFrame:
    """Per-(OG, domain, protein) physchem peripherality, ranked by z (one-sided).

    Reads the `by_domain=True` variant so a multi-domain protein appears once
    per domain. Columns: `orthogroup, domain, accession, physchem_z,
    is_physchem_outlier`.
    """
    candidate_ogs = _candidate_ogs_for_physchem(cfg)
    if not candidate_ogs:
        return pd.DataFrame()
    df = _load_modality_per_domain(
        cfg,
        modality="physchem",
        candidate_ogs=candidate_ogs,
        path_resolver=lambda og, *, cfg: paths.physchem_peripherality(og, by_domain=True, cfg=cfg),
        z_col="physchem_peripherality_z",
        flag_col="is_physchem_outlier",  # not present in source — synthesize below
        accession_col="parent_protein",
    )
    if df.empty:
        return df
    df = _threshold_modality(_prepare_modality(df, "physchem"), "physchem", z_threshold)
    return (
        df.sort_values("physchem_z", ascending=False, na_position="last")
        .head(n_top)
        .reset_index(drop=True)
    )


def patristic_top(
    cfg: Config,
    *,
    n_top: int = DEFAULT_TOP_N,
    z_threshold: float = DEFAULT_PATRISTIC_Z_THRESHOLD,
) -> pd.DataFrame:
    """Per-(OG, domain, leaf) patristic peripherality, ranked by z (one-sided).

    Columns: `orthogroup, domain, accession, patristic_z, is_patristic_outlier`.
    """
    candidate_ogs = _candidate_ogs_for_tree_modalities(cfg)
    if not candidate_ogs:
        return pd.DataFrame()
    df = _load_modality_per_domain(
        cfg,
        modality="patristic",
        candidate_ogs=candidate_ogs,
        path_resolver=paths.patristic_peripherality,
        z_col="patristic_peripherality_z",
        flag_col="is_patristic_outlier",
        accession_col="leaf",
    )
    if df.empty:
        return df
    df = _threshold_modality(_prepare_modality(df, "patristic"), "patristic", z_threshold)
    return (
        df.sort_values("patristic_z", ascending=False, na_position="last")
        .head(n_top)
        .reset_index(drop=True)
    )


def structural_top(
    cfg: Config,
    *,
    n_top: int = DEFAULT_TOP_N,
    z_threshold: float = DEFAULT_STRUCTURAL_Z_THRESHOLD,
) -> pd.DataFrame:
    """Per-(OG, domain, member) structural peripherality, ranked by z (one-sided).

    Columns: `orthogroup, domain, accession, structural_z, is_structural_outlier`.
    """
    candidate_ogs = _candidate_ogs_for_tree_modalities(cfg)
    if not candidate_ogs:
        return pd.DataFrame()
    df = _load_modality_per_domain(
        cfg,
        modality="structural",
        candidate_ogs=candidate_ogs,
        path_resolver=paths.structural_peripherality,
        z_col="structural_peripherality_z",
        flag_col="is_structural_outlier",
        accession_col="accession",
    )
    if df.empty:
        return df
    df = _threshold_modality(_prepare_modality(df, "structural"), "structural", z_threshold)
    return (
        df.sort_values("structural_z", ascending=False, na_position="last")
        .head(n_top)
        .reset_index(drop=True)
    )


def _load_rf_per_domain(
    cfg: Config, *, min_shared_leaves: int | None = None, driver_source: str = "local"
) -> pd.DataFrame:
    """Concatenate every OG's per-(OG, domain) RF summary from S3.

    The local `paths.domain_rf_combined_local()` aggregate has ONE row per OG
    (n_domains, status, paths_written) — not the per-domain detail with
    `norm_rf` that triage needs. The per-domain detail is on S3 at
    `paths.domain_rf_summary(og)`, one CSV per OG.

    Filters out non-ok rows and tiny domain trees (`n_shared < min_shared_leaves`,
    whose RF values aren't statistically meaningful). Returns the unfiltered-
    by-threshold frame so callers can apply their own thresholds. The candidate-OG
    list comes from the domain_index summary (head-node tree or S3 per
    `driver_source`); the per-OG RF details always stream from S3.
    """
    if min_shared_leaves is None:
        min_shared_leaves = cfg.analysis.thresholds.min_shared_leaves
    idx = _read_csv_uri(_driver_summary_uri(cfg, "domain_index.csv", driver_source))
    if idx.empty or "orthogroup" not in idx.columns:
        logger.warning("No domain_index.csv found")
        return pd.DataFrame()
    candidate_ogs = idx["orthogroup"].dropna().astype(str).unique().tolist()

    logger.info("rf: fetching per-OG RF summaries for %d OG(s)", len(candidate_ogs))
    rows: list[pd.DataFrame] = []
    for og in candidate_ogs:
        df = _read_csv_uri(paths.domain_rf_summary(og, cfg=cfg))
        if not df.empty:
            rows.append(df)
    if not rows:
        logger.warning("rf: every per-OG RF summary CSV was empty or missing")
        return pd.DataFrame()

    rf = pd.concat(rows, ignore_index=True)
    if "status" in rf.columns:
        rf = rf[rf["status"] == "ok"]
    if "n_shared" in rf.columns:
        rf = rf[rf["n_shared"].fillna(0) >= min_shared_leaves]
    return rf.copy()


def rf_top(
    cfg: Config,
    *,
    n_top: int | None = None,
    rf_threshold: float | None = None,
    min_shared_leaves: int | None = None,
) -> pd.DataFrame:
    """Rank per-(OG, domain) by norm_rf descending. See `_load_rf_per_domain`
    for the data source + status/min-shared filters."""
    th = cfg.analysis.thresholds
    n_top = th.top_n if n_top is None else n_top
    rf_threshold = th.rf if rf_threshold is None else rf_threshold
    min_shared_leaves = th.min_shared_leaves if min_shared_leaves is None else min_shared_leaves
    rf = _load_rf_per_domain(cfg, min_shared_leaves=min_shared_leaves)
    if rf.empty:
        return pd.DataFrame()
    rf["is_rf_outlier"] = rf["norm_rf"].fillna(0) >= rf_threshold
    return (
        rf.sort_values("norm_rf", ascending=False, na_position="last")
        .head(n_top)
        .reset_index(drop=True)
    )


# ---------------------------------------------------------------------------
# Cross-modality
# ---------------------------------------------------------------------------


#: The orderings `cross_modality` / `_top` can emit, and the tie-break columns each
#: uses after the two agreement counters. "z" is the DEFAULT and is bit-for-bit the
#: key that shipped before the rescales existed — every new aggregate is emitted
#: alongside it, never folded into it. Because all three orderings read columns that
#: are in the one output file, a single run can be re-sorted into any of them and the
#: results diffed directly.
SORT_KEYS: dict[str, tuple[str, ...]] = {
    "z": ("max_z",),
    "z_rescaled": ("max_z_rescaled",),
    "effect": ("max_effect_pct",),
}


def cross_modality(
    physchem: pd.DataFrame,
    patristic: pd.DataFrame,
    structural: pd.DataFrame,
    *,
    sort_by: str = "z",
) -> pd.DataFrame:
    """Per-(OG, accession, domain) view across all THREE modalities.

    Outer-joins the three per-domain modality frames on `(orthogroup, domain,
    accession)`. The `domain` column is already base-normalized in
    `_prepare_modality` so structural's copy-suffixed rows collapse
    onto the same key as physchem/patristic. Each protein-domain row carries:

      * `physchem_z` + `is_physchem_outlier`   (chemistry of the sequence)
      * `patristic_z` + `is_patristic_outlier` (position in the domain tree)
      * `structural_z` + `is_structural_outlier` (TM-align vs sampled reps)
      * `n_modalities_flagging`  (0-3, sum of the three z-threshold booleans)
      * `n_modalities_flagging_fdr` (0-3, sum of the three BH-FDR booleans)

    Sorted by `n_modalities_flagging_fdr` desc, then `n_modalities_flagging`
    desc, then the `sort_by` tie-break desc. BH-flagged candidates float to
    the top.

    `sort_by` selects the tie-break only (see `SORT_KEYS`); it never changes
    which columns are emitted, so one run carries all three orderings:

      * `"z"` (default) — `max_z`, bit-for-bit the pre-rescale ordering
      * `"z_rescaled"` — `max_z_rescaled`
      * `"effect"` — `max_effect_pct`, the unit-free cross-modality effect

    The FDR layer (`p`/`q`/`is_*_fdr`, `min_q`) stays on the ORIGINAL z only.
    It belongs to the z-threshold approach, and the effect ordering does not use
    q, so there is no second FDR pass on the rescaled z.

    All three inputs should be the **per-domain** loader output (columns
    `orthogroup, domain, accession, <metric>_z, is_<metric>_outlier`), not
    a per-protein rollup.
    """
    physchem, patristic, structural = (
        _prepare_modality(df, modality) if df is not None else df
        for modality, df in zip(
            ("physchem", "patristic", "structural"), (physchem, patristic, structural), strict=True
        )
    )
    frames = [df for df in (physchem, patristic, structural) if df is not None and not df.empty]
    if not frames:
        return pd.DataFrame()
    if len(frames) < 3:
        # When only 1 or 2 modalities are loaded, `n_modalities_flagging`
        # ceiling drops accordingly (≤2 or ≤1). Surface this so users don't
        # mis-interpret a "0/3" ranking that's actually "0 out of however
        # many actually ran" — typically happens during partial pipeline
        # runs or when a step's output is missing.
        present = []
        for name, df in zip(
            ("physchem", "patristic", "structural"), (physchem, patristic, structural), strict=False
        ):
            if df is not None and not df.empty:
                present.append(name)
        logger.warning(
            "cross_modality: only %d of 3 modalities loaded (%s); "
            "n_modalities_flagging is implicitly capped at %d",
            len(present),
            ", ".join(present),
            len(present),
        )

    # Outer-join all available modalities on (orthogroup, domain, accession).
    out = frames[0]
    for df in frames[1:]:
        out = out.merge(df, on=["orthogroup", "domain", "accession"], how="outer")

    # Guarantee every modality column exists; missing-data rows are "not flagged".
    for modality in ("physchem", "patristic", "structural"):
        z_col, flag_col = f"{modality}_z", f"is_{modality}_outlier"
        fdr_flag_col = f"is_{modality}_outlier_fdr"
        q_col = f"{modality}_q"
        if z_col not in out.columns:
            out[z_col] = float("nan")
        if flag_col not in out.columns:
            out[flag_col] = False
        out[flag_col] = out[flag_col].fillna(False).astype(bool)
        # FDR columns are optional — only present when triage() ran
        # `_apply_fdr`. When missing, treat the FDR flag as False so the
        # `_fdr` aggregates still compute cleanly.
        if q_col not in out.columns:
            out[q_col] = float("nan")
        if fdr_flag_col not in out.columns:
            out[fdr_flag_col] = False
        out[fdr_flag_col] = out[fdr_flag_col].fillna(False).astype(bool)

        # The rescaled pair. Physchem has NO rescale, so its rescaled column is
        # defined as an explicit copy of its original rather than being omitted.
        # Two reasons: every aggregate below can then sum/max across all three
        # modalities with no special-casing, and physchem becomes a free internal
        # control — if these two columns ever disagree, a rescale has leaked into
        # an axis that has none.
        z_res_col = f"{modality}_z_rescaled"
        flag_res_col = f"is_{modality}_outlier_rescaled"
        if modality == "physchem":
            out[z_res_col] = out[z_col]
            out[flag_res_col] = out[flag_col]
        else:
            if z_res_col not in out.columns:
                out[z_res_col] = float("nan")
            if flag_res_col not in out.columns:
                out[flag_res_col] = False
        out[flag_res_col] = out[flag_res_col].fillna(False).astype(bool)

    # Prepared effects retain their original copy baselines. Only fill columns
    # for absent modalities; recomputing after the join would mix copy families.
    for modality in _RAW_STATISTIC:
        for suffix in ("effect", "effect_pct", "degenerate_scale"):
            col = f"{modality}_{suffix}"
            if col not in out.columns:
                out[col] = False if suffix == "degenerate_scale" else np.nan
            elif suffix == "degenerate_scale":
                out[col] = out[col].fillna(False).astype(bool)

    out["n_modalities_flagging"] = (
        out["is_physchem_outlier"].astype(int)
        + out["is_patristic_outlier"].astype(int)
        + out["is_structural_outlier"].astype(int)
    )
    # Heuristic BH counterpart: how many modalities have q ≤ alpha for this
    # row? Equivalent in spirit to `n_modalities_flagging` but using the BH
    # threshold instead of the per-modality z-threshold. The "gold tier"
    # candidate has BOTH counters at their max.
    out["n_modalities_flagging_fdr"] = (
        out["is_physchem_outlier_fdr"].astype(int)
        + out["is_patristic_outlier_fdr"].astype(int)
        + out["is_structural_outlier_fdr"].astype(int)
    )
    # Tie-break the n=N rows by the maximum z across modalities (one-sided,
    # since peripherality is directional — negative z is "central", not an
    # outlier). A protein with extreme physchem AND tree position lands above
    # one with marginal flags in all three.
    out["max_z"] = out[["physchem_z", "patristic_z", "structural_z"]].max(axis=1, skipna=True)
    # Smallest q across modalities (lowest = strongest evidence). NaN-aware
    # min: if any modality has a real q, that wins; otherwise NaN.
    out["min_q"] = out[["physchem_q", "patristic_q", "structural_q"]].min(axis=1, skipna=True)

    # --- the rescaled counterparts, emitted ALONGSIDE the originals ---
    out["n_modalities_flagging_rescaled"] = (
        out["is_physchem_outlier_rescaled"].astype(int)
        + out["is_patristic_outlier_rescaled"].astype(int)
        + out["is_structural_outlier_rescaled"].astype(int)
    )
    out["max_z_rescaled"] = out[
        ["physchem_z_rescaled", "patristic_z_rescaled", "structural_z_rescaled"]
    ].max(axis=1, skipna=True)
    # The three effects are in incommensurable units, so this maxes the
    # PERCENTILES, not the raw effects — a bare max over the raw effects is won
    # by whichever modality has the largest numeric scale. See
    # `_add_effect_and_scale_flags`.
    pct_cols = [f"{m}_effect_pct" for m in ("physchem", "patristic", "structural")]
    present_pct = [c for c in pct_cols if c in out.columns]
    out["max_effect_pct"] = (
        out[present_pct].max(axis=1, skipna=True) if present_pct else float("nan")
    )

    if sort_by not in SORT_KEYS:
        raise ValueError(f"unknown sort_by {sort_by!r}; expected one of {sorted(SORT_KEYS)}")
    # The two agreement counters lead every ordering; `sort_by` only chooses what
    # breaks their ties. Missing tie-break columns are dropped rather than
    # silently sorting everything to one end.
    by = ["n_modalities_flagging_fdr", "n_modalities_flagging"]
    by += [c for c in SORT_KEYS[sort_by] if c in out.columns]
    return out.sort_values(
        by=by,
        ascending=[False] * len(by),
        na_position="last",
    ).reset_index(drop=True)


# ---------------------------------------------------------------------------
# Sibling-domain context (does this protein have OTHER flagged domains?)
# ---------------------------------------------------------------------------


def _load_domain_presence_inventory(
    cfg: Config, ogs: Iterable[str]
) -> dict[tuple[str, str], list[str]]:
    """`{(og, accession): [base domains the protein has]}` from the per-OG
    `domain_presence.csv` (`domains_present` column). Best-effort: a missing /
    unreadable OG is skipped, and those proteins fall back to their scored domains
    only (Case-1 fully-unscored domains simply won't appear for them)."""
    inv: dict[tuple[str, str], list[str]] = {}
    n_read = 0
    for og in sorted({o for o in ogs if o}):
        try:
            df = _read_csv_uri(str(paths.domain_presence(og, cfg=cfg)))
        except Exception:  # noqa: BLE001 — best-effort; missing presence is fine
            continue
        if df.empty or not {"parent_protein", "domains_present"} <= set(df.columns):
            continue
        n_read += 1
        for _, r in df.iterrows():
            acc = str(r["parent_protein"])
            doms = [base_domain(x) for x in str(r["domains_present"]).split(",") if x]
            if doms:
                inv[(og, acc)] = doms
    logger.info("triage: loaded domain-presence inventory for %d OG(s)", n_read)
    return inv


def annotate_sibling_domains(
    cross: pd.DataFrame,
    *,
    inventory: dict[tuple[str, str], list[str]] | None = None,
) -> pd.DataFrame:
    """Add per-row cross-domain context columns to the cross-modality frame.

    For each (orthogroup, accession) protein, builds the per-domain 3-state map —
    `o` outlier / `-` tested-clean / `·` not-scored — then codifies (in
    `cross_modality.csv`, so every downstream reader gets it for free) whether
    OTHER domains of the same protein are also flagged and in which modalities:

      * `n_protein_domains`            — domains this protein has (from `inventory`
        when supplied, else the domains scored by ≥1 modality)
      * `n_sibling_domains_flagged`    — OTHER domains flagged in ≥1 modality
      * `sibling_flagged`              — bool: any other domain flagged
      * `sibling_same_modalities`      — comma-joined; modalities flagged in BOTH
        this domain and a sibling
      * `sibling_diff_modalities`      — comma-joined; modalities a sibling is
        flagged in that this domain is NOT
      * `protein_domain_signature`     — `domain1:o-·|domain2:···` (same for every
        row of a protein)

    Per-modality state comes from the row: `o` if `is_<m>_outlier`, else `-` if
    `<m>_z` is present, else `·` (not scored). `inventory` (from
    :func:`_load_domain_presence_inventory`) adds domains a protein has but that no
    modality scored — they show as all-`·` rather than vanishing.
    """
    cols = [
        "n_protein_domains",
        "n_sibling_domains_flagged",
        "sibling_flagged",
        "sibling_same_modalities",
        "sibling_diff_modalities",
        "protein_domain_signature",
    ]
    if cross.empty or not {"orthogroup", "accession", "domain"} <= set(cross.columns):
        for c in cols:
            if c not in cross.columns:
                cross[c] = False if c == "sibling_flagged" else (0 if c.startswith("n_") else "")
        return cross

    cross = cross.copy()
    for m in MODALITY_GLYPH_ORDER:
        if f"is_{m}_outlier" not in cross.columns:
            cross[f"is_{m}_outlier"] = False
        if f"{m}_z" not in cross.columns:
            cross[f"{m}_z"] = float("nan")
    inv = inventory or {}

    new: dict[str, dict] = {c: {} for c in cols}
    # dropna=False so a row with a NaN join key still gets its (empty) sibling
    # columns rather than being silently excluded and left as NaN on reindex.
    for (og, acc), grp in cross.groupby(["orthogroup", "accession"], sort=False, dropna=False):
        states: dict[str, dict[str, str]] = {}
        for _, r in grp.iterrows():
            d = str(r["domain"])
            st = {}
            for m in MODALITY_GLYPH_ORDER:
                if bool(r.get(f"is_{m}_outlier")):
                    st[m] = OUTLIER_GLYPH
                elif pd.notna(r.get(f"{m}_z")):
                    st[m] = CLEAN_GLYPH
                else:
                    st[m] = UNSCORED_GLYPH
            states[d] = st
        # Domains the protein has but no modality scored → all-`·` (Case 1).
        for d in inv.get((str(og), str(acc)), ()):
            states.setdefault(d, {m: UNSCORED_GLYPH for m in MODALITY_GLYPH_ORDER})
        for idx, row in grp.iterrows():
            ctx = build_sibling_context(states, str(row["domain"]))
            new["n_protein_domains"][idx] = ctx["n_protein_domains"]
            new["n_sibling_domains_flagged"][idx] = ctx["n_sibling_domains_flagged"]
            new["sibling_flagged"][idx] = ctx["has_flagged_sibling"]
            new["sibling_same_modalities"][idx] = ",".join(ctx["same_modalities"])
            new["sibling_diff_modalities"][idx] = ",".join(ctx["different_modalities"])
            new["protein_domain_signature"][idx] = ctx["signature"]
    for c in cols:
        cross[c] = pd.Series(new[c])
    return cross


# ---------------------------------------------------------------------------
# UniProt gene-name lookup (cached)
# ---------------------------------------------------------------------------


def _parse_uniprot_tsv(text: str) -> dict[str, dict]:
    """Parse the TSV body of a UniProt `/search?format=tsv` response.

    Returns {accession: {gene_primary, gene_names, protein_name, organism}}.
    """
    out: dict[str, dict] = {}
    lines = text.strip().split("\n")
    if len(lines) < 2:
        return out
    header = lines[0].split("\t")
    # The TSV column names are the human-readable forms; map them back.
    col_map = {
        "Entry": "accession",
        "Gene Names (primary)": "gene_primary",
        "Gene Names": "gene_names",
        "Protein names": "protein_name",
        "Organism": "organism",
    }
    idx = {col_map.get(name, name): i for i, name in enumerate(header)}
    n_cols = len(header)
    for line in lines[1:]:
        # Pad short rows to header width. UniProt sometimes returns rows with
        # fewer tab-fields than the header (trailing empties dropped) — e.g.
        # an entry with no gene_primary/gene_names/protein_name comes back as
        # just `accession<TAB>organism`. Without padding, `cols[idx["protein_name"]]`
        # raises IndexError and kills the whole batch.
        cols = line.split("\t")
        if len(cols) < n_cols:
            cols = cols + [""] * (n_cols - len(cols))
        acc = cols[idx.get("accession", 0)] if idx.get("accession") is not None else None
        if not acc:
            continue
        out[acc] = {
            "gene_primary": cols[idx["gene_primary"]] if "gene_primary" in idx else "",
            "gene_names": cols[idx["gene_names"]] if "gene_names" in idx else "",
            "protein_name": cols[idx["protein_name"]] if "protein_name" in idx else "",
            "organism": cols[idx["organism"]] if "organism" in idx else "",
        }
    return out


def fetch_uniprot_gene_names(
    accessions: Iterable[str],
    *,
    cfg: Config,
    refresh: bool = False,
    request_timeout: float = 60.0,
) -> dict[str, dict]:
    """Look up gene names for a batch of UniProt accessions.

    Cached at `paths.uniprot_cache_local(cfg)`. Misses are batched into chunks
    of `_UNIPROT_BATCH` and fired at `rest.uniprot.org`.

    Two important behaviours of the cache:

      * Accessions that *were* fetched in a successful batch but didn't come
        back from UniProt (real 404s — UniProt doesn't know about them) are
        cached as empty so we don't keep retrying.
      * Accessions in a batch that *failed* (network blip, 5xx) are NOT cached
        — so the next invocation retries them. Otherwise a single hiccup
        would poison the cache permanently.

    Atomic cache write (`.partial` rename) prevents a crash mid-write from
    leaving a corrupt JSON that the next run would discard.
    """
    cache_path = paths.uniprot_cache_local(cfg=cfg)
    cache_path.parent.mkdir(parents=True, exist_ok=True)

    cached: dict[str, dict] = {}
    if cache_path.exists() and not refresh:
        try:
            cached = json.loads(cache_path.read_text())
        except json.JSONDecodeError:
            logger.warning("UniProt cache at %s is corrupt; rebuilding", cache_path)

    needed = sorted({a for a in accessions if a and a not in cached})
    if not needed:
        return cached

    # Don't send non-UniProt ids to UniProt: a malformed `accession:` term 400s
    # the whole batch (poisoning the valid accessions batched with it, forever).
    # These come from taxa with no UniProt reference proteome (genome ids like
    # `Aspergillus-spHF37_RMJ…`); they have no UniProt annotation by definition,
    # so cache them empty below rather than re-querying every run.
    non_uniprot = [a for a in needed if not _UNIPROT_ACC_RE.match(a)]
    needed = [a for a in needed if _UNIPROT_ACC_RE.match(a)]
    if non_uniprot:
        logger.info(
            "UniProt: skipping %d non-UniProt id(s) (no reference proteome; "
            "cached unannotated, not queried)",
            len(non_uniprot),
        )

    if needed:
        logger.info("UniProt: fetching gene names for %d accession(s)", len(needed))
    # Track which accessions were actually attempted in a *successful* batch —
    # only those get the "empty string" sentinel below. Failed batches leave
    # their accessions out of the cache so future runs retry.
    successfully_attempted: set[str] = set()
    session = requests.Session()
    for i in range(0, len(needed), _UNIPROT_BATCH):
        chunk = needed[i : i + _UNIPROT_BATCH]
        query = " OR ".join(f"accession:{a}" for a in chunk)
        params = {
            "format": "tsv",
            "fields": _UNIPROT_FIELDS,
            "query": query,
            "size": "500",
        }
        try:
            resp = session.get(_UNIPROT_URL, params=params, timeout=request_timeout)
            resp.raise_for_status()
        except requests.RequestException as exc:
            logger.warning(
                "UniProt batch %d-%d failed (%s); will retry on next run",
                i,
                i + len(chunk),
                exc,
            )
            # `continue` rather than `break` so a single 5xx mid-stream
            # doesn't abort every later chunk.
            continue
        successfully_attempted.update(chunk)
        cached.update(_parse_uniprot_tsv(resp.text))
        # Be polite — small inter-batch sleep keeps us comfortably under any
        # implicit rate limit, even for very large lookups.
        if i + _UNIPROT_BATCH < len(needed):
            time.sleep(0.1)

    # Cache as empty: accessions UniProt was asked about but didn't return (real
    # 404s), AND the non-UniProt ids we deliberately skipped — both have no UniProt
    # annotation, so cache empty rather than re-fetching/re-skipping every run.
    # Failed-batch accessions are left out so they retry.
    for a in (*successfully_attempted, *non_uniprot):
        cached.setdefault(
            a, {"gene_primary": "", "gene_names": "", "protein_name": "", "organism": ""}
        )

    # Atomic write via the shared helper so the partial filename includes
    # writer PID + uuid — matches the rest of the pipeline and gets swept by
    # manual cleanup of `data/summaries` along with every other orphaned `.partial`.
    bio_io.atomic_write_text(cache_path, json.dumps(cached, indent=2, sort_keys=True))
    return cached


# NovelTree MSA headers look like `>Aspergillus-taichungensis_tr|<acc>|<entry_name>`.
# Field 0 = species_tag (`<species>_tr` / `_sp` / `_ec`), field 1 = UniProt accession.
_MSA_SUFFIX_RE = re.compile(r"_[a-z]+$")


def _species_map_from_msas(ogs: Iterable[str], *, cfg: Config) -> dict[str, str]:
    """For each OG, fetch its NovelTree MSA from S3 and parse `{accession: species}`
    from the FASTA headers.

    This is always-available (one cached LIST + one GET per OG) and replaces
    UniProt as the source of the `organism` column. UniProt was unreliable
    (`Connection aborted, RemoteDisconnected` errors mid-stream); the MSA
    headers were always going to be a better source for organism anyway since
    they come from the same data the orthogroup itself was built from.
    """
    from aspergillus_bioutility.lib import domain_common as ds

    out: dict[str, str] = {}
    og_list = sorted({og for og in ogs if og})
    logger.info("species: parsing NovelTree MSA headers for %d OG(s)", len(og_list))
    for og in og_list:
        try:
            msa_uri = ds.msa_uri_for_orthogroup(og, cfg=cfg)
            with bio_io.open_for_read(msa_uri, mode="r") as fh:
                text = fh.read()
            if isinstance(text, bytes):
                text = text.decode("utf-8")
        except Exception as exc:  # noqa: BLE001 — best-effort per OG
            # exc_info=True so credentials / S3 errors surface a traceback
            # rather than silently emptying `organism` for every row in the OG.
            logger.warning(
                "species: couldn't read MSA for %s (%s); skipping",
                og,
                type(exc).__name__,
                exc_info=True,
            )
            continue
        for line in text.splitlines():
            if not line.startswith(">"):
                continue
            parts = line.lstrip(">").split("|")
            if len(parts) < 2:
                continue
            acc = parts[1].strip()
            species = _MSA_SUFFIX_RE.sub("", parts[0]).replace("-", " ").strip()
            if acc and species:
                out[acc] = species
    return out


def annotate_with_gene_names(
    df: pd.DataFrame,
    *,
    cfg: Config,
    accession_col: str = "parent_protein",
    refresh: bool = False,
    skip_uniprot: bool = False,
) -> pd.DataFrame:
    """Add `gene_primary`, `protein_name`, `organism` columns to a triage table.

    Species (`organism`) is sourced from the NovelTree MSA FASTA headers —
    one S3 GET per OG, fully offline-friendly, never falls back. UniProt's
    REST API is used as a best-effort *augmentation* for `gene_primary` and
    `protein_name` only; if it fails or is skipped, those columns are
    blank but `organism` is still populated.

    Always returns a frame with the three columns present so downstream
    consumers can rely on the schema.
    """
    out = df.copy()
    for col in ("gene_primary", "protein_name", "organism"):
        if col not in out.columns:
            out[col] = ""
    if out.empty or accession_col not in out.columns:
        return out

    # Always-on: species from MSA headers (per OG).
    if "orthogroup" in out.columns:
        species_map = _species_map_from_msas(
            out["orthogroup"].dropna().astype(str).unique(),
            cfg=cfg,
        )
        out["organism"] = out[accession_col].map(lambda a: species_map.get(a, ""))

    # Best-effort: UniProt for gene_primary + protein_name. Failures don't
    # affect the organism column.
    if not skip_uniprot:
        accessions = out[accession_col].dropna().unique().tolist()
        try:
            gene_map = fetch_uniprot_gene_names(accessions, cfg=cfg, refresh=refresh)
        except Exception as exc:  # noqa: BLE001
            logger.warning(
                "UniProt lookup failed (%s); gene_primary/protein_name omitted",
                exc,
                exc_info=True,
            )
            gene_map = {}
        out["gene_primary"] = out[accession_col].map(
            lambda a: gene_map.get(a, {}).get("gene_primary", "")
        )
        out["protein_name"] = out[accession_col].map(
            lambda a: gene_map.get(a, {}).get("protein_name", "")
        )

    # Move the human-readable columns next to the accession for legibility.
    front = [accession_col, "gene_primary", "protein_name", "organism"]
    rest = [c for c in out.columns if c not in front]
    return out[front + rest]


def _annotate_msa_difficulty(
    cross: pd.DataFrame,
    *,
    cfg: Config,
    z_threshold: float | None = None,
    driver_source: str = "local",
) -> pd.DataFrame:
    """Merge the per-OG MSA-complexity covariate onto the cross-modality frame.

    Adds `composite_difficulty`, `composite_zscore`, and the boolean
    `in_high_difficulty_alignment` (`composite_zscore >= z_threshold`), joined on
    `orthogroup`. This is a COVARIATE, NOT a modality: a call sitting in a
    hypervariable / gappy alignment is more likely an alignment artifact, so it
    *contextualises* calls and is deliberately NOT added to
    `n_modalities_flagging`.

    Best-effort: if the msa_complexity index is absent/empty the columns are
    still added (NaN / False) so the cross_modality schema stays stable.
    """
    z_threshold = cfg.analysis.thresholds.high_difficulty_z if z_threshold is None else z_threshold

    def _blank(df: pd.DataFrame) -> pd.DataFrame:
        df = df.copy()
        df["composite_difficulty"] = np.nan
        df["composite_zscore"] = np.nan
        df["in_high_difficulty_alignment"] = False
        return df

    if cross.empty or "orthogroup" not in cross.columns:
        return _blank(cross)
    idx_uri = _driver_summary_uri(cfg, "msa_complexity_index.csv", driver_source)
    try:
        with bio_io.open_for_read(idx_uri, mode="r") as fh:
            mc = pd.read_csv(fh)
    except (FileNotFoundError, pd.errors.EmptyDataError):
        mc = pd.DataFrame()
    if mc.empty or not {"orthogroup", "composite_zscore"} <= set(mc.columns):
        logger.info(
            "triage: no msa_complexity index at %s; MSA-difficulty covariate " "left blank",
            idx_uri,
        )
        return _blank(cross)

    keep = mc[["orthogroup", "composite_difficulty", "composite_zscore"]].copy()
    keep["orthogroup"] = keep["orthogroup"].astype(str)
    keep = keep.drop_duplicates("orthogroup")
    cross = cross.copy()
    cross["orthogroup"] = cross["orthogroup"].astype(str)
    cross = cross.merge(keep, on="orthogroup", how="left")
    cross["in_high_difficulty_alignment"] = (cross["composite_zscore"] >= z_threshold).fillna(False)
    logger.info(
        "triage: %d/%d cross-modality row(s) sit in high-difficulty "
        "alignments (composite_zscore >= %.2f)",
        int(cross["in_high_difficulty_alignment"].sum()),
        len(cross),
        z_threshold,
    )
    return cross


# ---------------------------------------------------------------------------
# Top-level
# ---------------------------------------------------------------------------


def triage(
    cfg: Config,
    *,
    n_top: int | None = None,
    physchem_z_threshold: float | None = None,
    patristic_z_threshold: float | None = None,
    structural_z_threshold: float | None = None,
    rf_threshold: float | None = None,
    fdr_alpha: float | None = None,
    skip_gene_lookup: bool = False,
    skip_uniprot: bool = False,
    refresh_genes: bool = False,
    driver_source: str = "local",
    sort_by: str | None = None,
) -> dict[str, Path]:
    """Run the full triage pass. Returns a dict mapping output name → local Path.

    Writes:
      * `physchem_top.csv`     per-(OG, domain, accession) chemistry outliers
      * `patristic_top.csv`    per-(OG, domain, leaf) tree-position outliers
      * `structural_top.csv`   per-(OG, domain, member) TM-align outliers
      * `rf_top.csv`           per-(OG, domain) topology discordance (side table)
      * `cross_modality.csv`   joins the 3 peripherality modalities per (OG,
                                accession, domain). `n_modalities_flagging`
                                runs 0-3. Carries `has_structure` so a NaN
                                structural_z is disambiguated (no model vs.
                                model present but domain too sparse to score),
                                and per-protein cross-domain context
                                (`sibling_flagged`, `sibling_same_modalities`,
                                `sibling_diff_modalities`, `protein_domain_signature`
                                — see `annotate_sibling_domains`).
                                Sorted strongest-first.
      * `summary.txt`          counts + thresholds used
    """
    sort_by = cfg.analysis.presentation.triage_sort_by if sort_by is None else sort_by
    if sort_by not in SORT_KEYS:
        raise ValueError(f"unknown sort_by {sort_by!r}; expected one of {sorted(SORT_KEYS)}")
    # Thresholds come from the config unless a caller passed an explicit override
    # (tests do). One canonical peripherality_z is shared by all three modalities.
    th = cfg.analysis.thresholds
    n_top = th.top_n if n_top is None else n_top
    physchem_z_threshold = (
        th.peripherality_z if physchem_z_threshold is None else physchem_z_threshold
    )
    patristic_z_threshold = (
        th.peripherality_z if patristic_z_threshold is None else patristic_z_threshold
    )
    structural_z_threshold = (
        th.peripherality_z if structural_z_threshold is None else structural_z_threshold
    )
    rf_threshold = th.rf if rf_threshold is None else rf_threshold
    fdr_alpha = th.fdr_alpha if fdr_alpha is None else fdr_alpha

    return reduce(
        cfg,
        gather(cfg, driver_source=driver_source),
        n_top=n_top,
        physchem_z_threshold=physchem_z_threshold,
        patristic_z_threshold=patristic_z_threshold,
        structural_z_threshold=structural_z_threshold,
        rf_threshold=rf_threshold,
        fdr_alpha=fdr_alpha,
        skip_gene_lookup=skip_gene_lookup,
        skip_uniprot=skip_uniprot,
        refresh_genes=refresh_genes,
        driver_source=driver_source,
        sort_by=sort_by,
    )


@dataclass(frozen=True)
class GatheredData:
    """The gather stage's output: the concatenated, normalized per-(OG, domain,
    accession) modality frames, retaining original copy labels, plus the RF
    frame. Effects must be computed before copies are collapsed. `reduce`
    consumes it. Splitting gather (per-OG S3 reads, parallelizable) from reduce
    (corpus-global FDR + ranking) is what lets the reads fan out one OG per Batch
    task while the reduce stays a single small step."""

    physchem: pd.DataFrame
    patristic: pd.DataFrame
    structural: pd.DataFrame
    rf: pd.DataFrame


def gather(cfg: Config, *, driver_source: str = "local") -> GatheredData:
    """Gather stage: read every candidate OG's per-modality peripherality + RF
    CSVs from S3 and normalize. This is the per-OG-read half of triage; the Batch
    path fans it out one OG per task and the reduce concatenates, while here
    (local) it loads all OGs in one pass. Loads each modality's FULL
    per-(OG, domain, accession) frame exactly once (the top-N table and the
    cross_modality input are both derived from it in `reduce`). `driver_source`
    selects where the candidate-OG summaries are read (head-node tree or the S3
    mirror for Batch); the per-OG artifacts themselves always stream from S3.

    All three modalities use `_candidate_ogs_for_tree_modalities` (every OG in
    domain_index). Physchem must NOT use `_candidate_ogs_for_physchem` here: that
    list keeps only OGs with `n_parent_proteins_flagged > 0`, i.e. OGs that already
    contained a z >= 3.5 protein, which drops whole OGs from the frame that `reduce`
    turns into the BH family. Because BH flags physchem well below 3.5 (q <= 0.05
    reached z ~2.87 in the 430-OG run), pre-filtering on the fixed cut hides rows
    the FDR route would have flagged, and shrinks the family so the surviving q
    values come out anti-conservative. Selecting on the outcome of one scheme
    before applying the other is the bug."""
    physchem = _load_modality_per_domain(
        cfg,
        modality="physchem",
        candidate_ogs=_candidate_ogs_for_tree_modalities(cfg, driver_source=driver_source),
        path_resolver=lambda og, *, cfg: paths.physchem_peripherality(
            og,
            by_domain=True,
            cfg=cfg,
        ),
        z_col="physchem_peripherality_z",
        flag_col="is_physchem_outlier",
        accession_col="parent_protein",
    )
    patristic = _load_modality_per_domain(
        cfg,
        modality="patristic",
        candidate_ogs=_candidate_ogs_for_tree_modalities(cfg, driver_source=driver_source),
        path_resolver=paths.patristic_peripherality,
        z_col="patristic_peripherality_z",
        flag_col="is_patristic_outlier",
        accession_col="leaf",
    )
    structural = _load_modality_per_domain(
        cfg,
        modality="structural",
        candidate_ogs=_candidate_ogs_for_tree_modalities(cfg, driver_source=driver_source),
        path_resolver=paths.structural_peripherality,
        z_col="structural_peripherality_z",
        flag_col="is_structural_outlier",
        accession_col="accession",
    )
    rf = _load_rf_per_domain(cfg, driver_source=driver_source)
    return GatheredData(physchem=physchem, patristic=patristic, structural=structural, rf=rf)


def reduce(
    cfg: Config,
    gathered: GatheredData,
    *,
    n_top: int,
    physchem_z_threshold: float,
    patristic_z_threshold: float,
    structural_z_threshold: float,
    rf_threshold: float,
    fdr_alpha: float,
    skip_gene_lookup: bool = False,
    skip_uniprot: bool = False,
    refresh_genes: bool = False,
    driver_source: str = "local",
    sort_by: str = "z",
) -> dict[str, Path]:
    """Reduce stage: apply per-modality z-threshold + BH-FDR flags, take the
    top-N per modality, build the cross-modality join, annotate, and write the
    triage tables. Corpus-global — it needs every OG's rows together for the BH
    FDR and the top-N ranking, so it stays a single step (see `gather`).
    `driver_source` selects where the msa_complexity_index covariate is read
    (head-node tree or the S3 mirror for Batch).

    `sort_by` chooses the ordering for both the per-modality top-N tables and the
    cross-modality table (see `SORT_KEYS`). It changes only the ORDER — every
    column is emitted either way — so `"z"` reproduces the pre-rescale output
    row for row."""
    out_dir = paths.triage_dir(cfg=cfg)
    out_dir.mkdir(parents=True, exist_ok=True)
    # Stamp the local tree with the run it belongs to. `paths.fetch_triage_table`
    # reuses these files only when the stamp matches, so a later run reading
    # triage output re-fetches from S3 instead of silently serving this run's
    # shortlist (different OG set -> different FDR -> different candidates).
    bio_io.atomic_write_text(out_dir / ".run_id", cfg.run_id)

    def prepare(df: pd.DataFrame, modality: str, threshold: float) -> pd.DataFrame:
        df = _threshold_modality(_prepare_modality(df, modality), modality, threshold)
        return _apply_fdr(df, f"{modality}_z", alpha=fdr_alpha) if not df.empty else df

    physchem_full = prepare(gathered.physchem, "physchem", physchem_z_threshold)
    patristic_full = prepare(gathered.patristic, "patristic", patristic_z_threshold)
    structural_full = prepare(gathered.structural, "structural", structural_z_threshold)

    if sort_by not in SORT_KEYS:
        raise ValueError(f"unknown sort_by {sort_by!r}; expected one of {sorted(SORT_KEYS)}")

    def _top(df: pd.DataFrame, modality: str) -> pd.DataFrame:
        """Top-N of one modality's own table, ordered per `sort_by`.

        The key is chosen ONCE for the whole frame, not per row: the candidates
        are on different scales entirely (z runs to hundreds, a percentile is
        bounded by 1), so a per-row fallback would sort every row lacking the new
        columns straight to the top. A modality whose source CSVs carry no raw
        statistic has an all-NaN effect column, which is not a usable key — fall
        back to its z rather than returning an arbitrary order.
        """
        if df.empty:
            return df
        wanted = {
            "z": [f"{modality}_z"],
            "z_rescaled": [f"{modality}_z_rescaled"],
            "effect": [f"{modality}_effect_pct"],
        }[sort_by]
        keys = [c for c in wanted if c in df.columns and df[c].notna().any()]
        if not keys:
            keys = [f"{modality}_z"]
        return (
            df.sort_values(keys, ascending=[False] * len(keys), na_position="last")
            .head(n_top)
            .reset_index(drop=True)
        )

    physchem = _top(physchem_full, "physchem")
    patristic = _top(patristic_full, "patristic")
    structural = _top(structural_full, "structural")

    # RF stays as a per-(OG, domain) informational side table — NOT joined
    # into cross_modality (patristic peripherality is the per-protein
    # tree-side signal now).
    rf_full = gathered.rf
    if rf_full.empty:
        rf = pd.DataFrame()
    else:
        rf = rf_full.copy()
        rf["is_rf_outlier"] = rf["norm_rf"].fillna(0) >= rf_threshold
        rf = (
            rf.sort_values("norm_rf", ascending=False, na_position="last")
            .head(n_top)
            .reset_index(drop=True)
        )

    # Three-way per-(OG, accession, domain) join. Use the FULL frames so
    # candidates outside any single modality's top-N cutoff are still joined
    # (a protein could rank #201 in physchem but #1 in patristic).
    cross = cross_modality(
        physchem=physchem_full,
        patristic=patristic_full,
        structural=structural_full,
        sort_by=sort_by,
    )

    # Per-protein AlphaFold availability, so a NaN `structural_z` can be read
    # correctly. `has_structure == False` means no AlphaFold model exists for
    # this accession (the NaN is the expected gap). `has_structure == True`
    # with a NaN `structural_z` means a model DOES exist but the domain was too
    # sparse to score (structural_peripherality MIN_MEMBERS) or the slice
    # failed — a more interesting "could-have-signal" gap worth triaging.
    # Same definition as the domain manifest's column: `pdb_s3_key` is a cached
    # UPID dict lookup, so this is one in-memory lookup per unique accession.
    if not cross.empty and "accession" in cross.columns:
        _struct_avail = {
            acc: pdb_s3_key(acc, cfg=cfg) is not None
            for acc in cross["accession"].astype(str).unique()
        }
        cross["has_structure"] = cross["accession"].astype(str).map(_struct_avail)

    # MSA-difficulty covariate (per-OG): contextualises calls that sit in
    # hypervariable/gappy alignments. NOT a modality — see _annotate_msa_difficulty.
    cross = _annotate_msa_difficulty(cross, cfg=cfg, driver_source=driver_source)

    # Cross-domain context (per-protein): does this domain sit in a protein whose
    # OTHER domains are also flagged, and for the same or different modalities?
    # Codified here so the brief / MCP / gallery read it rather than recompute it.
    # The domain-presence inventory lets a domain the protein HAS but that no
    # modality scored still appear (as all-`·`) instead of vanishing.
    _inventory = (
        _load_domain_presence_inventory(cfg, cross["orthogroup"].astype(str).unique())
        if not cross.empty and "orthogroup" in cross.columns
        else {}
    )
    cross = annotate_sibling_domains(cross, inventory=_inventory)

    # Annotate. Species comes from MSA headers; gene names from UniProt
    # (best-effort). `accession` is the join column for all four tables.
    if not skip_gene_lookup:
        physchem = annotate_with_gene_names(
            physchem,
            cfg=cfg,
            accession_col="accession",
            refresh=refresh_genes,
            skip_uniprot=skip_uniprot,
        )
        patristic = annotate_with_gene_names(
            patristic,
            cfg=cfg,
            accession_col="accession",
            refresh=refresh_genes,
            skip_uniprot=skip_uniprot,
        )
        structural = annotate_with_gene_names(
            structural,
            cfg=cfg,
            accession_col="accession",
            refresh=refresh_genes,
            skip_uniprot=skip_uniprot,
        )
        cross = annotate_with_gene_names(
            cross,
            cfg=cfg,
            accession_col="accession",
            refresh=refresh_genes,
            skip_uniprot=skip_uniprot,
        )

    # Write outputs
    out_paths = {
        "physchem_top": paths.triage_physchem_top_local(cfg=cfg),
        "patristic_top": paths.triage_patristic_top_local(cfg=cfg),
        "structural_top": paths.triage_structural_top_local(cfg=cfg),
        "rf_top": paths.triage_rf_top_local(cfg=cfg),
        "cross_modality": paths.triage_cross_modality_local(cfg=cfg),
        "summary": paths.triage_summary_local(cfg=cfg),
    }
    bio_io.atomic_write_dataframe(physchem, out_paths["physchem_top"], index=False)
    bio_io.atomic_write_dataframe(patristic, out_paths["patristic_top"], index=False)
    bio_io.atomic_write_dataframe(structural, out_paths["structural_top"], index=False)
    bio_io.atomic_write_dataframe(rf, out_paths["rf_top"], index=False)
    bio_io.atomic_write_dataframe(cross, out_paths["cross_modality"], index=False)

    def _count(df, col):
        return int(df.get(col, pd.Series(dtype=bool)).sum()) if not df.empty else 0

    # Count over the *_full frames (every (OG, domain, accession) row, before
    # top-N truncation) so the z-threshold and FDR counts share the same
    # denominator. Counting z-outliers in the truncated `physchem` / `patristic`
    # / `structural` top tables would undercount any row ranked below the cutoff,
    # making the two numbers in the summary refer to different row sets.
    n_phys = _count(physchem_full, "is_physchem_outlier")
    n_pat = _count(patristic_full, "is_patristic_outlier")
    n_str = _count(structural_full, "is_structural_outlier")
    n_rf = _count(rf, "is_rf_outlier")
    n_phys_fdr = _count(physchem_full, "is_physchem_outlier_fdr")
    n_pat_fdr = _count(patristic_full, "is_patristic_outlier_fdr")
    n_str_fdr = _count(structural_full, "is_structural_outlier_fdr")
    n_cross = (
        int((cross.get("n_modalities_flagging", pd.Series(dtype=int)) >= 2).sum())
        if not cross.empty
        else 0
    )
    n_three = (
        int((cross.get("n_modalities_flagging", pd.Series(dtype=int)) >= 3).sum())
        if not cross.empty
        else 0
    )
    n_cross_fdr = (
        int((cross.get("n_modalities_flagging_fdr", pd.Series(dtype=int)) >= 2).sum())
        if not cross.empty
        else 0
    )
    n_three_fdr = (
        int((cross.get("n_modalities_flagging_fdr", pd.Series(dtype=int)) >= 3).sum())
        if not cross.empty
        else 0
    )
    n_gold = (
        int(
            (
                (cross.get("n_modalities_flagging", pd.Series(dtype=int)) >= 2)
                & (cross.get("n_modalities_flagging_fdr", pd.Series(dtype=int)) >= 2)
            ).sum()
        )
        if not cross.empty
        else 0
    )
    n_high_diff = (
        int(cross.get("in_high_difficulty_alignment", pd.Series(dtype=bool)).sum())
        if not cross.empty
        else 0
    )
    lines = [
        f"Triage run summary  ({pd.Timestamp.now(tz='UTC'):%Y-%m-%d %H:%M:%S UTC})",
        "",
        "Z-threshold flagging (one-sided z ≥ T):",
        f"  physchem   outliers (z >= {physchem_z_threshold}):   {n_phys}",
        f"  patristic  outliers (z >= {patristic_z_threshold}):  {n_pat}",
        f"  structural outliers (z >= {structural_z_threshold}): {n_str}",
        f"  RF discordant domains (norm_rf >= {rf_threshold}):  {n_rf}",
        "",
        f"Heuristic BH flagging (Benjamini-Hochberg, q ≤ {fdr_alpha:.3g}):",
        f"  physchem   outliers (q ≤ {fdr_alpha:.3g}):   {n_phys_fdr}",
        f"  patristic  outliers (q ≤ {fdr_alpha:.3g}):  {n_pat_fdr}",
        f"  structural outliers (q ≤ {fdr_alpha:.3g}): {n_str_fdr}",
        "",
        "These scores are uncalibrated; q ≤ 0.05 does not establish 5% FDR.",
        "Cross-modality counts (descriptive agreement):",
        f"  CROSS-MODALITY z-only       (n_modalities_flagging     >=2):  {n_cross}",
        f"  TRIPLE-FLAG    z-only       (n_modalities_flagging     >=3):  {n_three}",
        f"  CROSS-MODALITY heuristic BH (n_modalities_flagging_fdr >=2): {n_cross_fdr}",
        f"  TRIPLE-FLAG    heuristic BH (n_modalities_flagging_fdr >=3): {n_three_fdr}",
        f"  GOLD TIER (≥2 z-flagged modalities AND ≥2 FDR-flagged modalities): {n_gold}",
        "",
        "MSA-difficulty covariate (contextual, NOT counted as a modality):",
        f"  cross-modality rows in high-difficulty alignments (composite z >= "
        f"{DEFAULT_HIGH_DIFFICULTY_ZSCORE:g}): {n_high_diff}",
        "",
        f"  per-modality top-N kept:                            {n_top}",
        "",
        f"Outputs at {out_dir}:",
        *(f"  - {p.name}" for p in out_paths.values() if p.name != "summary.txt"),
    ]
    bio_io.atomic_write_text(out_paths["summary"], "\n".join(lines) + "\n")
    logger.info("Triage complete. %s", out_paths["summary"])
    return out_paths
