"""Per-orthogroup physicochemical analysis of domain sequences.

Ported from `notebooks/domain/domain_properties.ipynb`. The notebook-level
`run_orthogroup()` driver becomes `process_orthogroup()` here. Plotting and
Jupyter `display()` calls are removed; everything else is preserved.

For each OG:

1. Discover its domain FASTAs (one per domain).
2. Clean sequences, compute per-domain length-filter bounds (mean ± N_SD·SD + PAD).
3. Compute 12 physicochemical properties per filtered sequence (all persisted to
   the per-domain property TSV — see `CORE_PROPERTIES`).
4. Tag parent proteins missing ≥ FEW_DOMAIN_MIN_MISSING domains as "domain-poor".
5. Run PCA + Isolation-Forest+MAD outlier detection per domain on a subset of
   those properties (see `OUTLIER_FEATURE_EXCLUDE`).
6. Roll up per-domain iForest scores into a per-protein "physchem peripherality" z.
7. Write per-domain property/outlier TSVs and per-OG consensus + peripherality CSVs.
"""

from __future__ import annotations
import io as _stdlib_io
import logging
import re
import tempfile
from collections import defaultdict
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from scipy.stats import chi2
from sklearn.decomposition import PCA
from sklearn.ensemble import IsolationForest
from sklearn.preprocessing import StandardScaler

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib.peripherality_common import _mad_z

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Constants (mirror the notebook defaults)
# ---------------------------------------------------------------------------

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")
MIN_LENGTH = 10  # ProtParam unreliable below this
LENGTH_FILTER_N_SD = 2.0
LENGTH_FILTER_PAD_AA = 5
FEW_DOMAIN_MIN_MISSING = 2

CORE_PROPERTIES = [
    "molecular_weight",
    "aromaticity",
    "instability_index",
    "flexibility_mean",
    "gravy_kyte_doolittle",
    "isoelectric_point",
    "charge_at_pH_7",
    # --- added sequence-derived features (2026): decorrelated from the above ---
    # `acid_charge_shift` captures pH-dependence (His/terminus protonation in the
    # acid range) distinct from net charge; `cys_fraction` is a disulfide proxy;
    # `glyc_sequon_density` is an N-glycosylation-site proxy. All cheap, all
    # sequence-only, all carrying signal the original 7 averages miss.
    "acid_charge_shift",
    "cys_fraction",
    "glyc_sequon_density",
    "helix_fraction",
    "sheet_fraction",
    "molar_ext_coeff_reduced",
]

#: Structure-aware features computed from the sliced domain PDB (see
#: `lib.structure_properties`). NOT computable from sequence, so they are NOT in
#: CORE_PROPERTIES (which `compute_properties` must fully populate); they are
#: merged into the per-domain table in `process_orthogroup` when a PDB is
#: available, and are NaN otherwise. `run_outlier_analysis` drops all-NaN columns
#: and median-imputes partial NaNs, so an offline run with no structures simply
#: falls back to the sequence features.
STRUCTURE_PROPERTIES = [
    "surface_charge_at_pH7",
    "surface_gravy",
    "frac_charged_surface",
    "n_salt_bridges_per100",
]

# Properties that are computed and persisted to the per-domain property TSV
# (CORE_PROPERTIES above) but excluded from outlier detection. They stay in
# the raw output for downstream / future analyses; the PCA + iForest +
# Mahalanobis just ignore them when `feature_cols` isn't given explicitly.
OUTLIER_FEATURE_EXCLUDE = frozenset(
    {
        "molecular_weight",  # dominated by length; adds little independent signal
        "helix_fraction",  # secondary-structure fractions are sequence-derived
        "sheet_fraction",  #   predictions, not measurements — noisy on short seqs
    }
)

MAHA_ALPHA = 0.01  # Mahalanobis chi^2 quantile (informational)
MAD_K = 3.5  # iForest+MAD threshold multiplier
ISO_TREES = 200
# Statistical floor for PCA + IsolationForest + Mahalanobis to produce
# meaningful scores. N=4 (the legacy notebook's value) leaves PCA with ~2 PCs
# and IsolationForest with tree depth ≤2 → scores are noise. N=10 is the
# practical minimum where the methods start to discriminate reliably; OGs with
# fewer members get a None back from `run_outlier_analysis` and are skipped
# downstream (logged at INFO).
MIN_N_FOR_OUTLIER = 10
DRIVER_TOP_N = 3

#: Per-FEATURE z-score cutoff used to pick which physchem properties to call
#: out as "drivers" of an outlier. Deliberately TWO-SIDED (`abs(z) >= T`) and
#: kept at 2.0 — this is a different concept from the per-PROTEIN outlier
#: threshold (one-sided, 3.5, in lib/peripherality_common.py). A protein
#: flagged at composite z=4 might have several individual features at z=2,
#: each contributing to the overall signal in either direction; 3.5 here
#: would empty the drivers list for most outliers. Do not unify with the
#: peripherality threshold.
DRIVER_Z_THRESHOLD = 2.0
PERIPHERALITY_AGG = "max"

#: Minimum SHARE (fraction of a member's positive IsolationForest attribution
#: mass) for a feature to be called an iForest "driver". Unlike the univariate
#: z (a marginal deviation), the iForest attribution answers "which features did
#: the fitted forest actually use to isolate THIS member" — so a feature can be a
#: strong z driver yet a weak iForest driver (marginally extreme but not what the
#: multivariate model keyed on) and vice-versa (isolated on a feature COMBINATION
#: where no single feature is marginally extreme). 0.15 ≈ "carries at least ~1/7
#: of the signal" for the 7-plot default feature panel.
DRIVER_ATTR_SHARE_THRESHOLD = 0.15

#: Per-feature weights applied (as sqrt, on the standardized matrix) to the
#: PCA + IsolationForest detection ONLY — the reported per-feature z drivers stay
#: unweighted. Rationale (see the feature-set review): the original 7 features
#: collapse to ~3-4 independent axes. `isoelectric_point` is near-collinear with
#: `charge_at_pH_7`, and `molar_ext_coeff_reduced` tracks `aromaticity`, so each
#: pair was effectively double-counting one axis; `instability_index` and
#: `flexibility_mean` are weak sequence heuristics. Down-weighting de-biases the
#: composite toward independent signal. Anything not listed gets weight 1.0.
FEATURE_WEIGHTS = {
    "isoelectric_point": 0.5,  # collinear with charge_at_pH_7
    "molar_ext_coeff_reduced": 0.5,  # collinear with aromaticity
    "instability_index": 0.5,  # weak (Guruprasad) heuristic
    "flexibility_mean": 0.5,  # weak (Vihinen) heuristic
}


def _n_glyc_sequons(seq: str) -> int:
    """Count N-glycosylation sequons N-X-[S/T], X != P, allowing overlaps."""
    n = 0
    for i in range(len(seq) - 2):
        if seq[i] == "N" and seq[i + 1] != "P" and seq[i + 2] in ("S", "T"):
            n += 1
    return n


#: The 2026 sequence-derived additions, as a named group, so the whole-protein
#: modality (`lib.properties_outliers`) can compute the SAME features over full
#: proteins and stay in parity with this domain stage.
SEQUENCE_EXTRA_PROPERTIES = ["acid_charge_shift", "cys_fraction", "glyc_sequon_density"]


def extra_sequence_features(clean_seq: str) -> dict:
    """The added sequence-derived features for one already-cleaned sequence
    (`SEQUENCE_EXTRA_PROPERTIES`). Shared by `compute_properties` (per domain)
    and `properties_outliers` (per whole protein). Assumes len >= 1."""
    pa = ProteinAnalysis(clean_seq)
    return {
        "acid_charge_shift": pa.charge_at_pH(3.0) - pa.charge_at_pH(7.0),
        "cys_fraction": clean_seq.count("C") / len(clean_seq),
        "glyc_sequon_density": _n_glyc_sequons(clean_seq) / len(clean_seq) * 100.0,
    }


_DOMAIN_FASTA_RE = re.compile(r"^(OG\d{7})_domain(\d+)\.(fasta|fa|faa)$")
# The `^`/`$` anchors must wrap BOTH alternatives, otherwise `re.compile`
# parses them as `(^A)|(B$)` and the prefix branch matches anywhere in the
# string (no end anchor) while the suffix branch matches anywhere it ends.
_UNIPROT_RE = re.compile(
    r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|" r"[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$"
)


# ---------------------------------------------------------------------------
# Tiny pure helpers (unit-testable in isolation)
# ---------------------------------------------------------------------------


def clean_sequence(seq: str) -> str:
    """Uppercase, strip gaps/stops, drop non-standard residues (X, B, Z, U, O, J)."""
    seq = seq.upper().replace("-", "").replace(".", "").replace("*", "")
    return "".join(aa for aa in seq if aa in STANDARD_AA)


def parse_parent_protein_id(protein_id: str) -> str:
    """Map a per-domain protein_id back to its parent protein ID.

    Robust to mixed header styles. Strategies tried in order:
      1. pipe-delimited → first UniProt-like field, else first field
      2. trailing `_domainN` / `.domainN` / `__d4` suffix → strip
      3. trailing `_45-180` coordinate range → strip
    """
    pid = protein_id.strip()
    if "|" in pid:
        parts = [p for p in pid.split("|") if p]
        for p in parts:
            if _UNIPROT_RE.match(p):
                return p
        return parts[0]
    pid2 = re.sub(r"(__|_|/|\.)d(omain)?\d+$", "", pid, flags=re.IGNORECASE)
    if pid2 != pid:
        return pid2
    pid3 = re.sub(r"_\d+-\d+$", "", pid)
    if pid3 != pid:
        return pid3
    return pid


def _format_drivers(z_row: pd.Series, top_n: int, z_threshold: float) -> str:
    """Top-N property names with `↑`/`↓` and z-value, where |z| ≥ threshold."""
    above = z_row[z_row.abs() >= z_threshold]
    if above.empty:
        return ""
    above_sorted = above.reindex(above.abs().sort_values(ascending=False).index).head(top_n)
    parts = []
    for prop, z in above_sorted.items():
        arrow = "↑" if z > 0 else "↓"
        parts.append(f"{prop}{arrow}({z:+.1f})")
    return ", ".join(parts)


def iforest_attributions(iso, X: np.ndarray, feature_cols: list[str]) -> pd.DataFrame | None:
    """Per-feature SHAP attribution of each member's IsolationForest anomaly score.

    Returns a DataFrame (one row per member, columns = ``feature_cols``) where a
    POSITIVE value means "this feature's value pushed this member TOWARD being an
    outlier"; negative means it pulled toward the bulk. Units are the forest's raw
    isolation-score units; SHAP is additive so a member's values sum to
    (its anomaly score − the baseline).

    Computed on the SAME weighted matrix ``X`` the forest was fit on, so the
    per-feature FEATURE_WEIGHTS down-weighting is already baked in (unlike the
    unweighted univariate z drivers, deliberately — see the module docstring on
    the two-signal design).

    Sign is oriented EMPIRICALLY (correlate the SHAP reconstruction with the
    anomaly score and flip if needed) so it stays correct across shap versions,
    which disagree on whether TreeExplainer explains the normal or anomaly score.

    Returns None (callers fall back to absent ``*_attr`` columns) if shap is
    unavailable or errors — attribution is explanatory, never gating.
    """
    # SHAP TreeExplainer needs >= 2 features (a single-column matrix has no
    # split-credit to distribute and raises inside shap). Skip quietly rather
    # than tripping the broad except below with a noisy WARNING — the caller
    # falls back to NaN attribution, exactly as for any other skip.
    if X.ndim != 2 or X.shape[1] < 2:
        return None
    try:
        import shap  # lazy: explanatory-only, keep module import cheap + robust
    except ImportError:
        logger.warning("shap not installed; skipping iForest driver attribution")
        return None
    try:
        explainer = shap.TreeExplainer(iso)
        sv = np.asarray(explainer.shap_values(X), dtype=float)  # (N, P)
        base = float(np.ravel(explainer.expected_value)[0])
        anomaly = -iso.score_samples(X)  # pipeline convention: higher = more anomalous
        recon = base + sv.sum(axis=1)
        # Orient so positive attribution == "toward anomalous", robust to the
        # shap-version sign convention. Guard the degenerate zero-variance case.
        if np.std(recon) > 1e-12 and np.std(anomaly) > 1e-12:
            if np.corrcoef(recon, anomaly)[0, 1] < 0:
                sv = -sv
    except Exception as exc:  # noqa: BLE001 — never let attribution break the DAG
        logger.warning("iForest attribution failed (%s); continuing without it", exc)
        return None
    return pd.DataFrame(sv, columns=feature_cols)


def _format_drivers_iforest(attr_row: pd.Series, top_n: int, share_threshold: float) -> str:
    """Top-N features by their SHARE of the member's positive iForest attribution.

    Only positive attributions (features that pushed TOWARD outlier) count, and a
    feature must carry ``>= share_threshold`` of that positive mass to be listed.
    Reports the share as a percent so it reads as "this feature accounts for X%
    of why the forest flagged this domain". Empty string if nothing qualifies.
    """
    pos = attr_row[attr_row > 0]
    total = float(pos.sum())
    if total <= 0:
        return ""
    share = (pos / total).sort_values(ascending=False)
    share = share[share >= share_threshold].head(top_n)
    if share.empty:
        return ""
    return ", ".join(f"{prop}({s * 100:.0f}%)" for prop, s in share.items())


# ---------------------------------------------------------------------------
# Physchem property computation
# ---------------------------------------------------------------------------


def compute_properties(seq_id: str, clean_seq: str, *, include_extras: bool = False) -> dict | None:
    """Compute physchem properties for ONE already-cleaned sequence.

    Returns None for sequences shorter than `MIN_LENGTH`.
    """
    if len(clean_seq) < MIN_LENGTH:
        return None
    pa = ProteinAnalysis(clean_seq)
    helix_frac, turn_frac, sheet_frac = pa.secondary_structure_fraction()
    eps_reduced, eps_cystines = pa.molar_extinction_coefficient()
    row = {
        "protein_id": seq_id,
        "length": len(clean_seq),
        "molecular_weight": pa.molecular_weight(),
        "aromaticity": pa.aromaticity(),
        "instability_index": pa.instability_index(),
        "flexibility_mean": sum(pa.flexibility()) / len(pa.flexibility()),
        "gravy_kyte_doolittle": pa.gravy(),
        "isoelectric_point": pa.isoelectric_point(),
        "charge_at_pH_7": pa.charge_at_pH(7.0),
        # acid_charge_shift (acid-range titration), cys_fraction (disulfide
        # proxy), glyc_sequon_density (N-glycosylation proxy) — see
        # extra_sequence_features; shared with the whole-protein modality.
        **extra_sequence_features(clean_seq),
        "helix_fraction": helix_frac,
        "sheet_fraction": sheet_frac,
        "molar_ext_coeff_reduced": eps_reduced,
    }
    if include_extras:
        row["turn_fraction"] = turn_frac
        row["molar_ext_coeff_cystines"] = eps_cystines
        for pH in (3.0, 5.0, 9.0, 11.0):
            row[f"charge_at_pH_{int(pH)}"] = pa.charge_at_pH(pH)
        aa_pct = (
            pa.amino_acids_percent
            if hasattr(pa, "amino_acids_percent")
            else pa.get_amino_acids_percent()
        )
        for aa, frac in aa_pct.items():
            row[f"aa_pct_{aa}"] = frac
    return row


def collect_lengths(records: Iterable[SeqIO.SeqRecord]) -> list[tuple[str, str, int]]:
    """Return [(protein_id, cleaned_sequence, length), ...] for a stream of SeqRecords."""
    out = []
    for record in records:
        clean = clean_sequence(str(record.seq))
        out.append((record.id, clean, len(clean)))
    return out


# ---------------------------------------------------------------------------
# Outlier detection (PCA + IsolationForest + MAD + Mahalanobis-ref + drivers)
# ---------------------------------------------------------------------------


def run_outlier_analysis(
    df: pd.DataFrame,
    *,
    label: str = "",
    feature_cols: list[str] | None = None,
) -> dict | None:
    """PCA + iForest+MAD outlier detection on one property table.

    `flagged` is from iForest+MAD (primary). Mahalanobis is computed and
    reported alongside but is NOT used to flag. Returns None if N < MIN_N_FOR_OUTLIER.
    """
    if feature_cols is None:
        feature_cols = [
            c
            for c in df.columns
            if c not in ("protein_id", "length")
            and c not in OUTLIER_FEATURE_EXCLUDE
            and pd.api.types.is_numeric_dtype(df[c])
        ]
    N = len(df)
    P = len(feature_cols)
    ids = df["protein_id"].tolist()
    if N < MIN_N_FOR_OUTLIER:
        logger.info("%s: N=%d < %d, skipping outlier analysis", label, N, MIN_N_FOR_OUTLIER)
        return None

    X_raw = df[feature_cols].values.astype(float)

    # Structure-aware features (lib.structure_properties) are NaN for members
    # whose sliced PDB was unavailable. Drop columns that are ENTIRELY NaN (e.g.
    # an offline run with no structures → fall back to sequence features), then
    # median-impute any remaining partial NaNs so a member missing one feature is
    # still scored on the rest.
    not_all_nan = ~np.isnan(X_raw).all(axis=0)
    if not not_all_nan.all():
        feature_cols = [c for c, k in zip(feature_cols, not_all_nan, strict=False) if k]
        X_raw = X_raw[:, not_all_nan]
        P = len(feature_cols)
    if X_raw.size and np.isnan(X_raw).any():
        col_median = np.nanmedian(X_raw, axis=0)
        nan_idx = np.where(np.isnan(X_raw))
        X_raw[nan_idx] = np.take(col_median, nan_idx[1])

    col_std = X_raw.std(axis=0)
    keep = col_std > 1e-12
    if not keep.all():
        feature_cols = [c for c, k in zip(feature_cols, keep, strict=False) if k]
        X_raw = X_raw[:, keep]
        P = len(feature_cols)

    scaler = StandardScaler()
    X_scaled = scaler.fit_transform(X_raw)  # the per-property z-matrix (UNWEIGHTED)

    # Decorrelation / down-weighting (FEATURE_WEIGHTS): scale each column's
    # variance by its weight for the PCA + iForest detection ONLY. sqrt on the
    # std-scaled matrix makes the variance contribution linear in the weight.
    # The reported per-feature z drivers (z_df below) stay UNWEIGHTED so they
    # still describe the true standardized shift.
    w = np.array([FEATURE_WEIGHTS.get(c, 1.0) for c in feature_cols])
    X = X_scaled * np.sqrt(w)

    n_pca = min(10, N - 1, P)
    pca = PCA(n_components=n_pca)
    pcs = pca.fit_transform(X)
    var_ratio = pca.explained_variance_ratio_
    cum_var = np.cumsum(var_ratio)
    K_PCS = int(np.searchsorted(cum_var, 0.90) + 1)
    # K_PCS must equal the actual number of PCs used in the Mahalanobis sum
    # below; previously this clamped to a floor of 2, but in the low-P
    # degenerate case `n_pca` can be 1, giving a chi² threshold with df=2
    # against a sum built from only one PC.
    K_PCS = max(1, min(K_PCS, n_pca))

    pcs_k = pcs[:, :K_PCS]
    pc_var = pca.explained_variance_[:K_PCS]
    maha_sq = ((pcs_k**2) / pc_var).sum(axis=1)
    maha = np.sqrt(maha_sq)
    maha_threshold = chi2.ppf(1 - MAHA_ALPHA, df=K_PCS)
    maha_flag = maha_sq > maha_threshold

    iso = IsolationForest(contamination="auto", n_estimators=ISO_TREES, random_state=0).fit(X)
    iso_score = -iso.score_samples(X)
    med = np.median(iso_score)
    mad = np.median(np.abs(iso_score - med))
    iso_threshold = med + MAD_K * 1.4826 * mad
    iso_flag = iso_score > iso_threshold

    z_df = pd.DataFrame(X_scaled, columns=feature_cols).add_suffix("_z")
    drivers = [_format_drivers(z_df.iloc[i], DRIVER_TOP_N, DRIVER_Z_THRESHOLD) for i in range(N)]

    # "True" per-feature attribution of the iForest decision (see the two-signal
    # design note on DRIVER_Z_THRESHOLD): computed on the SAME weighted matrix X
    # the forest was fit on. Explanatory-only — a None fallback (shap missing /
    # error) leaves the *_attr columns absent and the drivers_iforest blank; the
    # z drivers and the flag are unaffected.
    attr_raw = iforest_attributions(iso, X, feature_cols)
    if attr_raw is not None:
        attr_df = attr_raw.add_suffix("_attr")
        drivers_iforest = [
            _format_drivers_iforest(attr_raw.iloc[i], DRIVER_TOP_N, DRIVER_ATTR_SHARE_THRESHOLD)
            for i in range(N)
        ]
    else:
        attr_df = pd.DataFrame(np.nan, index=range(N), columns=[f"{c}_attr" for c in feature_cols])
        drivers_iforest = [""] * N

    table = pd.DataFrame(
        {
            "protein_id": ids,
            "pc1": pcs[:, 0],
            # NaN, not 0.0, in the degenerate 1-PC case so the absent axis
            # doesn't masquerade as a real coordinate in downstream scatter
            # plots / QC. (Broadcasting a scalar 0.0 looks legit but is a
            # silent constant column.)
            "pc2": pcs[:, 1] if pcs.shape[1] >= 2 else np.nan,
            "iso_score": iso_score,
            "flagged": iso_flag,
            "top_drivers": drivers,
            "top_drivers_iforest": drivers_iforest,
            "mahalanobis": maha,
            "maha_outlier_ref": maha_flag,
        }
    )
    table = pd.concat([table, z_df, attr_df], axis=1)
    table = table.sort_values(["flagged", "iso_score"], ascending=False).reset_index(drop=True)
    return {"label": label, "table": table, "K_PCS": K_PCS, "feature_cols": feature_cols}


# ---------------------------------------------------------------------------
# Per-OG peripherality rollup
# ---------------------------------------------------------------------------


def compute_physchem_peripherality(
    outlier_results: dict,
    og: str,
    *,
    agg: str = PERIPHERALITY_AGG,
    domain_poor: set[str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """MAD-z of per-domain iForest scores, rolled up to the parent protein.

    Returns (per_member_df, per_parent_df). The per-parent table is the
    cross-scale fusion artifact for the structural / phylogenetic layers.
    """
    dp = set(domain_poor) if domain_poor else set()
    rows = []
    for domain_num, result in sorted(outlier_results.items()):
        t = result["table"]
        ids = t["protein_id"].tolist()
        iso_z = _mad_z(t["iso_score"].values)
        # strict=True catches any future divergence between `ids` and `iso_z`;
        # they're built from the same row set today but the safety is free.
        for pid, pz in zip(ids, iso_z, strict=True):
            parent = parse_parent_protein_id(pid)
            rows.append(
                {
                    "orthogroup": og,
                    "domain": f"domain{domain_num}",
                    "protein_id": pid,
                    "parent_protein": parent,
                    "physchem_peripherality_z": float(pz),
                    "is_domain_poor": parent in dp,
                }
            )
    per_member = pd.DataFrame(rows)
    parent_cols = [
        "orthogroup",
        "parent_protein",
        "physchem_peripherality_z",
        "n_domains_scored",
        "is_domain_poor",
    ]
    if per_member.empty:
        return per_member, pd.DataFrame(columns=parent_cols)
    aggfun = "max" if agg == "max" else "mean"
    per_parent = (
        per_member.groupby(["orthogroup", "parent_protein"])
        .agg(
            physchem_peripherality_z=("physchem_peripherality_z", aggfun),
            n_domains_scored=("domain", "nunique"),
            # `groupby(...).agg(("is_domain_poor", "any"))` preserves the bool
            # dtype; `"max"` here would coerce to int because the bool column's
            # max is computed numerically. Downstream code (gallery, triage)
            # expects an actual bool.
            is_domain_poor=("is_domain_poor", "any"),
        )
        .reset_index()
        .sort_values("physchem_peripherality_z", ascending=False)
        .reset_index(drop=True)
    )
    return per_member, per_parent


# ---------------------------------------------------------------------------
# Domain-FASTA discovery (works for both local dirs and S3 prefixes)
# ---------------------------------------------------------------------------


def find_domain_fastas(
    og: str, *, cfg: Config | None = None, fasta_dir: str | Path | None = None
) -> list[tuple[int, str]]:
    """Return [(domain_number, fasta_uri), ...] sorted by domain number.

    `fasta_dir` overrides the default S3 lookup — pass a local Path during
    development to read legacy `data/domain_splitting/domain_fastas/` directly.
    """
    if fasta_dir is None:
        cfg = cfg if cfg is not None else load_config()
        prefix = paths.domain_fasta_dir(cfg=cfg)
    else:
        prefix = str(fasta_dir)

    matches: list[tuple[int, str]] = []
    # NOTE: uncached on purpose — this prefix is `domain_splitting`'s OUTPUT
    # directory, which is actively being written to during a pipeline run.
    # The process-global `lru_cache` would otherwise hand back a stale
    # snapshot and we'd miss FASTAs written by parallel splitting jobs.
    for name in bio_io.listdir(prefix):
        m = _DOMAIN_FASTA_RE.match(name)
        if m and m.group(1) == og:
            uri = prefix.rstrip("/") + "/" + name
            matches.append((int(m.group(2)), uri))
    matches.sort(key=lambda t: t[0])
    return matches


def _read_fasta_records(uri: str) -> list[SeqIO.SeqRecord]:
    with bio_io.open_for_read(uri, mode="r") as fh:
        text = fh.read()
        if isinstance(text, bytes):
            text = text.decode("utf-8")
    return list(SeqIO.parse(_stdlib_io.StringIO(text), "fasta"))


def _domain_ranges_from_manifest(og: str, *, cfg: Config) -> dict[tuple[str, str], tuple[int, int]]:
    """`{(accession, domain_label): (start, end)}` chain-residue ranges from the
    per-OG manifest (full-chain numbering, matching the AlphaFold model). Empty
    dict if the manifest is missing/unreadable."""
    try:
        uri = paths.domain_manifest(og, cfg=cfg)
        with bio_io.open_for_read(uri, mode="r") as fh:
            man = pd.read_csv(fh, sep="\t", comment="#")
    except Exception:  # noqa: BLE001
        return {}
    needed = {"accession", "domain_label", "start", "end"}
    if man.empty or not needed <= set(man.columns):
        return {}
    return {
        (str(r["accession"]), str(r["domain_label"])): (int(r["start"]), int(r["end"]))
        for _, r in man.iterrows()
    }


def _structure_features_for_domain(
    og: str,
    domain_num: int,
    protein_ids: list[str],
    *,
    cfg: Config,
    workdir: Path,
) -> dict[str, dict]:
    """Return ``{protein_id: structure_props}`` computed in **full-protein
    context**: each member's whole-protein AlphaFold model is fetched
    (``domain_splitting.download_pdb``), SASA is computed over the whole model,
    and the surface features are restricted to this domain's residue range (from
    the manifest). This avoids the interface-burial artifact of running SASA on a
    domain sliced out in isolation. Members whose model or range is unavailable
    are simply absent — the caller fills NaN. Best-effort: any import / S3 / parse
    failure degrades to fewer entries (or an empty dict), never an exception.
    """
    try:
        from aspergillus_bioutility.lib import domain_common as ds
        from aspergillus_bioutility.lib import structure_properties as sp
    except ImportError:  # pragma: no cover
        return {}
    ranges = _domain_ranges_from_manifest(og, cfg=cfg)
    if not ranges:
        return {}
    domain_label = f"domain{domain_num}"
    out: dict[str, dict] = {}
    for pid in protein_ids:
        acc = parse_parent_protein_id(pid)
        rng = ranges.get((acc, domain_label))
        if rng is None:
            continue  # no range for this (member, domain) — can't restrict
        dest = workdir / f"{acc}.full.pdb"  # whole-protein model, reused across domains
        try:
            pdb = ds.download_pdb(acc, dest, cfg=cfg)
        except Exception:  # noqa: BLE001 - model absent / no creds
            pdb = None
        if pdb is None:
            continue
        props = sp.compute_structure_properties(str(pdb), domain_range=rng)
        if props is not None:
            out[pid] = props
    return out


# ---------------------------------------------------------------------------
# Per-OG orchestration
# ---------------------------------------------------------------------------


@dataclass
class _DomainResult:
    domain: int
    n_total: int
    n_kept: int
    n_dropped: int
    properties_uri: str | None
    outliers_uri: str | None
    outlier_result: dict | None


def _write_tsv(df: pd.DataFrame, uri: str) -> None:
    """Write a TSV (UTF-8) to a local or S3 URI via fsspec."""
    with bio_io.open_for_write(uri, mode="w") as fh:
        df.to_csv(fh, sep="\t", index=False)


def _write_csv(df: pd.DataFrame, uri: str) -> None:
    with bio_io.open_for_write(uri, mode="w") as fh:
        df.to_csv(fh, index=False)


def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    fasta_dir: str | Path | None = None,
    force: bool = False,
    include_extras: bool = False,
    with_structure: bool = True,
) -> dict:
    """Run the per-OG physchem analysis end-to-end.

    Inputs are the per-domain FASTAs (either in S3 under the configured pipeline
    prefix, or in a local directory if `fasta_dir` is supplied). Outputs are
    written to canonical URIs via `paths.*`. Returns a small summary dict.

    If outputs already exist for every domain and `force` is False, no work is
    done and the returned dict has `skipped=True`.
    """
    cfg = cfg if cfg is not None else load_config()
    logger.info("Processing %s", og)
    domain_files = find_domain_fastas(og, cfg=cfg, fasta_dir=fasta_dir)
    if not domain_files:
        # Splitting legitimately produced no FASTAs (no clusters, or
        # `skip(too_few_structures)` → empty paths_written). Skip cleanly
        # instead of raising — the splitting fragment already records why.
        logger.info("%s: no domain FASTAs (splitting found no clusters); skipping", og)
        return {
            "orthogroup": og,
            "n_domains": 0,
            "skipped": True,
            "status": "no_domains_from_splitting",
            "paths_written": [],
        }

    # Skip-if-done: outputs are considered complete when the per-domain property
    # TSV exists for EVERY domain AND the presence CSV exists. Presence is
    # written LAST (see Phase 7 below) so its existence proves the whole pipeline
    # ran end-to-end — a crash between Phase 2 and Phase 6 leaves presence absent
    # and the next run picks up.
    target_uris = [paths.domain_property_table(og, d, cfg=cfg) for d, _ in domain_files]
    presence_uri = paths.domain_presence(og, cfg=cfg)
    if not force and bio_io.exists(presence_uri) and all(bio_io.exists(u) for u in target_uris):
        logger.info(
            "%s: outputs already exist for all %d domain(s); skipping", og, len(domain_files)
        )
        return {
            "orthogroup": og,
            "n_domains": len(domain_files),
            "skipped": True,
            "paths_written": [],
        }

    # ---- Phase 1: load + length filter ----
    domain_records: dict[int, list[tuple[str, str, int]]] = {}
    length_summary_rows = []
    for domain_num, fasta_uri in domain_files:
        records = collect_lengths(_read_fasta_records(fasta_uri))
        domain_records[domain_num] = records
        lengths = pd.Series([r[2] for r in records])
        mean = lengths.mean() if not lengths.empty else 0.0
        sd = lengths.std(ddof=1) if len(lengths) > 1 else 0.0
        half_width = LENGTH_FILTER_N_SD * sd + LENGTH_FILTER_PAD_AA
        lower, upper = mean - half_width, mean + half_width
        length_summary_rows.append(
            {
                "domain": f"domain{domain_num}",
                "n_total": len(lengths),
                "mean": round(mean, 1),
                "sd": round(sd, 1),
                "lower_bound": round(lower, 1),
                "upper_bound": round(upper, 1),
            }
        )

    filtered_records: dict[int, list[tuple[str, str, int]]] = {}
    for row in length_summary_rows:
        domain_num = int(row["domain"].removeprefix("domain"))
        lower, upper = row["lower_bound"], row["upper_bound"]
        kept = [
            (pid, seq, length)
            for pid, seq, length in domain_records[domain_num]
            if lower <= length <= upper
        ]
        filtered_records[domain_num] = kept

    # ---- Phase 2: compute physchem props per filtered sequence ----
    # Structure-aware features need the sliced domain PDBs from S3. We only
    # attempt them on real runs (no local `fasta_dir` override) so dev/test runs
    # against local FASTAs stay fully offline; failures degrade to NaN regardless.
    do_structure = with_structure and fasta_dir is None
    struct_tmp = tempfile.TemporaryDirectory(prefix=f"domprop_{og}_") if do_structure else None
    struct_workdir = Path(struct_tmp.name) if struct_tmp else None

    domain_tables: dict[int, pd.DataFrame] = {}
    paths_written: list[str] = []
    try:
        for domain_num, records in sorted(filtered_records.items()):
            rows = []
            for pid, clean_seq, _length in records:
                r = compute_properties(pid, clean_seq, include_extras=include_extras)
                if r is not None:
                    rows.append(r)
            if not rows:
                logger.info(
                    "%s domain%d: no usable sequences after length+MIN_LENGTH filter",
                    og,
                    domain_num,
                )
                continue
            df = pd.DataFrame(rows)
            if do_structure:
                feats = _structure_features_for_domain(
                    og,
                    domain_num,
                    df["protein_id"].tolist(),
                    cfg=cfg,
                    workdir=struct_workdir,
                )
                for col in STRUCTURE_PROPERTIES:
                    df[col] = df["protein_id"].map(
                        lambda p, c=col, f=feats: f.get(p, {}).get(c, np.nan)
                    )
                logger.info(
                    "%s domain%d: structure features for %d/%d members",
                    og,
                    domain_num,
                    len(feats),
                    len(df),
                )
            uri = paths.domain_property_table(og, domain_num, cfg=cfg)
            _write_tsv(df, uri)
            paths_written.append(uri)
            domain_tables[domain_num] = df
    finally:
        if struct_tmp is not None:
            struct_tmp.cleanup()

    # ---- Phase 3: domain presence + domain-poor tagging ----
    all_domain_nums = sorted(d for d, _ in domain_files)
    n_domains_total = len(all_domain_nums)
    parent_domains: dict[str, set[int]] = defaultdict(set)
    for d, recs in domain_records.items():  # use raw (pre-filter) records
        for pid, _seq, _length in recs:
            parent_domains[parse_parent_protein_id(pid)].add(d)

    presence_rows = []
    for parent, doms in parent_domains.items():
        n_present = len(doms)
        n_missing = n_domains_total - n_present
        presence_rows.append(
            {
                "parent_protein": parent,
                "n_domains_present": n_present,
                "domains_present": ",".join(f"domain{d}" for d in sorted(doms)),
                "domains_missing": ",".join(f"domain{d}" for d in all_domain_nums if d not in doms),
                "domain_poor": n_missing >= FEW_DOMAIN_MIN_MISSING,
            }
        )
    presence_df = (
        pd.DataFrame(presence_rows)
        .sort_values(["n_domains_present", "parent_protein"])
        .reset_index(drop=True)
    )
    domain_poor_proteins = set(presence_df.loc[presence_df["domain_poor"], "parent_protein"])
    # presence_uri is written LAST (after all other phases) as an end-of-OG
    # sentinel. See the skip-if-done block above.

    # ---- Phase 4: outlier analysis per domain ----
    outlier_results: dict[int, dict] = {}
    for domain_num, df in sorted(domain_tables.items()):
        result = run_outlier_analysis(df, label=f"{og} domain{domain_num}")
        if result is None:
            continue
        outlier_results[domain_num] = result
        uri = paths.domain_outlier_table(og, domain_num, cfg=cfg)
        _write_tsv(result["table"], uri)
        paths_written.append(uri)

    # ---- Phase 5: cross-domain consensus ----
    cross_rows = []
    flagged_per_parent: dict[str, list[dict]] = defaultdict(list)
    for domain_num, result in outlier_results.items():
        for _, row in result["table"][result["table"]["flagged"]].iterrows():
            parent = parse_parent_protein_id(row["protein_id"])
            flagged_per_parent[parent].append(
                {
                    "domain": f"domain{domain_num}",
                    "iso_score": row["iso_score"],
                    "mahalanobis": row["mahalanobis"],
                    "maha_outlier_ref": bool(row["maha_outlier_ref"]),
                    "top_drivers": row["top_drivers"],
                    "top_drivers_iforest": row["top_drivers_iforest"],
                }
            )
    for parent, hits in flagged_per_parent.items():
        for hit in hits:
            cross_rows.append(
                {
                    "parent_protein": parent,
                    "n_domains_flagging": len(hits),
                    "domains_flagging": ",".join(sorted(h["domain"] for h in hits)),
                    **hit,
                }
            )
    if cross_rows:
        cross_df = (
            pd.DataFrame(cross_rows)
            .sort_values(
                ["n_domains_flagging", "parent_protein", "domain"], ascending=[False, True, True]
            )
            .reset_index(drop=True)
        )
        cross_uri = paths.domain_cross_outliers(og, cfg=cfg)
        _write_tsv(cross_df, cross_uri)
        paths_written.append(cross_uri)
    else:
        cross_df = pd.DataFrame()

    # ---- Phase 6: physchem peripherality (parent + per-domain) ----
    if outlier_results:
        members_df, parent_df = compute_physchem_peripherality(
            outlier_results,
            og,
            domain_poor=domain_poor_proteins,
        )
        if not parent_df.empty:
            parent_uri = paths.physchem_peripherality(og, cfg=cfg)
            member_uri = paths.physchem_peripherality(og, by_domain=True, cfg=cfg)
            _write_csv(parent_df, parent_uri)
            _write_csv(members_df, member_uri)
            paths_written.extend([parent_uri, member_uri])

    # ---- Phase 7: write the presence sentinel LAST ----
    _write_csv(presence_df, presence_uri)
    paths_written.append(presence_uri)

    n_flagged = len(flagged_per_parent)
    n_multi = sum(1 for hits in flagged_per_parent.values() if len(hits) > 1)
    n_proteins_total = sum(len(recs) for recs in domain_records.values())

    return {
        "orthogroup": og,
        "n_domains": len(domain_files),
        "n_domains_with_outliers_run": len(outlier_results),
        "n_proteins_total": n_proteins_total,
        "n_parent_proteins": len(parent_domains),
        "n_parent_proteins_flagged": n_flagged,
        "n_multi_domain_flagged": n_multi,
        "n_domain_poor": len(domain_poor_proteins),
        "skipped": False,
        "paths_written": paths_written,
    }
