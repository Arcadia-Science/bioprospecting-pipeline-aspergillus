"""Per-OG multiple-sequence-alignment complexity / difficulty metrics.

Ported verbatim from `notebooks/full_sequence/msa_complexity.ipynb` (cells 6/10/12/16).
Scores each orthogroup's **whole-OG NovelTree MSA** (the same file
`domain_splitting.msa_uri_for_orthogroup` resolves) into a one-row summary of
column-entropy, gap, length-heterogeneity and pairwise-identity statistics, plus
a **composite difficulty** score.

Two-level design (this is the correctness pin):

  * `compute_for_og` / `process_orthogroup` are **per-OG** and emit only the RAW
    metric components. They MUST NOT compute the composite — `length_cv` is
    min-max scaled and `composite_zscore` is standardised **across the whole run**,
    so both are corpus-relative and can only be computed once every OG is in hand.
  * `compute_composite` (and its aggregate wrapper `aggregate_index`) run at
    **aggregate time** over all per-OG fragments, exactly reproducing notebook
    cell 16.

Getting that split wrong silently diverges from the notebook. See
`COMPOSITE_WEIGHTS` and the NOTE in `compute_composite`.

Used downstream by `lib/triage.py` as a **covariate** (NOT a modality): an
outlier that sits in a hypervariable / gappy alignment is more likely an
alignment artifact, so triage flags `in_high_difficulty_alignment` to
contextualise calls without counting it toward `n_modalities_flagging`.
"""

from __future__ import annotations
import io as _stdlib_io
import logging
from collections.abc import Collection, Iterable
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib import aggregate as agg_lib
from aspergillus_bioutility.lib import domain_splitting as ds

logger = logging.getLogger(__name__)

#: This step only needs the NovelTree MSA (an input), so it runs in both modes.
MODES: set[str] = {"full", "domain_only"}

# --------------------------------------------------------------------------- #
# Residue-class encoding (notebook cell 6, verbatim).
# --------------------------------------------------------------------------- #
STANDARD_AAS = "ACDEFGHIKLMNPQRSTVWY"  # 20 canonical
GAP_CHARS = set("-.")
AMBIGUOUS_CHARS = set("XBZJUO*")  # X, B, Z, J ambiguous; U/O rare; * stop

# Byte value -> column in the one-hot count matrix.
# 0..19 = standard AAs, 20 = gap, 21 = ambiguous, 22 = other.
_AA_TO_IDX = np.full(256, 22, dtype=np.int8)
for _i, _aa in enumerate(STANDARD_AAS):
    _AA_TO_IDX[ord(_aa)] = _i
    _AA_TO_IDX[ord(_aa.lower())] = _i
for _g in GAP_CHARS:
    _AA_TO_IDX[ord(_g)] = 20
for _a in AMBIGUOUS_CHARS:
    _AA_TO_IDX[ord(_a)] = 21
    _AA_TO_IDX[ord(_a.lower())] = 21

GAP_IDX = 20
AMBIG_IDX = 21
N_STANDARD = 20
LN20 = np.log(N_STANDARD)

# --------------------------------------------------------------------------- #
# Analysis parameters (notebook cell 4, verbatim).
# --------------------------------------------------------------------------- #
#: Minimum sequences for an MSA to be analysed. Entropy / pairwise-identity
#: statistics are unstable below ~4 seqs.
MIN_SEQS = 4
#: Normalized-entropy thresholds for calling a column conserved / hypervariable.
CONSERVED_ENTROPY_THRESHOLD = 0.2
HYPERVARIABLE_ENTROPY_THRESHOLD = 0.8
#: Gap-fraction threshold for calling a column "mostly gap".
HIGH_GAP_THRESHOLD = 0.5
#: Cap on sequence pairs sampled for pairwise identity (full all-vs-all is O(n^2)).
MAX_PAIRS_FOR_IDENTITY = 200
RANDOM_SEED = 0

#: Composite-difficulty weights (normalized internally). All four components are
#: scaled to [0, 1] where higher = harder. Corpus-relative — see compute_composite.
COMPOSITE_WEIGHTS = {
    "mean_entropy_norm":    1.0,  # higher entropy = more variable = harder
    "overall_gap_fraction": 1.0,  # more gaps = harder
    "length_cv":            1.0,  # more length variation = harder
    "one_minus_mean_pid":   1.0,  # lower identity = harder
}

#: z above which a per-OG composite marks a "high difficulty" alignment (used by
#: triage as the default cutoff for the `in_high_difficulty_alignment` covariate).
DEFAULT_HIGH_DIFFICULTY_ZSCORE = 1.0


# --------------------------------------------------------------------------- #
# MSA loading.
# --------------------------------------------------------------------------- #
def load_msa_as_array(uri: str) -> tuple[list[str], np.ndarray]:
    """Parse a FASTA MSA (local path or s3:// URI) into (ids, encoded_array).

    `encoded_array` has shape (n_seqs, n_cols), dtype int8, each entry an index
    into the residue-class scheme above. Streams via `bio_io.open_for_read`
    (replaces the notebook's bespoke boto3 reader).
    """
    with bio_io.open_for_read(uri, mode="rb") as fh:
        text = fh.read().decode("utf-8")
    handle = _stdlib_io.StringIO(text)
    ids: list[str] = []
    seqs: list[str] = []
    for rec in SeqIO.parse(handle, "fasta"):
        ids.append(rec.id)
        seqs.append(str(rec.seq))
    if not seqs:
        raise ValueError("empty MSA")
    lengths = {len(s) for s in seqs}
    if len(lengths) != 1:
        raise ValueError(f"unequal sequence lengths: {sorted(lengths)}")
    n_seqs = len(seqs)
    n_cols = lengths.pop()
    raw = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(n_seqs, n_cols)
    return ids, _AA_TO_IDX[raw]


# --------------------------------------------------------------------------- #
# Metrics (notebook cells 10 + 12, verbatim).
# --------------------------------------------------------------------------- #
def column_metrics(encoded: np.ndarray) -> dict[str, np.ndarray]:
    """Per-column metrics for an encoded MSA. Returns dict of 1D arrays (len n_cols)."""
    n_seqs, n_cols = encoded.shape
    counts = np.zeros((23, n_cols), dtype=np.int32)
    for r in range(n_seqs):
        np.add.at(counts, (encoded[r], np.arange(n_cols)), 1)

    standard_counts = counts[:N_STANDARD, :]
    gap_counts = counts[GAP_IDX, :]
    ambig_counts = counts[AMBIG_IDX, :]

    standard_totals = standard_counts.sum(axis=0)
    gap_fraction = gap_counts / n_seqs
    ambig_fraction = ambig_counts / n_seqs

    with np.errstate(divide="ignore", invalid="ignore"):
        probs = np.where(
            standard_totals > 0,
            standard_counts / np.where(standard_totals > 0, standard_totals, 1),
            0.0,
        )
        log_probs = np.where(probs > 0, np.log(probs), 0.0)
        entropy_nats = -(probs * log_probs).sum(axis=0)
        entropy_norm = entropy_nats / LN20
        entropy_nats = np.where(standard_totals > 0, entropy_nats, np.nan)
        entropy_norm = np.where(standard_totals > 0, entropy_norm, np.nan)
        effective_n_residues = np.where(standard_totals > 0, np.exp(entropy_nats), np.nan)

    richness = (standard_counts > 0).sum(axis=0)
    most_common_freq = np.where(
        standard_totals > 0,
        standard_counts.max(axis=0) / np.where(standard_totals > 0, standard_totals, 1),
        np.nan,
    )

    return {
        "entropy_nats": entropy_nats,
        "entropy_norm": entropy_norm,
        "gap_fraction": gap_fraction,
        "ambig_fraction": ambig_fraction,
        "richness": richness,
        "most_common_freq": most_common_freq,
        "effective_n_residues": effective_n_residues,
        "standard_total": standard_totals,
    }


def longest_run(mask: np.ndarray) -> int:
    """Length of the longest run of True values in a 1D boolean array."""
    if mask.size == 0:
        return 0
    padded = np.concatenate(([False], mask, [False]))
    diffs = np.diff(padded.astype(np.int8))
    starts = np.where(diffs == 1)[0]
    ends = np.where(diffs == -1)[0]
    if starts.size == 0:
        return 0
    return int((ends - starts).max())


def pairwise_identity_sample(encoded: np.ndarray, max_pairs: int = MAX_PAIRS_FOR_IDENTITY,
                             seed: int = RANDOM_SEED) -> tuple[float, float, float]:
    """Mean, std, min of pairwise % identity over a random sample of pairs.

    Identity is over columns where BOTH sequences have a standard residue.
    Returns NaNs if no usable pairs exist.
    """
    n_seqs = encoded.shape[0]
    if n_seqs < 2:
        return np.nan, np.nan, np.nan
    rng = np.random.default_rng(seed)
    total_pairs = n_seqs * (n_seqs - 1) // 2
    if total_pairs <= max_pairs:
        idx_i, idx_j = np.triu_indices(n_seqs, k=1)
    else:
        chosen: set[tuple[int, int]] = set()
        while len(chosen) < max_pairs:
            a = int(rng.integers(0, n_seqs))
            b = int(rng.integers(0, n_seqs))
            if a == b:
                continue
            if a > b:
                a, b = b, a
            chosen.add((a, b))
        idx_i = np.array([p[0] for p in chosen])
        idx_j = np.array([p[1] for p in chosen])

    standard_mask = encoded < N_STANDARD
    pids: list[float] = []
    for i, j in zip(idx_i, idx_j, strict=True):
        both_standard = standard_mask[i] & standard_mask[j]
        denom = both_standard.sum()
        if denom == 0:
            continue
        matches = ((encoded[i] == encoded[j]) & both_standard).sum()
        pids.append(matches / denom)
    if not pids:
        return np.nan, np.nan, np.nan
    pids_arr = np.asarray(pids)
    return float(pids_arr.mean()), float(pids_arr.std()), float(pids_arr.min())


def aggregate_msa(orthogroup: str, msa_uri: str, encoded: np.ndarray,
                  conserved_thr: float = CONSERVED_ENTROPY_THRESHOLD,
                  hypervar_thr: float = HYPERVARIABLE_ENTROPY_THRESHOLD,
                  high_gap_thr: float = HIGH_GAP_THRESHOLD) -> dict:
    """Compute one row of per-MSA metrics (notebook cell 12 `aggregate_msa`).

    The notebook derived `orthogroup` from `Path(path).stem` (e.g.
    `OG0001778_famsa`); here we take the canonical pipeline `orthogroup` id
    directly so the tool suffix never leaks into the join key.
    """
    n_seqs, n_cols = encoded.shape
    cm = column_metrics(encoded)

    valid_entropy = ~np.isnan(cm["entropy_norm"])
    n_valid_cols = int(valid_entropy.sum())

    mean_entropy = float(np.nanmean(cm["entropy_norm"])) if n_valid_cols else np.nan
    median_entropy = float(np.nanmedian(cm["entropy_norm"])) if n_valid_cols else np.nan
    std_entropy = float(np.nanstd(cm["entropy_norm"])) if n_valid_cols else np.nan

    conserved_frac = (float(np.nansum(cm["entropy_norm"] < conserved_thr) / n_valid_cols)
                      if n_valid_cols else np.nan)
    hypervar_frac = (float(np.nansum(cm["entropy_norm"] > hypervar_thr) / n_valid_cols)
                     if n_valid_cols else np.nan)

    overall_gap_fraction = float((encoded == GAP_IDX).mean())
    mean_col_gap = float(cm["gap_fraction"].mean())
    high_gap_col_frac = float((cm["gap_fraction"] > high_gap_thr).mean())
    longest_high_gap = longest_run(cm["gap_fraction"] > high_gap_thr)

    seq_gap_frac = (encoded == GAP_IDX).mean(axis=1)
    mean_seq_gap = float(seq_gap_frac.mean())
    max_seq_gap = float(seq_gap_frac.max())
    n_seqs_high_gap = int((seq_gap_frac > 0.5).sum())

    ungapped_len = (encoded != GAP_IDX).sum(axis=1)
    length_cv = (float(ungapped_len.std() / ungapped_len.mean())
                 if ungapped_len.mean() > 0 else np.nan)
    length_min = int(ungapped_len.min())
    length_max = int(ungapped_len.max())

    mean_pid, std_pid, min_pid = pairwise_identity_sample(encoded)
    overall_ambig = float((encoded == AMBIG_IDX).mean())

    return {
        "orthogroup": orthogroup,
        "msa_file": str(msa_uri),
        "n_seqs": int(n_seqs),
        "n_cols": int(n_cols),
        "n_valid_cols": n_valid_cols,
        "mean_entropy_norm": mean_entropy,
        "median_entropy_norm": median_entropy,
        "std_entropy_norm": std_entropy,
        "conserved_col_frac": conserved_frac,
        "hypervariable_col_frac": hypervar_frac,
        "overall_gap_fraction": overall_gap_fraction,
        "mean_col_gap_fraction": mean_col_gap,
        "high_gap_col_frac": high_gap_col_frac,
        "longest_high_gap_run": longest_high_gap,
        "mean_seq_gap_fraction": mean_seq_gap,
        "max_seq_gap_fraction": max_seq_gap,
        "n_seqs_high_gap": n_seqs_high_gap,
        "length_min_ungapped": length_min,
        "length_max_ungapped": length_max,
        "length_cv": length_cv,
        "mean_pairwise_identity": mean_pid,
        "std_pairwise_identity": std_pid,
        "min_pairwise_identity": min_pid,
        "overall_ambiguity_fraction": overall_ambig,
    }


# --------------------------------------------------------------------------- #
# Per-OG entry points.
# --------------------------------------------------------------------------- #
def compute_for_og(og: str, *, cfg: Config) -> dict | None:
    """Resolve the OG's NovelTree MSA, score it, and return the raw metric row.

    Returns None when the MSA has fewer than `MIN_SEQS` sequences (the notebook
    skips those). Never returns the composite — that is corpus-relative and
    computed at aggregate time (`compute_composite`).
    """
    msa_uri = ds.msa_uri_for_orthogroup(og, cfg=cfg)
    _ids, encoded = load_msa_as_array(msa_uri)
    if encoded.shape[0] < MIN_SEQS:
        logger.info("%s: MSA has only %d seq(s) (< MIN_SEQS=%d); skipping",
                    og, encoded.shape[0], MIN_SEQS)
        return None
    return aggregate_msa(og, msa_uri, encoded)


def process_orthogroup(og: str, *, cfg: Config | None = None, force: bool = False) -> dict:
    """Compute + persist one OG's raw MSA-complexity row to S3.

    Returns a per-OG summary dict that ALSO carries the metric fields, so the
    aggregate (which concatenates fragments and then computes the corpus-relative
    composite) has the full row. On skip-if-exists the persisted S3 row is read
    back so the fragment still carries the metrics.
    """
    cfg = cfg if cfg is not None else load_config()
    out_uri = paths.msa_complexity(og, cfg=cfg)

    if not force and bio_io.exists(out_uri):
        logger.info("%s: msa_complexity already exists; skipping", og)
        with bio_io.open_for_read(out_uri, mode="rb") as fh:
            row = pd.read_csv(_stdlib_io.BytesIO(fh.read())).to_dict("records")[0]
        return {**row, "skipped": True, "status": "already_done", "paths_written": []}

    row = compute_for_og(og, cfg=cfg)
    if row is None:
        return {"orthogroup": og, "skipped": False, "status": "too_few_seqs",
                "paths_written": []}

    with bio_io.open_for_write(out_uri, mode="w") as fh:
        pd.DataFrame([row]).to_csv(fh, index=False)
    return {**row, "skipped": False, "status": "ok", "paths_written": [out_uri]}


# --------------------------------------------------------------------------- #
# Corpus-relative composite (notebook cell 16, verbatim) — AGGREGATE-TIME ONLY.
# --------------------------------------------------------------------------- #
def _minmax(x: np.ndarray) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    finite = np.isfinite(x)
    if not finite.any():
        return np.full_like(x, np.nan, dtype=float)
    lo, hi = np.nanmin(x[finite]), np.nanmax(x[finite])
    if hi == lo:
        return np.where(finite, 0.0, np.nan)
    return np.where(finite, (x - lo) / (hi - lo), np.nan)


def compute_composite(df: pd.DataFrame) -> pd.DataFrame:
    """Add `composite_difficulty` + `composite_zscore` over the whole corpus.

    ⚠️ Corpus-relative: `length_cv` is min-max scaled and the z-score is
    standardised across `df`, so this MUST run once over ALL OGs, never per-OG.
    Rows missing the four raw components (e.g. `too_few_seqs`) get NaN composite
    and remain in the table. Reproduces notebook cell 16 exactly.
    """
    df = df.copy()
    if not len(df) or "mean_entropy_norm" not in df.columns:
        df["composite_difficulty"] = np.nan
        df["composite_zscore"] = np.nan
        return df

    components = pd.DataFrame({
        "mean_entropy_norm":    df["mean_entropy_norm"].to_numpy(dtype=float),
        "overall_gap_fraction": df["overall_gap_fraction"].to_numpy(dtype=float),
        "length_cv":            _minmax(df["length_cv"].to_numpy(dtype=float)),
        "one_minus_mean_pid":   1.0 - df["mean_pairwise_identity"].to_numpy(dtype=float),
    })

    w = pd.Series(COMPOSITE_WEIGHTS, dtype=float)
    w = w / w.sum()
    # Weighted mean, renormalizing weights over the components present per row.
    weighted = components.mul(w, axis=1)
    present = components.notna().astype(float).mul(w, axis=1)
    composite = weighted.sum(axis=1) / present.sum(axis=1).replace(0, np.nan)
    df["composite_difficulty"] = composite.to_numpy()

    mu, sd = np.nanmean(composite), np.nanstd(composite)
    if sd > 0:
        df["composite_zscore"] = ((composite - mu) / sd).to_numpy()
    else:
        # Degenerate (all composites equal / <=1 scored OG): z=0 where a
        # composite exists, NaN where it doesn't (don't fabricate a 0 for
        # too_few_seqs rows, which would read as in_high_difficulty=False).
        df["composite_zscore"] = np.where(composite.isna().to_numpy(), np.nan, 0.0)
    return df.sort_values("composite_difficulty", ascending=False,
                          na_position="last").reset_index(drop=True)


def aggregate_index(fragment_paths: Iterable[str | Path], target_path: str | Path,
                    expected_ogs: Collection[str]) -> None:
    """Concatenate per-OG fragments AND compute the corpus-relative composite.

    Wraps `lib.aggregate.concatenate_fragments` (preserving its empty/partial
    `.incomplete` sentinel behaviour) then rewrites the canonical summary with
    `composite_difficulty` / `composite_zscore` added. This is the msa_complexity
    aggregate step for both orchestrators.
    """
    target_path = Path(target_path)
    agg_lib.concatenate_fragments("msa_complexity", fragment_paths, target_path, expected_ogs)
    try:
        df = pd.read_csv(target_path)
    except (pd.errors.EmptyDataError, FileNotFoundError):
        return  # no OGs requested -> concatenate_fragments wrote an empty sentinel
    df = compute_composite(df)
    bio_io.atomic_write_dataframe(df, target_path, index=False)


__all__ = [
    "MODES",
    "MIN_SEQS",
    "COMPOSITE_WEIGHTS",
    "DEFAULT_HIGH_DIFFICULTY_ZSCORE",
    "load_msa_as_array",
    "column_metrics",
    "longest_run",
    "pairwise_identity_sample",
    "aggregate_msa",
    "compute_for_og",
    "process_orthogroup",
    "compute_composite",
    "aggregate_index",
]
