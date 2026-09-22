"""Per-(OG, domain, member) structural peripherality from full all-vs-all TM-align.

Third modality alongside physchem and patristic. Same shape (one row per
domain member, with a robust MAD-z + binary outlier flag), different signal:
how structurally divergent is this protein's domain from the bulk of the
family's domains, as measured by TM-align?

## Algorithm (full all-vs-all)

For each (OG, domain), we run TM-align between every pair of member PDBs
(upper triangle — TM is symmetrized so we only need N·(N-1)/2 calls). Each
protein's `mean_tm` is then its average TM to every other member of the
domain — a true estimate, not a sample.

1. Download every domain member's sliced PDB to a tempdir.
2. All-vs-all upper-triangle TM-align in parallel (joblib over the inner pair
   loop; one (OG, domain) is one pipeline job).
3. `mean_tm[i] = mean(M[i, j] for j != i)`. Lower mean = more divergent.
4. MAD-z within the domain on `-mean_tm` so peripherality z is POSITIVE for
   structurally divergent proteins. High z (one-sided) = unusual structure relative
   to the rest of the family.

**Length-outlier exclusion.** Sequences whose ungapped domain length falls
outside `mean ± (length_sd·SD + length_pad_aa)` (from config) are excluded
from both the MAD-z baseline AND from receiving a z-score — TM-align is
strongly length-sensitive (short/long chains score low against the bulk
regardless of structural similarity). This mirrors `domain_properties.py`,
which drops length outliers before computing physchem properties. Length
outliers still appear in the per-OG output (with `length_filtered=True`,
z=NaN, `is_structural_outlier=False`) so cross-modality joins remain
complete; the all-vs-all pair CSV is unchanged.

## Compute cost

Worst-case ~150 members per domain → ~11k pairs × ~100ms / (threads=4)
≈ 5 min per (OG, domain). Across 473 OGs × ~2 domains, with the orchestrator's
per-OG fan-out: roughly 16-24 hours wall-clock on an 8-core box. Caching
PDB downloads in the per-OG tempdir avoids re-fetches across the pair loop.

## Inputs

The sliced per-(OG, member, domain) PDBs live on S3 at
`paths.domain_pdb(og, accession, "domain<N>")` — produced by `domain_splitting`.
This module downloads each one to a per-OG tempdir, runs TM-align, and
discards the local copy at end.

## Outputs

`paths.structural_peripherality(og)` — one CSV per OG with columns:

  orthogroup, domain, accession, n_members, n_valid_members, mean_tm,
  median_tm, structural_peripherality_z, is_structural_outlier,
  structural_peripherality_z_rescaled, is_structural_outlier_rescaled,
  length_filtered

`structural_peripherality_z` is MAD-z of `-mean_tm` and is the unchanged
original. `structural_peripherality_z_rescaled` is a SECOND, additive z over the
same members on `STRUCTURAL_Z_SCALE` (`log(1 - mean_tm)`); it replaces nothing
and carries its own flag. See `STRUCTURAL_Z_SCALE` for why the rescale exists
and what it costs.

`length_filtered=True` means the row was excluded from MAD-z because its
ungapped domain length sat outside the per-domain length window (see
`cfg.analysis.filters.length_sd` / `length_pad_aa`).
"""

from __future__ import annotations
import io as _stdlib_io
import logging
import re
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from Bio import SeqIO

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib import domain_common as ds
from aspergillus_bioutility.lib.peripherality_common import (
    DEFAULT_PERIPHERALITY_Z_THRESHOLD as _CANONICAL_THRESHOLD,
)
from aspergillus_bioutility.lib.peripherality_common import (
    _mad_z,
)
from aspergillus_bioutility.lib.structure_comparison import TMComparison, all_vs_all_tm
from aspergillus_bioutility.lib.tm_scores import pairwise_similarity

logger = logging.getLogger(__name__)

#: This modality runs in both modes — the sliced domain PDBs come from
#: `domain_splitting`, which is in every mode.
MODES: set[str] = {"full", "domain_only"}

#: z above which a member is flagged as structurally peripheral (one-sided). Same
#: convention as the physchem and patristic sister modalities.
#: Modality-specific alias of the canonical threshold (see peripherality_common).
DEFAULT_STRUCTURAL_Z_THRESHOLD = _CANONICAL_THRESHOLD

#: Scale of the RESCALED z column (`structural_peripherality_z_rescaled`) ONLY.
#:
#: It does NOT decide what `structural_peripherality_z` is — that column is
#: always MAD-z of `-mean_tm` and is deliberately left untouched. Setting this
#: back to `"neg_tm"` therefore does not "revert" anything; it merely makes the
#: two columns identical. The real revert is dropping the rescaled column.
#:
#: WHY THE RESCALE EXISTS. TM is bounded above by 1 and conserved families crowd
#: that bound — corpus median `mean_tm` is 0.9803 and 50.5% of members sit above
#: 0.98. The within-family MAD then collapses, and dividing by it manufactures
#: enormous z: the score reports how UNIFORM a family is rather than how UNUSUAL
#: a member is. 92% of families were in the affected regime, so no threshold or
#: filter could patch it — the scale itself had to change. On `log1m` the corpus
#: max z falls 1,807 -> 444 and cross-family comparability 3.04 -> 2.56 (the
#: physchem reference is 1.40). A `logit` transform scored identically to two
#: decimals and was rejected on simplicity.
#:
#: THE COST, WHICH IS REAL. Candidate retention under clade-drop resampling falls
#: 92% -> 82%. Stretching the crowded region is what buys the comparability, and
#: the members whose ordering it newly resolves are the tightly packed ones whose
#: ordering is least stable — both effects come from the same change. It is an
#: improvement, not a repair: structural still spreads ~1.8x wider than physchem
#: and 70% of families remain skewed.
STRUCTURAL_Z_SCALE: str = "log1m"

#: TM is clipped into `[EPS, 1 - EPS]` INSIDE THE `log1m` BRANCH ONLY, so an exact
#: 1.0 (identical structures, which TM-align does return) cannot produce
#: `log(0) = -inf`. At 1e-6 the clip binds only on genuinely-identical pairs and
#: floors their contribution at log(1e-6) ~ -13.8, well below any real family's
#: spread.
#:
#: It must NOT apply to `neg_tm`. That branch reproduces `structural_peripherality_z`,
#: which the additive design requires to be unchanged BY CONSTRUCTION, not merely
#: unchanged on the corpus that happens to be in front of us. The code this replaced
#: did `_mad_z(-mean_tms)` with no clip; clipping there would shift an exact TM of 1.0
#: by 1e-6, and in a MAD-collapsed family — exactly the population this work exists
#: for — that perturbation is not small next to the divisor.
_TM_EPS: float = 1e-6

#: Default TM-align worker threads for the inner pair loop. The orchestrator
#: passes `threads` through (per `step_cpus`) so this is usually overridden.
DEFAULT_THREADS = 4


def _structural_z_input(mean_tm: np.ndarray, scale: str = STRUCTURAL_Z_SCALE) -> np.ndarray:
    """The quantity to MAD-z, oriented so that LOW mean TM gives HIGH z.

    Both scales are monotone decreasing in `mean_tm`, so they agree on the
    ORDER of members within a domain and differ only in spacing — which is the
    whole point, since the spacing is what MAD divides by. NaNs pass through
    (`np.clip` preserves them and `1 - t` stays positive, so no log warnings).

    `neg_tm` is deliberately NOT clipped — see `_TM_EPS`. It has to be the exact
    arithmetic the original z was always computed with.
    """
    t = np.asarray(mean_tm, dtype=float)
    if scale == "log1m":
        return np.log(1.0 - np.clip(t, _TM_EPS, 1.0 - _TM_EPS))
    if scale == "neg_tm":
        return -t
    raise ValueError(f"unknown STRUCTURAL_Z_SCALE {scale!r}; expected 'log1m' or 'neg_tm'")


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _domain_pdb_uris_for_og(og: str, *, cfg: Config) -> dict[str, list[tuple[str, str]]]:
    """Discover this OG's sliced domain PDBs by listing the S3 prefix.

    Returns {domain_label: [(accession, pdb_uri), ...]} — one entry per
    domain. The sliced PDB filenames follow the convention
    `{OG}_{accession}_{domain_label}.pdb` (see `paths.domain_pdb`).
    """
    # Read the per-OG manifest written by domain_splitting (one row per
    # (accession, domain_label)) and construct the per-domain PDB URIs from
    # paths.domain_pdb. This replaces the previous implementation, which
    # listed the FLAT bucket-wide `domain_pdbs/` prefix on every per-OG call
    # and did O(corpus × OG count) S3 LIST ops — plus risked partial-listing
    # races during the splitting -> structural transition.
    manifest_uri = paths.domain_manifest(og, cfg=cfg)
    out: dict[str, list[tuple[str, str]]] = {}
    try:
        with bio_io.open_for_read(manifest_uri, mode="r") as fh:
            manifest = pd.read_csv(fh, sep="\t", comment="#")
    except FileNotFoundError:
        return out
    except pd.errors.EmptyDataError:
        # The `# no domains found` sentinel manifest has only a comment line, so
        # with comment="#" pandas sees zero columns. Same meaning as empty.
        return out
    if manifest.empty:
        # Header-only manifest = OG had no domains (see write_domain_manifest)
        return out
    if "accession" not in manifest.columns or "domain_label" not in manifest.columns:
        logger.warning(
            "structural %s: manifest missing accession/domain_label columns; " "got %s — skipping",
            og,
            list(manifest.columns),
        )
        return out
    # Skip structureless members (no AlphaFold model — e.g. taxa lacking a UniProt
    # reference proteome). Since `project_to_structureless`, these are placed into
    # the sequence modalities and so appear in the manifest with has_structure=False,
    # but they have no sliced PDB: enumerating them here would 404 on download and
    # then seed all-NaN rows into the TM-score matrix. The structural axis correctly
    # leaves them NaN by simply not scoring them.
    if "has_structure" in manifest.columns:
        hs = manifest["has_structure"].astype(str).str.strip().str.lower()
        manifest = manifest[~hs.isin(["false", "0", "nan", ""])]
        if manifest.empty:
            return out
    # Skip segments flagged `ambiguous` by the fold-CATH supersplit (a mis-tiled chunk
    # spanning >1 structural slot). They're recorded in the manifest for visibility but
    # must not enter the structural baseline; the adapter also doesn't write their sliced
    # PDB, so enumerating them would 404 the same way.
    if "ambiguous" in manifest.columns:
        amb = manifest["ambiguous"].astype(str).str.strip().str.lower()
        manifest = manifest[~amb.isin(["true", "1"])]
        if manifest.empty:
            return out
    # One PDB per (accession, domain_label); duplicates within a manifest
    # would indicate multi-segment domains, which the slicer still writes
    # as a single per-(member, label) PDB. Deduplicate defensively.
    seen: set[tuple[str, str]] = set()
    for _, row in manifest.iterrows():
        acc = str(row["accession"])
        domain_label = str(row["domain_label"])
        key = (acc, domain_label)
        if key in seen:
            continue
        seen.add(key)
        uri = paths.domain_pdb(og, acc, domain_label, cfg=cfg)
        out.setdefault(domain_label, []).append((acc, uri))
    return out


def _download_pdb_to(uri: str, dest: Path, *, cfg: Config) -> Path | None:
    """Download an S3 PDB to a local path. Reuses domain_splitting's cached
    boto3 client."""
    if dest.exists():
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    # Strip the `s3://bucket/` prefix to get just the key
    bucket = cfg.s3_bucket
    key = uri[len(f"s3://{bucket}/") :]
    try:
        ds._s3_client().download_file(bucket, key, str(dest))
        return dest
    except Exception as exc:  # noqa: BLE001 — same pattern as `download_pdb`
        logger.warning("structural: PDB download failed for %s: %s", uri, exc)
        return None


# ---------------------------------------------------------------------------
# Per-(OG, domain) compute
# ---------------------------------------------------------------------------


def _length_window(
    lengths: list[int], length_sd: float, length_pad_aa: int
) -> tuple[float, float, float, float]:
    """Same window logic as `domain_properties.process_orthogroup`:
    `mean ± (length_sd · sd + length_pad_aa)`. Returns
    `(mean, std, lower, upper)`. Tolerates N<2 by widening the window."""
    if len(lengths) < 2:
        m = float(lengths[0]) if lengths else 0.0
        return m, 0.0, m, m
    arr = np.asarray(lengths, dtype=float)
    m = float(arr.mean())
    sd = float(arr.std(ddof=1))
    half = length_sd * sd + length_pad_aa
    return m, sd, m - half, m + half


def _ungapped_length(seq: str) -> int:
    return len(seq.replace("-", "").replace(".", ""))


def _build_pair_row(
    i: int,
    j: int,
    cmp: TMComparison | None,
    accs: list[str],
    aligned: dict[str, str] | None,
    length_outlier_set: set[str] | None = None,
    length_stats: tuple[float, float] | None = None,
) -> dict | None:
    """Build one (i, j) pair row from a pre-computed TM comparison, matching the
    legacy `<og>_<base>_pairs.csv` schema.

    Returns None if the comparison failed (missing PDB or TM-align reject) —
    dropped from the pairs CSV, exactly as before. Sequence-identity fields are
    NaN when the alignment is unavailable (e.g., `domain_rf` didn't write the
    MAFFT alignment for this domain). The TM-align itself now runs once per pair
    in `structure_comparison.all_vs_all_tm` (parse-once); this is pure assembly.
    """
    if cmp is None:
        return None

    acc_a, acc_b = accs[i], accs[j]
    seq_metrics: dict[str, float] = {}
    if aligned is not None and acc_a in aligned and acc_b in aligned:
        try:
            seq_metrics = pairwise_similarity(aligned[acc_a], aligned[acc_b])
        except ValueError:
            # Mismatched MSA-column lengths (shouldn't happen for same OG/domain).
            seq_metrics = {}

    outlier_a = bool(length_outlier_set and acc_a in length_outlier_set)
    outlier_b = bool(length_outlier_set and acc_b in length_outlier_set)
    length_mean = float(length_stats[0]) if length_stats else float("nan")
    length_std = float(length_stats[1]) if length_stats else float("nan")

    return {
        "i": i,
        "j": j,
        "acc_a": acc_a,
        "acc_b": acc_b,
        "tm_norm_chain1": cmp.tm_norm_chain1,
        "tm_norm_chain2": cmp.tm_norm_chain2,
        "tm_avg": cmp.tm_avg,
        "rmsd": cmp.rmsd,
        "column_identity": seq_metrics.get("column_identity", float("nan")),
        "shorter_identity": seq_metrics.get("shorter_identity", float("nan")),
        "blosum62_norm": seq_metrics.get("blosum62_norm", float("nan")),
        "aligned_cols": seq_metrics.get("aligned_cols", float("nan")),
        "outlier_a": outlier_a,
        "outlier_b": outlier_b,
        "outlier_pair": outlier_a or outlier_b,
        "length_mean": length_mean,
        "length_std": length_std,
    }


# Domain alignment FASTA headers from `domain_rf.relabel_fasta` are the bare
# gene IDs (whatever `header_to_gene` returned — for our domain FASTAs that's
# the UniProt accession, since the headers were already `{acc}|{label}|...`).
_DOMAIN_NUM_RE = re.compile(r"domain(\d+)")


def _load_domain_alignment(og: str, domain_label: str, *, cfg: Config) -> dict[str, str] | None:
    """Read the MAFFT alignment that `domain_rf.process_one_domain` wrote, and
    return `{accession: aligned_sequence_with_gaps}` so the pair loop can
    compute MSA-column identity. Returns None if the alignment isn't on S3
    (e.g., domain_rf failed for this domain — then we skip seq-identity columns)."""
    m = _DOMAIN_NUM_RE.search(domain_label)
    if not m:
        return None
    d = int(m.group(1))
    uri = paths.domain_alignment(og, d, cfg=cfg)
    if not bio_io.exists(uri):
        return None
    try:
        with bio_io.open_for_read(uri, mode="r") as fh:
            text = fh.read()
        if isinstance(text, bytes):
            text = text.decode("utf-8")
    except Exception as exc:  # noqa: BLE001
        logger.warning(
            "structural: couldn't read alignment %s (%s); seq-identity skipped",
            uri,
            type(exc).__name__,
        )
        return None
    out: dict[str, str] = {}
    for rec in SeqIO.parse(_stdlib_io.StringIO(text), "fasta"):
        # `domain_rf.relabel_fasta` strips headers to the bare gene id (= the
        # accession for our domain FASTAs). One sequence per accession.
        out[rec.id] = str(rec.seq)
    return out


def compute_for_domain(
    og: str,
    domain_label: str,
    members: list[tuple[str, str]],
    workdir: Path,
    *,
    cfg: Config,
    threads: int = DEFAULT_THREADS,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """**Full all-vs-all** TM-align for one (OG, domain).

    `members` is `[(accession, pdb_uri), ...]`. Each accession appears at
    most once per domain (since the sliced PDB writer overwrites
    per-(member, copy) keys).

    Returns ``(peripherality_df, pairs_df)``:
      * `peripherality_df` — one row per member with `mean_tm`, `median_tm`,
        and the MAD-z + outlier flag.
      * `pairs_df` — one row per unordered pair with full TM detail
        (`tm_norm_chain1`, `tm_norm_chain2`, `tm_avg`, `rmsd`) plus
        sequence-identity columns derived from the MAFFT alignment that
        `domain_rf` wrote for this domain.

    Compute is O(N²) per domain — see the module docstring for the corpus-
    scale estimate. The inner pair loop is parallelised across `threads`
    workers via joblib's `loky` backend.
    """
    min_members = cfg.analysis.filters.min_members.structural
    z_thr = cfg.analysis.thresholds.peripherality_z
    length_sd = cfg.analysis.filters.length_sd
    length_pad_aa = cfg.analysis.filters.length_pad_aa
    n = len(members)
    if n < min_members:
        # Mirror patristic_peripherality.compute_for_og — emit one row per
        # member with z=NaN so the protein is still present in the
        # cross-modality outer join (just not flagged as a structural
        # outlier). Returning empty frames here used to silently drop the
        # protein from cross_modality entirely.
        logger.info(
            "structural %s %s: only %d member(s); writing NaN rows (need >= %d for MAD-z)",
            og,
            domain_label,
            n,
            min_members,
        )
        nan_rows = [
            {
                "orthogroup": og,
                "domain": domain_label,
                "accession": acc,
                "n_members": n,
                "n_valid_members": 0,
                "mean_tm": float("nan"),
                "median_tm": float("nan"),
                "structural_peripherality_z": float("nan"),
                "is_structural_outlier": False,
                "structural_peripherality_z_rescaled": float("nan"),
                "is_structural_outlier_rescaled": False,
                # No length filter applied — population is below MAD-z threshold,
                # so a length window from <min_members sequences isn't meaningful.
                "length_filtered": False,
            }
            for acc, _ in members
        ]
        return pd.DataFrame(nan_rows), pd.DataFrame()

    # Stage every member's PDB into the workdir (each one is needed: N²-pair
    # loop hits every member exactly N-1 times). PDB downloads use the cached
    # boto3 client so this is fast.
    accs = [acc for acc, _ in members]
    pdb_paths: list[Path | None] = [None] * n
    for i, (acc, uri) in enumerate(members):
        local = workdir / f"{acc}_{domain_label}.pdb"
        pdb_paths[i] = _download_pdb_to(uri, local, cfg=cfg)

    # MAFFT alignment for this domain (from `domain_rf`). Optional — if absent,
    # we still compute TM but the seq-identity columns of the pairs CSV are NaN.
    aligned = _load_domain_alignment(og, domain_label, cfg=cfg)

    # Length-window flag: members whose ungapped domain length sits outside
    # `mean ± (N_SD·SD + PAD)` get `outlier_a`/`outlier_b` in the pair CSV.
    # Mirrors `domain_properties.LENGTH_FILTER_N_SD/PAD_AA` semantics.
    length_outliers: set[str] = set()
    length_stats: tuple[float, float] | None = None
    if aligned is not None:
        ungapped = {acc: _ungapped_length(seq) for acc, seq in aligned.items()}
        if len(ungapped) >= 2:
            mean_len, std_len, low, high = _length_window(
                list(ungapped.values()), length_sd, length_pad_aa
            )
            length_stats = (mean_len, std_len)
            length_outliers = {acc for acc, n_aa in ungapped.items() if n_aa < low or n_aa > high}
            # Manifest accessions that have a PDB but are missing from the
            # MAFFT alignment (e.g. domain_rf dropped them as length filter
            # casualties or they failed alignment) would otherwise sneak
            # through the length filter. Treat them as length outliers so
            # they get the same `length_filtered=True` semantics downstream.
            missing_from_alignment = {acc for acc in accs if acc not in aligned}
            if missing_from_alignment:
                logger.info(
                    "structural %s %s: %d member(s) absent from MAFFT alignment "
                    "(treating as length outliers): %s",
                    og,
                    domain_label,
                    len(missing_from_alignment),
                    sorted(missing_from_alignment)[:5]
                    + (["..."] if len(missing_from_alignment) > 5 else []),
                )
                length_outliers |= missing_from_alignment

    n_present = sum(1 for p in pdb_paths if p is not None)
    n_pairs = n_present * (n_present - 1) // 2
    logger.info(
        "structural %s %s: %d members (%d PDBs present), %d unique pairs, "
        "threads=%d, seq-identity=%s, length-outliers=%d",
        og,
        domain_label,
        n,
        n_present,
        n_pairs,
        threads,
        "yes" if aligned is not None else "NO (no MAFFT alignment)",
        len(length_outliers),
    )

    # All-vs-all upper-triangle. Each PDB is parsed once inside `all_vs_all_tm`
    # (removing the O(N²) redundant re-parsing the per-pair path used to do);
    # the pair loop runs in parallel over `threads`. `tm_avg` symmetrizes
    # tm_norm_chain1/tm_norm_chain2. Row assembly (seq-identity, length flags)
    # is cheap and done serially from the returned comparisons.
    comparisons = all_vs_all_tm(pdb_paths, threads=threads)
    pair_rows = [
        _build_pair_row(i, j, cmp, accs, aligned, length_outliers, length_stats)
        for i, j, cmp in comparisons
    ]

    # Drop pairs that failed entirely (None) and build the per-pair frame.
    valid_pair_rows = [r for r in pair_rows if r is not None]
    pairs_df = pd.DataFrame(valid_pair_rows)
    if not pairs_df.empty:
        pairs_df.insert(0, "orthogroup", og)
        pairs_df.insert(1, "domain_label", domain_label)
        # Drop the working-index columns — they're internal to the join below.
        pairs_df = pairs_df.drop(columns=["i", "j"], errors="ignore")

    # Build the symmetric N x N TM matrix from the same per-pair results.
    mat = np.full((n, n), np.nan)
    for r in pair_rows:
        if r is None:
            continue
        i, j, tm_avg = r["i"], r["j"], r.get("tm_avg")
        if tm_avg is not None and pd.notna(tm_avg):
            mat[i, j] = tm_avg
            mat[j, i] = tm_avg

    # Length-outlier handling. TM-align is strongly length-sensitive — short
    # or long chains score low against the bulk regardless of structural
    # similarity. To decouple structural from length, we:
    #   1. Restrict the "baseline" to length-matched (kept) members only.
    #   2. Compute every member's mean_tm against ONLY the kept members so
    #      kept members' baseline isn't dragged down by their pairs against
    #      length outliers. Without this, the very signal we tried to clean
    #      still leaks back in via the column dimension of `mat`.
    #   3. MAD-z over the kept members' mean_tm.
    # Length outliers still get a `mean_tm` (their pairs against kept members),
    # so the row remains interpretable for downstream plotting, but they
    # don't receive a z-score and `length_filtered=True`. The all-vs-all
    # pair CSV is unchanged so per-pair analyses still see every pair.
    length_outlier_mask = np.array(
        [accs[i] in length_outliers for i in range(n)],
        dtype=bool,
    )
    # NaN-out columns of length outliers so nanmean only averages over kept
    # neighbours. The diagonal is already NaN (self-pair never written), and
    # any pair-level TM-align failures are also NaN — so nanmean naturally
    # ignores all three.
    kept_cols = ~length_outlier_mask
    mat_kept_cols = np.where(kept_cols[np.newaxis, :], mat, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_tms = np.nanmean(mat_kept_cols, axis=1)
        median_tms = np.nanmedian(mat_kept_cols, axis=1)

    # Robust z on the kept members' mean TMs. Lower mean_tm = more divergent,
    # so we z-score `-mean_tm` to make peripherality POSITIVE for divergent
    # proteins (consistent with the physchem + patristic sister modalities).
    #
    # Survivorship caveat: members with zero successful pairs against the kept
    # set have `mean_tm=NaN` and are also excluded. If many fail the survivors'
    # z reflects a smaller subset of the population. `n_valid_members` is
    # exported per-row so downstream callers can spot rows whose z was
    # computed over a thinned baseline.
    valid_mask = ~np.isnan(mean_tms)
    scoring_mask = valid_mask & ~length_outlier_mask
    n_valid_members = int(scoring_mask.sum())
    if n_valid_members < min_members:
        logger.warning(
            "structural %s %s: only %d members had ≥1 successful pair AND "
            "passed the length filter (excluded %d length outliers); skipping z-score",
            og,
            domain_label,
            n_valid_members,
            int(length_outlier_mask.sum()),
        )
        zs = np.full(n, np.nan)
        zs_rescaled = np.full(n, np.nan)
    else:
        # TWO MAD-z passes over the same members, not one. The first reproduces
        # today's `structural_peripherality_z` exactly — the scale is now named
        # explicitly instead of implied, and nothing about its value changes.
        # The second is the ADDITIONAL rescaled column (`STRUCTURAL_Z_SCALE`).
        # Both travel to triage and each gets its own >= 3.5 flag; no existing
        # column is overwritten.
        tm = mean_tms[scoring_mask]
        z_valid = _mad_z(_structural_z_input(tm, scale="neg_tm"))
        z_valid_rescaled = _mad_z(_structural_z_input(tm))  # STRUCTURAL_Z_SCALE
        zs = np.full(n, np.nan)
        zs[scoring_mask] = z_valid
        zs_rescaled = np.full(n, np.nan)
        zs_rescaled[scoring_mask] = z_valid_rescaled

    rows = []
    for i in range(n):
        acc, _ = members[i]
        rows.append(
            {
                "orthogroup": og,
                "domain": domain_label,
                "accession": acc,
                "n_members": n,
                # baseline N for MAD-z (excludes length outliers)
                "n_valid_members": n_valid_members,
                "mean_tm": float(mean_tms[i]) if not np.isnan(mean_tms[i]) else float("nan"),
                "median_tm": float(median_tms[i]) if not np.isnan(median_tms[i]) else float("nan"),
                "structural_peripherality_z": float(zs[i]) if not np.isnan(zs[i]) else float("nan"),
                "is_structural_outlier": bool(not np.isnan(zs[i]) and zs[i] >= z_thr),
                "structural_peripherality_z_rescaled": (
                    float(zs_rescaled[i]) if not np.isnan(zs_rescaled[i]) else float("nan")
                ),
                "is_structural_outlier_rescaled": bool(
                    not np.isnan(zs_rescaled[i]) and zs_rescaled[i] >= z_thr
                ),
                "length_filtered": bool(length_outlier_mask[i]),
            }
        )
    return pd.DataFrame(rows), pairs_df


def _write_csv(df: pd.DataFrame, uri: str) -> None:
    with bio_io.open_for_write(uri, mode="w") as fh:
        df.to_csv(fh, index=False)


def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    force: bool = False,
    threads: int = DEFAULT_THREADS,
) -> dict:
    """**Full all-vs-all** TM-align peripherality across every domain of an OG.

    Returns the per-OG summary dict written into the pipeline fragment CSV.
    Writes `paths.structural_peripherality(og)` on S3.

    `threads` controls the pair-loop parallelism within a single domain's
    all-vs-all (joblib worker pool). The orchestrator's `threads` wiring (per
    `step_cpus`) is the canonical source.
    """
    cfg = cfg if cfg is not None else load_config()
    out_uri = paths.structural_peripherality(og, cfg=cfg)
    if not force and bio_io.exists(out_uri):
        logger.info("%s: structural peripherality already exists; skipping", og)
        return {
            "orthogroup": og,
            "skipped": True,
            "status": "already_done",
            "paths_written": [],
        }

    by_domain = _domain_pdb_uris_for_og(og, cfg=cfg)
    if not by_domain:
        logger.info("%s: no sliced PDBs found for any domain; nothing to score", og)
        return {
            "orthogroup": og,
            "n_domains": 0,
            "n_members_total": 0,
            "n_outliers": 0,
            "skipped": False,
            "status": "no_pdbs",
            "paths_written": [],
        }

    all_rows: list[pd.DataFrame] = []
    paths_written: list[str] = []
    with tempfile.TemporaryDirectory(prefix=f"ab_struct_{og}_") as td:
        td_path = Path(td)
        for domain_label, members in sorted(by_domain.items()):
            peri_df, pairs_df = compute_for_domain(
                og,
                domain_label,
                members,
                td_path,
                cfg=cfg,
                threads=threads,
            )
            if not peri_df.empty:
                all_rows.append(peri_df)
            # Write the per-(OG, domain) pair CSV — same per-pair schema the
            # legacy notebook produced (`<og>_<base>_pairs.csv`). Downstream
            # plotting / analysis can read these directly without re-running
            # TM-align.
            if not pairs_df.empty:
                m = _DOMAIN_NUM_RE.search(domain_label)
                if m:
                    d_num = int(m.group(1))
                    pair_uri = paths.domain_tm_pairs(og, d_num, cfg=cfg)
                    _write_csv(pairs_df, pair_uri)
                    paths_written.append(pair_uri)

    if not all_rows:
        logger.info("%s: every domain too small for structural peripherality", og)
        return {
            "orthogroup": og,
            "n_domains": len(by_domain),
            "n_members_total": 0,
            "n_outliers": 0,
            "skipped": False,
            "status": "all_too_small",
            "paths_written": paths_written,
        }

    combined = pd.concat(all_rows, ignore_index=True)
    _write_csv(combined, out_uri)
    paths_written.append(out_uri)
    n_outliers = int(combined["is_structural_outlier"].sum())
    return {
        "orthogroup": og,
        "n_domains": int(combined["domain"].nunique()),
        "n_members_total": int(len(combined)),
        "n_outliers": n_outliers,
        "skipped": False,
        "status": "ok",
        "paths_written": paths_written,
    }


__all__ = [
    "MODES",
    "DEFAULT_STRUCTURAL_Z_THRESHOLD",
    "DEFAULT_THREADS",
    "compute_for_domain",
    "process_orthogroup",
]
