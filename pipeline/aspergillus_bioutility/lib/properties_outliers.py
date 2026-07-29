"""Whole-protein physicochemical outlier detection (PCA + IsolationForest + Mahalanobis).

Ported from `notebooks/full_sequence/properties_outliers.ipynb`. Operates on
NovelTree's per-OG full-protein property tables (one CSV per OG at
`cfg.noveltree_properties_prefix`). For each OG:

  1. Stream the property table from S3.
  2. Drop banned columns, fill NaNs, drop constant columns.
  3. Run outlier analysis on ALL proteins.
  4. If `domain_splitting` has already run for this OG, also run a second pass
     restricted to *domain-complete* members (proteins that carry every domain
     of the orthogroup) — surfaces chemical outliers without confusing them
     with proteins that have unusual architectures.

The algorithmic core (`run_outlier_analysis`) is shared with `lib.domain_properties`
so the two steps stay in sync. The wrapping in here is just I/O + summary.
"""

from __future__ import annotations
import io as _stdlib_io
import logging
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib import domain_properties as dp_lib

logger = logging.getLogger(__name__)

PROPERTY_TABLE_SUFFIX = "_summary_statistics.csv"
_BANNED_COLUMNS = ("Unnamed: 0",)
_ID_COL_CANDIDATES = (
    "id",
    "ID",
    "sequence_id",
    "seq_id",
    "protein",
    "protein_id",
    "name",
    "header",
)


def _accession_from_seq_id(seq_id: str) -> str:
    """Extract the UniProt accession from a NovelTree-style sequence ID.

    Common forms:
      - 'Aspergillus-foo_tr|A0A1B2C3D4|A0A1B2C3D4-FOOSP'  → 'A0A1B2C3D4'
      - 'A0A1B2C3D4'                                       → 'A0A1B2C3D4'
    """
    if "|" in seq_id:
        parts = seq_id.split("|")
        if len(parts) >= 2 and parts[1]:
            return parts[1]
    return seq_id.split("_")[-1]


def _property_uri(og: str, *, cfg: Config) -> str:
    """NovelTree property table URI for an OG."""
    return cfg.noveltree_properties_prefix.rstrip("/") + "/" + og + PROPERTY_TABLE_SUFFIX


def load_property_table(og: str, *, cfg: Config) -> pd.DataFrame:
    """Load and clean the NovelTree per-OG property table.

    Returns a DataFrame with a `protein_id` column and numeric feature columns.
    Banned / empty / constant columns are dropped; remaining NaNs filled with
    the per-column median.
    """
    uri = _property_uri(og, cfg=cfg)
    sep = "\t" if uri.endswith(".tsv") else ","
    with bio_io.open_for_read(uri, mode="r") as fh:
        text = fh.read()
    if isinstance(text, bytes):
        text = text.decode("utf-8")
    raw = pd.read_csv(_stdlib_io.StringIO(text), sep=sep)
    df = raw.drop(columns=[c for c in _BANNED_COLUMNS if c in raw.columns])

    # Identify the ID column
    id_col = next((c for c in _ID_COL_CANDIDATES if c in df.columns), None)
    if id_col is not None:
        ids = df[id_col].astype(str).tolist()
        df = df.drop(columns=[id_col])
    elif not pd.api.types.is_integer_dtype(df.index):
        ids = df.index.astype(str).tolist()
    else:
        ids = [f"seq_{i}" for i in range(len(df))]
    df = df.reset_index(drop=True)

    # Numeric only, drop fully-NaN rows/cols, impute remaining NaNs, drop constants
    df = df.select_dtypes(include=["number"])
    df = df.dropna(axis=1, how="all").dropna(axis=0, how="all")
    if df.isna().any().any():
        df = df.fillna(df.median(numeric_only=True))
    non_const = df.std(axis=0) > 0
    df = df.loc[:, non_const]
    ids = [ids[i] for i in df.index]
    df = df.reset_index(drop=True)
    df.insert(0, "protein_id", ids)
    return df


def load_complete_members(og: str, *, cfg: Config) -> set[str] | None:
    """Load the set of domain-complete accessions for an OG, or None if absent."""
    uri = paths.complete_members(og, cfg=cfg)
    if not bio_io.exists(uri):
        return None
    with bio_io.open_for_read(uri, mode="r") as fh:
        text = fh.read()
    if isinstance(text, bytes):
        text = text.decode("utf-8")
    cm = pd.read_csv(_stdlib_io.StringIO(text), sep="\t")
    if "accession" not in cm.columns:
        return None
    return set(cm["accession"].astype(str).tolist())


def _enrich_with_new_features(
    og: str,
    df: pd.DataFrame,
    *,
    cfg: Config,
    with_structure: bool,
    workdir: Path | None,
) -> pd.DataFrame:
    """Add the domain-stage parity features to the whole-protein table so `full`
    mode measures the same biology over whole proteins.

    NovelTree's table already carries the classic ProtParam descriptors, so we
    add only the NEW features: the three sequence features
    (`SEQUENCE_EXTRA_PROPERTIES`) computed from the full-protein sequences, and —
    when `with_structure` — the four structure features
    (`STRUCTURE_PROPERTIES`) computed over the FULL-protein AlphaFold model (the
    "full protein structure" source, vs the sliced-domain PDB used at the domain
    stage). Keyed by accession; members whose sequence/PDB is unavailable get
    NaN (then dropped/imputed by `run_outlier_analysis`). Best-effort: any
    import/S3 failure degrades to NaN columns rather than raising.
    """
    from aspergillus_bioutility.lib import domain_common as ds

    accs = [_accession_from_seq_id(s) for s in df["protein_id"]]

    # --- sequence features from the full-protein sequences ---
    try:
        seqs = ds.load_og_full_sequences(og, cfg=cfg)
    except Exception:  # noqa: BLE001 - FASTA missing/unreadable
        seqs = {}
    seq_feats: dict[str, dict] = {}
    for acc in set(accs):
        s = dp_lib.clean_sequence(seqs.get(acc, ""))
        if len(s) >= dp_lib.MIN_LENGTH:
            seq_feats[acc] = dp_lib.extra_sequence_features(s)
    for col in dp_lib.SEQUENCE_EXTRA_PROPERTIES:
        df[col] = [seq_feats.get(a, {}).get(col, np.nan) for a in accs]

    # --- structure features from the full-protein AlphaFold model ---
    if with_structure and workdir is not None:
        from aspergillus_bioutility.lib import structure_properties as sp

        struct_feats: dict[str, dict] = {}
        for acc in set(accs):
            dest = workdir / f"{acc}.pdb"
            try:
                pdb = ds.download_pdb(acc, dest, cfg=cfg)
            except Exception:  # noqa: BLE001
                pdb = None
            if pdb is not None:
                props = sp.compute_structure_properties(
                    str(pdb),
                    surface_rel_sasa=cfg.analysis.thresholds.surface_rel_sasa,
                    salt_bridge_cutoff=cfg.analysis.thresholds.salt_bridge_cutoff,
                )
                if props is not None:
                    struct_feats[acc] = props
        logger.info(
            "%s: full-protein structure features for %d/%d proteins",
            og,
            len(struct_feats),
            len(set(accs)),
        )
        for col in dp_lib.STRUCTURE_PROPERTIES:
            df[col] = [struct_feats.get(a, {}).get(col, np.nan) for a in accs]
    return df


def _outlier_table_with_consensus(df: pd.DataFrame, *, cfg: Config) -> pd.DataFrame | None:
    """Run `lib.domain_properties.run_outlier_analysis` and recompute a
    Mahalanobis-flag column so the table mirrors the legacy two-method output."""
    result = dp_lib.run_outlier_analysis(df, cfg=cfg, label="whole-protein")
    if result is None:
        return None
    t = result["table"].rename(
        columns={
            "protein_id": "id",
            "flagged": "iso_outlier",
            "maha_outlier_ref": "maha_outlier",
        }
    )
    t["n_methods_flagging"] = t["iso_outlier"].astype(int) + t["maha_outlier"].astype(int)
    return t.sort_values(
        ["n_methods_flagging", "mahalanobis"],
        ascending=False,
    ).reset_index(drop=True)


def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    force: bool = False,
    with_structure: bool = True,
) -> dict:
    """Run whole-protein outlier detection for one OG.

    Writes one per-OG outlier TSV to `paths.properties_outlier_table(og)`. If
    `domain_splitting` outputs exist for this OG, additionally runs a second
    pass restricted to domain-complete members and includes a `complete_only`
    column on the table.

    The NovelTree property table is enriched with the parity features (see
    `_enrich_with_new_features`) so `full` mode measures the same chemistry as
    the domain stage; `with_structure=False` skips the full-protein PDB fetch.
    """
    cfg = cfg if cfg is not None else load_config()
    out_uri = paths.properties_outlier_table(og, cfg=cfg)
    if not force and bio_io.exists(out_uri):
        logger.info("%s: outlier table already exists; skipping", og)
        return {"orthogroup": og, "skipped": True, "paths_written": []}

    min_n = cfg.analysis.filters.min_members.physchem
    df = load_property_table(og, cfg=cfg)
    if len(df) < min_n:
        logger.info("%s: only %d proteins; skipping", og, len(df))
        return {
            "orthogroup": og,
            "n_proteins": len(df),
            "skipped": False,
            "status": "too_few_proteins",
            "paths_written": [],
        }

    struct_tmp = tempfile.TemporaryDirectory(prefix=f"wpprop_{og}_") if with_structure else None
    try:
        df = _enrich_with_new_features(
            og,
            df,
            cfg=cfg,
            with_structure=with_structure,
            workdir=Path(struct_tmp.name) if struct_tmp else None,
        )
        all_table = _outlier_table_with_consensus(df, cfg=cfg)
    finally:
        if struct_tmp is not None:
            struct_tmp.cleanup()
    if all_table is None:
        return {
            "orthogroup": og,
            "n_proteins": len(df),
            "skipped": False,
            "status": "no_outliers_returned",
            "paths_written": [],
        }

    # Optional: complete-members-only pass
    complete = load_complete_members(og, cfg=cfg)
    complete_table = None
    if complete is not None:
        accs = [_accession_from_seq_id(s) for s in df["protein_id"]]
        mask = pd.Series([a in complete for a in accs])
        if int(mask.sum()) >= min_n:
            complete_table = _outlier_table_with_consensus(df[mask].reset_index(drop=True), cfg=cfg)

    # Merge the two passes: tag the per-protein flags from the complete-only run
    out = all_table.copy()
    out["analysis_scope"] = "all"
    if complete_table is not None:
        co = complete_table.copy()
        co["analysis_scope"] = "complete_only"
        out = pd.concat([out, co], ignore_index=True)

    paths_written: list[str] = []
    with bio_io.open_for_write(out_uri, mode="w") as fh:
        out.to_csv(fh, sep="\t", index=False)
    paths_written.append(out_uri)

    n_iso_all = int((all_table["iso_outlier"]).sum())
    n_both_all = int((all_table["n_methods_flagging"] == 2).sum())
    n_iso_complete = int(complete_table["iso_outlier"].sum()) if complete_table is not None else 0

    return {
        "orthogroup": og,
        "n_proteins": int(len(df)),
        "n_complete_members": int(
            0
            if complete is None
            else len(complete & set(_accession_from_seq_id(s) for s in df["protein_id"]))
        ),
        "n_outliers_iso_all": n_iso_all,
        "n_outliers_consensus_all": n_both_all,
        "n_outliers_iso_complete": n_iso_complete,
        "skipped": False,
        "status": "ok",
        "paths_written": paths_written,
    }
