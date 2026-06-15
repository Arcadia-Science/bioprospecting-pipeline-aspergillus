"""Post-pipeline triage: rank per-modality outliers, flag cross-modality candidates,
annotate with UniProt gene names.

Runs after the per-modality steps have written their summaries + per-OG artifacts.
No external bioinformatics tools needed — just pandas + a UniProt REST lookup.

Modalities (all per-(OG, parent_protein) where possible):

  1. Physchem peripherality — `paths.physchem_peripherality(og)` from S3.
     One z-score per protein, computed from per-domain IsolationForest scores.

  2. Robinson-Foulds discordance — `paths.domain_rf_combined_local()`.
     Per (OG, domain) topological disagreement with the parent OG tree.
     A protein "gets flagged" if its containing OG has any domain with high
     norm_rf (a coarse but useful first-cut signal).

The cross-modality table is the high-signal output: proteins flagged by ≥2
independent modalities, sorted by total evidence. That's the shortlist
to hand to a collaborator.

UniProt annotation: `gene_primary`, `protein_name`, `organism` are pulled
from `rest.uniprot.org` in a single batched call and cached on disk so
re-runs are free.
"""

from __future__ import annotations
import json
import logging
import time
from collections.abc import Iterable
from pathlib import Path

import pandas as pd
import requests

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Tuning knobs
# ---------------------------------------------------------------------------

#: |z| above which a protein is considered a physchem outlier.
DEFAULT_PHYSCHEM_Z_THRESHOLD = 2.0

#: normalised Robinson-Foulds distance above which a (OG, domain) is "discordant".
DEFAULT_RF_THRESHOLD = 0.5

#: Top-N kept per modality table (the cross-modality joins across these).
DEFAULT_TOP_N = 500

#: UniProt batch size. The REST API supports up to ~500 OR-clauses per query,
#: but URL length grows with the OR list — 200 is a safer per-request size.
_UNIPROT_BATCH = 200
_UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"
_UNIPROT_FIELDS = "accession,gene_primary,gene_names,protein_name,organism_name"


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


def physchem_top(
    cfg: Config,
    *,
    n_top: int = DEFAULT_TOP_N,
    z_threshold: float = DEFAULT_PHYSCHEM_Z_THRESHOLD,
) -> pd.DataFrame:
    """Aggregate per-OG physchem peripherality → one row per parent protein.

    Looks at every OG that flagged at least one protein (per the local
    consensus summary), pulls its `physchem_peripherality.csv` from S3,
    concatenates, ranks by |z|, takes the top N.
    """
    consensus = _read_csv_uri(str(paths.domain_consensus_outliers_local(cfg=cfg)))
    if consensus.empty:
        logger.warning("No domain_consensus_outliers.csv found — has the pipeline run yet?")
        return pd.DataFrame()

    # Only fetch per-OG tables for OGs with at least one flagged protein.
    # Use n_parent_proteins_flagged > 0; treat NaN (e.g. errored OGs) as 0.
    if "n_parent_proteins_flagged" in consensus.columns:
        flagged = consensus["n_parent_proteins_flagged"].fillna(0)
        candidate_ogs = consensus.loc[flagged > 0, "orthogroup"].dropna().unique().tolist()
    else:
        candidate_ogs = consensus["orthogroup"].dropna().unique().tolist()

    logger.info("physchem_top: fetching peripherality CSVs for %d OG(s)", len(candidate_ogs))
    rows: list[pd.DataFrame] = []
    for og in candidate_ogs:
        df = _read_csv_uri(paths.physchem_peripherality(og, cfg=cfg))
        if not df.empty:
            rows.append(df)
    if not rows:
        logger.warning("physchem_top: every per-OG peripherality CSV was empty")
        return pd.DataFrame()

    combined = pd.concat(rows, ignore_index=True)
    combined["is_physchem_outlier"] = combined["physchem_peripherality_z"].abs() >= z_threshold
    # Rank by z desc; ties broken by domain-poor first (sparser support = more interesting).
    combined = (
        combined.sort_values(
            by=["physchem_peripherality_z", "is_domain_poor"],
            ascending=[False, False],
            na_position="last",
        )
        .head(n_top)
        .reset_index(drop=True)
    )
    combined = combined.rename(columns={"physchem_peripherality_z": "physchem_z"})
    return combined


def rf_top(
    cfg: Config,
    *,
    n_top: int = DEFAULT_TOP_N,
    rf_threshold: float = DEFAULT_RF_THRESHOLD,
    min_shared_leaves: int = 8,
) -> pd.DataFrame:
    """Rank per-(OG, domain) by norm_rf descending. Filters out non-ok statuses
    and tiny domain trees (< `min_shared_leaves` shared leaves vs the OG tree —
    those RF values aren't statistically meaningful)."""
    rf = _read_csv_uri(str(paths.domain_rf_combined_local(cfg=cfg)))
    if rf.empty:
        logger.warning("No domain_vs_og_rf.csv found")
        return pd.DataFrame()

    if "status" in rf.columns:
        rf = rf[rf["status"] == "ok"]
    if "n_shared" in rf.columns:
        rf = rf[rf["n_shared"].fillna(0) >= min_shared_leaves]
    rf = rf.copy()
    rf["is_rf_outlier"] = rf["norm_rf"].fillna(0) >= rf_threshold
    return (
        rf.sort_values("norm_rf", ascending=False, na_position="last")
        .head(n_top)
        .reset_index(drop=True)
    )


# ---------------------------------------------------------------------------
# Cross-modality
# ---------------------------------------------------------------------------


def cross_modality(
    physchem: pd.DataFrame,
    rf: pd.DataFrame,
    *,
    rf_threshold: float = DEFAULT_RF_THRESHOLD,
) -> pd.DataFrame:
    """Per-protein view across both modalities. One row per (OG, parent_protein).

    A protein "RF-flagged" means its containing OG has *any* domain whose
    norm_rf clears `rf_threshold`. That's a coarse first-cut — drill into
    `rf_top` to see which specific domain.

    Output is sorted by `n_modalities_flagging` desc, then by `physchem_z` desc.
    """
    if physchem.empty:
        return pd.DataFrame()

    cols = [
        "orthogroup",
        "parent_protein",
        "physchem_z",
        "n_domains_scored",
        "is_domain_poor",
        "is_physchem_outlier",
    ]
    out = physchem[[c for c in cols if c in physchem.columns]].copy()

    # Per-OG max norm_rf across all its domains
    if rf.empty:
        out["max_rf_norm"] = 0.0
        out["is_rf_outlier"] = False
    else:
        # `rf` here might already be filtered/topped — use the *raw* domain_rf
        # summary so we don't miss discordant domains outside the top-N.
        # NB: caller passes the post-top_N table; for cross-modality we want
        # the full set, so callers should pass the unfiltered frame. We accept
        # what's given and document the caveat below.
        rf_per_og = (
            rf.groupby("orthogroup", as_index=False)["norm_rf"]
            .max()
            .rename(columns={"norm_rf": "max_rf_norm"})
        )
        rf_per_og["is_rf_outlier"] = rf_per_og["max_rf_norm"].fillna(0) >= rf_threshold
        out = out.merge(rf_per_og, on="orthogroup", how="left")
        out["max_rf_norm"] = out["max_rf_norm"].fillna(0.0)
        out["is_rf_outlier"] = out["is_rf_outlier"].fillna(False).astype(bool)

    # Defensive .fillna(False) before .astype(int): if a future change makes
    # either column NaN-able (e.g. an outer-join introducing NaN bools), pandas
    # would raise IntCastingNaNError on the cast. Cheap insurance.
    out["n_modalities_flagging"] = (
        out["is_physchem_outlier"].fillna(False).astype(int)
        + out["is_rf_outlier"].fillna(False).astype(int)
    )

    return out.sort_values(
        by=["n_modalities_flagging", "physchem_z"],
        ascending=[False, False],
        na_position="last",
    ).reset_index(drop=True)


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
    for line in lines[1:]:
        cols = line.split("\t")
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
                i, i + len(chunk), exc,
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

    # Cache real-misses (accession was attempted but UniProt didn't return it)
    # as empty strings; leave failed-batch accessions alone so they retry.
    for a in successfully_attempted:
        cached.setdefault(
            a, {"gene_primary": "", "gene_names": "", "protein_name": "", "organism": ""}
        )

    # Atomic write: tmp + rename so a crash mid-write doesn't leave a corrupt
    # JSON that the next run would discard.
    tmp_path = cache_path.with_suffix(cache_path.suffix + ".partial")
    tmp_path.write_text(json.dumps(cached, indent=2, sort_keys=True))
    tmp_path.replace(cache_path)
    return cached


def annotate_with_gene_names(
    df: pd.DataFrame,
    *,
    cfg: Config,
    accession_col: str = "parent_protein",
    refresh: bool = False,
) -> pd.DataFrame:
    """Add `gene_primary`, `protein_name`, `organism` columns to a triage table.

    Always returns a frame with those three columns present (empty strings on
    miss) so downstream consumers can rely on the schema even when the
    accession column is missing, the frame is empty, or UniProt is down.
    """
    out = df.copy()
    # Guarantee the gene-annotation columns exist, even on empty input / missing
    # accession column / UniProt outage. Downstream code can rely on the schema.
    for col in ("gene_primary", "protein_name", "organism"):
        if col not in out.columns:
            out[col] = ""
    if out.empty or accession_col not in out.columns:
        return out

    accessions = out[accession_col].dropna().unique().tolist()
    try:
        gene_map = fetch_uniprot_gene_names(accessions, cfg=cfg, refresh=refresh)
    except Exception as exc:  # noqa: BLE001 — annotation is best-effort
        logger.warning("UniProt lookup failed entirely (%s); annotation skipped", exc)
        gene_map = {}

    out["gene_primary"] = out[accession_col].map(
        lambda a: gene_map.get(a, {}).get("gene_primary", "")
    )
    out["protein_name"] = out[accession_col].map(
        lambda a: gene_map.get(a, {}).get("protein_name", "")
    )
    out["organism"] = out[accession_col].map(lambda a: gene_map.get(a, {}).get("organism", ""))
    # Move the human-readable columns next to the accession for legibility.
    front = [accession_col, "gene_primary", "protein_name", "organism"]
    rest = [c for c in out.columns if c not in front]
    return out[front + rest]


# ---------------------------------------------------------------------------
# Top-level
# ---------------------------------------------------------------------------


def triage(
    cfg: Config,
    *,
    n_top: int = DEFAULT_TOP_N,
    physchem_z_threshold: float = DEFAULT_PHYSCHEM_Z_THRESHOLD,
    rf_threshold: float = DEFAULT_RF_THRESHOLD,
    skip_gene_lookup: bool = False,
    refresh_genes: bool = False,
) -> dict[str, Path]:
    """Run the full triage pass. Returns a dict mapping output name → local Path.

    Writes:
      * `physchem_top.csv`    one row per parent protein, ranked by physchem z
      * `rf_top.csv`          one row per (OG, domain), ranked by norm_rf
      * `cross_modality.csv`  per (OG, protein) with flags from both modalities
      * `summary.txt`         counts + thresholds used
    """
    out_dir = paths.triage_dir(cfg=cfg)
    out_dir.mkdir(parents=True, exist_ok=True)

    # Per-modality top-N tables
    physchem = physchem_top(cfg, n_top=n_top, z_threshold=physchem_z_threshold)
    rf = rf_top(cfg, n_top=n_top, rf_threshold=rf_threshold)

    # Cross-modality uses the UNTOPPED RF set so we don't miss high-RF domains
    # outside the per-modality top-N — read it fresh.
    rf_full = _read_csv_uri(str(paths.domain_rf_combined_local(cfg=cfg)))
    cross = cross_modality(physchem, rf_full, rf_threshold=rf_threshold)

    # Annotate with gene names (best-effort)
    if not skip_gene_lookup:
        physchem = annotate_with_gene_names(physchem, cfg=cfg, refresh=refresh_genes)
        cross = annotate_with_gene_names(cross, cfg=cfg, refresh=refresh_genes)

    # Write outputs
    out_paths = {
        "physchem_top": paths.triage_physchem_top_local(cfg=cfg),
        "rf_top": paths.triage_rf_top_local(cfg=cfg),
        "cross_modality": paths.triage_cross_modality_local(cfg=cfg),
        "summary": paths.triage_summary_local(cfg=cfg),
    }
    physchem.to_csv(out_paths["physchem_top"], index=False)
    rf.to_csv(out_paths["rf_top"], index=False)
    cross.to_csv(out_paths["cross_modality"], index=False)

    # Human-readable summary
    n_phys_outlier = (
        int(physchem.get("is_physchem_outlier", pd.Series(dtype=bool)).sum())
        if not physchem.empty
        else 0
    )
    n_rf_outlier = int(rf.get("is_rf_outlier", pd.Series(dtype=bool)).sum()) if not rf.empty else 0
    n_cross = (
        int((cross.get("n_modalities_flagging", pd.Series(dtype=int)) >= 2).sum())
        if not cross.empty
        else 0
    )
    lines = [
        f"Triage run summary  ({pd.Timestamp.now(tz='UTC'):%Y-%m-%d %H:%M:%S UTC})",
        f"  physchem outliers (|z| >= {physchem_z_threshold}):  {n_phys_outlier}",
        f"  RF discordant domains (norm_rf >= {rf_threshold}):  {n_rf_outlier}",
        f"  CROSS-MODALITY (>=2 modalities flagging):           {n_cross}",
        f"  per-modality top-N kept:                            {n_top}",
        "",
        f"Outputs at {out_dir}:",
        *(f"  - {p.name}" for p in out_paths.values() if p.name != "summary.txt"),
    ]
    out_paths["summary"].write_text("\n".join(lines) + "\n")
    logger.info("Triage complete. %s", out_paths["summary"])
    return out_paths
