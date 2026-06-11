"""Per-orthogroup domain splitting (TED-only path, no HMM projection, no fold redundancy).

Phase-2.3a port of `notebooks/domain/domain_splitting.ipynb`. Faithfully implements:

  1. Stream the orthogroup's MSA from NovelTree S3 → degap → `{accession: sequence}`.
  2. Skip OGs with fewer than `MIN_MEMBERS_WITH_STRUCTURE` proteins backed by an
     AlphaFold PDB (we can't slice domains we can't see).
  3. Pull each member's TED domain calls from the on-disk lookup pickle.
  4. Resolve nested / contained TED hits per protein (keep larger by default).
  5. KDE-cluster the surviving (start_frac, end_frac) calls across all members
     into positional `putdom1`, `putdom2`, ... clusters.
  6. Write per-cluster FASTA + per-(member, domain) sliced PDBs to S3, and a
     per-OG `domain_lists/<OG>_domains_first_pass.tsv` manifest.

Skipped vs the legacy notebook (will land in 2.3b / 2.3c):
  - Pfam-A fallback when TED finds nothing.
  - HMM projection for members without direct TED calls.
  - TM-align-based fold-redundancy detection and `findom*_copy*` relabeling.
  - The combined per-base-domain FASTA promotion (`putdom*` → `domain*`).
"""

from __future__ import annotations

import io as _stdlib_io
import logging
import pickle
import re
import shutil
import tempfile
from collections import defaultdict
from pathlib import Path

import boto3
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBIO, PDBParser, Select
from scipy.ndimage import label as _nd_label
from scipy.ndimage import maximum_filter

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Tuning knobs (ported from the legacy notebook's config cell)
# ---------------------------------------------------------------------------

MIN_MEMBERS_WITH_STRUCTURE = 3

# TED handling
TED_CONSENSUS_LEVELS: tuple[str, ...] = ("high", "med")
TED_MULTI_SEGMENT_POLICY: str = "collapse"   # drop / explode / collapse
TED_CONTAINMENT_THRESHOLD: float = 0.7
TED_OVERLAP_RESOLUTION: str = "keep_larger"

# KDE-based positional clustering
TED_KDE_BANDWIDTH: float = 0.04
TED_PEAK_PROMINENCE: float = 0.10
TED_PEAK_MIN_SEPARATION: float = 0.08

# Cluster-survival floor
MIN_MEMBER_FRACTION: float = 0.10
MIN_DOMAIN_ABSOLUTE_MEMBERS: int = 3

# TED confidence ordering for tie-breaks
_TED_CONFIDENCE_RANK = {"TED_high": 0, "TED_med": 1, "TED_low": 2}

_PRESENT_GENES_GLOB = "*_present_genes.txt"


# ---------------------------------------------------------------------------
# Reference-data loaders (cached per-process)
# ---------------------------------------------------------------------------

_acc_to_upid_cache: dict[str, str] | None = None
_ted_lookup_cache: dict[str, list[dict]] | None = None


def _clear_caches_for_tests() -> None:
    global _acc_to_upid_cache, _ted_lookup_cache
    _acc_to_upid_cache = None
    _ted_lookup_cache = None


def build_accession_to_upid(present_dir: Path) -> dict[str, str]:
    """Read every `<UPID>_present_genes.txt` and return {accession: UPID}."""
    if not present_dir.exists():
        raise FileNotFoundError(f"present_genes dir does not exist: {present_dir}")
    files = sorted(present_dir.glob(_PRESENT_GENES_GLOB))
    if not files:
        raise FileNotFoundError(f"no *_present_genes.txt files in {present_dir}")
    upid_pat = re.compile(r"^(UP\d+)")
    acc_to_upid: dict[str, str] = {}
    for p in files:
        m = upid_pat.match(p.name)
        if not m:
            continue
        upid = m.group(1)
        for line in p.read_text().splitlines():
            acc = line.strip().split()[0] if line.strip() else ""
            if acc and not acc.startswith("#"):
                acc_to_upid[acc] = upid
    return acc_to_upid


def get_accession_to_upid(cfg: Config) -> dict[str, str]:
    global _acc_to_upid_cache
    if _acc_to_upid_cache is None:
        _acc_to_upid_cache = build_accession_to_upid(cfg.afdb_present_genes_dir)
        logger.info(
            "Loaded %d accession→UPID entries from %s",
            len(_acc_to_upid_cache),
            cfg.afdb_present_genes_dir,
        )
    return _acc_to_upid_cache


def get_ted_lookup(cfg: Config) -> dict[str, list[dict]]:
    """Load the `{accession: [{segments, consensus, start, end, length, chain_length}]}`
    lookup from the configured pickle. Building from the bulk TSV is deferred to 2.3b."""
    global _ted_lookup_cache
    if _ted_lookup_cache is None:
        path = cfg.afdb_ted_lookup_pickle
        if not path.exists():
            raise FileNotFoundError(
                f"TED lookup pickle not found at {path}. "
                "Run domain_splitting once with the legacy notebook to build it, "
                "or wait for the auto-builder in 2.3b."
            )
        with open(path, "rb") as fh:
            _ted_lookup_cache = pickle.load(fh)
        logger.info("Loaded TED lookup: %d accessions from %s", len(_ted_lookup_cache), path)
    return _ted_lookup_cache


# ---------------------------------------------------------------------------
# S3 and MSA helpers
# ---------------------------------------------------------------------------

def _accession_from_record(rec) -> str:
    """`Aspergillus-aculeatus_tr|A0A1L9WTK5|…` → `A0A1L9WTK5`."""
    parts = rec.id.split("|")
    return parts[1] if len(parts) >= 2 else rec.id


def msa_uri_for_orthogroup(og: str, *, cfg: Config) -> str:
    """Find the canonical NovelTree MSA URI for an OG.

    NovelTree filenames are `{og}_<tool>.fa` (e.g. `OG0001778_famsa.fa`); the
    tool suffix isn't part of the OG ID, so we list-and-match.
    """
    prefix = cfg.noveltree_msa_prefix
    names = bio_io.listdir(prefix)
    match = next((n for n in names if n.startswith(f"{og}_") or n.startswith(f"{og}.")), None)
    if match is None:
        # Fall back to the conventional famsa name
        match = f"{og}_famsa.fa"
    return prefix.rstrip("/") + "/" + match


def degap_msa_to_fasta(msa_uri: str, out_path: Path) -> dict[str, str]:
    """Stream an MSA (S3 or local), write a gap-free FASTA, return {accession: seq}."""
    seqs: dict[str, str] = {}
    with bio_io.open_for_read(msa_uri, mode="r") as fh:
        text = fh.read()
        if isinstance(text, bytes):
            text = text.decode("utf-8")
    buf = _stdlib_io.StringIO(text)
    with open(out_path, "w") as f:
        for rec in SeqIO.parse(buf, "fasta"):
            acc = _accession_from_record(rec)
            ungapped = str(rec.seq).replace("-", "").replace(".", "")
            seqs[acc] = ungapped
            f.write(f">{acc}\n{ungapped}\n")
    return seqs


def pdb_s3_key(accession: str, *, cfg: Config) -> str | None:
    """S3 key for an accession's AlphaFold PDB, or None if accession isn't mapped."""
    upid = get_accession_to_upid(cfg).get(accession)
    if upid is None:
        return None
    return f"{cfg.afdb_structures_prefix.rstrip('/')}/{upid}/{accession}.pdb"


def download_pdb(accession: str, dest: Path, *, cfg: Config) -> Path | None:
    """Download an accession's PDB to `dest`. Returns the path or None on failure."""
    key = pdb_s3_key(accession, cfg=cfg)
    if key is None:
        return None
    dest.parent.mkdir(parents=True, exist_ok=True)
    try:
        boto3.client("s3").download_file(cfg.afdb_bucket, key, str(dest))
        return dest
    except Exception as exc:
        logger.warning("PDB download failed for %s (%s): %s", accession, key, exc)
        return None


# ---------------------------------------------------------------------------
# TED domain extraction
# ---------------------------------------------------------------------------

def _max_intersegment_gap(segments: list[tuple[int, int]]) -> int:
    if len(segments) < 2:
        return 0
    ordered = sorted((int(s), int(e)) for s, e in segments)
    return max(ordered[i + 1][0] - ordered[i][1] - 1 for i in range(len(ordered) - 1))


def get_ted_domains_for_orthogroup(seqs: dict[str, str], *, cfg: Config) -> pd.DataFrame:
    """Convert TED lookup hits for this OG's members into the canonical row layout."""
    ted_lookup = get_ted_lookup(cfg)
    rows = []
    n_drop = n_explode = n_collapse = 0
    policy = TED_MULTI_SEGMENT_POLICY
    for acc, seq in seqs.items():
        for ent in ted_lookup.get(acc, []):
            segments = list(ent["segments"])
            is_multi = len(segments) >= 2
            gap = _max_intersegment_gap(segments)

            if is_multi and policy == "drop":
                n_drop += 1
                continue
            if is_multi and policy == "explode":
                n_explode += 1
                for idx, (s, e) in enumerate(segments, start=1):
                    rows.append({
                        "query_name": acc,
                        "target_name": f"TED_{ent['consensus']}",
                        "env_from": s, "env_to": e,
                        "segments": [(s, e)],
                        "is_multi_segment": False, "intersegment_gap": 0,
                        "chain_length": ent["chain_length"],
                        "fasta_length": len(seq),
                        "dom_ievalue": float("nan"),
                        "ted_segment_index": idx,
                    })
                continue
            if is_multi and policy == "collapse":
                n_collapse += 1
            rows.append({
                "query_name": acc,
                "target_name": f"TED_{ent['consensus']}",
                "env_from": ent["start"], "env_to": ent["end"],
                "segments": segments,
                "is_multi_segment": bool(is_multi),
                "intersegment_gap": int(gap),
                "chain_length": ent["chain_length"],
                "fasta_length": len(seq),
                "dom_ievalue": float("nan"),
            })
    if n_drop or n_explode or n_collapse:
        logger.info(
            "TED multi-segment policy=%r: drop=%d explode=%d collapse=%d",
            policy, n_drop, n_explode, n_collapse,
        )
    return pd.DataFrame(rows)


def resolve_ted_overlaps(
    df: pd.DataFrame,
    *,
    containment_threshold: float = TED_CONTAINMENT_THRESHOLD,
    rule: str = TED_OVERLAP_RESOLUTION,
) -> pd.DataFrame:
    """Drop nested / contained TED hits on the same protein.

    Containment fires when `overlap_residues / min(len_a, len_b) >= threshold`.
    Cross-confidence ties always favour the higher-confidence call.
    """
    if df.empty or rule == "none":
        return df
    if rule not in ("keep_larger", "keep_smaller"):
        raise ValueError(f"TED_OVERLAP_RESOLUTION must be keep_larger/keep_smaller/none (got {rule!r})")

    df = df.copy()
    df["_len"] = df["env_to"].astype(int) - df["env_from"].astype(int) + 1
    df["_conf_rank"] = df["target_name"].map(_TED_CONFIDENCE_RANK).fillna(99).astype(int)

    def _segments(row) -> list[tuple[int, int]]:
        segs = row.get("segments")
        if isinstance(segs, (list, tuple)) and segs:
            return [(int(s), int(e)) for s, e in segs]
        return [(int(row["env_from"]), int(row["env_to"]))]

    def _seg_overlap(a, b) -> int:
        tot = 0
        for sa, ea in a:
            for sb, eb in b:
                tot += max(0, min(ea, eb) - max(sa, sb) + 1)
        return tot

    def _seg_len(segs) -> int:
        return sum(e - s + 1 for s, e in segs)

    size_ascending = (rule == "keep_smaller")
    kept_rows = []
    n_dropped = 0
    for _, group in df.groupby("query_name", sort=False):
        ordered = group.sort_values(
            ["_conf_rank", "_len"], ascending=[True, size_ascending], kind="stable",
        )
        kept_segs_lists: list[list[tuple[int, int]]] = []
        for _, row in ordered.iterrows():
            cand = _segments(row)
            cand_len = _seg_len(cand)
            contained = False
            for kept in kept_segs_lists:
                ov = _seg_overlap(cand, kept)
                if ov <= 0:
                    continue
                if ov / min(cand_len, _seg_len(kept)) >= containment_threshold:
                    contained = True
                    break
            if contained:
                n_dropped += 1
                continue
            kept_segs_lists.append(cand)
            kept_rows.append(row)
    if n_dropped:
        logger.info("Dropped %d contained TED hit(s) (rule=%s)", n_dropped, rule)
    if not kept_rows:
        return df.iloc[0:0].drop(columns=["_len", "_conf_rank"], errors="ignore")
    out = pd.DataFrame(kept_rows).drop(columns=["_len", "_conf_rank"])
    return out.sort_values(["query_name", "env_from"]).reset_index(drop=True)


def cluster_ted_domains(df: pd.DataFrame, n_members: int) -> pd.DataFrame:
    """KDE-cluster TED hits across members; survivors get `putdomN` labels."""
    if df.empty:
        out = df.copy()
        out["domain_label"] = []
        return out

    df = df.copy()
    df["start_frac"] = df["env_from"] / df["fasta_length"]
    df["end_frac"] = df["env_to"] / df["fasta_length"]
    df["length_frac"] = df["end_frac"] - df["start_frac"]
    df["midpoint_frac"] = (df["start_frac"] + df["end_frac"]) / 2

    starts = df["start_frac"].to_numpy()
    ends = df["end_frac"].to_numpy()

    grid_size = 200
    grid = np.linspace(0, 1, grid_size)
    bw = TED_KDE_BANDWIDTH
    sg, eg = np.meshgrid(grid, grid, indexing="ij")
    density = np.zeros_like(sg)
    for s, e in zip(starts, ends):
        density += np.exp(-0.5 * (((sg - s) / bw) ** 2 + ((eg - e) / bw) ** 2))
    density /= len(starts) * 2 * np.pi * bw ** 2

    peak_min_sep = max(3, int(TED_PEAK_MIN_SEPARATION * grid_size))
    local_max = maximum_filter(density, size=peak_min_sep)
    threshold = TED_PEAK_PROMINENCE * density.max()
    eps = 1e-12
    is_peak = (np.abs(density - local_max) < eps) & (density > threshold)
    if is_peak.any():
        components, n_comp = _nd_label(is_peak)
        ps, pe = [], []
        for cid in range(1, n_comp + 1):
            ys, xs = np.where(components == cid)
            w = density[ys, xs]
            if w.sum() == 0:
                ps.append(grid[int(ys.mean())])
                pe.append(grid[int(xs.mean())])
            else:
                ps.append(np.average(grid[ys], weights=w))
                pe.append(np.average(grid[xs], weights=w))
        peak_starts = np.asarray(ps)
        peak_ends = np.asarray(pe)
    else:
        peak_starts = np.array([])
        peak_ends = np.array([])

    logger.info(
        "cluster_ted: peaks=%d n_hits=%d density_max=%.3f threshold=%.3f bw=%.3f",
        len(peak_starts), len(df), density.max(), threshold, bw,
    )

    if len(peak_starts) == 0:
        df["cluster"] = 0
    else:
        pts = np.column_stack([starts, ends])
        peaks = np.column_stack([peak_starts, peak_ends])
        dists = np.linalg.norm(pts[:, None, :] - peaks[None, :, :], axis=-1)
        df["cluster"] = dists.argmin(axis=1)

    cluster_stats = (
        df.groupby("cluster")
        .agg(n_members=("query_name", "nunique"), mean_mid=("midpoint_frac", "mean"))
        .sort_values(["n_members", "mean_mid"], ascending=[False, True])
    )
    if n_members > 0:
        cutoff = max(MIN_MEMBER_FRACTION * n_members, MIN_DOMAIN_ABSOLUTE_MEMBERS)
        cluster_stats = cluster_stats[cluster_stats["n_members"] >= cutoff]

    label_map = {c: f"putdom{i+1}" for i, c in enumerate(cluster_stats.index)}
    df = df[df["cluster"].isin(label_map)].copy()
    df["domain_label"] = df["cluster"].map(label_map)
    df["_len"] = df["env_to"] - df["env_from"]
    df = (
        df.sort_values("_len", ascending=False)
        .drop_duplicates(["query_name", "domain_label"], keep="first")
        .drop(columns=["_len"])
    )
    return df.sort_values(["query_name", "env_from"]).reset_index(drop=True)


# ---------------------------------------------------------------------------
# Output writers
# ---------------------------------------------------------------------------

class _DomainSelect(Select):
    """BioPython PDBIO selector that emits only ATOM residues in [start, end] of one chain."""

    def __init__(self, chain_id: str, start: int, end: int):
        self.chain_id = chain_id
        self.start = start
        self.end = end

    def accept_chain(self, chain):
        return chain.id == self.chain_id

    def accept_residue(self, residue):
        hetflag, resseq, _ = residue.get_id()
        if hetflag.strip() != "":
            return False
        return self.start <= resseq <= self.end


def slice_pdb_local(pdb_path: Path, out_path: Path, start: int, end: int) -> bool:
    """Write a PDB containing only residues `start..end` of the first chain.

    Returns True if any ATOM records were emitted; returns False (and deletes
    the empty file) if the slice produced no atoms.
    """
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("s", str(pdb_path))
    model = next(structure.get_models())
    chain_id = next(model.get_chains()).id
    io_writer = PDBIO()
    io_writer.set_structure(structure)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    io_writer.save(str(out_path), _DomainSelect(chain_id, start, end))
    has_atoms = False
    with open(out_path) as f:
        for line in f:
            if line.startswith("ATOM"):
                has_atoms = True
                break
    if not has_atoms:
        out_path.unlink(missing_ok=True)
    return has_atoms


def _putdom_number(label: str) -> int:
    """`putdom3` → 3. Used to map putdomN labels onto our paths.* `domain N` slot."""
    m = re.match(r"^putdom(\d+)$", label)
    if not m:
        raise ValueError(f"unrecognised cluster label {label!r}")
    return int(m.group(1))


def _write_text(uri: str, body: str) -> None:
    with bio_io.open_for_write(uri, mode="w") as fh:
        fh.write(body)


def _upload_local(local: Path, uri: str) -> None:
    with open(local, "rb") as src:
        with bio_io.open_for_write(uri, mode="wb") as dst:
            shutil.copyfileobj(src, dst)


def write_per_cluster_fastas(
    og: str,
    labelled: pd.DataFrame,
    seqs: dict[str, str],
    *,
    cfg: Config,
) -> list[str]:
    """One FASTA per `putdomN` cluster (the first-pass output). Returns list of URIs."""
    written = []
    for label, group in labelled.groupby("domain_label"):
        n = _putdom_number(str(label))
        out_uri = paths.domain_fasta(og, n, cfg=cfg)
        lines = []
        for _, row in group.iterrows():
            acc = row["query_name"]
            seq = seqs.get(acc)
            if seq is None:
                continue
            start, end = int(row["env_from"]), int(row["env_to"])
            sub = seq[start - 1:end]
            pfam = row["target_name"]
            lines.append(f">{acc}|{pfam}|{start}-{end}\n{sub}")
        if lines:
            _write_text(out_uri, "\n".join(lines) + "\n")
            written.append(out_uri)
    return written


def slice_orthogroup_pdbs(
    og: str,
    labelled: pd.DataFrame,
    pdb_workdir: Path,
    *,
    cfg: Config,
) -> tuple[list[dict], list[str]]:
    """For every (member, domain) row, download the full PDB, slice it, upload.

    Returns (records, uris). `records` mirrors the legacy notebook's pdb_records.
    """
    records = []
    uris: list[str] = []
    for acc, gene_df in labelled.groupby("query_name"):
        local_full = download_pdb(acc, pdb_workdir / f"{acc}.pdb", cfg=cfg)
        if local_full is None:
            continue
        for _, row in gene_df.iterrows():
            label = str(row["domain_label"])
            start, end = int(row["env_from"]), int(row["env_to"])
            local_slice = pdb_workdir / f"{og}_{acc}_{label}.pdb"
            ok = slice_pdb_local(local_full, local_slice, start, end)
            if not ok:
                records.append({
                    "orthogroup": og, "query_name": acc, "domain_label": label,
                    "target_name": row["target_name"], "start": start, "end": end,
                    "pdb_path": None,
                })
                continue
            n = _putdom_number(label)
            out_uri = paths.domain_pdb(og, acc, n, cfg=cfg)
            _upload_local(local_slice, out_uri)
            uris.append(out_uri)
            records.append({
                "orthogroup": og, "query_name": acc, "domain_label": label,
                "target_name": row["target_name"], "start": start, "end": end,
                "pdb_path": out_uri,
            })
    return records, uris


def write_domain_manifest(og: str, labelled: pd.DataFrame, *, cfg: Config) -> str:
    """Write the per-OG manifest TSV (one row per (member, domain))."""
    uri = paths.domain_manifest(og, cfg=cfg)
    if labelled.empty:
        _write_text(uri, "# no domains found\n")
        return uri
    df = labelled.copy()
    df["start"] = df["env_from"].astype(int)
    df["end"] = df["env_to"].astype(int)
    df["length"] = df["end"] - df["start"] + 1
    cols = ["query_name", "domain_label", "start", "end", "length", "target_name"]
    if "is_multi_segment" in df.columns:
        df["is_multi_segment"] = df["is_multi_segment"].fillna(False).astype(bool)
        cols.append("is_multi_segment")
    if "intersegment_gap" in df.columns:
        df["intersegment_gap"] = df["intersegment_gap"].fillna(0).astype(int)
        cols.append("intersegment_gap")
    out = df[cols].rename(columns={"query_name": "accession", "target_name": "source"})
    out = out.sort_values(["accession", "start"])
    with bio_io.open_for_write(uri, mode="w") as fh:
        out.to_csv(fh, sep="\t", index=False)
    return uri


# ---------------------------------------------------------------------------
# Per-OG orchestration
# ---------------------------------------------------------------------------

def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    force: bool = False,
) -> dict:
    """TED-only domain split for one OG. Returns a summary dict.

    Writes per-cluster FASTAs (`paths.domain_fasta`), sliced PDBs
    (`paths.domain_pdb`), and a manifest (`paths.domain_manifest`).
    """
    cfg = cfg if cfg is not None else load_config()
    manifest_uri = paths.domain_manifest(og, cfg=cfg)
    if not force and bio_io.exists(manifest_uri):
        logger.info("%s: manifest already exists; skipping", og)
        return {"orthogroup": og, "skipped": True, "paths_written": []}

    with tempfile.TemporaryDirectory(prefix="ab_split_") as td:
        td_path = Path(td)
        ungapped = td_path / f"{og}.ungapped.fasta"
        msa_uri = msa_uri_for_orthogroup(og, cfg=cfg)
        seqs = degap_msa_to_fasta(msa_uri, ungapped)

        # Membership check
        n_with_structure = sum(1 for acc in seqs if pdb_s3_key(acc, cfg=cfg) is not None)
        if n_with_structure < MIN_MEMBERS_WITH_STRUCTURE:
            logger.info("%s: only %d members have a PDB; skipping", og, n_with_structure)
            return {
                "orthogroup": og, "n_members": len(seqs),
                "n_with_structure": n_with_structure,
                "n_clusters": 0, "skipped": False, "status": "skip(too_few_structures)",
                "paths_written": [],
            }

        # Annotate, resolve overlaps, KDE-cluster
        raw = get_ted_domains_for_orthogroup(seqs, cfg=cfg)
        resolved = resolve_ted_overlaps(raw)
        labelled = cluster_ted_domains(resolved, n_members=len(seqs))
        if labelled.empty:
            logger.info("%s: TED produced no surviving clusters", og)
            return {
                "orthogroup": og, "n_members": len(seqs),
                "n_with_structure": n_with_structure,
                "n_clusters": 0, "skipped": False, "status": "no_ted_clusters",
                "paths_written": [],
            }

        # Stamp metadata on every row and write outputs
        labelled = labelled.copy()
        labelled.insert(0, "orthogroup", og)

        paths_written: list[str] = []
        paths_written += write_per_cluster_fastas(og, labelled, seqs, cfg=cfg)
        _, pdb_uris = slice_orthogroup_pdbs(og, labelled, td_path, cfg=cfg)
        paths_written += pdb_uris
        paths_written.append(write_domain_manifest(og, labelled, cfg=cfg))

    return {
        "orthogroup": og,
        "n_members": len(seqs),
        "n_with_structure": n_with_structure,
        "n_clusters": int(labelled["domain_label"].nunique()),
        "n_domain_rows": int(len(labelled)),
        "skipped": False,
        "status": "ok",
        "paths_written": paths_written,
    }
