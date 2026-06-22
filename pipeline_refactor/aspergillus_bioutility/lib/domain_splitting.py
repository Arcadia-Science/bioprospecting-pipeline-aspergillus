"""Per-orthogroup domain splitting (TED + Pfam fallback + HMM projection).

Phase-2.3a/b port of `notebooks/domain/domain_splitting.ipynb`:

  1. Stream the orthogroup's MSA from NovelTree S3 → degap → `{accession: sequence}`.
  2. Skip OGs with fewer than `MIN_MEMBERS_WITH_STRUCTURE` proteins backed by an
     AlphaFold PDB (we can't slice domains we can't see).
  3. Annotate per the TED path: TED lookup → overlap resolution → KDE clustering.
  4. **(2.3b)** If TED found nothing, fall back to Pfam-A via `hmmscan`.
  5. **(2.3b)** HMM-project members without direct calls: build an HMM from each
     cluster's reference subsequences, scan the unannotated members.
  6. Write per-cluster FASTA + per-(member, domain) sliced PDBs to S3, and a
     per-OG `domain_manifest.tsv`.

Deferred to 2.3c:
  - TM-align-based fold-redundancy detection and `findom*_copy*` relabeling.
  - The combined per-base-domain FASTA promotion (`putdom*` → `domain*`).
"""

from __future__ import annotations
import functools
import hashlib
import io as _stdlib_io
import logging
import pickle
import random
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import boto3
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBIO, PDBParser, Select
from scipy.ndimage import label as _nd_label
from scipy.ndimage import maximum_filter

try:
    from tmtools import tm_align
    from tmtools.io import get_residue_data
except ImportError:  # pragma: no cover
    tm_align = None
    get_residue_data = None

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
TED_MULTI_SEGMENT_POLICY: str = "collapse"  # drop / explode / collapse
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

# Pfam fallback knobs
PFAM_FALLBACK_IF_NO_TED: bool = True
USE_PFAM_GATHERING: bool = True
HMMSCAN_EVALUE: float = 1e-3
HMMSCAN_DOM_EVALUE: float = 1e-3
HMMSCAN_CPU: int = 4
OVERLAP_THRESHOLD: float = 0.5
SAME_FAMILY_OVERLAP_THRESHOLD: float = 0.5
TANDEM_COPY_FRACTION: float = 0.5

# HMM projection knobs
HMM_PROJECTION_ENABLED: bool = True
MIN_REFS_FOR_HMM: int = 3
HMM_PROJECT_EVALUE: float = 1e-3
HMM_PROJECT_MIN_COVERAGE: float = 0.5
HMM_PROJECT_MIN_LENGTH_FRAC: float = 0.5
HMM_PROJECT_OVERLAP_THRESHOLD: float = 0.5

# Fold-redundancy detection (TM-align)
FOLD_GROUP_ENABLED: bool = True
FOLD_GROUP_TM_THRESHOLD: float = 0.9
FOLD_GROUP_SAMPLE_SIZE: int = 5
FOLD_GROUP_SAMPLE_SEED: int = 0
MIN_DOMAIN_RESIDUES: int = 20

_BASE_DOMAIN_RE = re.compile(r"^((?:put|fin)?dom(?:ain)?\d+)(?:_copy\d+)?$")

DOMTBL_COLS = [
    "target_name",
    "target_acc",
    "tlen",
    "query_name",
    "query_acc",
    "qlen",
    "full_evalue",
    "full_score",
    "full_bias",
    "dom_num",
    "dom_of",
    "dom_cevalue",
    "dom_ievalue",
    "dom_score",
    "dom_bias",
    "hmm_from",
    "hmm_to",
    "ali_from",
    "ali_to",
    "env_from",
    "env_to",
    "posterior_prob",
    "description",
]


# ---------------------------------------------------------------------------
# Reference-data loaders (cached per-process)
# ---------------------------------------------------------------------------

# Cache keyed by the present_genes directory. Two configs that point at
# different upstream catalogs (e.g. tests vs production) must not share the
# lookup, so we key on the resolved directory rather than seeding a
# process-global singleton from whichever cfg called first. Same pattern as
# `domain_rf._ref_lookup_by_prefix`.
_acc_to_upid_cache_by_dir: dict[str, dict[str, str]] = {}
_ted_lookup_cache: dict[str, list[dict]] | None = None


def _clear_caches_for_tests() -> None:
    global _ted_lookup_cache
    _acc_to_upid_cache_by_dir.clear()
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
    key = str(cfg.afdb_present_genes_dir)
    cached = _acc_to_upid_cache_by_dir.get(key)
    if cached is None:
        cached = build_accession_to_upid(cfg.afdb_present_genes_dir)
        _acc_to_upid_cache_by_dir[key] = cached
        logger.info(
            "Loaded %d accession→UPID entries from %s",
            len(cached),
            cfg.afdb_present_genes_dir,
        )
    return cached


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
    # Per-OG hot path called by every step; the NovelTree prefix is stable
    # across a run, so cache the LIST result. See `io.listdir_cached`.
    names = bio_io.listdir_cached(prefix)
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


@functools.lru_cache(maxsize=1)
def _s3_client():
    """Reuse a single boto3 S3 client across the ~millions of `download_pdb` calls
    a corpus run makes. boto3 clients are thread-safe; forking workers inherit
    None and rebuild lazily."""
    return boto3.client("s3")


def download_pdb(accession: str, dest: Path, *, cfg: Config) -> Path | None:
    """Download an accession's PDB to `dest`. Returns the path or None on failure.

    Narrow exception handling: boto3's `ClientError` covers IAM denied, key
    not found, throttling, transient 5xx, etc. — all legitimate "skip this
    member" outcomes. Anything else (network errors, unexpected boto3 bugs)
    is re-raised so a bad-credentials run fails loud instead of producing
    silently-empty domain sets.
    """
    from botocore.exceptions import BotoCoreError, ClientError

    key = pdb_s3_key(accession, cfg=cfg)
    if key is None:
        return None
    dest.parent.mkdir(parents=True, exist_ok=True)
    try:
        _s3_client().download_file(cfg.afdb_bucket, key, str(dest))
        return dest
    except (ClientError, BotoCoreError) as exc:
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
                    rows.append(
                        {
                            "query_name": acc,
                            "target_name": f"TED_{ent['consensus']}",
                            "env_from": s,
                            "env_to": e,
                            "segments": [(s, e)],
                            "is_multi_segment": False,
                            "intersegment_gap": 0,
                            "chain_length": ent["chain_length"],
                            "fasta_length": len(seq),
                            "dom_ievalue": float("nan"),
                            "ted_segment_index": idx,
                        }
                    )
                continue
            if is_multi and policy == "collapse":
                n_collapse += 1
            rows.append(
                {
                    "query_name": acc,
                    "target_name": f"TED_{ent['consensus']}",
                    "env_from": ent["start"],
                    "env_to": ent["end"],
                    "segments": segments,
                    "is_multi_segment": bool(is_multi),
                    "intersegment_gap": int(gap),
                    "chain_length": ent["chain_length"],
                    "fasta_length": len(seq),
                    "dom_ievalue": float("nan"),
                }
            )
    if n_drop or n_explode or n_collapse:
        logger.info(
            "TED multi-segment policy=%r: drop=%d explode=%d collapse=%d",
            policy,
            n_drop,
            n_explode,
            n_collapse,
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
        raise ValueError(
            f"TED_OVERLAP_RESOLUTION must be keep_larger/keep_smaller/none (got {rule!r})"
        )

    df = df.copy()
    df["_len"] = df["env_to"].astype(int) - df["env_from"].astype(int) + 1
    df["_conf_rank"] = df["target_name"].map(_TED_CONFIDENCE_RANK).fillna(99).astype(int)

    def _segments(row) -> list[tuple[int, int]]:
        segs = row.get("segments")
        if isinstance(segs, list | tuple) and segs:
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

    size_ascending = rule == "keep_smaller"
    kept_rows = []
    n_dropped = 0
    for _, group in df.groupby("query_name", sort=False):
        ordered = group.sort_values(
            ["_conf_rank", "_len"],
            ascending=[True, size_ascending],
            kind="stable",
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
    for s, e in zip(starts, ends, strict=False):
        density += np.exp(-0.5 * (((sg - s) / bw) ** 2 + ((eg - e) / bw) ** 2))
    density /= len(starts) * 2 * np.pi * bw**2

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
        len(peak_starts),
        len(df),
        density.max(),
        threshold,
        bw,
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
            sub = seq[start - 1 : end]
            pfam = row["target_name"]
            lines.append(f">{acc}|{pfam}|{start}-{end}\n{sub}")
        if lines:
            _write_text(out_uri, "\n".join(lines) + "\n")
            written.append(out_uri)
    return written


def slice_pdbs_locally(
    og: str,
    labelled: pd.DataFrame,
    pdb_workdir: Path,
    *,
    cfg: Config,
) -> dict[tuple[str, str], Path]:
    """Slice every (member, domain) PDB to a local tempfile. Returns
    `{(accession, current_label): local_path}`. No S3 uploads; the caller
    decides what to do after fold-redundancy + label promotion."""
    out: dict[tuple[str, str], Path] = {}
    full_pdb_cache: dict[str, Path | None] = {}
    for acc, gene_df in labelled.groupby("query_name"):
        if acc not in full_pdb_cache:
            full_pdb_cache[acc] = download_pdb(acc, pdb_workdir / f"{acc}.pdb", cfg=cfg)
        full = full_pdb_cache[acc]
        if full is None:
            continue
        for _, row in gene_df.iterrows():
            label = str(row["domain_label"])
            start, end = int(row["env_from"]), int(row["env_to"])
            local_slice = pdb_workdir / f"{og}_{acc}_{label}.pdb"
            if slice_pdb_local(full, local_slice, start, end):
                out[(acc, label)] = local_slice
    return out


# Length-window constants — kept in sync with the legacy notebook's globals.
_OUTLIER_SIGMA = 2.0
_OUTLIER_PADDING_RESIDUES = 5
_MIN_N_FOR_SD = 10  # below this, use median + MAD instead of mean + SD
_MAD_SCALE = 1.4826  # makes MAD comparable to SD under normality


def _length_window(lengths: list[int]) -> tuple[float, float, float, float]:
    """Robust inclusion window. Returns (center, scale, low, high).

    n >= MIN_N_FOR_SD: mean ± sigma*SD ± padding.
    n  < MIN_N_FOR_SD: median ± sigma*(MAD*1.4826) ± padding (steadier on tiny
    domain groups where one outlier inflates SD by 3x).
    n == 0 or identical values: scale=0, window collapses to ±padding.
    """
    arr = np.asarray(list(lengths), dtype=float)
    if arr.size == 0:
        return (0.0, 0.0, -_OUTLIER_PADDING_RESIDUES, _OUTLIER_PADDING_RESIDUES)
    if arr.size < _MIN_N_FOR_SD:
        center = float(np.median(arr))
        scale = float(np.median(np.abs(arr - center)) * _MAD_SCALE)
    else:
        center = float(arr.mean())
        scale = float(arr.std(ddof=0))
    half = _OUTLIER_SIGMA * scale + _OUTLIER_PADDING_RESIDUES
    return (center, scale, center - half, center + half)


def write_complete_members(
    og: str,
    labelled: pd.DataFrame,
    *,
    cfg: Config,
    with_pdb: set[str] | None = None,
) -> str:
    """Write the per-OG complete-members TSV (legacy schema).

    A "complete member" is a PDB-having accession that has at least one
    hit *within the length window* for every canonical domain in the OG.
    Length windows are computed per-base from the pooled per-base length
    distribution (see `_length_window` — uses MAD when n < 10).

    Each row carries per-canonical-domain `n_copies / copy_labels / sources /
    coords / lengths` columns — the same schema the legacy notebook produces.
    Multi-value cells are comma-separated to match.

    `with_pdb` should be the set of accessions whose AlphaFold PDB is
    available; if None, recomputes it from `pdb_s3_key(acc)`. Restricting
    to PDB-having members matches the legacy notebook's behaviour and keeps
    `properties_outliers`' complete-subset analysis well-defined.

    Read back by `lib.properties_outliers.load_complete_members` to restrict
    whole-protein outlier analysis to the domain-complete subset.
    """
    uri = paths.complete_members(og, cfg=cfg)
    if labelled.empty:
        _write_text(uri, "orthogroup\taccession\n")
        return uri

    df = labelled.copy()
    df["start"] = df["env_from"].astype(int)
    df["end"] = df["env_to"].astype(int)
    df["domain_length"] = df["end"] - df["start"] + 1
    df["_base"] = df["domain_label"].map(base_domain)

    if with_pdb is None:
        with_pdb = {
            acc for acc in df["query_name"].unique() if pdb_s3_key(acc, cfg=cfg) is not None
        }
    df = df[df["query_name"].isin(with_pdb)]
    if df.empty:
        _write_text(uri, "orthogroup\taccession\n")
        return uri

    canonical = sorted(df["_base"].unique(), key=lambda b: int(b.removeprefix("domain")))

    # Per-base length window + per-base pass-set
    members_per_base: list[set[str]] = []
    for base in canonical:
        dom_rows = df[df["_base"] == base]
        if dom_rows.empty:
            members_per_base.append(set())
            continue
        lengths = dom_rows["domain_length"].to_numpy()
        _center, scale, low, high = _length_window(list(lengths))
        if scale == 0:
            in_window = dom_rows
        else:
            in_window = dom_rows[
                (dom_rows["domain_length"] >= low) & (dom_rows["domain_length"] <= high)
            ]
        members_per_base.append(set(in_window["query_name"]))

    complete = set.intersection(*members_per_base) if members_per_base else set()

    rows = []
    for acc in sorted(complete):
        row: dict = {"orthogroup": og, "accession": acc}
        for base in canonical:
            hits = df[(df["_base"] == base) & (df["query_name"] == acc)].sort_values("env_from")
            if hits.empty:
                continue
            labels = list(hits["domain_label"].astype(str))
            sources = list(hits["target_name"].astype(str))
            coords = [
                f"{int(s)}-{int(e)}" for s, e in zip(hits["env_from"], hits["env_to"], strict=False)
            ]
            lengths = list(hits["domain_length"].astype(int))
            row[f"{base}_n_copies"] = len(hits)
            row[f"{base}_copy_labels"] = ",".join(labels)
            row[f"{base}_sources"] = ",".join(sources)
            row[f"{base}_coords"] = ",".join(coords)
            row[f"{base}_lengths"] = ",".join(map(str, lengths))
        rows.append(row)

    cols = ["orthogroup", "accession"]
    for base in canonical:
        cols += [
            f"{base}_n_copies",
            f"{base}_copy_labels",
            f"{base}_sources",
            f"{base}_coords",
            f"{base}_lengths",
        ]
    out = pd.DataFrame(rows, columns=cols)
    with bio_io.open_for_write(uri, mode="w") as fh:
        out.to_csv(fh, sep="\t", index=False)
    return uri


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
# Pfam fallback (used when TED returns nothing)
# ---------------------------------------------------------------------------


def ensure_pfam_hmm(cfg: Config) -> Path:
    """Return the prepared Pfam-A.hmm path; verify the hmmpress indices exist."""
    hmm = cfg.afdb_pfam_hmm
    if not hmm.exists():
        raise FileNotFoundError(
            f"Pfam-A HMM not found at {hmm}. Download and `hmmpress` it once "
            "before running domain_splitting with Pfam fallback enabled."
        )
    if not hmm.with_suffix(".hmm.h3i").exists():
        logger.info("Pfam-A.hmm at %s is not pressed; running hmmpress…", hmm)
        subprocess.run(["hmmpress", str(hmm)], check=True)
    return hmm


def parse_domtblout(path: Path) -> pd.DataFrame:
    """Parse a HMMER `--domtblout` file into a DataFrame."""
    rows = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip().split(None, len(DOMTBL_COLS) - 1)
            if len(parts) < len(DOMTBL_COLS):
                continue
            rows.append(parts)
    if not rows:
        return pd.DataFrame(columns=DOMTBL_COLS)
    df = pd.DataFrame(rows, columns=DOMTBL_COLS)
    for col in (
        "tlen",
        "qlen",
        "full_evalue",
        "full_score",
        "full_bias",
        "dom_num",
        "dom_of",
        "dom_cevalue",
        "dom_ievalue",
        "dom_score",
        "dom_bias",
        "hmm_from",
        "hmm_to",
        "ali_from",
        "ali_to",
        "env_from",
        "env_to",
        "posterior_prob",
    ):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def run_hmmscan(fasta_path: Path, out_dir: Path, *, cfg: Config) -> pd.DataFrame:
    """Scan a FASTA against Pfam-A. Uses gathering thresholds by default."""
    hmm = ensure_pfam_hmm(cfg)
    domtbl = out_dir / (fasta_path.stem + ".domtbl")
    cmd = [
        "hmmscan",
        "--cpu",
        str(HMMSCAN_CPU),
        "--domtblout",
        str(domtbl),
        "-o",
        "/dev/null",
    ]
    if USE_PFAM_GATHERING:
        cmd.append("--cut_ga")
    else:
        cmd += ["-E", str(HMMSCAN_EVALUE), "--domE", str(HMMSCAN_DOM_EVALUE)]
    cmd += [str(hmm), str(fasta_path)]
    subprocess.run(cmd, check=True)
    return parse_domtblout(domtbl)


def resolve_overlaps(
    df: pd.DataFrame,
    *,
    threshold: float = OVERLAP_THRESHOLD,
    same_family_threshold: float = SAME_FAMILY_OVERLAP_THRESHOLD,
) -> pd.DataFrame:
    """Pfam-style overlap resolution. Walks hits per protein by E-value and drops
    a hit only if it overlaps a kept hit by more than the relevant threshold of
    its own length. Two thresholds so that same-family and different-family
    overlaps can be tuned independently."""
    if df.empty:
        return df
    keep_rows = []
    for _, group in df.sort_values("dom_ievalue").groupby("query_name", sort=False):
        kept: list[tuple[int, int, str]] = []
        for _, row in group.iterrows():
            a, b = int(row["env_from"]), int(row["env_to"])
            length = b - a + 1
            target = row["target_name"]
            too_much = False
            for ka, kb, kt in kept:
                ov = max(0, min(b, kb) - max(a, ka) + 1)
                cutoff = same_family_threshold if kt == target else threshold
                if ov / length > cutoff:
                    too_much = True
                    break
            if not too_much:
                kept.append((a, b, target))
                keep_rows.append(row)
    if not keep_rows:
        return df.iloc[0:0]
    return pd.DataFrame(keep_rows).sort_values(["query_name", "env_from"]).reset_index(drop=True)


def assign_domain_labels(df: pd.DataFrame, n_members: int) -> pd.DataFrame:
    """Order Pfam families by member count (desc, tie-break by mean N-term),
    drop families with too few members, and label tandem-repeat copies as
    `_copyN` when copies appear in ≥ TANDEM_COPY_FRACTION of members."""
    if df.empty:
        out = df.copy()
        out["domain_label"] = []
        return out

    members_with_family = df.groupby("target_name")["query_name"].nunique()
    mean_start = df.groupby("target_name")["env_from"].mean()
    fam_order = pd.DataFrame({"n_members": members_with_family, "mean_start": mean_start})
    fam_order = fam_order.sort_values(["n_members", "mean_start"], ascending=[False, True])

    if n_members > 0:
        cutoff = max(MIN_MEMBER_FRACTION * n_members, MIN_DOMAIN_ABSOLUTE_MEMBERS)
        kept_fams = fam_order[fam_order["n_members"] >= cutoff]
    else:
        kept_fams = fam_order

    base_label_map = {fam: f"putdom{i+1}" for i, fam in enumerate(kept_fams.index)}
    df = df[df["target_name"].isin(base_label_map)].copy()
    if df.empty:
        df["domain_label"] = []
        return df

    copies_per_seq = df.groupby(["target_name", "query_name"]).size()
    is_repeat: dict[str, bool] = {}
    for fam in base_label_map:
        seqs_with_repeats = (copies_per_seq.get(fam, pd.Series(dtype=int)) >= 2).sum()
        is_repeat[fam] = n_members > 0 and seqs_with_repeats / n_members >= TANDEM_COPY_FRACTION

    df = df.sort_values(["query_name", "target_name", "env_from"]).copy()
    labels: list[str | None] = []
    for (_acc, fam), group in df.groupby(["query_name", "target_name"], sort=False):
        base = base_label_map[fam]
        if is_repeat[fam] and len(group) > 1:
            labels.extend(f"{base}_copy{i+1}" for i in range(len(group)))
        elif len(group) > 1:
            best_idx = group["dom_ievalue"].idxmin()
            for idx in group.index:
                labels.append(base if idx == best_idx else None)
        else:
            labels.append(base)
    df["domain_label"] = labels
    df = df[df["domain_label"].notna()].copy()
    return df.sort_values(["query_name", "env_from"]).reset_index(drop=True)


def _normalise_pfam_to_ted_columns(pfam_df: pd.DataFrame, seqs: dict[str, str]) -> pd.DataFrame:
    """Map Pfam-path columns onto the TED-path row layout so downstream code
    (cluster filtering, writers) doesn't care which annotation source we used."""
    if pfam_df.empty:
        return pfam_df
    out = pfam_df.copy()
    out["fasta_length"] = out["query_name"].map(lambda a: len(seqs.get(a, "")))
    out["chain_length"] = out["fasta_length"]
    out["is_multi_segment"] = False
    out["intersegment_gap"] = 0
    out["segments"] = out.apply(lambda r: [(int(r["env_from"]), int(r["env_to"]))], axis=1)
    return out


# ---------------------------------------------------------------------------
# HMM projection
# ---------------------------------------------------------------------------


def _check_projection_tools() -> bool:
    return all(shutil.which(t) is not None for t in ("mafft", "hmmbuild", "hmmsearch"))


def build_domain_hmm(
    og: str,
    label: str,
    ref_subseqs: dict[str, str],
    work_dir: Path,
) -> Path | None:
    """Align reference subsequences with MAFFT and build an HMM with hmmbuild."""
    if len(ref_subseqs) < MIN_REFS_FOR_HMM:
        return None
    work = work_dir / og
    work.mkdir(parents=True, exist_ok=True)
    fa = work / f"{label}_refs.fa"
    aln = work / f"{label}_refs.aln.fa"
    hmm = work / f"{label}.hmm"
    if hmm.exists():
        return hmm
    with open(fa, "w") as f:
        for acc, sub in ref_subseqs.items():
            f.write(f">{acc}\n{sub}\n")
    with open(aln, "w") as out:
        subprocess.run(["mafft", "--auto", "--quiet", str(fa)], check=True, stdout=out)
    subprocess.run(
        ["hmmbuild", "-n", f"{og}_{label}", str(hmm), str(aln)],
        check=True,
        capture_output=True,
    )
    return hmm


def search_hmm_against_candidates(
    hmm_path: Path,
    candidate_seqs: dict[str, str],
    work: Path,
) -> pd.DataFrame:
    """Run hmmsearch and parse the domtblout. Returns one row per domain hit."""
    if not candidate_seqs:
        return pd.DataFrame()
    cand_fa = work / f"{hmm_path.stem}_candidates.fa"
    domtbl = work / f"{hmm_path.stem}_candidates.domtbl"
    with open(cand_fa, "w") as f:
        for acc, seq in candidate_seqs.items():
            f.write(f">{acc}\n{seq}\n")
    subprocess.run(
        [
            "hmmsearch",
            "--domtblout",
            str(domtbl),
            "-o",
            "/dev/null",
            "-E",
            str(HMM_PROJECT_EVALUE),
            "--domE",
            str(HMM_PROJECT_EVALUE),
            str(hmm_path),
            str(cand_fa),
        ],
        check=True,
    )
    rows = []
    with open(domtbl) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip().split(None, 22)
            if len(parts) < 23:
                continue
            try:
                rows.append(
                    {
                        "query_name": parts[0],
                        "hmm_length": int(parts[5]),
                        "dom_ievalue": float(parts[12]),
                        "env_from": int(parts[19]),
                        "env_to": int(parts[20]),
                    }
                )
            except (ValueError, IndexError):
                continue
    return pd.DataFrame(rows)


def filter_projection_hits(
    hits: pd.DataFrame,
    ref_lengths: list[int],
    hmm_length: int,
) -> pd.DataFrame:
    """Apply E-value, HMM-coverage, and length-vs-reference filters."""
    if hits.empty:
        return hits
    median_ref_len = float(np.median(ref_lengths)) if ref_lengths else 0.0
    df = hits.copy()
    df["hit_length"] = df["env_to"] - df["env_from"] + 1
    df["hmm_coverage"] = df["hit_length"] / max(hmm_length, 1)
    df["length_frac_vs_ref"] = df["hit_length"] / median_ref_len if median_ref_len > 0 else 0.0
    keep = (
        (df["dom_ievalue"] <= HMM_PROJECT_EVALUE)
        & (df["hmm_coverage"] >= HMM_PROJECT_MIN_COVERAGE)
        & (df["length_frac_vs_ref"] >= HMM_PROJECT_MIN_LENGTH_FRAC)
    )
    return (
        df[keep]
        .sort_values("dom_ievalue")
        .drop_duplicates(subset=["query_name"], keep="first")
        .reset_index(drop=True)
    )


def project_missing_members(
    og: str,
    labelled: pd.DataFrame,
    seqs: dict[str, str],
    work_dir: Path,
    *,
    cfg: Config,
) -> pd.DataFrame:
    """For each cluster, build an HMM from its direct calls and scan members
    that don't have a direct call yet. Returns rows to append to `labelled`.

    Cross-cluster overlap resolution: a candidate projection is dropped if it
    overlaps either an existing direct call OR a higher-confidence projection
    already accepted on the same member by more than `HMM_PROJECT_OVERLAP_THRESHOLD`.
    """
    if not HMM_PROJECTION_ENABLED or labelled.empty or not _check_projection_tools():
        return pd.DataFrame()

    accs_with_pdb = {acc for acc in seqs if pdb_s3_key(acc, cfg=cfg) is not None}

    def _overlap_frac(a_start, a_end, b_start, b_end):
        a_len = a_end - a_start + 1
        if a_len <= 0:
            return 0.0
        ov = max(0, min(a_end, b_end) - max(a_start, b_start) + 1)
        return ov / a_len

    # Phase 1: gather candidate projections from every cluster
    candidates: list[dict] = []
    for label, dom_df in labelled.groupby("domain_label"):
        ref_accs = set(dom_df["query_name"])
        candidate_accs = accs_with_pdb - ref_accs
        if not candidate_accs:
            continue
        ref_subseqs: dict[str, str] = {}
        ref_lengths: list[int] = []
        for _, row in dom_df.iterrows():
            acc = row["query_name"]
            seq = seqs.get(acc)
            if seq is None:
                continue
            start, end = int(row["env_from"]), int(row["env_to"])
            sub = seq[start - 1 : end]
            if len(sub) >= 20:
                ref_subseqs[acc] = sub
                ref_lengths.append(len(sub))
        if len(ref_subseqs) < MIN_REFS_FOR_HMM:
            continue
        hmm = build_domain_hmm(og, str(label), ref_subseqs, work_dir)
        if hmm is None:
            continue
        hmm_length = 0
        with open(hmm) as fh:
            for line in fh:
                if line.startswith("LENG"):
                    hmm_length = int(line.split()[1])
                    break
        if hmm_length <= 0:
            # No LENG line → hmm_coverage in filter_projection_hits would
            # become `hit_length / 1`, which is always >> HMM_PROJECT_MIN_COVERAGE
            # and silently lets every hit through. Skip projection for this
            # cluster rather than projecting against a malformed HMM.
            logger.warning(
                "%s %s: built HMM has no LENG line (length=0); skipping projection",
                og, label,
            )
            continue
        cand_seqs = {acc: seqs[acc] for acc in candidate_accs if acc in seqs}
        hits = search_hmm_against_candidates(hmm, cand_seqs, work_dir / og)
        kept = filter_projection_hits(hits, ref_lengths, hmm_length)
        base_target = dom_df["target_name"].iloc[0]
        for _, h in kept.iterrows():
            candidates.append(
                {
                    "query_name": h["query_name"],
                    "target_name": f"{base_target}_hmmproj",
                    "env_from": int(h["env_from"]),
                    "env_to": int(h["env_to"]),
                    "dom_ievalue": float(h["dom_ievalue"]),
                    "domain_label": label,
                }
            )

    if not candidates:
        return pd.DataFrame()

    # Phase 2: resolve overlaps across all candidates (per member)
    occupied: dict[str, list[tuple[int, int]]] = {}
    for _, ex in labelled.iterrows():
        occupied.setdefault(ex["query_name"], []).append((int(ex["env_from"]), int(ex["env_to"])))

    cand_df = (
        pd.DataFrame(candidates)
        .sort_values(["dom_ievalue", "domain_label", "query_name", "env_from"])
        .reset_index(drop=True)
    )
    accepted: list[dict] = []
    for _, h in cand_df.iterrows():
        member = h["query_name"]
        hs, he = int(h["env_from"]), int(h["env_to"])
        clash = False
        for es, ee in occupied.get(member, []):
            if _overlap_frac(hs, he, es, ee) > HMM_PROJECT_OVERLAP_THRESHOLD:
                clash = True
                break
        if clash:
            continue
        accepted.append(h.to_dict())
        occupied.setdefault(member, []).append((hs, he))

    if not accepted:
        return pd.DataFrame()
    out = pd.DataFrame(accepted)
    return out[["query_name", "target_name", "env_from", "env_to", "dom_ievalue", "domain_label"]]


# ---------------------------------------------------------------------------
# Fold-redundancy detection (TM-align across cluster representatives)
# ---------------------------------------------------------------------------


def base_domain(label: str) -> str:
    """Strip a trailing `_copyN` from a domain label. Handles every namespace
    the pipeline uses: `putdom3`, `findom3[_copyN]`, `domain3[_copyN]`."""
    m = _BASE_DOMAIN_RE.match(str(label))
    return m.group(1) if m else str(label)


def _promote_findom_to_domain(label: str) -> str:
    """Promote any of `putdomN`, `findomN`, `domainN`, with optional `_copyM`
    suffix, to its reconciled `domainN[_copyM]` form."""
    m = re.match(r"^(?:put|fin)?dom(?:ain)?(\d+)(_copy\d+)?$", str(label))
    if not m:
        return str(label)
    suffix = m.group(2) or ""
    return f"domain{m.group(1)}{suffix}"


def _pairwise_tm(pdb_a: Path, pdb_b: Path) -> float | None:
    """Symmetrised TM-score (mean of chain1/chain2 norms) for two local PDBs.

    Narrow exception handling: the expected failure modes are an empty/
    HETATM-only PDB (StopIteration on first chain) or TM-align rejecting
    the inputs (ValueError from tmtools). Other exceptions (e.g. AttributeError
    from a code bug) are re-raised so genuine regressions don't hide as
    "skipped pair" warnings.
    """
    if tm_align is None or get_residue_data is None:
        return None
    parser = PDBParser(QUIET=True)
    try:
        sa = parser.get_structure("a", str(pdb_a))
        sb = parser.get_structure("b", str(pdb_b))
        coords_a, seq_a = get_residue_data(next(next(sa.get_models()).get_chains()))
        coords_b, seq_b = get_residue_data(next(next(sb.get_models()).get_chains()))
        if len(seq_a) < MIN_DOMAIN_RESIDUES or len(seq_b) < MIN_DOMAIN_RESIDUES:
            return None
        res = tm_align(coords_a, coords_b, seq_a, seq_b)
        return 0.5 * (float(res.tm_norm_chain1) + float(res.tm_norm_chain2))
    except (FileNotFoundError, OSError, StopIteration, ValueError, RuntimeError) as exc:
        logger.warning("TM-align failed for %s vs %s: %s", pdb_a.name, pdb_b.name, exc)
        return None


def compute_cluster_fold_groups(
    og: str,
    labelled: pd.DataFrame,
    pdb_locator: dict[tuple[str, str], Path],
    *,
    tm_threshold: float = FOLD_GROUP_TM_THRESHOLD,
    sample_size: int = FOLD_GROUP_SAMPLE_SIZE,
    sample_seed: int = FOLD_GROUP_SAMPLE_SEED,
) -> dict[str, str]:
    """Sample PDBs from each cluster, run TM-align across clusters, merge
    same-fold clusters into `findomN[_copyM]` labels via union-find.

    `pdb_locator`: `{(accession, putdom_label): local_path_to_sliced_pdb}` — used
    so we don't re-download anything. PDBs missing from this map are skipped.

    Returns `{old_label: new_label}`. If labels[len] < 2, returns identity.
    """
    labels = sorted(labelled["domain_label"].unique())
    if len(labels) < 2 or tm_align is None:
        return {lab: lab for lab in labels}

    seed = int(hashlib.sha1((og + str(sample_seed)).encode("utf-8")).hexdigest()[:12], 16)
    rng = random.Random(seed)

    samples: dict[str, list[Path]] = {}
    for lab in labels:
        members = labelled.loc[labelled["domain_label"] == lab, "query_name"].tolist()
        paths_for_lab = [pdb_locator.get((acc, lab)) for acc in members]
        paths_for_lab = [p for p in paths_for_lab if p is not None and p.exists()]
        if len(paths_for_lab) < 2:
            continue
        samples[lab] = rng.sample(paths_for_lab, min(sample_size, len(paths_for_lab)))
    if len(samples) < 2:
        return {lab: lab for lab in labels}

    sample_labels = sorted(samples.keys())
    medians: dict[tuple[str, str], float] = {}
    for i, a in enumerate(sample_labels):
        for j in range(i + 1, len(sample_labels)):
            b = sample_labels[j]
            tms = []
            for pa in samples[a]:
                for pb in samples[b]:
                    tm = _pairwise_tm(pa, pb)
                    if tm is not None:
                        tms.append(tm)
            if not tms:
                logger.warning(
                    "fold-redundancy %s: every TM-align failed between clusters "
                    "%s and %s (all sampled PDBs too short or unreadable); "
                    "treating as distinct folds.",
                    og,
                    a,
                    b,
                )
                medians[(a, b)] = float("nan")
            else:
                medians[(a, b)] = float(np.median(tms))

    # Union-find on labels with median TM ≥ threshold
    parent = {lab: lab for lab in labels}

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry

    for (a, b), tm in medians.items():
        if not np.isnan(tm) and tm >= tm_threshold:
            union(a, b)

    groups: dict[str, list[str]] = {}
    for lab in labels:
        groups.setdefault(find(lab), []).append(lab)

    def mean_env_from(lab: str) -> float:
        return labelled.loc[labelled["domain_label"] == lab, "env_from"].astype(int).mean()

    group_min_pos = {
        root: min(mean_env_from(lab) for lab in members) for root, members in groups.items()
    }
    sorted_roots = sorted(groups, key=lambda r: group_min_pos[r])

    relabel: dict[str, str] = {}
    for new_idx, root in enumerate(sorted_roots, start=1):
        members = sorted(groups[root], key=mean_env_from)
        if len(members) == 1:
            relabel[members[0]] = f"findom{new_idx}"
        else:
            logger.info(
                "fold-redundancy: %s merged %s into findom%d (threshold=%.2f)",
                og,
                members,
                new_idx,
                tm_threshold,
            )
            for copy_idx, lab in enumerate(members, start=1):
                relabel[lab] = f"findom{new_idx}_copy{copy_idx}"
    return relabel


def resolve_within_member_base_domain_overlaps(
    labelled: pd.DataFrame,
    *,
    containment_threshold: float = TED_CONTAINMENT_THRESHOLD,
    rule: str = TED_OVERLAP_RESOLUTION,
) -> tuple[pd.DataFrame, list[tuple[str, str]]]:
    """After fold-redundancy, drop within-member contained copies of the SAME base.

    Same shape as `resolve_ted_overlaps` but scoped to (member, base) groups.
    Returns the filtered frame and a list of `(accession, dropped_label)` pairs
    so the caller can also delete orphan sliced PDBs.
    """
    if labelled.empty or rule == "none":
        return labelled, []
    if rule not in ("keep_larger", "keep_smaller"):
        raise ValueError(f"rule must be keep_larger / keep_smaller / none (got {rule!r})")

    df = labelled.copy()
    df["_len"] = df["env_to"].astype(int) - df["env_from"].astype(int) + 1
    df["_base"] = df["domain_label"].map(base_domain)
    size_ascending = rule == "keep_smaller"

    kept_idx: list = []
    dropped: list[tuple[str, str]] = []
    for (_member, _base), group in df.groupby(["query_name", "_base"], sort=False):
        if len(group) == 1:
            kept_idx.extend(group.index.tolist())
            continue
        ordered = group.sort_values("_len", ascending=size_ascending, kind="stable")
        kept_intervals: list[tuple[int, int]] = []
        for idx, row in ordered.iterrows():
            a, b = int(row["env_from"]), int(row["env_to"])
            length = b - a + 1
            contained = False
            for ka, kb in kept_intervals:
                ov = max(0, min(b, kb) - max(a, ka) + 1)
                if ov > 0 and ov / min(length, kb - ka + 1) >= containment_threshold:
                    contained = True
                    break
            if contained:
                dropped.append((row["query_name"], str(row["domain_label"])))
                continue
            kept_intervals.append((a, b))
            kept_idx.append(idx)
    out = df.loc[kept_idx].drop(columns=["_len", "_base"])
    if dropped:
        logger.info("within-member-overlap: dropped %d contained same-base copy(ies)", len(dropped))
    return out.sort_values(["query_name", "env_from"]).reset_index(drop=True), dropped


def write_combined_domain_fastas(
    og: str,
    df: pd.DataFrame,
    seqs: dict[str, str],
    *,
    cfg: Config,
) -> tuple[list[str], dict[str, str]]:
    """Write one combined FASTA per BASE domain (pooling copies). Headers
    carry the promoted `domainN[_copyM]` label. Returns:
      * list of S3 URIs written
      * `{findom_label: domain_label}` promotion map for the caller to apply
        to the in-memory frame.
    """
    if df.empty:
        return [], {}

    work = df.copy()
    work["_findom_base"] = work["domain_label"].map(base_domain)
    work["_domain_label"] = work["domain_label"].map(_promote_findom_to_domain)
    work["_domain_base"] = work["_domain_label"].map(base_domain)

    promote = {
        str(old): str(new)
        for old, new in zip(work["domain_label"], work["_domain_label"], strict=False)
    }
    written: list[str] = []
    for dom_base, group in work.groupby("_domain_base"):
        # dom_base is like "domain3"; extract the int for paths.domain_fasta.
        # Use a strict match (not re.sub of digit-extraction) so any regression
        # that produces e.g. "domain3_copy2" or "putdomN" past the promotion
        # pipeline fails loudly instead of silently extracting "32".
        m = re.match(r"^domain(\d+)$", str(dom_base))
        if m is None:
            raise ValueError(
                f"expected domain label of the form 'domainN' after promotion, "
                f"got {dom_base!r} for OG {og}"
            )
        n = int(m.group(1))
        uri = paths.domain_fasta(og, n, cfg=cfg)
        lines = []
        for _, row in group.sort_values(["_domain_label", "query_name", "env_from"]).iterrows():
            acc = row["query_name"]
            seq = seqs.get(acc)
            if seq is None:
                continue
            start, end = int(row["env_from"]), int(row["env_to"])
            sub = seq[start - 1 : end]
            if not sub:
                continue
            copy_label = str(row["_domain_label"])
            target = str(row["target_name"])
            lines.append(f">{acc}|{copy_label}|{target}|{start}-{end}\n{sub}")
        if lines:
            _write_text(uri, "\n".join(lines) + "\n")
            written.append(uri)
    return written, promote


# ---------------------------------------------------------------------------
# Per-OG orchestration
# ---------------------------------------------------------------------------


def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    force: bool = False,
    source: str = "ted",
    pfam_fallback: bool = PFAM_FALLBACK_IF_NO_TED,
    enable_projection: bool = HMM_PROJECTION_ENABLED,
    enable_fold_grouping: bool = FOLD_GROUP_ENABLED,
) -> dict:
    """TED + Pfam fallback + HMM projection for one OG.

    `source`: ``"ted"`` (default) or ``"pfam"`` to start with the Pfam path.
    """
    cfg = cfg if cfg is not None else load_config()
    manifest_uri = paths.domain_manifest(og, cfg=cfg)
    if not force and bio_io.exists(manifest_uri):
        # Reconstruct summary stats from the existing manifest. Returning
        # `{orthogroup, skipped, paths_written}` would leave the local
        # `domain_index.csv` aggregate with NaN n_clusters / n_domain_rows
        # for this OG, which crashes the figures notebook's int(n_clusters).
        # Reading the manifest is cheap (one small S3 GET per OG).
        logger.info("%s: manifest already exists; rebuilding summary from S3", og)
        with bio_io.open_for_read(manifest_uri, mode="r") as fh:
            manifest = pd.read_csv(fh, sep="\t")
        # `write_domain_manifest` renames `query_name` -> `accession`; tolerate
        # either so this still works on manifests written by older code paths.
        member_col = "accession" if "accession" in manifest.columns else "query_name"
        n_members = (
            int(manifest[member_col].nunique()) if member_col in manifest.columns else 0
        )
        n_domain_rows = int(len(manifest))
        if "domain_label" in manifest.columns and not manifest.empty:
            n_clusters = int(manifest["domain_label"].astype(str).map(base_domain).nunique())
        else:
            n_clusters = 0
        return {
            "orthogroup": og,
            "n_members": n_members,
            "n_clusters": n_clusters,
            "n_domain_rows": n_domain_rows,
            "skipped": True,
            "status": "already_done",
            "paths_written": [],
        }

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
                "orthogroup": og,
                "n_members": len(seqs),
                "n_with_structure": n_with_structure,
                "n_clusters": 0,
                "skipped": False,
                "status": "skip(too_few_structures)",
                "paths_written": [],
            }

        used_source = source
        if source == "pfam":
            raw_pfam = run_hmmscan(ungapped, td_path, cfg=cfg)
            resolved = resolve_overlaps(raw_pfam)
            labelled = assign_domain_labels(resolved, n_members=len(seqs))
            labelled = _normalise_pfam_to_ted_columns(labelled, seqs)
        else:
            raw = get_ted_domains_for_orthogroup(seqs, cfg=cfg)
            resolved = resolve_ted_overlaps(raw)
            labelled = cluster_ted_domains(resolved, n_members=len(seqs))
            if labelled.empty and pfam_fallback:
                logger.info("%s: TED found no clusters; trying Pfam-A fallback…", og)
                raw_pfam = run_hmmscan(ungapped, td_path, cfg=cfg)
                resolved_pfam = resolve_overlaps(raw_pfam)
                labelled = assign_domain_labels(resolved_pfam, n_members=len(seqs))
                labelled = _normalise_pfam_to_ted_columns(labelled, seqs)
                used_source = "pfam_fallback"

        if labelled.empty:
            logger.info(
                "%s: no clusters from %s%s",
                og,
                source,
                " (Pfam fallback also empty)" if pfam_fallback and source == "ted" else "",
            )
            return {
                "orthogroup": og,
                "n_members": len(seqs),
                "n_with_structure": n_with_structure,
                "n_clusters": 0,
                "skipped": False,
                "status": "no_clusters",
                "paths_written": [],
            }

        # HMM projection — recover members without direct calls
        n_projected = 0
        if enable_projection:
            proj_dir = td_path / "hmm_projection"
            proj_dir.mkdir(parents=True, exist_ok=True)
            projected = project_missing_members(og, labelled, seqs, proj_dir, cfg=cfg)
            if not projected.empty:
                logger.info("%s: HMM projection recovered %d hit(s)", og, len(projected))
                n_projected = len(projected)
                # Carry through the QC columns (projection rows don't have them)
                for col, default in (
                    ("segments", None),
                    ("is_multi_segment", False),
                    ("intersegment_gap", 0),
                    ("chain_length", float("nan")),
                    ("fasta_length", float("nan")),
                ):
                    if col not in projected.columns:
                        projected[col] = default
                projected["fasta_length"] = projected["query_name"].map(
                    lambda a: len(seqs.get(a, ""))
                )
                labelled = (
                    pd.concat([labelled, projected], ignore_index=True)
                    .sort_values(["query_name", "env_from"])
                    .reset_index(drop=True)
                )

        # Slice PDBs locally (don't upload yet — labels may change after
        # fold-redundancy detection).
        labelled = labelled.copy()
        labelled.insert(0, "orthogroup", og)
        local_slices = slice_pdbs_locally(og, labelled, td_path, cfg=cfg)

        # Fold-redundancy detection: TM-align across cluster representatives
        n_merged_groups = 0
        if enable_fold_grouping and labelled["domain_label"].nunique() > 1 and tm_align is not None:
            relabel = compute_cluster_fold_groups(og, labelled, local_slices)
            if any(old != new for old, new in relabel.items()):
                n_merged_groups = sum(1 for v in set(relabel.values()) if "_copy" in v)
                # Apply relabel both in-memory and on the local slice paths
                labelled["domain_label"] = labelled["domain_label"].map(
                    lambda lab: relabel.get(str(lab), str(lab))
                )
                new_slices: dict[tuple[str, str], Path] = {}
                for (acc, old), p in local_slices.items():
                    new_label = relabel.get(old, old)
                    new_slices[(acc, new_label)] = p
                local_slices = new_slices

        # Within-member same-base overlap cleanup
        labelled, dropped_pairs = resolve_within_member_base_domain_overlaps(labelled)
        for acc, dropped_label in dropped_pairs:
            local_slices.pop((acc, dropped_label), None)

        # Promote findomN[_copyM] (or surviving putdomN) to canonical domainN[_copyM]
        labelled["domain_label"] = labelled["domain_label"].map(_promote_findom_to_domain)
        local_slices = {
            (acc, _promote_findom_to_domain(lbl)): p for (acc, lbl), p in local_slices.items()
        }

        # ---- Write final outputs to S3 ----
        paths_written: list[str] = []
        combined_uris, _ = write_combined_domain_fastas(og, labelled, seqs, cfg=cfg)
        paths_written += combined_uris

        # Upload PDBs with their final per-(member, copy) labels
        for (acc, label), local_path in local_slices.items():
            uri = paths.domain_pdb(og, acc, label, cfg=cfg)
            _upload_local(local_path, uri)
            paths_written.append(uri)

        # `complete_members` is written BEFORE the manifest so that the manifest
        # acts as an end-of-OG sentinel: skip-if-done at line 1347 tests for it,
        # so a crash before this point leaves the manifest absent and the next
        # run will pick the OG up from scratch. See 1.2 in the audit.
        with_pdb = {acc for (acc, _) in local_slices.keys()}
        paths_written.append(write_complete_members(og, labelled, cfg=cfg, with_pdb=with_pdb))
        paths_written.append(write_domain_manifest(og, labelled, cfg=cfg))

    return {
        "orthogroup": og,
        "n_members": len(seqs),
        "n_with_structure": n_with_structure,
        "n_clusters": int(labelled["domain_label"].map(base_domain).nunique()),
        "n_domain_rows": int(len(labelled)),
        "n_projected": n_projected,
        "n_merged_copy_groups": n_merged_groups,
        "annotation_source": used_source,
        "skipped": False,
        "status": "ok",
        "paths_written": paths_written,
    }
