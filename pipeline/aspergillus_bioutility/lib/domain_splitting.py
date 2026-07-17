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
import math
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

# Consensus-architecture reconciliation. TED parses each AlphaFold model
# independently and sometimes over-splits one (bilobed / discontiguous) domain
# into two in a low-confidence minority of an orthogroup's members, while the
# high-confidence majority keeps it as a single domain — so structurally
# identical members get inconsistent domain counts. We collapse a secondary
# domain cluster into the domain that contains it when it is (a) a MINORITY of
# the OG, (b) ENVELOPE-NESTED inside another domain in most members that carry
# it, and (c) predominantly LOW-confidence. Each guard protects a real
# architecture: genuine multi-domain families are not a minority; genuine
# adjacent domains are side-by-side (not nested); genuine inserted domains that
# TED is sure about are high-confidence.
RECONCILE_ARCHITECTURE: bool = True
RECONCILE_NESTING_THRESHOLD: float = 0.8  # envelope containment to call "nested"
RECONCILE_NESTING_MEMBER_FRACTION: float = 0.8  # frac of the cluster's members nested
RECONCILE_MINORITY_FRACTION: float = 0.5  # collapse only if present in < this frac of OG
RECONCILE_LOW_CONF_FRACTION: float = 0.5  # >= this frac of cluster hits low-confidence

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
#: Also HMM-project domains onto members that have NO AlphaFold model
#: (structureless taxa — e.g. a genome with no UniProt reference proteome, or one
#: whose models aren't in the AFDB set). Projection is sequence-only, so these
#: members can still be placed and flow into the SEQUENCE modalities (physchem,
#: patristic); they carry no PDB so the structural axis skips them. Default ON:
#: silently dropping whole taxa from every modality is the worse failure mode.
PROJECT_TO_STRUCTURELESS: bool = True
MIN_REFS_FOR_HMM: int = 3
HMM_PROJECT_EVALUE: float = 1e-3
HMM_PROJECT_MIN_COVERAGE: float = 0.5
HMM_PROJECT_MIN_LENGTH_FRAC: float = 0.5
HMM_PROJECT_OVERLAP_THRESHOLD: float = 0.5

# Fold-redundancy detection (TM-align)
FOLD_GROUP_ENABLED: bool = True
FOLD_GROUP_TM_THRESHOLD: float = 0.9
# Number of PDBs sampled per cluster for fold-redundancy detection. 10 gives
# 10*9/2 = 45 within-cluster pairs and 10*10 = 100 cross-cluster pairs per
# pair — enough to detect bimodal within-cluster TM distributions cleanly
# (via the KDE + peak-finding detector in scripts/ab_fold_redundancy.py).
# At N=5 (the prior value) we had only 10 within-pairs, requiring a tight
# KDE bandwidth and producing noisy mode estimates. ~4× more TM-aligns per
# cluster pair vs N=5 — ~30-60 s extra per OG.
FOLD_GROUP_SAMPLE_SIZE: int = 10
FOLD_GROUP_SAMPLE_SEED: int = 0

# ----- Within-cluster multimodality (sub-cluster) detection knobs -----
# These power BOTH the production-side _split_heterogeneous_clusters step
# (lib/domain_splitting.py) AND the diagnostic in
# scripts/ab_fold_redundancy.py — same function, same numbers, so the AB
# log mirror what the splitter would do.
#
# KDE is fit on the within-cluster TM-score sample with bw_method =
# KDE_BANDWIDTH; peaks must have density ≥ KDE_MIN_PEAK_HEIGHT_FRAC × max
# density to count. Adjacent peaks must be separated by ≥
# KDE_MIN_PEAK_SEPARATION in TM units AND the valley between them must dip
# below (1 - KDE_MIN_VALLEY_DROP) × min(peak_density) — i.e. the modes have
# to be well-resolved, not just a wobble on one mode. KDE_MIN_SAMPLES is the
# floor on pair count before we even attempt detection.
KDE_BANDWIDTH: float = 0.08
KDE_MIN_PEAK_HEIGHT_FRAC: float = 0.30
KDE_MIN_VALLEY_DROP: float = 0.50
KDE_MIN_PEAK_SEPARATION: float = 0.20
KDE_MIN_SAMPLES: int = 6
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
    lookup from the configured pickle. Build it with the acquisition bootstrap
    (`python -m aspergillus_bioutility.steps.acquire.acquire_ted`), which filters the
    TED bulk TSV by the present-genes accessions and pickles the result."""
    global _ted_lookup_cache
    if _ted_lookup_cache is None:
        path = cfg.afdb_ted_lookup_pickle
        if not path.exists():
            raise FileNotFoundError(
                f"TED lookup pickle not found at {path}. Build it with the acquisition "
                "bootstrap: `python -m aspergillus_bioutility.steps.acquire.acquire_ted` "
                "(or `make nextflow-acquire`)."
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


def _species_from_header(header: str) -> str:
    """`Aspergillus-aculeatus_tr|ACC|…` or `Aspergillus-spHF37_RMJ…` →
    `Aspergillus-aculeatus` / `Aspergillus-spHF37` (strip the `_tr`/`_sp`/gene tag)."""
    return header.split("|", 1)[0].rsplit("_", 1)[0]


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


def og_fasta_uri_for_orthogroup(og: str, *, cfg: Config) -> str:
    """Resolve the S3 URI of the orthogroup's full (unaligned, untrimmed)
    FASTA. This is the canonical sequence source — the WITCH MSA
    (msa_uri_for_orthogroup) trims insertion-only residues per-protein
    and so its residue indices don't match TED's full-chain coords.

    OrthoFinder writes the per-OG FASTAs to TWO parallel directories
    (`species_tree_og_fas/` and `gene_tree_og_fas/`) — neither is a
    strict superset of the other. We check each prefix in order and
    return the first one that contains `{og}.fa`. Raises FileNotFoundError
    when none of the configured prefixes has it.
    """
    candidates: list[str] = []
    for prefix in cfg.noveltree_og_fasta_prefixes:
        uri = prefix.rstrip("/") + f"/{og}.fa"
        candidates.append(uri)
        if bio_io.exists(uri):
            return uri
    raise FileNotFoundError(
        f"No OG FASTA found for {og} in any configured prefix:\n  " + "\n  ".join(candidates)
    )


def load_og_full_sequences(
    og: str,
    *,
    cfg: Config,
    write_to: Path | None = None,
    species_out: dict[str, str] | None = None,
) -> dict[str, str]:
    """Stream the OG's full-sequence FASTA from S3 and return
    `{accession: full_protein_sequence}`. Sequences are the untrimmed
    UniProt chain — same indexing as TED env_from/env_to.

    When `write_to` is provided, also writes a local FASTA copy (useful
    as input to hmmscan / hmmsearch, which need a path on disk).

    Tries `cfg.noveltree_og_fasta_prefixes` in order; raises
    FileNotFoundError if none have the OG.
    """
    uri = og_fasta_uri_for_orthogroup(og, cfg=cfg)
    with bio_io.open_for_read(uri, mode="r") as fh:
        text = fh.read()
    if isinstance(text, bytes):
        text = text.decode("utf-8")
    seqs: dict[str, str] = {}
    if write_to is not None:
        write_to.parent.mkdir(parents=True, exist_ok=True)
        out = open(write_to, "w")
    else:
        out = None
    try:
        for rec in SeqIO.parse(_stdlib_io.StringIO(text), "fasta"):
            acc = _accession_from_record(rec)
            seq = str(rec.seq).replace("-", "").replace(".", "")
            seqs[acc] = seq
            if species_out is not None:
                species_out[acc] = _species_from_header(rec.id)
            if out is not None:
                out.write(f">{acc}\n{seq}\n")
    finally:
        if out is not None:
            out.close()
    return seqs


def degap_msa_to_fasta(msa_uri: str, out_path: Path) -> dict[str, str]:
    """Stream an MSA (S3 or local), write a gap-free FASTA, return {accession: seq}.

    IMPORTANT — coordinate system caveat:
        NovelTree's MSAs are produced by WITCH (`*_witch.fa`), which builds an
        HMM-backbone alignment and DISCARDS insertion-only residues (any column
        a member sequence doesn't HMM-align to is dropped). The ungapped
        sequences this function returns are therefore the conserved CORE only —
        they are NOT the full UniProt / AlphaFold chain. For a protein whose
        orthogroup region is a subset of its full chain (signal peptide, fungus-
        specific extension, flexible linker, etc.), the returned sequence is
        shorter than the chain and its residues are at SCATTERED chain
        positions, not contiguous.

        Consequence: TED's env_from / env_to coordinates are in FULL CHAIN
        space and MUST NOT be used to index into the strings returned here.
        Doing so produces silently-truncated or empty domain slices for
        WITCH-trimmed proteins. Use `chain_sequence_from_pdb(...)` for any
        slicing that needs to round-trip TED coords. See ARCHITECTURE.md
        §"Sequence source for slicing".
    """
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


def chain_sequence_from_pdb(pdb_path: Path) -> str | None:
    """Return the one-letter sequence of the first chain in `pdb_path`.

    Uses tmtools.io.get_residue_data so the residue ordering and one-letter
    code mapping match exactly what TM-align sees elsewhere in the pipeline.
    For AlphaFold structures the residue numbering is 1..chain_length
    continuous, so the returned string `s` satisfies
    `s[i-1]` == residue at PDB position `i` — exactly the indexing the
    TED env_from/env_to columns assume.

    Returns None if the PDB is unreadable, has no chains, or tmtools is
    unavailable. Callers must handle None.
    """
    if get_residue_data is None:
        return None
    try:
        parser = PDBParser(QUIET=True)
        structure = parser.get_structure("p", str(pdb_path))
        chain = next(next(structure.get_models()).get_chains())
        _coords, seq = get_residue_data(chain)
        # get_residue_data returns a str on recent tmtools; older versions
        # returned an array-like. Coerce defensively.
        if isinstance(seq, str):
            return seq
        return "".join(seq)
    except (StopIteration, FileNotFoundError, OSError, ValueError) as exc:
        logger.warning(
            "chain_sequence_from_pdb(%s): %s: %s",
            pdb_path,
            type(exc).__name__,
            exc,
        )
        return None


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
    decides what to do after fold-redundancy + label promotion.

    Sequence-level slicing (per-domain FASTA writes) does NOT use PDBs —
    it sources residues from the OG FASTA via `load_og_full_sequences`.
    PDBs are only needed for the structural artefacts (sliced PDBs + the
    fold-redundancy TM-align comparisons).
    """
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
    # Per-member AlphaFold availability, recorded explicitly. Domain assignment
    # is sequence-based and runs on every member, but PDB slicing / structural
    # peripherality only ran for members that have a structure. Without this
    # column a structureless member is indistinguishable in the manifest from
    # one that simply wasn't a structural outlier — this makes "domains defined
    # but no structure" a first-class, queryable fact. `pdb_s3_key` is a cached
    # dict lookup, so one call per unique accession is cheap.
    _struct_by_acc = {
        acc: pdb_s3_key(acc, cfg=cfg) is not None for acc in df["query_name"].astype(str).unique()
    }
    df["has_structure"] = df["query_name"].astype(str).map(_struct_by_acc)
    cols = [
        "query_name",
        "domain_label",
        "start",
        "end",
        "length",
        "has_structure",
        "target_name",
    ]
    if "is_multi_segment" in df.columns:
        df["is_multi_segment"] = df["is_multi_segment"].fillna(False).astype(bool)
        cols.append("is_multi_segment")
    if "intersegment_gap" in df.columns:
        df["intersegment_gap"] = df["intersegment_gap"].fillna(0).astype(int)
        cols.append("intersegment_gap")
    # Provenance columns emitted by the fold-CATH method (domain_method=foldseek_cath);
    # absent for the TED path, so this is a no-op there. `ambiguous` flags segments that
    # span >1 supersplit slot — recorded here but excluded from the scored artifacts.
    if "ambiguous" in df.columns:
        df["ambiguous"] = df["ambiguous"].fillna(False).astype(bool)
    for extra in ("cath", "struct_subtype", "ambiguous"):
        if extra in df.columns:
            cols.append(extra)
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
    full_seqs: dict[str, str],
    work_dir: Path,
    *,
    cfg: Config,
    project_to_structureless: bool = PROJECT_TO_STRUCTURELESS,
) -> pd.DataFrame:
    """For each cluster, build an HMM from its direct calls and scan members
    that don't have a direct call yet. Returns rows to append to `labelled`.

    Cross-cluster overlap resolution: a candidate projection is dropped if it
    overlaps either an existing direct call OR a higher-confidence projection
    already accepted on the same member by more than `HMM_PROJECT_OVERLAP_THRESHOLD`.

    `full_seqs`: {accession: full untrimmed UniProt sequence} from the OG
    FASTA (`load_og_full_sequences`). Used for BOTH reference subseqs
    (HMM build) AND candidate hmmsearch targets, so projected
    env_from / env_to come out in chain coords (consistent with the TED
    rows already in `labelled`).
    """
    if not HMM_PROJECTION_ENABLED or labelled.empty or not _check_projection_tools():
        return pd.DataFrame()

    # Members eligible to receive a sequence-projected domain. Projection is
    # purely HMM/sequence-based, so by default this INCLUDES members with no
    # AlphaFold model (structureless taxa): they get placed by sequence and flow
    # into the sequence modalities (physchem, patristic). They carry no PDB, so
    # PDB slicing skips them (`slice_pdbs_locally`: `if full is None: continue`)
    # and the structural axis / manifest mark them has_structure=False.
    if project_to_structureless:
        candidate_pool = set(full_seqs)
    else:
        candidate_pool = {acc for acc in full_seqs if pdb_s3_key(acc, cfg=cfg) is not None}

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
        candidate_accs = candidate_pool - ref_accs
        if not candidate_accs:
            continue
        ref_subseqs: dict[str, str] = {}
        ref_lengths: list[int] = []
        for _, row in dom_df.iterrows():
            acc = row["query_name"]
            src_seq = full_seqs.get(acc)
            if src_seq is None:
                continue
            start, end = int(row["env_from"]), int(row["env_to"])
            sub = src_seq[start - 1 : end]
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
                og,
                label,
            )
            continue
        # Full-chain candidate sequences so projected env_from/env_to come
        # out in chain coords (consistent with the TED rows in `labelled`).
        cand_seqs = {acc: full_seqs[acc] for acc in candidate_accs if acc in full_seqs}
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


def _is_low_confidence(target_name) -> bool:
    """A TED hit is low-confidence unless it was called at the `high` consensus
    level (e.g. `TED_high`, `TED_high_hmmproj`). `TED_med*`, projected-from-med,
    and anything unrecognised count as low-confidence."""
    return "high" not in str(target_name)


def reconcile_consensus_architecture(
    labelled: pd.DataFrame,
    *,
    nesting_threshold: float = RECONCILE_NESTING_THRESHOLD,
    nesting_member_fraction: float = RECONCILE_NESTING_MEMBER_FRACTION,
    minority_fraction: float = RECONCILE_MINORITY_FRACTION,
    low_conf_fraction: float = RECONCILE_LOW_CONF_FRACTION,
) -> tuple[pd.DataFrame, list[tuple[str, str]]]:
    """Collapse a low-confidence, minority, envelope-nested secondary domain
    cluster into the domain that contains it, so structurally identical members
    of an orthogroup get a consistent domain count.

    Operates on the post-clustering (+ post-projection) frame, before slicing,
    using only domain envelopes + TED confidence (no structures). A secondary
    base-domain cluster K (i.e. not the most-populous "primary" cluster) is
    collapsed into the primary when ALL hold:
      * minority   — K is present in `< minority_fraction` of the OG's members;
      * nested     — in `>= nesting_member_fraction` of K's members, K's envelope
                     is `>= nesting_threshold` contained in a LARGER domain of the
                     same member (it is a sub-region, not an adjacent domain);
      * low-conf   — `>= low_conf_fraction` of K's hits are low-confidence.
    On collapse, a member that also carries the primary domain has its K rows
    DROPPED (it already has the full domain); a member carrying only K (an
    orphan) has its K rows RELABELLED to the primary (it is the same fold, just
    mis-clustered). Returns `(reconciled_df, [(accession, dropped_label), ...])`.
    The dropped list lets the caller delete orphan slices — but this runs BEFORE
    slicing, so normally there are none to delete.
    """
    if labelled.empty or "domain_label" not in labelled.columns:
        return labelled, []
    df = labelled.copy()
    df["_base"] = df["domain_label"].astype(str).map(base_domain)
    members_per_base = df.groupby("_base")["query_name"].nunique()
    if len(members_per_base) < 2:
        return labelled, []  # single-cluster OG: nothing to reconcile
    primary = members_per_base.idxmax()
    n_members = df["query_name"].nunique()

    # per (member, base) envelope = (min start, max end) across its segments/rows
    env_by_member: dict[str, dict[str, tuple[int, int]]] = {}
    for (mem, base), g in df.groupby(["query_name", "_base"]):
        env_by_member.setdefault(mem, {})[base] = (int(g["env_from"].min()), int(g["env_to"].max()))

    drop_idx: list = []
    relabel_idx: list = []
    dropped: list[tuple[str, str]] = []
    primary_label = df[df["_base"] == primary]["domain_label"].iloc[0]

    for base in members_per_base.index:
        if base == primary:
            continue
        sub = df[df["_base"] == base]
        members_K = list(sub["query_name"].unique())
        nK = len(members_K)
        if nK == 0 or nK / n_members >= minority_fraction:
            continue
        if sub["target_name"].map(_is_low_confidence).mean() < low_conf_fraction:
            continue
        # nesting: in how many of K's members is K contained in a larger domain?
        nested_members = set()
        for mem in members_K:
            envs = env_by_member.get(mem, {})
            ks, ke = envs[base]
            klen = ke - ks + 1
            for ob, (os_, oe) in envs.items():
                if ob == base or (oe - os_ + 1) < klen:
                    continue
                ov = max(0, min(ke, oe) - max(ks, os_) + 1)
                if klen > 0 and ov / klen >= nesting_threshold:
                    nested_members.add(mem)
                    break
        if len(nested_members) / nK < nesting_member_fraction:
            continue
        # COLLAPSE base -> primary
        for idx, row in sub.iterrows():
            mem = row["query_name"]
            if primary in env_by_member.get(mem, {}):
                drop_idx.append(idx)  # member already carries the full domain
            else:
                relabel_idx.append(idx)  # orphan: same fold, mis-clustered
            dropped.append((mem, str(row["domain_label"])))

    if relabel_idx:
        df.loc[relabel_idx, "domain_label"] = primary_label
    if drop_idx:
        df = df.drop(index=drop_idx)
    return df.drop(columns=["_base"]).reset_index(drop=True), dropped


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


def detect_multimodal_within_tms(
    tms: list[float],
    *,
    grid_size: int = 100,
    kde_bandwidth: float = KDE_BANDWIDTH,
    min_peak_height_frac: float = KDE_MIN_PEAK_HEIGHT_FRAC,
    min_valley_drop: float = KDE_MIN_VALLEY_DROP,
    min_peak_separation: float = KDE_MIN_PEAK_SEPARATION,
    min_samples: int = KDE_MIN_SAMPLES,
) -> dict | None:
    """KDE + peak-finding on a 1-D list of within-cluster TM-scores.

    Returns:
        None  — if the distribution looks unimodal (or has insufficient
                samples / degenerate variance to test).
        dict  — when the distribution is multimodal:
            {
                "valley_tm":          float,        # the cut threshold
                "peak_positions":     list[float],
                "peak_densities":     list[float],
                "valley_density_ratio": float,      # valley / min(peak densities)
            }

    Shared between production splitting (`_split_heterogeneous_clusters`) and
    the AB diagnostic (`scripts/ab_fold_redundancy.py`) so the two stay in
    lockstep — same constants, same logic, same calls. Drops NaN entries.
    """
    from scipy.signal import find_peaks
    from scipy.stats import gaussian_kde

    finite = [t for t in tms if t == t]  # filter NaN
    if len(finite) < min_samples:
        return None
    try:
        kde = gaussian_kde(finite, bw_method=kde_bandwidth)
    except Exception:
        # zero-variance sample → degenerate (unimodal by definition).
        return None
    xs = np.linspace(0.0, 1.0, grid_size)
    ys = kde(xs)
    ymax = float(ys.max()) if len(ys) else 0.0
    if ymax <= 0:
        return None
    peak_idx, _ = find_peaks(ys, height=min_peak_height_frac * ymax)
    if len(peak_idx) < 2:
        return None
    peaks = sorted(
        [(float(xs[i]), float(ys[i])) for i in peak_idx],
        key=lambda p: p[0],
    )
    # Walk adjacent peak pairs; flag at the first pair that satisfies both
    # the peak-separation and valley-depth rules.
    for k in range(len(peaks) - 1):
        (xp1, yp1), (xp2, yp2) = peaks[k], peaks[k + 1]
        if xp2 - xp1 < min_peak_separation:
            continue
        valley_slice = ys[peak_idx[k] : peak_idx[k + 1] + 1]
        if len(valley_slice) == 0:
            continue
        v_local = int(valley_slice.argmin())
        valley_density = float(valley_slice.min())
        valley_x = float(xs[peak_idx[k] + v_local])
        valley_threshold = (1.0 - min_valley_drop) * min(yp1, yp2)
        if valley_density > valley_threshold:
            continue
        return {
            "valley_tm": valley_x,
            "peak_positions": [p[0] for p in peaks],
            "peak_densities": [p[1] for p in peaks],
            "valley_density_ratio": (
                valley_density / min(yp1, yp2) if min(yp1, yp2) > 0 else float("nan")
            ),
        }
    return None


def _within_cluster_tm_matrix(sample: list[Path]) -> np.ndarray:
    """NxN symmetric TM-score matrix for a cluster sample. Diagonal = 1.0.
    Off-diagonal failed pairs filled with NaN. Used by the sub-cluster split
    step where we need the full matrix (not just upper-triangular) to drive
    hierarchical clustering / find representatives."""
    n = len(sample)
    mat = np.eye(n, dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            tm = _pairwise_tm(sample[i], sample[j])
            v = tm if tm is not None else float("nan")
            mat[i, j] = v
            mat[j, i] = v
    return mat


def _within_cluster_tms(sample: list[Path]) -> list[float]:
    """All-vs-all TM-align over a cluster sample. Returns the upper-triangular
    list (n choose 2 entries) of TM-scores in lexicographic (i<j) order. Failed
    alignments are emitted as NaN so the position-to-accession mapping is
    preserved (caller can pair scores with the sample's accession list)."""
    out: list[float] = []
    for i in range(len(sample)):
        for j in range(i + 1, len(sample)):
            tm = _pairwise_tm(sample[i], sample[j])
            out.append(tm if tm is not None else float("nan"))
    return out


def _mwu_decision(
    cross: list[float],
    within: list[float],
    alpha: float = 0.05,
) -> tuple[bool, float, float]:
    """One-sided Mann–Whitney U: H1 = cross stochastically less than within.

    Returns (merge_under_mwu, p_value, effect_size). Merge when we fail to
    reject H0 (no evidence cross-cluster TMs are systematically worse than
    within-cluster TMs → same fold). `effect_size` is U / (n_cross * n_within)
    = empirical P(cross < within) with ties counted half.
    """
    if len(cross) < 2 or len(within) < 2:
        return False, float("nan"), float("nan")
    from scipy.stats import mannwhitneyu

    res = mannwhitneyu(cross, within, alternative="less")
    effect = float(res.statistic) / (len(cross) * len(within))
    return (bool(res.pvalue >= alpha), float(res.pvalue), effect)


def compute_cluster_fold_groups(
    og: str,
    labelled: pd.DataFrame,
    pdb_locator: dict[tuple[str, str], Path],
    *,
    tm_threshold: float = FOLD_GROUP_TM_THRESHOLD,
    sample_size: int = FOLD_GROUP_SAMPLE_SIZE,
    sample_seed: int = FOLD_GROUP_SAMPLE_SEED,
    ab_log_path: Path | None = None,
    mwu_alpha: float = 0.05,
) -> dict[str, str]:
    """Sample PDBs from each cluster, run TM-align across clusters, merge
    same-fold clusters into `findomN[_copyM]` labels via union-find.

    `pdb_locator`: `{(accession, putdom_label): local_path_to_sliced_pdb}` — used
    so we don't re-download anything. PDBs missing from this map are skipped.

    `ab_log_path` (opt-in): when set, additionally compute within-cluster
    TM-aligns (cached once per cluster) and write a per-OG CSV recording
    BOTH the current median-TM-threshold rule AND a Mann–Whitney U
    alternative for every cluster pair. **The production partition still
    uses the median rule** — the AB log is a side artefact for offline
    comparison via `scripts/ab_fold_redundancy.py`.

    Returns `{old_label: new_label}`. With fewer than 2 labels — or no
    `tm_align` callable — there's nothing to merge, so returns the identity
    map.
    """
    labels = sorted(labelled["domain_label"].unique())
    if len(labels) < 2 or tm_align is None:
        return {lab: lab for lab in labels}

    seed = int(hashlib.sha1((og + str(sample_seed)).encode("utf-8")).hexdigest()[:12], 16)
    rng = random.Random(seed)

    # Track each sample as (accession, path) pairs so the AB log can record
    # WHICH accession contributed each TM-score. Order is preserved across
    # the sample + every downstream loop, so cross_tms / within_tms are
    # exactly aligned to sample_<x>_accs by index.
    samples: dict[str, list[tuple[str, Path]]] = {}
    for lab in labels:
        members = labelled.loc[labelled["domain_label"] == lab, "query_name"].tolist()
        # Keep accession + path together; drop any (acc, None) pairs upstream.
        acc_paths: list[tuple[str, Path]] = []
        for acc in members:
            p = pdb_locator.get((acc, lab))
            if p is not None and p.exists():
                acc_paths.append((acc, p))
        if len(acc_paths) < 2:
            continue
        samples[lab] = rng.sample(acc_paths, min(sample_size, len(acc_paths)))
    if len(samples) < 2:
        return {lab: lab for lab in labels}

    # Per-cluster within-sample TM-aligns. Computed once per cluster and
    # reused across every cross-cluster comparison this cluster participates
    # in (avoids re-aligning the same within-cluster pairs K times). Only
    # populated when the AB log is enabled.
    within_tms: dict[str, list[float]] = {}
    if ab_log_path is not None:
        for lab, acc_paths in samples.items():
            paths_only = [p for _, p in acc_paths]
            within_tms[lab] = _within_cluster_tms(paths_only)

    sample_labels = sorted(samples.keys())
    medians: dict[tuple[str, str], float] = {}
    # Full per-pair record for the AB log (raw TMs + both decisions). Empty
    # when ab_log_path is None.
    ab_rows: list[dict] = []
    for i, a in enumerate(sample_labels):
        for j in range(i + 1, len(sample_labels)):
            b = sample_labels[j]
            # Row-major grid: a_index * n_b + b_index. NaN entries preserve
            # the position-to-accession mapping when a TM-align fails.
            tms: list[float] = []
            for _acc_a, pa in samples[a]:
                for _acc_b, pb in samples[b]:
                    tm = _pairwise_tm(pa, pb)
                    tms.append(tm if tm is not None else float("nan"))
            finite_tms = [t for t in tms if t == t]
            if not finite_tms:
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
                medians[(a, b)] = float(np.median(finite_tms))

            if ab_log_path is not None:
                cross_med = medians[(a, b)]
                merge_under_median = bool(not np.isnan(cross_med) and cross_med >= tm_threshold)
                pooled_within = [
                    t for t in (within_tms.get(a, []) + within_tms.get(b, [])) if t == t
                ]
                merge_under_mwu, mwu_p, mwu_effect = _mwu_decision(
                    finite_tms, pooled_within, alpha=mwu_alpha
                )
                ab_rows.append(
                    {
                        "orthogroup": og,
                        "cluster_a": a,
                        "cluster_b": b,
                        "n_a_sampled": len(samples[a]),
                        "n_b_sampled": len(samples[b]),
                        "n_a_total": int((labelled["domain_label"] == a).sum()),
                        "n_b_total": int((labelled["domain_label"] == b).sum()),
                        # Raw counts (incl. NaN slots so the grid stays
                        # reconstructible) and counts of finite values.
                        "cross_n": len(tms),
                        "cross_n_finite": len(finite_tms),
                        "within_a_n": len(within_tms.get(a, [])),
                        "within_b_n": len(within_tms.get(b, [])),
                        "cross_median": cross_med,
                        "within_a_median": (
                            float(np.nanmedian(within_tms[a]))
                            if within_tms.get(a)
                            else float("nan")
                        ),
                        "within_b_median": (
                            float(np.nanmedian(within_tms[b]))
                            if within_tms.get(b)
                            else float("nan")
                        ),
                        # Accession lists — parallel to the sample order. Combined
                        # with cross_tms (row-major a-by-b) and within_<x>_tms
                        # (upper-triangular i<j), these let the AB analysis recover
                        # which protein contributed each score.
                        "sample_a_accs": ";".join(acc for acc, _ in samples[a]),
                        "sample_b_accs": ";".join(acc for acc, _ in samples[b]),
                        "cross_tms": ";".join(f"{t:.4f}" for t in tms),
                        "within_a_tms": ";".join(f"{t:.4f}" for t in within_tms.get(a, [])),
                        "within_b_tms": ";".join(f"{t:.4f}" for t in within_tms.get(b, [])),
                        "merge_under_median": merge_under_median,
                        "merge_under_mwu": merge_under_mwu,
                        "mwu_p": mwu_p,
                        "mwu_effect": mwu_effect,
                        "tm_threshold": tm_threshold,
                        "mwu_alpha": mwu_alpha,
                    }
                )

    # Union-find on labels with median TM ≥ threshold (production rule).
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

    # Write the AB log AFTER union-find so we can backfill each row with the
    # post-promotion `domainN[_copyM]` label — much friendlier to read than
    # the internal `putdomN` numbering, which gets reshuffled by the merge
    # + promotion steps.
    if ab_log_path is not None and ab_rows:
        final_for = {
            putdom: _promote_findom_to_domain(findom) for putdom, findom in relabel.items()
        }
        for row in ab_rows:
            row["cluster_a_final"] = final_for.get(row["cluster_a"], row["cluster_a"])
            row["cluster_b_final"] = final_for.get(row["cluster_b"], row["cluster_b"])
        # Order columns so the final labels sit next to the putdom ones.
        df_ab = pd.DataFrame(ab_rows)
        col_order = list(df_ab.columns)
        for col in ("cluster_a_final", "cluster_b_final"):
            col_order.remove(col)
        # Insert cluster_a_final right after cluster_a and cluster_b_final
        # right after cluster_b. The pair `(cluster_a, cluster_a_final)` and
        # `(cluster_b, cluster_b_final)` then read naturally side-by-side.
        col_order.insert(col_order.index("cluster_a") + 1, "cluster_a_final")
        col_order.insert(col_order.index("cluster_b") + 1, "cluster_b_final")
        bio_io.atomic_write_dataframe(df_ab[col_order], Path(ab_log_path), index=False)

    return relabel


# ---------------------------------------------------------------------------
# Within-cluster sub-cluster splitting (opt-in; runs before fold-redundancy)
# ---------------------------------------------------------------------------


def _split_heterogeneous_clusters(
    og: str,
    labelled: pd.DataFrame,
    local_slices: dict[tuple[str, str], Path],
    pdb_workdir: Path,
    *,
    cfg: Config,
    sample_size: int = FOLD_GROUP_SAMPLE_SIZE,
    sample_seed: int = FOLD_GROUP_SAMPLE_SEED,
    kde_bandwidth: float = KDE_BANDWIDTH,
) -> tuple[pd.DataFrame, dict[tuple[str, str], Path], dict[str, list[str]]]:
    """For each cluster in `labelled`, detect within-cluster multimodality
    via KDE + peak-finding; if multimodal, split the cluster into sub-
    clusters using hierarchical clustering on the (1-TM) distance matrix
    and propagate the assignment to all non-sampled members.

    Returns:
        (labelled, local_slices, split_map)

        - `labelled`: copy of the input frame with `domain_label` rewritten
          where splits occurred. New labels reuse the `putdom` namespace
          (so the existing `compute_cluster_fold_groups` step works
          unchanged): the original `putdomN` stays for the LARGEST
          sub-cluster, additional sub-clusters take fresh putdom slots
          (`putdomK+1`, `putdomK+2`, …, K = max existing putdom number).
        - `local_slices`: copy of the input dict, re-keyed so the new
          (acc, label) tuples point at the same on-disk PDBs.
        - `split_map`: diagnostic record `{original_putdom: [new_putdom, …]}`.

    The existing fold-redundancy step (running AFTER this) naturally
    handles the "reassignment" of a contaminator that was split off into
    its own sub-cluster: if that sub-cluster's structure matches an
    existing cluster, union-find merges it. No special-case logic.

    Singleton sub-clusters (1 member after propagation) are allowed.
    `compute_cluster_fold_groups` already requires ≥ 2 sample paths and so
    will skip a singleton — leaving it as its own `domainN` after promotion
    (the user can spot it in the manifest as a structurally unusual outlier).
    """
    if labelled.empty or tm_align is None:
        return labelled, local_slices, {}

    # Use the SAME seed as compute_cluster_fold_groups so the splitter's
    # within-cluster sample matches the sample fold-redundancy records in the
    # AB log. Without this consistency, the AB log can flag a cluster as
    # multimodal while the splitter — drawing a different random sample —
    # sees a clean cluster and doesn't act (the original `+ "split"` bug
    # behaved exactly this way on OG0000220's putdom2, which has 1–3
    # contaminators in 75 members; sample of 10 had ~25–50% catch rate per
    # seed, so different seeds produced different verdicts).
    seed = int(hashlib.sha1((og + str(sample_seed)).encode("utf-8")).hexdigest()[:12], 16)
    rng = random.Random(seed)

    split_map: dict[str, list[str]] = {}
    next_putdom = (
        max(
            (
                int(m.group(1))
                for m in (
                    re.match(r"^putdom(\d+)$", str(lab))
                    for lab in labelled["domain_label"].unique()
                )
                if m
            ),
            default=0,
        )
        + 1
    )

    # Build a {label: [(acc, path), …]} index over the existing local slices.
    by_label: dict[str, list[tuple[str, Path]]] = {}
    for (acc, lab), p in local_slices.items():
        if p is None or not p.exists():
            continue
        by_label.setdefault(lab, []).append((acc, p))

    relabel: dict[tuple[str, str], str] = {}  # (acc, old_label) -> new_label
    # Floor: enough members to produce KDE_MIN_SAMPLES within-cluster pairs
    # (one TM-score per pair). n*(n-1)/2 >= KDE_MIN_SAMPLES → n >= ceil of
    # the positive root of n²-n-2·K = 0. For KDE_MIN_SAMPLES=6 → n>=4.
    # The previous gate `len(acc_paths) < KDE_MIN_SAMPLES + 1` confused
    # member count with pair count and skipped any cluster < 7 members.
    min_members_for_kde = math.ceil(0.5 + math.sqrt(0.25 + 2 * KDE_MIN_SAMPLES))
    for lab, acc_paths in by_label.items():
        if len(acc_paths) < min_members_for_kde:
            # Too few members to generate KDE_MIN_SAMPLES within-cluster pairs.
            continue
        sample = rng.sample(acc_paths, min(sample_size, len(acc_paths)))
        sample_paths = [p for _, p in sample]
        within_mat = _within_cluster_tm_matrix(sample_paths)
        # Upper-triangular TM-score vector (excluding the 1.0 diagonal).
        triu = within_mat[np.triu_indices_from(within_mat, k=1)].tolist()
        detection = detect_multimodal_within_tms(triu, kde_bandwidth=kde_bandwidth)
        if detection is None:
            continue

        valley_tm = detection["valley_tm"]
        # Distance matrix: 1 - TM, NaN handled by setting to max-distance.
        D = 1.0 - within_mat
        D[np.isnan(D)] = 1.0
        # Symmetrise (slight numerical asymmetry possible) + zero diagonal.
        D = 0.5 * (D + D.T)
        np.fill_diagonal(D, 0.0)
        # Hierarchical clustering: average linkage on the condensed distance
        # vector. Cut height = (1 - valley_tm) so the cut separates
        # exactly the modes the KDE found.
        from scipy.cluster.hierarchy import fcluster, linkage

        condensed = D[np.triu_indices_from(D, k=1)]
        try:
            Z = linkage(condensed, method="average")
        except ValueError:
            continue  # degenerate distances; skip split
        sample_subs = fcluster(Z, t=1.0 - valley_tm, criterion="distance")
        unique_subs = sorted(set(sample_subs.tolist()))
        if len(unique_subs) < 2:
            continue  # cut still produced one cluster; nothing to split

        # Pick a representative per sub-cluster — the sampled PDB with the
        # highest mean TM-score to the other members of its sub-cluster.
        # Singleton sub-clusters use their lone member as the rep.
        reps: dict[int, tuple[str, Path]] = {}
        for sub_id in unique_subs:
            members_idx = [k for k, s in enumerate(sample_subs) if s == sub_id]
            if len(members_idx) == 1:
                reps[sub_id] = sample[members_idx[0]]
                continue
            sub_tm = within_mat[np.ix_(members_idx, members_idx)]
            # nanmean across rows; the highest-mean member is most central.
            with np.errstate(invalid="ignore"):
                means = np.nanmean(sub_tm, axis=1)
            best_local_idx = int(np.nanargmax(means))
            reps[sub_id] = sample[members_idx[best_local_idx]]

        # Propagation: every NON-sampled member of the cluster TM-aligns to
        # each representative. Assign to the sub-cluster with highest TM.
        assignments: dict[str, int] = {}  # acc -> sub_id
        for k, (acc, _) in enumerate(sample):
            assignments[acc] = int(sample_subs[k])
        for acc, p in acc_paths:
            if acc in assignments:
                continue
            best_sub, best_tm = None, -1.0
            for sub_id, (_, rep_path) in reps.items():
                tm = _pairwise_tm(p, rep_path)
                if tm is None:
                    continue
                if tm > best_tm:
                    best_tm, best_sub = tm, sub_id
            if best_sub is None:
                # All TM-aligns failed; leave with the original label by
                # convention (skip assignment).
                continue
            assignments[acc] = best_sub

        # Promote sub-cluster ids to fresh `putdomN` labels. The LARGEST
        # sub-cluster keeps the original label; others get next-available
        # putdomN slots. Tie-break by smallest sub_id so the assignment is
        # deterministic.
        sub_counts = {sub_id: 0 for sub_id in unique_subs}
        for _acc, sub_id in assignments.items():
            sub_counts[sub_id] += 1
        # Sort sub_ids by (count desc, sub_id asc) — largest first.
        sub_ids_ranked = sorted(sub_counts, key=lambda s: (-sub_counts[s], s))
        sub_to_label: dict[int, str] = {}
        for k, sub_id in enumerate(sub_ids_ranked):
            if k == 0:
                sub_to_label[sub_id] = lab  # original cluster name
            else:
                sub_to_label[sub_id] = f"putdom{next_putdom}"
                next_putdom += 1

        # Apply the assignment to every (acc, old_label) for this cluster.
        for acc, _ in acc_paths:
            sub_id = assignments.get(acc)
            new_lab = sub_to_label.get(sub_id, lab) if sub_id is not None else lab
            relabel[(acc, lab)] = new_lab

        new_labels = sorted(set(sub_to_label.values()))
        # Only record the split when it actually produced ≥2 labels.
        if len(new_labels) >= 2:
            split_map[lab] = new_labels
            logger.info(
                "%s: split %s into %s (counts: %s); valley_tm=%.3f",
                og,
                lab,
                new_labels,
                {sub_to_label[s]: sub_counts[s] for s in unique_subs},
                valley_tm,
            )

    if not split_map:
        # Nothing was split; return originals unchanged.
        return labelled, local_slices, {}

    # Materialise the relabel into a new `labelled` frame and re-key
    # `local_slices` so the (acc, label) tuples point at the same files
    # but under the new labels.
    new_labelled = labelled.copy()
    new_labelled["domain_label"] = [
        relabel.get((acc, lab), lab)
        for acc, lab in zip(new_labelled["query_name"], new_labelled["domain_label"], strict=False)
    ]
    new_slices: dict[tuple[str, str], Path] = {}
    for (acc, old_lab), p in local_slices.items():
        new_lab = relabel.get((acc, old_lab), old_lab)
        new_slices[(acc, new_lab)] = p

    return new_labelled, new_slices, split_map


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


def _slice_domain_residues(
    *,
    og: str,
    acc: str,
    label: str,
    start: int,
    end: int,
    full_seqs: dict[str, str],
) -> tuple[str | None, str]:
    """Slice residues [start..end] (inclusive, 1-indexed) for one (acc, domain)
    from the orthogroup's full (unaligned, untrimmed) FASTA.

    The OG FASTA (`load_og_full_sequences`) provides the canonical full
    UniProt chain sequence — same indexing as TED's env_from / env_to.
    Slicing is therefore always correct in length and identity. No WITCH
    fallback is needed (see ARCHITECTURE.md §"Sequence source for slicing" for the history).

    Returns (sub, source) where source ∈ {"full", "missing"}.
    `sub` is None when the accession is absent from the OG FASTA or the
    slice falls past the chain.
    """
    seq = full_seqs.get(acc)
    if seq is None:
        return None, "missing"
    sub = seq[start - 1 : end]
    if not sub:
        logger.warning(
            "%s %s %s: slice [%d:%d] of %d-aa full sequence is empty; "
            "TED coords out of range — domain skipped",
            og,
            label,
            acc,
            start,
            end,
            len(seq),
        )
        return None, "full"
    return sub, "full"


def _coverage_sanity_check(
    og: str,
    df: pd.DataFrame,
    full_seqs: dict[str, str],
) -> None:
    """Per-protein audit: for each accession in `df`, log
    (residues in any domain, residues not in any domain, chain_length) and
    warn if they don't reconcile.

    `full_seqs` provides chain_length (= len of the full UniProt sequence
    from the OG FASTA). The check uses the UNION of domain intervals (so
    overlapping domains don't double-count) — `covered + uncovered` must
    equal `chain_length`. Useful as an end-of-step audit; doesn't affect
    any output.
    """
    if df.empty:
        return
    for acc, gene_df in df.groupby("query_name"):
        chain = full_seqs.get(acc)
        if chain is None:
            continue  # can't audit without a chain length
        chain_len = len(chain)
        intervals = sorted(
            (int(s), int(e)) for s, e in zip(gene_df["env_from"], gene_df["env_to"], strict=False)
        )
        # Compute union of intervals
        union: list[tuple[int, int]] = []
        for s, e in intervals:
            if not union or s > union[-1][1] + 1:
                union.append((s, e))
            else:
                union[-1] = (union[-1][0], max(union[-1][1], e))
        covered = sum(e - s + 1 for s, e in union)
        # Clip the covered count to the chain length in case a (probably-bad)
        # TED interval extends past it — covered residues outside the chain
        # don't exist, so they shouldn't count toward chain coverage.
        out_of_range = sum(max(0, e - chain_len) for s, e in union)
        if out_of_range > 0:
            logger.warning(
                "%s coverage: %s has %d residues in domain intervals "
                "extending past chain_length=%d (TED coord drift?)",
                og,
                acc,
                out_of_range,
                chain_len,
            )
        covered_in_chain = covered - out_of_range
        uncovered = chain_len - covered_in_chain
        if covered_in_chain + uncovered != chain_len:
            logger.warning(
                "%s coverage: %s arithmetic mismatch — covered_in_chain=%d, "
                "uncovered=%d, chain_length=%d (sum=%d)",
                og,
                acc,
                covered_in_chain,
                uncovered,
                chain_len,
                covered_in_chain + uncovered,
            )


def write_combined_domain_fastas(
    og: str,
    df: pd.DataFrame,
    full_seqs: dict[str, str],
    *,
    cfg: Config,
) -> tuple[list[str], dict[str, str]]:
    """Write one combined FASTA per BASE domain (pooling copies). Headers
    carry the promoted `domainN[_copyM]` label. Returns:
      * list of S3 URIs written
      * `{findom_label: domain_label}` promotion map for the caller to apply
        to the in-memory frame.

    `full_seqs`: {accession: full untrimmed UniProt sequence}, as returned by
    `load_og_full_sequences(og, cfg)`. TED's env_from/env_to coords are in
    chain space; the OG FASTA gives us those chain sequences directly, so
    slicing is always correct. Proteins not in `full_seqs` are skipped
    (no silent fallback). See ARCHITECTURE.md §"Sequence source for slicing" for the legacy WITCH
    coord-system mismatch this replaced.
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
    n_skipped_wrong_length = 0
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
            start, end = int(row["env_from"]), int(row["env_to"])
            expected_len = end - start + 1
            copy_label = str(row["_domain_label"])
            sub, _src = _slice_domain_residues(
                og=og,
                acc=acc,
                label=copy_label,
                start=start,
                end=end,
                full_seqs=full_seqs,
            )
            if sub is None:
                continue
            # Length sanity check — every domain FASTA entry must have
            # exactly env_to - env_from + 1 residues. The full-seq slicer
            # satisfies this by construction except when TED coords run
            # past the chain end (caught upstream as a None return). Drop
            # rows that come out the wrong length so downstream physchem
            # / domain_rf never see truncated sequences passed off as
            # full-length domains.
            if len(sub) != expected_len:
                n_skipped_wrong_length += 1
                logger.warning(
                    "%s %s %s: wrong sliced length — got %d aa, expected %d "
                    "(env=%d-%d); SKIPPING.",
                    og,
                    copy_label,
                    acc,
                    len(sub),
                    expected_len,
                    start,
                    end,
                )
                continue
            target = str(row["target_name"])
            lines.append(f">{acc}|{copy_label}|{target}|{start}-{end}\n{sub}")
        if lines:
            _write_text(uri, "\n".join(lines) + "\n")
            written.append(uri)
    if n_skipped_wrong_length:
        logger.warning(
            "%s: skipped %d domain entries with wrong sliced length across " "all domain FASTAs",
            og,
            n_skipped_wrong_length,
        )

    # End-of-step audit: log domain coverage vs chain length per protein.
    _coverage_sanity_check(og, work, full_seqs)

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
    project_to_structureless: bool = PROJECT_TO_STRUCTURELESS,
    enable_fold_grouping: bool = FOLD_GROUP_ENABLED,
    enable_subclustering: bool = True,
    log_fold_redundancy_ab: bool = True,
    reconcile_architecture: bool = RECONCILE_ARCHITECTURE,
) -> dict:
    """TED + Pfam fallback + HMM projection for one OG.

    `source`: ``"ted"`` (default) or ``"pfam"`` to start with the Pfam path.
    `log_fold_redundancy_ab`: write a per-OG side artefact comparing the
        median-TM merge rule against a Mann–Whitney alternative. Default ON
        so the test10/full runs capture the data; set False to skip the
        small extra TM-align cost when not running the A/B comparison.
    `enable_subclustering`: ON by default (best resolves the correct domains;
        matches the Snakefile/Makefile default). Runs
        `_split_heterogeneous_clusters` between PDB slicing and
        fold-redundancy detection — clusters with bimodal within-cluster
        TM distributions get split into sub-clusters, and the existing
        fold-redundancy step then naturally merges any sub-cluster whose
        structure matches an existing cluster (handling cross-cluster
        contamination as a side effect). Pass False to disable. Deterministic
        either way (sha1-seeded sampling), but on/off changes membership — keep
        it fixed across runs you intend to compare.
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
        n_members = int(manifest[member_col].nunique()) if member_col in manifest.columns else 0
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
        # Canonical sequence source: the orthogroup's full (unaligned,
        # untrimmed) FASTA from NovelTree's OrthoFinder output. These are
        # the same sequences the orthogroup was built from — no WITCH
        # trimming, no coord-system mismatch with TED env_from/env_to.
        # We also write a local copy for hmmscan (which needs a path).
        og_fasta_local = td_path / f"{og}.full.fasta"
        species_by_acc: dict[str, str] = {}
        full_seqs = load_og_full_sequences(
            og, cfg=cfg, write_to=og_fasta_local, species_out=species_by_acc
        )

        # Membership check. `no_structure_accs` = members with no AlphaFold model
        # (no UniProt reference proteome, or model absent from the AFDB set); reused
        # below to report how many are rescued into the sequence modalities vs lost.
        no_structure_accs = {acc for acc in full_seqs if pdb_s3_key(acc, cfg=cfg) is None}
        n_with_structure = len(full_seqs) - len(no_structure_accs)
        if n_with_structure < MIN_MEMBERS_WITH_STRUCTURE:
            logger.info("%s: only %d members have a PDB; skipping", og, n_with_structure)
            return {
                "orthogroup": og,
                "n_members": len(full_seqs),
                "n_with_structure": n_with_structure,
                "n_clusters": 0,
                "skipped": False,
                "status": "skip(too_few_structures)",
                "paths_written": [],
            }

        used_source = source
        if source == "pfam":
            raw_pfam = run_hmmscan(og_fasta_local, td_path, cfg=cfg)
            resolved = resolve_overlaps(raw_pfam)
            labelled = assign_domain_labels(resolved, n_members=len(full_seqs))
            labelled = _normalise_pfam_to_ted_columns(labelled, full_seqs)
        else:
            raw = get_ted_domains_for_orthogroup(full_seqs, cfg=cfg)
            resolved = resolve_ted_overlaps(raw)
            labelled = cluster_ted_domains(resolved, n_members=len(full_seqs))
            if labelled.empty and pfam_fallback:
                logger.info("%s: TED found no clusters; trying Pfam-A fallback…", og)
                raw_pfam = run_hmmscan(og_fasta_local, td_path, cfg=cfg)
                resolved_pfam = resolve_overlaps(raw_pfam)
                labelled = assign_domain_labels(resolved_pfam, n_members=len(full_seqs))
                labelled = _normalise_pfam_to_ted_columns(labelled, full_seqs)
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
                "n_members": len(full_seqs),
                "n_with_structure": n_with_structure,
                "n_clusters": 0,
                "skipped": False,
                "status": "no_clusters",
                "paths_written": [],
            }

        # HMM projection — recover members without direct calls. Both the
        # reference subseqs and the hmmsearch targets are sliced from the
        # OG FASTA, so projected env_from / env_to come out in chain coords
        # (matching the TED rows already in `labelled`).
        n_projected = 0
        if enable_projection:
            proj_dir = td_path / "hmm_projection"
            proj_dir.mkdir(parents=True, exist_ok=True)
            projected = project_missing_members(
                og,
                labelled,
                full_seqs,
                proj_dir,
                cfg=cfg,
                project_to_structureless=project_to_structureless,
            )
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
                    lambda a: len(full_seqs.get(a, ""))
                )
                labelled = (
                    pd.concat([labelled, projected], ignore_index=True)
                    .sort_values(["query_name", "env_from"])
                    .reset_index(drop=True)
                )

        # Consensus-architecture reconciliation — collapse a low-confidence,
        # minority, envelope-nested secondary cluster into the domain that
        # contains it, so structurally identical members get the same domain
        # count. Runs on the full (TED + projected) frame, before slicing, so no
        # orphan slices are created for collapsed domains.
        n_reconciled = 0
        if reconcile_architecture:
            labelled, reconciled = reconcile_consensus_architecture(labelled)
            n_reconciled = len(reconciled)
            if n_reconciled:
                logger.info(
                    "%s: reconciled %d over-split domain hit(s) into the consensus "
                    "single domain",
                    og,
                    n_reconciled,
                )

        # Slice PDBs locally (don't upload yet — labels may change after
        # fold-redundancy detection).
        labelled = labelled.copy()
        labelled.insert(0, "orthogroup", og)
        local_slices = slice_pdbs_locally(og, labelled, td_path, cfg=cfg)

        # OPT-IN: split heterogeneous clusters BEFORE fold-redundancy, so the
        # existing fold-redundancy merge can naturally place any "alien"
        # sub-cluster into the structurally-correct existing cluster.
        # See `_split_heterogeneous_clusters` docstring + the AB log
        # `suspected_subclusters.csv` for the diagnostic that drives this.
        n_sub_split = 0
        if enable_subclustering and tm_align is not None:
            labelled, local_slices, split_map = _split_heterogeneous_clusters(
                og,
                labelled,
                local_slices,
                td_path,
                cfg=cfg,
            )
            n_sub_split = len(split_map)
            if n_sub_split:
                logger.info(
                    "%s: split %d cluster(s) into sub-clusters: %s",
                    og,
                    n_sub_split,
                    split_map,
                )

        # Fold-redundancy detection: TM-align across cluster representatives
        n_merged_groups = 0
        if enable_fold_grouping and labelled["domain_label"].nunique() > 1 and tm_align is not None:
            ab_path = (
                paths.fold_redundancy_ab_local(og, cfg=cfg) if log_fold_redundancy_ab else None
            )
            relabel = compute_cluster_fold_groups(
                og,
                labelled,
                local_slices,
                ab_log_path=ab_path,
            )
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
        combined_uris, _ = write_combined_domain_fastas(
            og,
            labelled,
            full_seqs,
            cfg=cfg,
        )
        paths_written += combined_uris

        # Upload PDBs with their final per-(member, copy) labels
        for (acc, label), local_path in local_slices.items():
            uri = paths.domain_pdb(og, acc, label, cfg=cfg)
            _upload_local(local_path, uri)
            paths_written.append(uri)

        # `complete_members` is written BEFORE the manifest so the manifest
        # acts as an end-of-OG sentinel: the skip-if-done check at the top of
        # `process_orthogroup` tests for the manifest, so a crash before this
        # point leaves it absent and the next run picks the OG up from scratch.
        with_pdb = {acc for (acc, _) in local_slices.keys()}
        paths_written.append(write_complete_members(og, labelled, cfg=cfg, with_pdb=with_pdb))
        paths_written.append(write_domain_manifest(og, labelled, cfg=cfg))

    # Structure-coverage accounting — never let a whole taxon vanish silently.
    placed = set(labelled["query_name"]) if not labelled.empty else set()
    structureless_placed = no_structure_accs & placed  # rescued into seq modalities
    structureless_dropped = no_structure_accs - placed  # no model AND no HMM placement
    n_structureless = len(no_structure_accs)
    dropped_taxa = sorted({species_by_acc.get(a, a) for a in structureless_dropped})
    if n_structureless:
        logger.info(
            "%s: no AlphaFold model for %d/%d members — %d placed into the sequence "
            "modalities by projection, dropped for no structure: %d members / %d taxa%s",
            og,
            n_structureless,
            len(full_seqs),
            len(structureless_placed),
            len(structureless_dropped),
            len(dropped_taxa),
            (" (" + ", ".join(dropped_taxa) + ")") if dropped_taxa else "",
        )

    return {
        "orthogroup": og,
        "n_members": len(full_seqs),
        "n_with_structure": n_with_structure,
        "n_structureless": n_structureless,
        "n_structureless_placed": len(structureless_placed),
        "n_structureless_dropped": len(structureless_dropped),
        "n_clusters": int(labelled["domain_label"].map(base_domain).nunique()),
        "n_domain_rows": int(len(labelled)),
        "n_projected": n_projected,
        "n_reconciled": n_reconciled,
        "n_sub_split": n_sub_split,
        "n_merged_copy_groups": n_merged_groups,
        "annotation_source": used_source,
        "skipped": False,
        "status": "ok",
        "paths_written": paths_written,
    }
