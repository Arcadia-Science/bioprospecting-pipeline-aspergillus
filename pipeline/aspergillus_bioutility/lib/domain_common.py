"""Shared domain-splitting substrate: S3/PDB IO, MSA/FASTA loaders, and writers.

This is the common layer the CATH structural splitter (`cath_domain_splitting.py`)
and the downstream per-OG steps build on. It provides:

  * accession→UPID resolution from the present-genes catalog,
  * an orthogroup's MSA / full-sequence loading from S3,
  * AlphaFold PDB fetching and per-(member, domain) slicing,
  * the domain-label grammar (`base_domain`), and
  * the per-OG output writers (manifest, per-member FASTAs, combined domain FASTAs).

It contains no domain-calling algorithm of its own — that lives in the splitter.
"""

from __future__ import annotations
import functools
import io as _stdlib_io
import json
import logging
import re
import shutil
from pathlib import Path

import boto3
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB import PDBIO, PDBParser, Select

try:
    from tmtools.io import get_residue_data
except ImportError:  # pragma: no cover
    get_residue_data = None

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Tuning knobs
# ---------------------------------------------------------------------------

_PRESENT_GENES_GLOB = "*_present_genes.txt"

_BASE_DOMAIN_RE = re.compile(r"^((?:put|fin)?dom(?:ain)?\d+)(?:_copy\d+)?$")


# ---------------------------------------------------------------------------
# Reference-data loaders (cached per-process)
# ---------------------------------------------------------------------------

# Cache keyed by the present_genes directory. Two configs that point at
# different upstream catalogs (e.g. tests vs production) must not share the
# lookup, so we key on the resolved directory rather than seeding a
# process-global singleton from whichever cfg called first. Same pattern as
# `domain_rf._ref_lookup_by_prefix`.
_acc_to_upid_cache_by_dir: dict[str, dict[str, str]] = {}


def _clear_caches_for_tests() -> None:
    _acc_to_upid_cache_by_dir.clear()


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
    and so its residue indices don't match the full-chain coordinates the
    splitter works in.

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
    UniProt chain — the same full-chain indexing the splitter's domain
    coordinates use.

    When `write_to` is provided, also writes a local FASTA copy (useful
    as input to downstream tools that need a path on disk).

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
    domain `env_from`/`env_to` columns assume.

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


def _write_text(uri: str, body: str) -> None:
    with bio_io.open_for_write(uri, mode="w") as fh:
        fh.write(body)


def _upload_local(local: Path, uri: str) -> None:
    with open(local, "rb") as src:
        with bio_io.open_for_write(uri, mode="wb") as dst:
            shutil.copyfileobj(src, dst)


_MIN_N_FOR_SD = 10  # below this, use median + MAD instead of mean + SD
_MAD_SCALE = 1.4826  # makes MAD comparable to SD under normality


def _length_window(
    lengths: list[int], *, length_sd: float, length_pad_aa: int
) -> tuple[float, float, float, float]:
    """Robust inclusion window. Returns (center, scale, low, high).

    For at least ten lengths, use mean ± (length_sd * SD + length_pad_aa).
    For smaller groups, use the median and the scaled median absolute deviation.
    At zero scale the window collapses to the center ± length_pad_aa.
    """
    arr = np.asarray(list(lengths), dtype=float)
    if arr.size == 0:
        return (0.0, 0.0, -length_pad_aa, length_pad_aa)
    if arr.size < _MIN_N_FOR_SD:
        center = float(np.median(arr))
        scale = float(np.median(np.abs(arr - center)) * _MAD_SCALE)
    else:
        center = float(arr.mean())
        scale = float(arr.std(ddof=0))
    half = length_sd * scale + length_pad_aa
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
    distribution with `analysis.filters.length_sd` and `length_pad_aa`.
    The small-group window uses MAD. At zero scale all rows pass the length check.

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
    filters = cfg.analysis.filters
    members_per_base: list[set[str]] = []
    for base in canonical:
        dom_rows = df[df["_base"] == base]
        if dom_rows.empty:
            members_per_base.append(set())
            continue
        lengths = dom_rows["domain_length"].to_numpy()
        _center, scale, low, high = _length_window(
            list(lengths), length_sd=filters.length_sd, length_pad_aa=filters.length_pad_aa
        )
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
    # Provenance columns emitted by the CATH splitter. `ambiguous` flags segments
    # with uncertain supersplit assignments — recorded here but excluded from
    # the scored artifacts.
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


def write_domain_gate(
    og: str,
    *,
    gate_open: bool,
    max_domain_members: int,
    per_domain_members: dict[str, int],
    min_members: int,
    cfg: Config,
) -> str:
    """Write the per-OG early-stop decision as a small durable JSON on S3.

    `gate_open` is True when at least one base domain is shared by
    `>= min_members` members; when False the orchestrator drops the OG from
    every downstream per-OG step."""
    uri = paths.domain_gate(og, cfg=cfg)
    payload = {
        "orthogroup": og,
        "gate_open": bool(gate_open),
        "max_domain_members": int(max_domain_members),
        "min_members": int(min_members),
        "per_domain_members": {str(k): int(v) for k, v in per_domain_members.items()},
    }
    with bio_io.open_for_write(uri, mode="w") as fh:
        json.dump(payload, fh, indent=2)
    return uri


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
    UniProt chain sequence — same indexing as the domain `env_from`/`env_to`.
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
            "domain coords out of range — domain skipped",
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
        # domain interval extends past it — covered residues outside the chain
        # don't exist, so they shouldn't count toward chain coverage.
        out_of_range = sum(max(0, e - chain_len) for s, e in union)
        if out_of_range > 0:
            logger.warning(
                "%s coverage: %s has %d residues in domain intervals "
                "extending past chain_length=%d (coord drift?)",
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
    `load_og_full_sequences(og, cfg)`. The domain `env_from`/`env_to` coords are in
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
            # satisfies this by construction except when domain coords run
            # past the chain end (caught upstream as a None return). Drop
            # rows that come out the wrong length so downstream physchem
            # / domain_rf never see truncated sequences passed off as
            # full-length domains.
            if len(sub) != expected_len:
                n_skipped_wrong_length += 1
                logger.warning(
                    "%s %s %s: wrong sliced length — got %d aa, expected %d (env=%d-%d); SKIPPING.",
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
            "%s: skipped %d domain entries with wrong sliced length across all domain FASTAs",
            og,
            n_skipped_wrong_length,
        )

    # End-of-step audit: log domain coverage vs chain length per protein.
    _coverage_sanity_check(og, work, full_seqs)

    return written, promote
