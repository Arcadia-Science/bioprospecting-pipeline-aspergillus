"""Per-OG TM-align all-vs-all + sequence-similarity regression.

Ported from `notebooks/full_sequence/tmscore_vs_seqid.ipynb`. For each OG:

  1. Stream the MSA from NovelTree S3, parse the accession from each header.
  2. Filter to members whose AlphaFold PDB is available on S3.
  3. Download each surviving PDB to a per-OG tempdir.
  4. All-vs-all: compute three sequence-similarity metrics from the MSA columns
     (column identity, shorter-sequence identity, BLOSUM62-normalised) AND
     run TM-align on the two structures.
  5. Write one CSV per OG with one row per (member_a, member_b) gene pair,
     containing the three similarity metrics + the four TM-align fields.

Per-OG plotting (3-panel regression scatter from the legacy notebook) is
skipped here — the per-pair CSVs contain everything needed to regenerate plots
on demand from the local summaries.
"""

from __future__ import annotations
import io as _stdlib_io
import logging
import re
import tempfile
from itertools import combinations
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from Bio.Align import substitution_matrices
from joblib import Parallel, delayed

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib import domain_splitting as ds

try:
    from Bio.PDB import PDBParser
    from tmtools import tm_align
    from tmtools.io import get_residue_data
except ImportError:  # pragma: no cover
    tm_align = None
    get_residue_data = None

logger = logging.getLogger(__name__)

MIN_MEMBERS_WITH_STRUCTURE: int = 3
MIN_RESIDUES_FOR_TM: int = 5

_BLOSUM62 = substitution_matrices.load("BLOSUM62")
_GAP_CHARS = set("-.")

#: NovelTree's MSA header convention: `<species_prefix>|<uniprot_acc>|<...>`.
_UNIPROT_HEADER_RE = re.compile(r"^[^|]+\|([^|]+)\|")


# ---------------------------------------------------------------------------
# Tiny pure helpers
# ---------------------------------------------------------------------------


def parse_uniprot_acc(header: str) -> str | None:
    """Extract the middle pipe-field as the UniProt accession."""
    m = _UNIPROT_HEADER_RE.match(header)
    return m.group(1) if m else None


def _blosum62_lookup(a: str, b: str) -> float:
    a, b = a.upper(), b.upper()
    try:
        return float(_BLOSUM62[a, b])
    except (KeyError, IndexError):
        try:
            return float(_BLOSUM62["X", "X"])
        except (KeyError, IndexError):
            return 0.0


def pairwise_similarity(seq_a: str, seq_b: str) -> dict[str, float]:
    """Three sequence-similarity metrics for two aligned (gapped) sequences.

    Both sequences must have the same length (MSA columns). Returns:
      * `column_identity`  — matches / (columns where at least one side is a residue)
      * `shorter_identity` — matches / length of the shorter ungapped sequence
      * `blosum62_norm`    — sum(BLOSUM62) over both-residue cols, normalised by the
                              average of the self-self scores. ~1.0 for identical seqs.
    Plus `aligned_cols` and `both_residue_cols` for diagnostics.
    """
    if len(seq_a) != len(seq_b):
        raise ValueError("sequences must be the same aligned length")
    matches = 0
    aligned_cols = 0
    both_residue_cols = 0
    blosum_sum = 0.0
    blosum_self_a = 0.0
    blosum_self_b = 0.0
    len_a = sum(1 for c in seq_a if c not in _GAP_CHARS)
    len_b = sum(1 for c in seq_b if c not in _GAP_CHARS)

    for ca, cb in zip(seq_a, seq_b, strict=False):
        a_gap = ca in _GAP_CHARS
        b_gap = cb in _GAP_CHARS
        if a_gap and b_gap:
            continue
        aligned_cols += 1
        if not a_gap and not b_gap:
            both_residue_cols += 1
            if ca.upper() == cb.upper():
                matches += 1
            blosum_sum += _blosum62_lookup(ca, cb)
            blosum_self_a += _blosum62_lookup(ca, ca)
            blosum_self_b += _blosum62_lookup(cb, cb)

    column_identity = matches / aligned_cols if aligned_cols else 0.0
    shorter = min(len_a, len_b)
    shorter_identity = matches / shorter if shorter else 0.0
    self_avg = 0.5 * (blosum_self_a + blosum_self_b)
    blosum62_norm = (blosum_sum / self_avg) if self_avg > 0 else 0.0
    return {
        "column_identity": column_identity,
        "shorter_identity": shorter_identity,
        "blosum62_norm": blosum62_norm,
        "aligned_cols": aligned_cols,
        "both_residue_cols": both_residue_cols,
    }


def pairwise_tm_detailed(pdb_a: Path, pdb_b: Path) -> dict[str, float] | None:
    """Run TM-align on two PDBs. Returns the four TM-align fields, or None on failure."""
    if tm_align is None or get_residue_data is None:
        return None
    parser = PDBParser(QUIET=True)
    try:
        sa = parser.get_structure("a", str(pdb_a))
        sb = parser.get_structure("b", str(pdb_b))
        coords_a, seq_a = get_residue_data(next(next(sa.get_models()).get_chains()))
        coords_b, seq_b = get_residue_data(next(next(sb.get_models()).get_chains()))
        if len(seq_a) < MIN_RESIDUES_FOR_TM or len(seq_b) < MIN_RESIDUES_FOR_TM:
            return None
        res = tm_align(coords_a, coords_b, seq_a, seq_b)
        return {
            "tm_norm_chain1": float(res.tm_norm_chain1),
            "tm_norm_chain2": float(res.tm_norm_chain2),
            "tm_avg": 0.5 * (float(res.tm_norm_chain1) + float(res.tm_norm_chain2)),
            "rmsd": float(res.rmsd),
        }
    # Narrow: missing PDB file (FileNotFoundError/OSError), empty/HETATM-only
    # PDB (StopIteration), TM-align reject (ValueError), or tmtools internal
    # error (RuntimeError). Other exceptions re-raise so code bugs aren't
    # silently swallowed as "skipped pair". See audit item 1.4.
    except (FileNotFoundError, OSError, StopIteration, ValueError, RuntimeError) as exc:
        logger.warning("TM-align failed for %s vs %s: %s", pdb_a.name, pdb_b.name, exc)
        return None


# ---------------------------------------------------------------------------
# MSA + PDB I/O
# ---------------------------------------------------------------------------


def _read_msa(og: str, *, cfg: Config) -> dict[str, str]:
    """Stream the OG's MSA from S3 and return `{accession: aligned_sequence}`.

    Falls back to the local first if needed. Mirrors `domain_splitting.msa_uri_for_orthogroup`
    so both modules find the same MSA file.
    """
    uri = ds.msa_uri_for_orthogroup(og, cfg=cfg)
    with bio_io.open_for_read(uri, mode="r") as fh:
        text = fh.read()
    if isinstance(text, bytes):
        text = text.decode("utf-8")
    seqs: dict[str, str] = {}
    for rec in SeqIO.parse(_stdlib_io.StringIO(text), "fasta"):
        acc = parse_uniprot_acc(rec.description) or parse_uniprot_acc(rec.id)
        if not acc:
            continue
        if acc in seqs:
            continue
        seqs[acc] = str(rec.seq)
    return seqs


# ---------------------------------------------------------------------------
# Per-OG orchestration
# ---------------------------------------------------------------------------


def _pair_row(
    a: str,
    b: str,
    aligned: dict[str, str],
    acc_to_pdb: dict[str, Path],
    acc_to_upid: dict[str, str],
    og: str,
) -> dict | None:
    """Compute one (a, b) row. Returns None if TM-align fails (matches the
    sequential semantics — failed pairs are dropped, not recorded)."""
    sim = pairwise_similarity(aligned[a], aligned[b])
    tm = pairwise_tm_detailed(acc_to_pdb[a], acc_to_pdb[b])
    if tm is None:
        return None
    return {
        "orthogroup": og,
        "acc_a": a,
        "acc_b": b,
        "upid_a": acc_to_upid[a],
        "upid_b": acc_to_upid[b],
        **sim,
        **tm,
    }


def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    force: bool = False,
    threads: int = 1,
) -> dict:
    """Compute the per-OG pairwise TM-score + sequence-similarity table.

    `threads` controls per-OG parallelism over the N²/2 TM-align pairs. The
    outer step driver already parallelises across OGs, so set `threads > 1`
    when running few large OGs sequentially (where the inner loop dominates),
    or leave at 1 when running many small OGs in parallel at the outer level.
    """
    cfg = cfg if cfg is not None else load_config()
    out_uri = paths.tm_pairs(og, cfg=cfg)
    if not force and bio_io.exists(out_uri):
        logger.info("%s: pair table already exists; skipping", og)
        return {"orthogroup": og, "skipped": True, "paths_written": []}

    aligned = _read_msa(og, cfg=cfg)
    n_total = len(aligned)
    if n_total < MIN_MEMBERS_WITH_STRUCTURE:
        return {
            "orthogroup": og,
            "n_total": n_total,
            "skipped": False,
            "status": "too_few_members",
            "paths_written": [],
        }

    acc_to_upid = ds.get_accession_to_upid(cfg)
    members_with_struct = [a for a in aligned if a in acc_to_upid]
    if len(members_with_struct) < MIN_MEMBERS_WITH_STRUCTURE:
        return {
            "orthogroup": og,
            "n_total": n_total,
            "n_with_structure": len(members_with_struct),
            "skipped": False,
            "status": "too_few_with_structure",
            "paths_written": [],
        }

    rows: list[dict] = []
    with tempfile.TemporaryDirectory(prefix=f"ab_tm_{og}_") as td:
        td_path = Path(td)
        # Download each member's PDB once
        acc_to_pdb: dict[str, Path] = {}
        for acc in members_with_struct:
            pdb = ds.download_pdb(acc, td_path / f"{acc}.pdb", cfg=cfg)
            if pdb is not None:
                acc_to_pdb[acc] = pdb
        if len(acc_to_pdb) < MIN_MEMBERS_WITH_STRUCTURE:
            return {
                "orthogroup": og,
                "n_total": n_total,
                "n_with_structure": len(members_with_struct),
                "n_pdbs_downloaded": len(acc_to_pdb),
                "skipped": False,
                "status": "too_few_pdbs",
                "paths_written": [],
            }
        accs = sorted(acc_to_pdb)
        pairs = list(combinations(accs, 2))
        if threads > 1 and len(pairs) > 1:
            # `loky` (default for n_jobs > 1) forks subprocesses, which inherit
            # acc_to_pdb / aligned by pickle; TM-align is CPU-bound C so processes
            # beat threads for the GIL-free speedup.
            results = Parallel(n_jobs=threads, backend="loky")(
                delayed(_pair_row)(a, b, aligned, acc_to_pdb, acc_to_upid, og) for a, b in pairs
            )
        else:
            results = [_pair_row(a, b, aligned, acc_to_pdb, acc_to_upid, og) for a, b in pairs]
        rows = [r for r in results if r is not None]

    if not rows:
        return {
            "orthogroup": og,
            "n_total": n_total,
            "n_with_structure": len(members_with_struct),
            "n_pdbs_downloaded": len(acc_to_pdb),
            "n_pairs_successful": 0,
            "skipped": False,
            "status": "no_successful_pairs",
            "paths_written": [],
        }

    df = pd.DataFrame(rows)
    with bio_io.open_for_write(out_uri, mode="w") as fh:
        df.to_csv(fh, index=False)

    return {
        "orthogroup": og,
        "n_total": n_total,
        "n_with_structure": len(members_with_struct),
        "n_pdbs_downloaded": len(acc_to_pdb),
        "n_pairs_attempted": (len(accs) * (len(accs) - 1)) // 2,
        "n_pairs_successful": int(len(df)),
        "skipped": False,
        "status": "ok",
        "paths_written": [out_uri],
    }
