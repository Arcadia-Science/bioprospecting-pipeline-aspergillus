"""Shared structure-comparison primitives: parse a PDB, TM-align two chains.

The essence operation behind three modalities — `tm_scores` (full-length
all-vs-all), `structural_peripherality` (sliced-domain all-vs-all), and
`og_structural_alignment` (all-vs-reference superposition) — is "compare two
protein structures with TM-align". Previously each module re-implemented the
PDB parse and the tmtools call inline, and the two all-vs-all modules also
re-parsed both PDBs on *every* pair (O(N²) redundant parses).

This module centralizes three layers:

  * `load_ca_coords`  — parse a PDB's first chain into (CA coords, sequence).
  * `compare_structures` — TM-align two *already-parsed* chains (coord-based, no
    disk), returning scores and optionally the rotation/translation transform.
  * `all_vs_all_tm` — parse each PDB **once**, then TM-align every unordered
    pair in parallel. The parse-once cache removes the O(N²) redundant parsing.

Callers keep their own per-pair schema (sequence-identity columns, length
filtering, MAD-z, superposition matrices) and build rows from the returned
comparisons.
"""

from __future__ import annotations
import logging
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

import numpy as np
from joblib import Parallel, delayed

try:
    from Bio.PDB import PDBParser
    from tmtools import tm_align
    from tmtools.io import get_residue_data
except ImportError:  # pragma: no cover
    PDBParser = None
    tm_align = None
    get_residue_data = None

logger = logging.getLogger(__name__)

#: Chains shorter than this are skipped — TM-align is ill-defined for a handful
#: of residues, and tmtools raises on degenerate input. Matches the threshold
#: the per-modality modules used before this extraction.
MIN_RESIDUES_FOR_TM: int = 5


@dataclass(frozen=True)
class TMComparison:
    """One TM-align result. `u`/`t` (3x3 rotation, length-3 translation) are
    populated only when `compare_structures(..., want_transform=True)`; the
    all-vs-all modules that only need scores leave them None."""

    tm_norm_chain1: float
    tm_norm_chain2: float
    tm_avg: float
    rmsd: float
    u: np.ndarray | None = None
    t: np.ndarray | None = None


def load_ca_coords(pdb_path: Path) -> tuple[np.ndarray, str] | None:
    """Parse a PDB's first chain into `(CA coords Nx3 float, one-letter seq)`.

    Returns None when tmtools/Bio.PDB is unavailable, the file is missing or
    malformed, or the chain is shorter than `MIN_RESIDUES_FOR_TM`. Callers treat
    None as "this structure can't participate in an alignment".
    """
    if get_residue_data is None:
        return None
    try:
        structure = PDBParser(QUIET=True).get_structure("s", str(pdb_path))
        chain = next(next(structure.get_models()).get_chains())
        coords, seq = get_residue_data(chain)
        if len(seq) < MIN_RESIDUES_FOR_TM:
            return None
        return np.asarray(coords, dtype=float), seq
    except (FileNotFoundError, OSError, StopIteration, ValueError, RuntimeError) as exc:
        logger.warning("load_ca_coords(%s): %s: %s", pdb_path, type(exc).__name__, exc)
        return None


def compare_structures(
    coords_a: np.ndarray,
    seq_a: str,
    coords_b: np.ndarray,
    seq_b: str,
    want_transform: bool = False,
) -> TMComparison | None:
    """TM-align two already-parsed chains. Returns None on TM-align failure.

    `tm_avg` is the mean of the two length-normalised TM scores — the
    symmetrised score every caller uses. `want_transform` additionally returns
    the rotation `u` and translation `t` for superposition.
    """
    if tm_align is None:
        return None
    try:
        res = tm_align(coords_a, coords_b, seq_a, seq_b)
    except (ValueError, RuntimeError) as exc:
        logger.warning("compare_structures failed: %s: %s", type(exc).__name__, exc)
        return None
    tm1 = float(res.tm_norm_chain1)
    tm2 = float(res.tm_norm_chain2)
    return TMComparison(
        tm_norm_chain1=tm1,
        tm_norm_chain2=tm2,
        tm_avg=0.5 * (tm1 + tm2),
        rmsd=float(res.rmsd),
        u=np.asarray(res.u, dtype=float) if want_transform else None,
        t=np.asarray(res.t, dtype=float) if want_transform else None,
    )


def _compare_indexed(
    coords_a: tuple[np.ndarray, str] | None,
    coords_b: tuple[np.ndarray, str] | None,
    i: int,
    j: int,
    want_transform: bool,
) -> tuple[int, int, TMComparison | None]:
    if coords_a is None or coords_b is None:
        return i, j, None
    cmp = compare_structures(coords_a[0], coords_a[1], coords_b[0], coords_b[1], want_transform)
    return i, j, cmp


def all_vs_all_tm(
    pdb_paths: list[Path | None],
    threads: int = 1,
    want_transform: bool = False,
) -> list[tuple[int, int, TMComparison | None]]:
    """Parse each PDB once, then TM-align every unordered pair (upper triangle).

    `pdb_paths[i] is None` marks a member with no downloadable structure. The
    result is one `(i, j, TMComparison | None)` per pair in `combinations(range(n), 2)`
    order; `None` means either member failed to parse or the alignment failed —
    callers drop those pairs, exactly as the inline loops did before.

    Only the two coordinate tuples a task needs are shipped to each `loky`
    worker (not the whole cache), so the parse-once win isn't undone by pickling.
    """
    coords_cache = [load_ca_coords(p) if p is not None else None for p in pdb_paths]
    pair_indices = list(combinations(range(len(pdb_paths)), 2))
    if threads > 1 and len(pair_indices) > 1:
        return Parallel(n_jobs=threads, backend="loky")(
            delayed(_compare_indexed)(coords_cache[i], coords_cache[j], i, j, want_transform)
            for i, j in pair_indices
        )
    return [
        _compare_indexed(coords_cache[i], coords_cache[j], i, j, want_transform)
        for i, j in pair_indices
    ]


__all__ = [
    "MIN_RESIDUES_FOR_TM",
    "TMComparison",
    "load_ca_coords",
    "compare_structures",
    "all_vs_all_tm",
]
