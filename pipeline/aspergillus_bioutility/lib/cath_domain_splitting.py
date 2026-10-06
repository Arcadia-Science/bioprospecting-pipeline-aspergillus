"""Fold-CATH domain splitting — the pipeline's structural domain-calling method.

Ported from the standalone ``aspdomains`` package
(``2026-aspergillus-domain-splitting``, colleague's proof-of-principle). This module
holds the *algorithm only*; wiring into the pipeline (fetch structures, emit the
manifest / per-domain FASTAs / sliced PDBs) lives in the same-named adapter/step and
the shared ``domain_common`` helpers — see ``ARCHITECTURE.md`` §"Domain splitting".

Pipeline, per orthogroup, on AlphaFold structures only (structureless members are
ignored — a deliberate design choice, D2 in the plan):

    search  -> foldseek easy-search of every structure vs CATH50 (3Di structural align)
    assign  -> greedy trim-or-reject tiling into non-overlapping segments per protein
    merge   -> per-OG: fold superfamilies that contend for one resolved region (overlapping
               eligible hits within `competing_bits` of the tile-defining hit) into a
               composite `cath` id (see
               merge_competing_superfamilies)
    subtype -> structural subtyping within each CATH-H (foldseek all-vs-all TM + clustering)

See ``METHODOLOGY.md`` in the upstream repo for the full rationale. The one substantive
change from a naive port is the ``alntmscore`` clamp in :func:`segment_tm_matrix`
(foldseek overshoots TM > 1.0 on near-identical hits; unclamped it yields negative
distances that scipy rejects).
"""

from __future__ import annotations
import logging
import shutil
import subprocess
import tempfile
from collections import Counter, defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import squareform

from .. import io as bio_io
from .. import paths
from ..config import Config, load_config
from . import domain_common as ds

logger = logging.getLogger(__name__)

# foldseek easy-search output columns. `tstart/tend/tlen` are required by the
# target-coverage gate in `tile_domains`.
FORMAT_OUTPUT = "query,theader,qstart,qend,qlen,evalue,bits,alntmscore,lddt,tstart,tend,tlen"
HIT_COLUMNS = FORMAT_OUTPUT.split(",")


@dataclass(frozen=True)
class Params:
    """Tunable knobs (defaults match the upstream ``aspdomains`` proof-of-principle)."""

    max_overlap: int = 30  # largest neighbour overlap (aa) that is trimmed not rejected
    min_hit_length: int = 40  # floor on any painted segment (must be > max_overlap)
    min_target_coverage: float = 0.75  # min frac of the reference CATH domain a segment must cover
    min_plddt: float = 60.0  # proteins below this mean pLDDT are flagged low_confidence
    subtype_method: str = "average"  # linkage method for structural subtyping
    tm_threshold: float = 0.5  # TM-score cut for merging segments into one subtype
    ambig_margin: float = 0.10  # supersplit: flag ambiguous if best−2nd slot TM gap < this
    foldseek_sensitivity: float = 9.5  # subtyping all-vs-all foldseek -s
    foldseek_max_evalue: float = 1000.0  # subtyping all-vs-all foldseek -e
    competing_bits: float = 50.0  # maximum score deficit from the tile-defining hit
    min_reciprocal_overlap: float = 0.80  # overlap must cover this fraction of both spans
    tiling_bits_window: float = 50.0  # maximum score deficit for a longer same-CATH hit
    tiling_min_seed_overlap: float = 0.80  # fraction of the seed hit covered by an alternative


def _params_from_cfg(cfg: Config) -> Params:
    """Build the tiling/subtyping Params from the analysis config — the single
    object threaded through tile/assign/subtype, so no per-knob prop-drilling."""
    d = cfg.analysis.domain_splitting
    return Params(
        max_overlap=d.max_overlap,
        min_hit_length=d.min_hit_length,
        min_target_coverage=d.min_target_coverage,
        min_plddt=d.min_plddt,
        tm_threshold=d.tm_threshold,
        ambig_margin=d.ambig_margin,
        min_reciprocal_overlap=d.min_reciprocal_overlap,
        tiling_bits_window=d.tiling_bits_window,
        tiling_min_seed_overlap=d.tiling_min_seed_overlap,
        foldseek_sensitivity=d.foldseek.sensitivity,
        foldseek_max_evalue=d.foldseek.max_evalue,
    )


@dataclass
class Segment:
    accession: str
    target: str
    cath: str
    start: int
    end: int
    raw_start: int
    raw_end: int
    source_bits: float  # original hit score, preserved even when its span is trimmed


@dataclass
class MdsPanel:
    cath: str
    coords: np.ndarray
    labels: list[str]
    variance: float


# ---------------------------------------------------------------------------
# CATH resolution
# ---------------------------------------------------------------------------


def load_cath_map(cath_domain_list: Path) -> dict[str, str]:
    """Map classic CATH domain id (e.g. ``3itkA01``) -> ``C.A.T.H`` superfamily code."""
    mapping: dict[str, str] = {}
    for line in Path(cath_domain_list).read_text().splitlines():
        if line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 5:  # skip blank / malformed lines (need id + C.A.T.H)
            continue
        mapping[parts[0]] = ".".join(parts[1:5])
    return mapping


def cath_from_theader(theader: str, cath_map: dict[str, str]) -> str | None:
    """Resolve a foldseek target header to its ``C.A.T.H`` code.

    ``af_*`` AlphaFold targets carry the code as the header suffix; classic CATH domain
    ids are looked up in ``cath_map``.

    The staged CATH50 DB uses bare ids (e.g. ``af_A0A023GPK8_21_130_2.60.40.10``),
    so ``theader`` is a single token. A DB rebuilt with descriptive FASTA headers
    (``"<id>  some description"``) would carry trailing tokens; take the leading
    whitespace token so resolution stays robust to that and doesn't raise for the
    whole OG. Empty / whitespace-only headers don't resolve.
    """
    tokens = theader.split()
    if not tokens:
        return None
    tid = tokens[0]
    if tid.startswith("af_"):
        token = tid.rsplit("_", 1)[-1]
        return token if token.count(".") == 3 else None
    return cath_map.get(tid)


def resolve_cath(hits: pd.DataFrame, cath_map: dict[str, str]) -> pd.DataFrame:
    """Add a ``cath`` column; raise if any target header fails to resolve."""
    hits = hits.copy()
    hits["cath"] = hits["theader"].map(lambda t: cath_from_theader(t, cath_map))
    unresolved = sorted(hits.loc[hits["cath"].isna(), "theader"].unique())
    if unresolved:
        raise ValueError(
            f"{len(unresolved)} target headers did not resolve to a CATH superfamily "
            f"(missing from cath-domain-list or malformed af_ code): {unresolved[:10]}"
        )
    return hits


# ---------------------------------------------------------------------------
# Structure helpers (fast line-based PDB parsing; matches the upstream port)
# ---------------------------------------------------------------------------


def protein_features(pdb: Path) -> tuple[int, float]:
    """Return (residue count, mean pLDDT) from a PDB's CA atoms (pLDDT = B-factor col)."""
    residues: set[tuple[str, str]] = set()
    plddt: list[float] = []
    for line in Path(pdb).read_text().splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            # resSeq is PDB cols 23-26 (index [22:26]) — same span excise_segment
            # parses, so residue identity is consistent between the two. AlphaFold
            # chains are numbered 1..N continuously with no insertion codes.
            residues.add((line[21], line[22:26].strip()))
            plddt.append(float(line[60:66]))
    if not plddt:
        return 0, 0.0
    return len(residues), sum(plddt) / len(plddt)


def excise_segment(pdb_lines: list[str], start: int, end: int, out: Path) -> None:
    """Write a mini-PDB with only the ATOM records whose residue number is in [start, end]."""
    kept = [ln for ln in pdb_lines if ln.startswith("ATOM") and start <= int(ln[22:26]) <= end]
    out.write_text("".join(kept) + "END\n")


# ---------------------------------------------------------------------------
# search — foldseek vs CATH50
# ---------------------------------------------------------------------------


def ensure_cath_reference(cfg: Config) -> None:
    """Validate the local CATH50 DB + domain list are present; raise a clear error if not.

    The CATH50 reference is provisioned locally, once, up front — build it from source with
    ``foldseek databases CATH50`` + the domain-list curl via
    ``python -m aspergillus_bioutility.steps.acquire.acquire_cath`` (or ``make stage-cath``);
    see ``data/reference/README.md``. The per-OG step only reads the local files
    (`cfg.cath_db_local` / `cfg.cath_domain_list_local`), so there is no download — and no
    cross-task race — in the analysis hot path.
    """
    missing = [
        str(p)
        for p in (Path(cfg.cath_db_local), Path(cfg.cath_domain_list_local))
        if not p.exists()
    ]
    if missing:
        raise FileNotFoundError(
            "CATH50 reference not found locally: "
            + ", ".join(missing)
            + ". Provision it once with "
            "`python -m aspergillus_bioutility.steps.acquire.acquire_cath` "
            "(foldseek databases CATH50 + domain-list curl) — see data/reference/README.md."
        )


def run_foldseek_search(
    pdb_paths: list[Path],
    db_path: Path,
    out_hits: Path,
    tmp_dir: Path,
    *,
    evalue: float = 0.001,
    threads: int = 8,
) -> Path:
    """Run ``foldseek easy-search`` of ``pdb_paths`` vs the CATH50 DB → ``out_hits`` TSV.

    foldseek's stdout/stderr are captured (it prints a verbose MMseqs banner + progress
    per search) so they don't flood the console / bury the pipeline's progress output; on
    failure the tail of stderr is logged before re-raising.
    """
    out_hits.parent.mkdir(parents=True, exist_ok=True)
    pdbs = [str(p) for p in sorted(pdb_paths)]
    try:
        subprocess.run(
            [
                "foldseek",
                "easy-search",
                *pdbs,
                str(db_path),
                str(out_hits),
                str(tmp_dir),
                "--format-output",
                FORMAT_OUTPUT,
                "-e",
                str(evalue),
                "--threads",
                str(threads),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
    except subprocess.CalledProcessError as exc:
        logger.error(
            "foldseek easy-search failed (exit %s); stderr tail:\n%s",
            exc.returncode,
            (exc.stderr or "")[-2000:],
        )
        raise
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)
    return out_hits


# ---------------------------------------------------------------------------
# assign — greedy trim-or-reject tiling
# ---------------------------------------------------------------------------


def _fit_hit(hit: pd.Series, length: int, painted: list[Segment], params: Params) -> Segment | None:
    """Evaluate one hit against occupied intervals without modifying the tiling."""
    if int(hit["qend"]) - int(hit["qstart"]) + 1 < params.min_hit_length:
        return None
    target_coverage = (int(hit["tend"]) - int(hit["tstart"]) + 1) / int(hit["tlen"])
    if target_coverage < params.min_target_coverage:
        return None
    raw_start, raw_end = int(hit["qstart"]), min(int(hit["qend"]), length)
    overlaps = [(seg, min(raw_end, seg.end) - max(raw_start, seg.start) + 1) for seg in painted]
    overlaps = [(seg, ov) for seg, ov in overlaps if ov > 0]
    if any(ov > params.max_overlap for _, ov in overlaps):
        return None
    start = max([raw_start] + [seg.end + 1 for seg, _ in overlaps if seg.start <= raw_start])
    end = min([raw_end] + [seg.start - 1 for seg, _ in overlaps if seg.start > raw_start])
    if end - start + 1 < params.min_hit_length:
        return None
    retained = (end - start + 1) / (raw_end - raw_start + 1)
    if target_coverage * retained < params.min_target_coverage:
        return None
    return Segment(
        str(hit["query"]),
        str(hit["theader"]),
        str(hit["cath"]),
        start,
        end,
        raw_start,
        raw_end,
        float(hit["bits"]),
    )


def tile_domains(hits: pd.DataFrame, length: int, params: Params) -> list[Segment]:
    """Tile one protein's hits into non-overlapping segments (see METHODOLOGY §3).

    Visit hits by bit score, then length, with deterministic ties. For each viable
    seed, prefer a longer same-CATH hit within ``tiling_bits_window`` bits and
    covering at least ``tiling_min_seed_overlap`` of the seed's original span.
    Choose the longest valid retained tile, breaking ties by ranked hit order.
    The score window stays anchored to the seed; selection does not recurse.
    """
    ranked = hits.assign(hit_length=hits["qend"] - hits["qstart"] + 1)
    ranked = ranked[ranked["hit_length"] >= params.min_hit_length]
    ranked = ranked.sort_values(
        ["bits", "hit_length", "qstart", "qend", "theader", "cath"],
        ascending=[False, False, True, True, True, True],
    )

    painted: list[Segment] = []
    for _, hit in ranked.iterrows():
        seed = _fit_hit(hit, length, painted, params)
        if seed is None:
            continue
        seed_length = seed.raw_end - seed.raw_start + 1
        candidate_end = ranked["qend"].clip(upper=length)
        overlap = (
            candidate_end.clip(upper=seed.raw_end) - ranked["qstart"].clip(lower=seed.raw_start) + 1
        ).clip(lower=0)
        alternatives = ranked[
            (ranked["query"] == hit["query"])
            & (ranked["cath"] == hit["cath"])
            & (ranked["bits"] >= hit["bits"] - params.tiling_bits_window)
            & (ranked["bits"] <= hit["bits"])
            & (candidate_end - ranked["qstart"] + 1 > seed_length)
            & (overlap / seed_length >= params.tiling_min_seed_overlap)
        ]
        best = seed
        for _, alternative in alternatives.iterrows():
            fitted = _fit_hit(alternative, length, painted, params)
            if fitted is not None and fitted.end - fitted.start > best.end - best.start:
                best = fitted
        # Keep coordinates, target, CATH and source_bits from the same selected hit.
        painted.append(best)
    return sorted(painted, key=lambda s: s.start)


def _pdb_query_to_accession(query: str) -> str:
    """Reduce foldseek's ``query`` field to the bare accession (the PDB stem).

    foldseek may emit ``query`` as a bare stem, a ``.pdb`` basename, or a full
    path depending on version/how inputs were passed. ``assign_domains`` matches
    ``hits["query"] == pdb.stem``; if the two forms disagree the match yields
    zero hits for *every* protein and the whole OG silently reports ``no_clusters``.
    Normalising here makes that match robust.
    """
    name = Path(query).name
    return name[:-4] if name.endswith(".pdb") else name


def assign_domains(
    hits: pd.DataFrame, structures: Path, params: Params
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Tile every structure in ``structures`` and return (domains_raw, proteins) frames."""
    hits = hits.copy()
    hits["query"] = hits["query"].map(_pdb_query_to_accession)
    hit_counts = hits.groupby("query").size()
    segments: list[Segment] = []
    protein_rows: list[tuple[str, int, float, bool, int, int]] = []
    for pdb in sorted(Path(structures).glob("*.pdb")):
        accession = pdb.stem
        length, plddt = protein_features(pdb)
        protein_hits = pd.DataFrame(hits[hits["query"] == accession])
        protein_segments = tile_domains(protein_hits, length, params) if len(protein_hits) else []
        segments.extend(protein_segments)
        protein_rows.append(
            (
                accession,
                length,
                round(plddt, 2),
                bool(plddt < params.min_plddt),
                int(hit_counts.get(accession, 0)),
                len(protein_segments),
            )
        )

    domains = pd.DataFrame(
        [asdict(s) for s in segments],
        columns=[
            "accession",
            "target",
            "cath",
            "start",
            "end",
            "raw_start",
            "raw_end",
            "source_bits",
        ],
    )
    proteins = pd.DataFrame(
        protein_rows,
        columns=["accession", "length", "mean_plddt", "low_confidence", "n_hits", "n_segments"],
    )
    return domains, proteins


# ---------------------------------------------------------------------------
# Competing-superfamily merge — collapse CATH superfamilies that contend for the
# same resolved region into one composite domain id, scoped to the OG.
# ---------------------------------------------------------------------------


def _uf_find(parent: dict[str, str], x: str) -> str:
    """Union-find root of `x` with path compression (`parent` grows in place)."""
    parent.setdefault(x, x)
    root = x
    while parent[root] != root:
        root = parent[root]
    while parent[x] != root:
        parent[x], x = root, parent[x]
    return root


def _uf_union(parent: dict[str, str], a: str, b: str) -> None:
    parent[_uf_find(parent, a)] = _uf_find(parent, b)


def merge_competing_superfamilies(
    domains: pd.DataFrame, hits: pd.DataFrame, params: Params
) -> pd.DataFrame:
    """Relabel `domains['cath']` to per-OG composite ids where CATH superfamilies compete.

    A competitor's query span must overlap at least ``min_reciprocal_overlap``
    of BOTH its own span and the final tile's span (inclusive residue counts).
    It must pass the tiler's minimum hit-length and target-coverage gates, and
    score at least ``source_bits - params.competing_bits``. ``source_bits`` is
    the original score of the hit that defined the tile, preserved through
    trimming. The tile's CATH label is unioned with each qualifying competitor.

    Unions propagate transitively across the OG. Each group of >1 superfamily is
    renamed to ``'-'.join(sorted(members))`` (alphanumeric), and every segment
    carrying any member takes that composite id.

    Scope is the passed frames (one OG): a superfamily merges only where its
    competitors co-occur, so the identical CATH code stays plain in another OG
    where they do not. Reciprocal overlap permits small boundary differences
    while rejecting matches between a short piece and a much larger region.
    Non-competing OGs are returned unchanged.
    """
    if domains.empty:
        return domains
    h = hits.assign(_acc=hits["query"].map(_pdb_query_to_accession))
    hit_length = h["qend"] - h["qstart"] + 1
    target_coverage = (h["tend"] - h["tstart"] + 1) / h["tlen"]
    h = h[(hit_length >= params.min_hit_length) & (target_coverage >= params.min_target_coverage)]
    parent: dict[str, str] = {}
    for seg in domains.itertuples():
        candidates = h[h["_acc"] == seg.accession]
        overlap = (
            candidates["qend"].clip(upper=seg.end) - candidates["qstart"].clip(lower=seg.start) + 1
        ).clip(lower=0)
        tile_length = seg.end - seg.start + 1
        candidate_length = candidates["qend"] - candidates["qstart"] + 1
        competitors = candidates[
            (overlap / tile_length >= params.min_reciprocal_overlap)
            & (overlap / candidate_length >= params.min_reciprocal_overlap)
            & (candidates["bits"] >= seg.source_bits - params.competing_bits)
        ]
        if competitors.empty:
            continue
        fams = sorted(set(competitors["cath"].dropna().astype(str)))
        for other in fams:
            if other != str(seg.cath):
                _uf_union(parent, str(seg.cath), other)
    if not parent:
        return domains

    groups: dict[str, set[str]] = defaultdict(set)
    for fam in list(parent):
        groups[_uf_find(parent, fam)].add(fam)
    composite = {
        m: "-".join(sorted(members))
        for members in groups.values()
        if len(members) > 1
        for m in members
    }
    if not composite:
        return domains
    domains = domains.copy()
    domains["cath"] = domains["cath"].astype(str).map(lambda c: composite.get(c, c))
    return domains


# ---------------------------------------------------------------------------
# subtype — structural subtyping within an H
# ---------------------------------------------------------------------------


def cluster_average_linkage(tm: np.ndarray, tm_threshold: float) -> np.ndarray:
    """Average-linkage hierarchical clustering on ``1 - TM``, cut at ``1 - tm_threshold``."""
    if tm.shape[0] == 1:
        return np.array([1])
    dist = 1.0 - tm
    np.fill_diagonal(dist, 0.0)
    dist = np.minimum(dist, dist.T)
    linkage_matrix = linkage(squareform(dist, checks=False), method="average")
    return fcluster(linkage_matrix, t=1.0 - tm_threshold, criterion="distance")


CLUSTER_METHODS = {"average": cluster_average_linkage}


def match_seg_id(name: str, seg_ids: set[str]) -> str | None:
    """Map a foldseek query/target name back to a segment id (strips .pdb / trailing chunk)."""
    base = name[:-4] if name.endswith(".pdb") else name
    if base in seg_ids:
        return base
    if "_" in base and base.rsplit("_", 1)[0] in seg_ids:
        return base.rsplit("_", 1)[0]
    return None


def segment_tm_matrix(
    seg_ids: list[str],
    seg_dir: Path,
    threads: int,
    *,
    sensitivity: float = 9.5,
    max_evalue: float = 1000.0,
) -> np.ndarray:
    """foldseek all-vs-all TM matrix over the mini-PDBs in ``seg_dir`` (symmetrised, clamped)."""
    aln = seg_dir.parent / f"{seg_dir.name}_aln.tsv"
    tmp = seg_dir.parent / f"{seg_dir.name}_tmp"
    tm = np.zeros((len(seg_ids), len(seg_ids)))
    np.fill_diagonal(tm, 1.0)
    try:
        subprocess.run(
            [
                "foldseek",
                "easy-search",
                str(seg_dir),
                str(seg_dir),
                str(aln),
                str(tmp),
                "-s",
                str(sensitivity),
                "--max-seqs",
                "100000",
                "-e",
                str(max_evalue),
                "--format-output",
                "query,target,alntmscore",
                "--threads",
                str(threads),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
    except subprocess.CalledProcessError as exc:
        logger.error(
            "foldseek all-vs-all (subtyping) failed for %s (exit %s); stderr tail:\n%s",
            seg_dir.name,
            exc.returncode,
            (exc.stderr or "")[-2000:],
        )
        raise
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    # foldseek writes no alignment file when there are zero cross-hits; the
    # seeded identity diagonal (every off-diagonal = 0 = max distance) is the
    # correct fallback, so return it rather than crashing on a missing file.
    if not aln.exists():
        return tm
    index = {sid: i for i, sid in enumerate(seg_ids)}
    ids = set(seg_ids)
    for line in aln.read_text().splitlines():
        query, target, score = line.split("\t")
        qi, ti = match_seg_id(query, ids), match_seg_id(target, ids)
        if qi is None or ti is None:
            continue
        # foldseek's alntmscore can overshoot 1.0 by a few thousandths on
        # self/near-identical hits (a numerical artifact — TM-score is bounded
        # in [0,1]). Clamp so `1.0 - tm` stays non-negative downstream.
        value = min(1.0, max(0.0, float(score)))
        i, j = index[qi], index[ti]
        tm[i, j] = tm[j, i] = max(tm[i, j], value)
    return tm


def classical_mds(dist: np.ndarray) -> tuple[np.ndarray, float]:
    """Classical MDS of a distance matrix → (2D coords, fraction of variance in top 2)."""
    n = dist.shape[0]
    centering = np.eye(n) - np.ones((n, n)) / n
    gram = -0.5 * centering @ (dist**2) @ centering
    values, vectors = np.linalg.eigh(gram)
    order = np.argsort(values)[::-1]
    values, vectors = values[order], vectors[:, order]
    top = np.clip(values[:2], 0.0, None)
    coords = vectors[:, :2] * np.sqrt(top)
    positive = np.clip(values, 0.0, None).sum()
    variance = float(top.sum() / positive) if positive > 0 else 0.0
    return coords, variance


def _assign_slots(
    accs: list[str], starts: list[int], tm: np.ndarray, k: int, ambig_margin: float
) -> tuple[list[int], list[bool]]:
    """Split one subtype's segments into `k` positional/structural slots (supersplit).

    A subtype whose segments recur within single proteins (k = max segments per protein)
    is really k distinct domains (e.g. a helicase's two RecA lobes). This assigns every
    segment — including proteins that only have some of the k — to a slot:

    * Seed slots from proteins that have all k segments, ordered N→C by start; those
      define per-slot structural reference sets.
    * Assign each protein's segments to distinct slots by mean TM to each slot's refs
      (optimal one-per-protein matching); lone segments go to their best-matching slot.
      A sole complete seed keeps its positional slots but is marked ambiguous:
      there are no independent same-slot references to validate its assignment.
    * Flag a segment **ambiguous** when it fails to *prefer* one slot: the gap between its
      best and second-best slot score is below `ambig_margin`. Absolute similarity to the
      second slot is deliberately NOT used — folds within one superfamily are all broadly
      similar, so a cleanly-assigned lobe still scores moderately on the other slot; only a
      near-tie (a mis-tiled chunk genuinely spanning >1 slot) is ambiguous.

    Returns (slot_of, ambiguous), aligned to the input order.
    """
    n = len(accs)
    by_acc: dict[str, list[int]] = {}
    for i, a in enumerate(accs):
        by_acc.setdefault(a, []).append(i)

    complete = [idxs for idxs in by_acc.values() if len(idxs) == k]
    slot_seed: list[list[int]] = [[] for _ in range(k)]
    for idxs in complete:
        for slot, i in enumerate(sorted(idxs, key=lambda j: starts[j])):
            slot_seed[slot].append(i)
    if all(not s for s in slot_seed):  # no complete protein — seed by global start rank
        for r, i in enumerate(sorted(range(n), key=lambda j: starts[j])):
            slot_seed[min(r, k - 1)].append(i)

    def score(i: int, slot: int) -> float:
        refs = [m for m in slot_seed[slot] if m != i]
        return float(np.mean([tm[i, m] for m in refs])) if refs else -1.0

    slot_of = [0] * n
    ambiguous = [False] * n
    for idxs in by_acc.values():
        if len(complete) == 1 and len(idxs) == k:
            # Leave-one-out empties every own-slot reference for the sole seed.
            # Keep the anchors, but exclude these unvalidated segments from scoring.
            for slot, i in enumerate(sorted(idxs, key=lambda j: starts[j])):
                slot_of[i] = slot
                ambiguous[i] = True
            continue
        S = np.array([[score(i, s) for s in range(k)] for i in idxs])
        if len(idxs) == 1:
            slot_of[idxs[0]] = int(np.argmax(S[0]))
        else:
            rows, cols = linear_sum_assignment(-S)  # optimal one-per-slot
            for r, c in zip(rows, cols, strict=False):
                slot_of[idxs[r]] = int(c)
        # Ambiguity is per-segment and assignment-independent: does it discriminate
        # between slots? Small best−second gap ⇒ it doesn't ⇒ ambiguous.
        for r, i in enumerate(idxs):
            top = np.sort(S[r])[::-1]
            if len(top) >= 2 and (top[0] - top[1]) < ambig_margin:
                ambiguous[i] = True
    return slot_of, ambiguous


def assign_subtypes(
    domains: pd.DataFrame,
    structures: Path,
    params: Params,
    workroot: Path,
    threads: int,
    supersplit: bool = False,
) -> tuple[pd.DataFrame, list[MdsPanel]]:
    """Add ``struct_subtype`` by clustering each CATH-H group's segments by structure.

    For each H with ≥2 segments: excise each segment to a mini-PDB, run foldseek all-vs-all,
    cluster the TM matrix, and label ``H.1, H.2, …`` by cluster size. Singleton H groups get
    ``H.1`` directly. Returns the augmented frame and the MDS panels for H's that split.
    """
    domains = domains.copy()
    # seg_id uses "__" as a delimiter and `match_seg_id` parses foldseek's
    # query/target names back through it. An accession containing "__" would make
    # that round-trip ambiguous. UniProt accessions never do; fail loudly rather
    # than silently mis-map if a non-UniProt id ever does.
    _acc = domains["accession"].astype(str)
    if _acc.str.contains("__").any():
        bad = sorted(_acc[_acc.str.contains("__")].unique())
        raise ValueError(
            f"accession(s) contain the '__' seg_id delimiter, breaking segment-id "
            f"parsing in structural subtyping: {bad[:10]}"
        )
    domains["seg_id"] = (
        _acc + "__" + domains["start"].astype(str) + "__" + domains["end"].astype(str)
    )
    cluster_fn = CLUSTER_METHODS[params.subtype_method]

    pdb_cache: dict[str, list[str]] = {}
    subtype_of: dict[str, str] = {}
    ambiguous_of: dict[str, bool] = {}
    panels: list[MdsPanel] = []
    for cath, group in domains.groupby("cath"):
        hdir = workroot / str(cath).replace(".", "_")
        hdir.mkdir(parents=True, exist_ok=True)
        seg_ids: list[str] = []
        seg_accs: list[str] = []
        seg_starts: list[int] = []
        for row in group.itertuples():
            if row.accession not in pdb_cache:
                pdb_cache[row.accession] = (
                    Path(structures, f"{row.accession}.pdb").read_text().splitlines(keepends=True)
                )
            excise_segment(
                pdb_cache[row.accession],
                int(row.start),
                int(row.end),
                hdir / f"{row.seg_id}.pdb",
            )
            seg_ids.append(row.seg_id)
            seg_accs.append(str(row.accession))
            seg_starts.append(int(row.start))

        if len(seg_ids) == 1:
            subtype_of[seg_ids[0]] = f"{cath}.1"
            continue

        tm = segment_tm_matrix(
            seg_ids,
            hdir,
            threads,
            sensitivity=params.foldseek_sensitivity,
            max_evalue=params.foldseek_max_evalue,
        )
        clusters = cluster_fn(tm, params.tm_threshold)
        sizes = Counter(clusters.tolist())
        ordered = sorted(sizes.items(), key=lambda kv: (-kv[1], kv[0]))
        rank = {cid: k + 1 for k, (cid, _) in enumerate(ordered)}
        labels = [f"{cath}.{rank[cid]}" for cid in clusters.tolist()]
        for sid, lab in zip(seg_ids, labels, strict=False):
            subtype_of[sid] = lab
        if len(sizes) >= 2:
            coords, variance = classical_mds(1.0 - tm)
            panels.append(MdsPanel(str(cath), coords, labels, variance))

        # supersplit: a subtype whose segments recur within one protein is really
        # >1 domain (e.g. two RecA lobes). Split it into positional/structural slots
        # so each becomes its own struct_subtype -> its own domainN (no _copy pooling),
        # and flag near-ties or unsupported seed assignments as ambiguous.
        if supersplit:
            for sub in sorted(set(labels)):
                members = [i for i, lab in enumerate(labels) if lab == sub]
                m_accs = [seg_accs[i] for i in members]
                k = max(Counter(m_accs).values())
                if k < 2:
                    continue
                m_starts = [seg_starts[i] for i in members]
                tm_sub = tm[np.ix_(members, members)]
                slot_of, ambig = _assign_slots(m_accs, m_starts, tm_sub, k, params.ambig_margin)
                for j, i in enumerate(members):
                    subtype_of[seg_ids[i]] = f"{sub}_s{slot_of[j] + 1}"
                    if ambig[j]:
                        ambiguous_of[seg_ids[i]] = True

    domains["struct_subtype"] = domains["seg_id"].map(subtype_of)
    # Every segment must receive a struct_subtype. A NaN here would silently
    # become the literal string "nan" once `_to_labelled` does `.astype(str)`,
    # flowing into the manifest / FASTA writer as a bogus domain label. Fail
    # loudly instead — a gap means an internal bug in the assignment above.
    if domains["struct_subtype"].isna().any():
        missing = domains.loc[domains["struct_subtype"].isna(), "seg_id"].tolist()
        raise ValueError(
            f"{len(missing)} segment(s) did not receive a struct_subtype "
            f"(internal subtype-assignment bug): {missing[:10]}"
        )
    domains["ambiguous"] = domains["seg_id"].map(lambda s: ambiguous_of.get(s, False))
    return domains.drop(columns=["seg_id"]), panels


# ---------------------------------------------------------------------------
# Pipeline integration (adapter): fold-CATH domains -> the pipeline's manifest,
# per-domain FASTAs, sliced PDBs, and complete-members — the canonical schema every
# downstream modality consumes.
# ---------------------------------------------------------------------------

#: manifest `source` value marking rows produced by this method.
SOURCE = "foldseek_cath"

#: Early-stop threshold. An OG is worth analysing only if at least one base
#: domain is shared by this many members; otherwise domain_splitting closes the
#: gate and the orchestrator drops the OG from every downstream per-OG step.
#: Hardcoded for now — surfaced as config later with the rest of the tunables.
MIN_GATE_DOMAIN_MEMBERS = 10


@dataclass
class DomainSplitSummary:
    """The per-OG summary row for domain splitting — one typed schema for the
    success, skip, and skip-if-exists paths so `domain_index.csv` has identical
    columns for every OG (previously the skip paths silently dropped
    `n_structureless` / `n_domain_rows` / `n_subtypes` / `n_ambiguous`, which then
    came back as NaN). Field order == the CSV column order. The step CLI /
    orchestrator serialize this via `asdict`."""

    orthogroup: str
    status: str
    skipped: bool
    n_members: int = 0
    n_with_structure: int = 0
    n_structureless: int = 0
    n_clusters: int = 0
    n_domain_rows: int = 0
    n_subtypes: int = 0
    n_ambiguous: int = 0
    #: Largest per-base-domain member count (excludes ambiguous rows). Drives the
    #: early-stop gate; the orchestrator filters downstream steps on `gate_open`.
    max_domain_members: int = 0
    gate_open: bool = False
    annotation_source: str = SOURCE
    paths_written: list[str] = field(default_factory=list)


def map_subtypes_to_labels(domains: pd.DataFrame) -> pd.DataFrame:
    """D1: add a `domain_label` (`domainN[_copyK]`) column to a fold-CATH `domains` frame.

    Each distinct ``struct_subtype`` becomes an ordinal ``domainN`` ranked by total span
    across the OG (largest = ``domain1``), matching the upstream colour ranking. Multiple
    segments of the *same* subtype within one protein (tandem copies) get ``_copyK`` suffixes
    ordered by position. ``cath`` / ``struct_subtype`` are preserved as provenance columns.
    """
    df = domains.copy()
    span = df["end"] - df["start"] + 1
    rank = (
        df.assign(_span=span).groupby("struct_subtype")["_span"].sum().sort_values(ascending=False)
    )
    subtype_to_domain = {st: f"domain{i + 1}" for i, st in enumerate(rank.index)}
    df["_base"] = df["struct_subtype"].map(subtype_to_domain)

    df = df.sort_values(["accession", "_base", "start"]).reset_index(drop=True)
    grp = df.groupby(["accession", "_base"])
    copy_idx = grp.cumcount() + 1
    grp_size = grp["start"].transform("size")
    df["domain_label"] = np.where(
        grp_size > 1, df["_base"] + "_copy" + copy_idx.astype(str), df["_base"]
    )
    return df.drop(columns=["_base"])


def _to_labelled(domains: pd.DataFrame) -> pd.DataFrame:
    """Shape a labelled fold-CATH `domains` frame into the pipeline's `labelled` schema."""
    return pd.DataFrame(
        {
            "query_name": domains["accession"].astype(str),
            "domain_label": domains["domain_label"].astype(str),
            "env_from": domains["start"].astype(int),
            "env_to": domains["end"].astype(int),
            "target_name": SOURCE,  # -> manifest `source` column
            "cath": domains["cath"].astype(str),
            "struct_subtype": domains["struct_subtype"].astype(str),
            "ambiguous": (
                domains["ambiguous"].astype(bool) if "ambiguous" in domains.columns else False
            ),
            "is_multi_segment": False,
            "intersegment_gap": 0,
        }
    )


def _gate_from_domains(frame: pd.DataFrame) -> tuple[int, dict[str, int]]:
    """Compute the early-stop metric from a labelled/manifest frame: the number of
    distinct members per BASE domain (excluding `ambiguous` rows), returning
    (max_over_domains, {base_domain: member_count}). Empty frame -> (0, {})."""
    if frame.empty:
        return 0, {}
    df = frame
    if "ambiguous" in df.columns:
        df = df[~df["ambiguous"].fillna(False).astype(bool)]
    acc_col = "accession" if "accession" in df.columns else "query_name"
    if df.empty or "domain_label" not in df.columns or acc_col not in df.columns:
        return 0, {}
    per = df.assign(_base=df["domain_label"].map(ds.base_domain))
    per = per.groupby("_base")[acc_col].nunique()
    counts = {str(k): int(v) for k, v in per.items()}
    return (max(counts.values()) if counts else 0), counts


def _finalize_gate(og: str, max_members: int, per_domain: dict[str, int], cfg: Config) -> bool:
    """Persist the durable per-OG gate JSON on S3 and return `gate_open`."""
    gate_open = max_members >= MIN_GATE_DOMAIN_MEMBERS
    ds.write_domain_gate(
        og,
        gate_open=gate_open,
        max_domain_members=max_members,
        per_domain_members=per_domain,
        min_members=MIN_GATE_DOMAIN_MEMBERS,
        cfg=cfg,
    )
    return gate_open


def _summary_from_manifest(og: str, manifest_uri: str, cfg: Config) -> dict:
    """Rebuild the per-OG summary from an existing manifest (skip-if-exists path).

    A skip must still report `n_clusters` etc. so the aggregated
    `domain_index.csv` keeps its full schema (the figures notebook reads `n_clusters`).
    The manifest is structured-only, so `n_members` == `n_with_structure` here.
    Recomputes + rewrites the gate JSON so a resumed run has it even if the
    original run predated the gate.
    """
    try:
        with bio_io.open_for_read(manifest_uri, mode="r") as fh:
            m = pd.read_csv(fh, sep="\t")
    except Exception:  # noqa: BLE001 — a malformed/absent manifest just yields an empty summary
        m = pd.DataFrame()
    if m.empty or "domain_label" not in m.columns:
        gate_open = _finalize_gate(og, 0, {}, cfg)
        return asdict(DomainSplitSummary(og, status="exists", skipped=True, gate_open=gate_open))
    acc_col = "accession" if "accession" in m.columns else "query_name"
    n_struct = int(m[acc_col].nunique())
    n_clusters = int(m["domain_label"].map(ds.base_domain).nunique())
    n_sub = int(m["struct_subtype"].nunique()) if "struct_subtype" in m.columns else n_clusters
    max_members, per_domain = _gate_from_domains(m)
    gate_open = _finalize_gate(og, max_members, per_domain, cfg)
    return asdict(
        DomainSplitSummary(
            og,
            status="exists",
            skipped=True,
            n_members=n_struct,
            n_with_structure=n_struct,
            n_clusters=n_clusters,
            n_domain_rows=int(len(m)),
            n_subtypes=n_sub,
            max_domain_members=max_members,
            gate_open=gate_open,
        )
    )


def _skip_summary(og: str, n_members: int, status: str) -> dict:
    """A no-domains skip: the gate is always closed (gate_open defaults False), so
    the orchestrator drops the OG off the fragment's gate_open column alone — no
    durable gate.json needed for a path that produced no domains."""
    return asdict(DomainSplitSummary(og, status=status, skipped=False, n_members=n_members))


def process_orthogroup_cath(
    og: str,
    *,
    cfg: Config | None = None,
    params: Params | None = None,
    threads: int = 8,
    force: bool = False,
) -> dict:
    """Fold-CATH domain splitting for one OG, emitting the pipeline's standard artifacts.

    Domain-splitting knobs (tiling / subtyping / foldseek) come from
    ``cfg.analysis.domain_splitting`` via :func:`_params_from_cfg` unless an explicit
    ``params`` is passed; ``supersplit`` comes from ``cfg.run.supersplit``.

    Structured members only (D2): members without an AlphaFold model are skipped and
    reported in the coverage log, not projected. Produces the domain manifest,
    per-domain FASTAs, sliced domain PDBs, and complete-members TSV,
    with `domain_label = domainN[_copyK]` (D1) plus `cath`/`struct_subtype` provenance —
    where `cath` is a per-OG composite (`a.b.c.d-e.f.g.h`) when superfamilies compete for
    one region (see :func:`merge_competing_superfamilies`).
    """
    if cfg is None:
        cfg = load_config()
    params = params or _params_from_cfg(cfg)

    manifest_uri = paths.domain_manifest(og, cfg=cfg)
    if not force and bio_io.exists(manifest_uri):
        logger.info("%s: manifest already exists; rebuilding summary from it (foldseek_cath)", og)
        return _summary_from_manifest(og, manifest_uri, cfg)

    ensure_cath_reference(cfg)  # validate the locally-provisioned CATH50 DB + domain list

    with tempfile.TemporaryDirectory(prefix=f"cath_{og}_") as td:
        td_path = Path(td)
        species_by_acc: dict[str, str] = {}
        full_seqs = ds.load_og_full_sequences(og, cfg=cfg, species_out=species_by_acc)

        # D2: structured members only.
        structured = [a for a in full_seqs if ds.pdb_s3_key(a, cfg=cfg) is not None]
        n_structureless = len(full_seqs) - len(structured)
        if len(structured) < cfg.analysis.filters.min_members.with_structure:
            logger.info("%s: only %d structured members; skipping", og, len(structured))
            return _skip_summary(og, len(full_seqs), "skip(too_few_structures)")

        # Download the structured members' full-protein PDBs once (used for both the
        # foldseek search and the domain slicing).
        struct_dir = td_path / "structures"
        struct_dir.mkdir(parents=True, exist_ok=True)
        pdb_paths: list[Path] = []
        for acc in structured:
            p = ds.download_pdb(acc, struct_dir / f"{acc}.pdb", cfg=cfg)
            if p is not None:
                pdb_paths.append(p)
        if len(pdb_paths) < cfg.analysis.filters.min_members.with_structure:
            logger.info("%s: only %d PDBs downloaded; skipping", og, len(pdb_paths))
            return _skip_summary(og, len(full_seqs), "skip(too_few_downloaded)")

        # search -> assign -> subtype
        hits_path = run_foldseek_search(
            pdb_paths,
            Path(cfg.cath_db_local),
            td_path / "cath50_hits.tsv",
            td_path / "search_tmp",
            threads=threads,
            evalue=cfg.analysis.domain_splitting.foldseek.evalue,
        )
        hits = pd.read_csv(hits_path, sep="\t", names=HIT_COLUMNS)
        if hits.empty:
            logger.info("%s: no foldseek/CATH hits; no domains", og)
            ds.write_domain_manifest(og, pd.DataFrame(), cfg=cfg)
            return _skip_summary(og, len(full_seqs), "no_hits")
        hits = resolve_cath(hits, load_cath_map(Path(cfg.cath_domain_list_local)))

        # Surface the raw (CATH-resolved) hit table before tiling consumes it —
        # the search ran in a tempdir that is deleted on the way out, so this is
        # the only chance to keep the tiler's input. Written here, not in the
        # artifact block below, so it also lands for OGs that end up with no
        # surviving segments (`no_clusters`) — exactly the case you want it for.
        # `accession` is the manifest's `query_name`, so the two tables join.
        hits_uri = paths.domain_hits(og, cfg=cfg)
        local_hits = td_path / f"{og}_cath50_hits.tsv.gz"
        hits.assign(accession=hits["query"].map(_pdb_query_to_accession)).to_csv(
            local_hits, sep="\t", index=False, compression="gzip"
        )
        ds._upload_local(local_hits, hits_uri)

        domains_raw, proteins = assign_domains(hits, struct_dir, params)
        if domains_raw.empty:
            logger.info("%s: no domain segments survived tiling", og)
            ds.write_domain_manifest(og, pd.DataFrame(), cfg=cfg)
            return _skip_summary(og, len(full_seqs), "no_clusters")

        # Collapse CATH superfamilies that contend for the same resolved region
        # within THIS OG into one composite `cath` id (a.b.c.d-e.f.g.h), so a
        # domain that fits >1 superfamily at competing scores is treated as one
        # domain from here on (subtyping, labels, gate, every downstream reader).
        domains_raw = merge_competing_superfamilies(domains_raw, hits, params)

        domains, _panels = assign_subtypes(
            domains_raw,
            struct_dir,
            params,
            td_path / "segments",
            threads,
            supersplit=cfg.run.supersplit,
        )

        # D1: map struct_subtype -> domainN; shape into the `labelled` schema.
        domains = map_subtypes_to_labels(domains)
        labelled = _to_labelled(domains)

        # Ambiguous segments (near-ties or unsupported seeds, supersplit only) are
        # RECORDED in the manifest (highlighted) but EXCLUDED from every scored artifact —
        # FASTAs, sliced PDBs, complete-members — so they never enter any outlier baseline
        # (median / MAD / PCA / IsolationForest). `scored` is the non-ambiguous subset.
        if "ambiguous" in labelled.columns:
            scored = labelled[~labelled["ambiguous"].astype(bool)]
        else:
            scored = labelled
        n_ambiguous = int(len(labelled) - len(scored))

        # Slice PDBs from the already-downloaded structures (no re-download).
        local_slices: dict[tuple[str, str], Path] = {}
        for acc, gene_df in scored.groupby("query_name"):
            full = struct_dir / f"{acc}.pdb"
            if not full.exists():
                continue
            for _, row in gene_df.iterrows():
                label = str(row["domain_label"])
                s, e = int(row["env_from"]), int(row["env_to"])
                outp = td_path / f"{og}_{acc}_{label}.pdb"
                if ds.slice_pdb_local(full, outp, s, e):
                    local_slices[(acc, label)] = outp

        # Per-domain FASTA slices MUST be taken in the SAME coordinate frame as
        # the tiling coords, which are foldseek query positions into the
        # AlphaFold PDB chain — NOT the OG FASTA. The OG FASTA is the
        # OrthoFinder/UniProt sequence, whose numbering can differ from the model
        # chain (isoform / length mismatch); slicing it with PDB-frame coords
        # silently shifts or truncates the FASTA (the writer's length check then
        # drops the row) while the sliced PDB stays correct — the two artifacts
        # would disagree. Source the sequences straight from the PDB chains so
        # the domain FASTA and the sliced domain PDB are definitionally the same
        # residues. Fall back to the OG FASTA only when a chain sequence can't be
        # read (unreadable PDB / tmtools unavailable).
        seq_source: dict[str, str] = dict(full_seqs)
        for acc in scored["query_name"].astype(str).unique():
            pdb = struct_dir / f"{acc}.pdb"
            if not pdb.exists():
                continue
            chain_seq = ds.chain_sequence_from_pdb(pdb)
            if chain_seq is None:
                continue
            og_seq = full_seqs.get(acc)
            if og_seq is not None and len(og_seq) != len(chain_seq):
                logger.warning(
                    "%s %s: OG FASTA length (%d) != AlphaFold chain length (%d); "
                    "using the PDB chain sequence so domain FASTA slices match the "
                    "sliced PDBs",
                    og,
                    acc,
                    len(og_seq),
                    len(chain_seq),
                )
            seq_source[acc] = chain_seq

        # ---- Write the standard artifact set ----
        paths_written: list[str] = [hits_uri]
        combined_uris, _ = write_and_promote_fastas(og, scored, seq_source, cfg)
        paths_written += combined_uris
        for (acc, label), local_path in local_slices.items():
            uri = paths.domain_pdb(og, acc, label, cfg=cfg)
            ds._upload_local(local_path, uri)
            paths_written.append(uri)
        with_pdb = {acc for (acc, _) in local_slices}
        paths_written.append(ds.write_complete_members(og, scored, cfg=cfg, with_pdb=with_pdb))
        # Manifest keeps ALL rows (incl. ambiguous, flagged) so they're recorded/highlighted.
        paths_written.append(ds.write_domain_manifest(og, labelled, cfg=cfg))
        if n_ambiguous:
            logger.info(
                "%s: %d segment(s) have ambiguous slot assignments — recorded in the "
                "manifest but excluded from outlier detection",
                og,
                n_ambiguous,
            )

    # Coverage accounting (structureless are skipped in this mode — D2).
    dropped_taxa = sorted(
        {species_by_acc.get(a, a) for a in full_seqs if ds.pdb_s3_key(a, cfg=cfg) is None}
    )
    if n_structureless:
        pct = 100.0 * n_structureless / max(1, len(full_seqs))
        logger.warning(
            "%s: fold-CATH DROPPED %d/%d members (%.0f%%) with no AlphaFold model "
            "from ALL modalities (%d taxa)%s. The CATH method is structured-only "
            "(no projection), so structureless members are not covered.",
            og,
            n_structureless,
            len(full_seqs),
            pct,
            len(dropped_taxa),
            (" [" + ", ".join(dropped_taxa) + "]") if dropped_taxa else "",
        )

    n_domains = int(labelled["domain_label"].map(ds.base_domain).nunique())
    # Early-stop gate: count members per base domain on the SCORED (non-ambiguous)
    # rows — the same set every downstream modality consumes — and persist the
    # durable decision to S3. The orchestrator drops the OG when the gate is closed.
    max_members, per_domain = _gate_from_domains(scored)
    gate_open = _finalize_gate(og, max_members, per_domain, cfg)
    return asdict(
        DomainSplitSummary(
            og,
            status="ok",
            skipped=False,
            n_members=len(full_seqs),
            n_with_structure=len(structured),
            n_structureless=n_structureless,
            n_clusters=n_domains,
            n_domain_rows=int(len(labelled)),
            n_subtypes=int(domains["struct_subtype"].nunique()),
            n_ambiguous=n_ambiguous,
            max_domain_members=max_members,
            gate_open=gate_open,
            paths_written=paths_written,
        )
    )


def write_and_promote_fastas(
    og: str, labelled: pd.DataFrame, full_seqs: dict[str, str], cfg: Config
) -> tuple[list[str], dict[str, str]]:
    """Thin wrapper around the pipeline's per-domain FASTA writer (labels already
    promoted to ``domainN[_copyK]``, so the promotion map is an identity no-op)."""
    return ds.write_combined_domain_fastas(og, labelled, full_seqs, cfg=cfg)
