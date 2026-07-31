"""Per-OG whole-protein structural alignment (superposition).

For each orthogroup, superpose every structured member's FULL AlphaFold chain
onto a common reference (the OG medoid) with TM-align, and emit two artifacts:

  * **Artifact A** (`paths.og_structural_alignment`) — a compact JSON record:
    reference accession + per-member 4x4 transform (maps the member's coords into
    the reference frame), TM-to-reference, mean pLDDT, and the member's annotated
    domain spans (from the domain manifest). Drives the in-brief OG 3D viewer and
    is the machine-readable record. Each member also carries **focal-domain-centred
    transforms** (`domain_transforms` / `domain_tm`, keyed by base domain) for every
    base domain carried by > 3 members, and the record lists those in
    `domains_precomputed` (base_label -> {reference, abundance}). The viewer fits on
    the focal domain's Cα alone — so single- and multi-domain members co-align on that
    domain instead of scattering under a whole-chain compromise fit.
  * **Artifact B** (`paths.og_superposed_bundle`) — a tar.gz of every member's
    pre-superposed full PDB plus a `view.pml`, so a user can open the whole set,
    already aligned, in PyMOL.

Superposition uses `tmtools.tm_align`, which returns the rotation `u` (3x3) and
translation `t` (3,) such that ``member_ca @ u.T + t`` lands on the reference —
a rigid transform applied to every atom of the member chain. Reference = medoid
(highest mean TM to the rest, read from the `tm_scores` pairwise table); falls
back to the median-length member when that table isn't present.
"""

from __future__ import annotations
import io as _stdlib_io
import json
import logging
import re
import tarfile
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib import domain_common as ds
from aspergillus_bioutility.lib.structure_comparison import MIN_RESIDUES_FOR_TM

try:
    from Bio.PDB import PDBIO, PDBParser
    from tmtools import tm_align
    from tmtools.io import get_residue_data
except ImportError:  # pragma: no cover
    tm_align = None
    get_residue_data = None
    PDBParser = None
    PDBIO = None

logger = logging.getLogger(__name__)


# Per-domain (focal-domain-centred) superposition: only build a domain-level
# alignment for base domains carried by strictly more than this many members
# (`> 3` → `>= 4`), and only fit domain slices of at least this many residues.
# A whole-protein TM-align frame co-aligns single- and multi-domain members only
# by compromise; fitting on the focal domain's Cα alone puts every member's copy
# of that domain in one frame regardless of what else is in the chain.
MIN_DOMAIN_ABUNDANCE: int = 4
MIN_DOMAIN_RESIDUES: int = 20

_COPY_SUFFIX_RE = re.compile(r"_copy\d+$")


def _base_domain(label: str) -> str:
    """`domain2_copy3` -> `domain2`; bare labels pass through (mirrors
    ``brief_style.base_domain`` for the manifest's ``domainN[_copyK]`` scheme)."""
    return _COPY_SUFFIX_RE.sub("", str(label))


# ---------------------------------------------------------------------------
# Structure I/O helpers
# ---------------------------------------------------------------------------


def _first_chain(pdb_path: Path):
    structure = PDBParser(QUIET=True).get_structure("s", str(pdb_path))
    return next(next(structure.get_models()).get_chains()), structure


def _ca_and_seq(pdb_path: Path):
    """Return (ca_coords Nx3, one-letter seq) for the first chain, or None."""
    try:
        chain, _ = _first_chain(pdb_path)
        coords, seq = get_residue_data(chain)
        if len(seq) < MIN_RESIDUES_FOR_TM:
            return None
        return np.asarray(coords, dtype=float), seq
    except (FileNotFoundError, OSError, StopIteration, ValueError, RuntimeError) as exc:
        logger.warning("could not read chain from %s: %s", pdb_path.name, exc)
        return None


def _mean_ca_plddt(pdb_path: Path) -> float | None:
    """Mean CA B-factor (= pLDDT for AlphaFold models). None if unreadable."""
    vals: list[float] = []
    try:
        for line in Path(pdb_path).read_text().splitlines():
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                vals.append(float(line[60:66]))
    except (FileNotFoundError, OSError, ValueError):
        return None
    return round(sum(vals) / len(vals), 1) if vals else None


# ---------------------------------------------------------------------------
# Reference selection + domain spans
# ---------------------------------------------------------------------------


def pick_reference(
    accs: list[str], ca_by_acc: dict[str, np.ndarray], *, cfg: Config, og: str
) -> str:
    """Medoid = member with the highest mean TM to the rest, read from the
    `tm_scores` pairwise table. Falls back to the median-chain-length member when
    that table is absent (tm_scores not run for this OG)."""
    tm_uri = paths.tm_pairs(og, cfg=cfg)
    try:
        if bio_io.exists(tm_uri):
            with bio_io.open_for_read(tm_uri, mode="rb") as fh:
                pairs = pd.read_csv(_stdlib_io.BytesIO(fh.read()))
            if {"acc_a", "acc_b", "tm_avg"} <= set(pairs.columns) and not pairs.empty:
                long = pd.concat(
                    [
                        pairs.rename(columns={"acc_a": "acc", "acc_b": "other"})[["acc", "tm_avg"]],
                        pairs.rename(columns={"acc_b": "acc", "acc_a": "other"})[["acc", "tm_avg"]],
                    ]
                )
                mean_tm = long[long["acc"].isin(accs)].groupby("acc")["tm_avg"].mean()
                if not mean_tm.empty:
                    return str(mean_tm.idxmax())
    except Exception as exc:  # noqa: BLE001 — a bad tm_pairs shouldn't block the step
        logger.warning("%s: tm_pairs medoid lookup failed (%s); using median length", og, exc)
    # Fallback: median chain length (matches domain_scoping's reference choice —
    # avoids letting a long/short outlier define the frame).
    by_len = sorted(accs, key=lambda a: len(ca_by_acc[a]))
    return by_len[len(by_len) // 2]


def _domains_by_member(og: str, *, cfg: Config) -> dict[str, list[dict]]:
    """{accession: [{label, start, end}, ...]} from the per-OG domain manifest."""
    try:
        with bio_io.open_for_read(paths.domain_manifest(og, cfg=cfg), mode="r") as fh:
            text = fh.read()
        if isinstance(text, bytes):
            text = text.decode("utf-8")
        man = pd.read_csv(_stdlib_io.StringIO(text), sep="\t", comment="#")
    except Exception:  # noqa: BLE001 — no manifest → no domain overlay, not fatal
        return {}
    if man.empty or not {"accession", "domain_label", "start", "end"} <= set(man.columns):
        return {}
    out: dict[str, list[dict]] = {}
    for _, r in man.iterrows():
        out.setdefault(str(r["accession"]), []).append(
            {"label": str(r["domain_label"]), "start": int(r["start"]), "end": int(r["end"])}
        )
    return out


def _domain_slice(ca: np.ndarray, seq: str, start: int, end: int):
    """The Cα rows + one-letter subsequence for residues [start, end] (1-based,
    inclusive) of a chain. AlphaFold chains are numbered 1..N contiguously, so
    residue *r* is row *r-1*. Returns None if the slice is shorter than
    ``MIN_DOMAIN_RESIDUES`` (too small to TM-align meaningfully)."""
    lo = max(0, int(start) - 1)
    hi = min(len(seq), int(end))
    if hi - lo < MIN_DOMAIN_RESIDUES:
        return None
    return ca[lo:hi], seq[lo:hi]


def _compute_domain_transforms(
    accs: list[str],
    ca_by_acc: dict[str, np.ndarray],
    seq_by_acc: dict[str, str],
    domains: dict[str, list[dict]],
    og: str,
):
    """Focal-domain-centred superposition, per base domain (see MIN_DOMAIN_*).

    For every base domain carried by > 3 members, TM-align each carrier's domain
    slice onto a domain-specific reference (the median-length carrier) and return
    the transform that, applied to the member's WHOLE chain, lands its copy of
    that domain in the domain's common frame. Returns
    ``(per_member, meta)`` where
      * ``per_member[acc][base_label] = (transform_4x4, domain_tm)``
      * ``meta[base_label] = {"reference": acc, "abundance": n}``.

    A member with tandem copies of a base domain contributes its longest segment
    (copies are structurally near-identical, so the longest is the cleanest fit)."""
    # base_label -> {acc: (ca_slice, seq_slice)}
    slices: dict[str, dict[str, tuple]] = {}
    for acc in accs:
        if acc not in ca_by_acc:
            continue
        longest: dict[str, tuple[int, int, int]] = {}  # base -> (span, start, end)
        for d in domains.get(acc, []):
            b = _base_domain(d["label"])
            span = int(d["end"]) - int(d["start"])
            if b not in longest or span > longest[b][0]:
                longest[b] = (span, int(d["start"]), int(d["end"]))
        for b, (_, s, e) in longest.items():
            sl = _domain_slice(ca_by_acc[acc], seq_by_acc[acc], s, e)
            if sl is not None:
                slices.setdefault(b, {})[acc] = sl

    per_member: dict[str, dict[str, tuple]] = {}
    meta: dict[str, dict] = {}
    for b, acc_slices in slices.items():
        if len(acc_slices) < MIN_DOMAIN_ABUNDANCE:
            continue
        # Domain reference = median-length carrier (mirrors pick_reference's
        # fallback; avoids letting a long/short outlier define the domain frame).
        ordered = sorted(acc_slices, key=lambda a: len(acc_slices[a][1]))
        ref = ordered[len(ordered) // 2]
        ref_ca, ref_seq = acc_slices[ref]
        meta[b] = {"reference": ref, "abundance": len(acc_slices)}
        for acc, (ca, seq) in acc_slices.items():
            if acc == ref:
                per_member.setdefault(acc, {})[b] = (_transform_4x4(np.eye(3), np.zeros(3)), 1.0)
                continue
            try:
                res = tm_align(ca, ref_ca, seq, ref_seq)
            except (ValueError, RuntimeError) as exc:
                logger.warning("%s: domain %s TM-align %s→%s failed: %s", og, b, acc, ref, exc)
                continue
            u = np.asarray(res.u, dtype=float)
            t = np.asarray(res.t, dtype=float)
            tm = 0.5 * (float(res.tm_norm_chain1) + float(res.tm_norm_chain2))
            per_member.setdefault(acc, {})[b] = (_transform_4x4(u, t), round(tm, 4))
    return per_member, meta


# ---------------------------------------------------------------------------
# Superposition
# ---------------------------------------------------------------------------


def _transform_4x4(u: np.ndarray, t: np.ndarray) -> list[list[float]]:
    """4x4 (row-major) for the map p' = u·p + t (column-vector convention),
    equivalently p' = p @ u.T + t for row-vector coords."""
    m = np.eye(4)
    m[:3, :3] = u
    m[:3, 3] = t
    return [[round(float(x), 6) for x in row] for row in m]


def superpose_from_matrix(pdb_path: Path, transform: list[list[float]], out_path: Path) -> None:
    """Apply an Artifact-A 4x4 transform to a raw PDB, writing the superposed PDB.
    Used by the brief to place freshly-downloaded member PDBs into the OG frame."""
    m = np.asarray(transform, dtype=float)
    _write_superposed_pdb(pdb_path, m[:3, :3], m[:3, 3], out_path)


def _write_superposed_pdb(pdb_path: Path, u: np.ndarray, t: np.ndarray, out_path: Path) -> None:
    """Bake the transform into every atom (rigid) and write the superposed PDB.
    BioPython transform is `coord = coord @ rot + tran`; we want `coord @ u.T + t`,
    so rot = u.T, tran = t."""
    _, structure = _first_chain(pdb_path)
    structure.transform(u.T, t)
    io_w = PDBIO()
    io_w.set_structure(structure)
    io_w.save(str(out_path))


# ---------------------------------------------------------------------------
# Per-OG orchestration
# ---------------------------------------------------------------------------


def process_orthogroup(
    og: str, *, cfg: Config | None = None, force: bool = False, threads: int = 1
) -> dict:
    """Superpose all structured members onto the OG medoid; write Artifacts A + B."""
    cfg = cfg if cfg is not None else load_config()
    if tm_align is None:
        return {
            "orthogroup": og,
            "skipped": False,
            "status": "tmtools_unavailable",
            "paths_written": [],
        }

    out_json = paths.og_structural_alignment(og, cfg=cfg)
    bundle = paths.og_superposed_bundle(og, cfg=cfg)
    # Both artifacts must be present to skip — a crash between the two writes can
    # leave A without B, and a non-`--force` rerun should repair that, not skip it.
    if not force and bio_io.exists(out_json) and bio_io.exists(bundle):
        logger.info("%s: structural alignment already exists; skipping", og)
        return {"orthogroup": og, "skipped": True, "status": "already_done", "paths_written": []}

    full_seqs = ds.load_og_full_sequences(og, cfg=cfg)
    structured = [a for a in full_seqs if ds.pdb_s3_key(a, cfg=cfg) is not None]
    if len(structured) < cfg.analysis.filters.min_members.with_structure:
        logger.info("%s: only %d structured members; skipping", og, len(structured))
        return {
            "orthogroup": og,
            "n_members": len(full_seqs),
            "n_with_structure": len(structured),
            "skipped": False,
            "status": "too_few_structures",
            "paths_written": [],
        }

    with tempfile.TemporaryDirectory(prefix=f"og_align_{og}_") as td:
        td_path = Path(td)
        pdb_by_acc: dict[str, Path] = {}
        ca_by_acc: dict[str, np.ndarray] = {}
        seq_by_acc: dict[str, str] = {}
        for acc in structured:
            p = ds.download_pdb(acc, td_path / f"{acc}.pdb", cfg=cfg)
            if p is None:
                continue
            cs = _ca_and_seq(p)
            if cs is None:
                continue
            pdb_by_acc[acc] = p
            ca_by_acc[acc], seq_by_acc[acc] = cs
        accs = sorted(pdb_by_acc)
        if len(accs) < cfg.analysis.filters.min_members.with_structure:
            return {
                "orthogroup": og,
                "n_members": len(full_seqs),
                "n_with_structure": len(structured),
                "n_superposed": len(accs),
                "skipped": False,
                "status": "too_few_pdbs",
                "paths_written": [],
            }

        reference = pick_reference(accs, ca_by_acc, cfg=cfg, og=og)
        ref_ca, ref_seq = ca_by_acc[reference], seq_by_acc[reference]
        domains = _domains_by_member(og, cfg=cfg)

        members: list[dict] = []
        superposed_dir = td_path / "superposed"
        superposed_dir.mkdir()
        for acc in accs:
            if acc == reference:
                u, t, tm_to_ref = np.eye(3), np.zeros(3), 1.0
            else:
                try:
                    res = tm_align(ca_by_acc[acc], ref_ca, seq_by_acc[acc], ref_seq)
                except (ValueError, RuntimeError) as exc:
                    logger.warning("%s: TM-align %s→%s failed: %s", og, acc, reference, exc)
                    continue
                u = np.asarray(res.u, dtype=float)
                t = np.asarray(res.t, dtype=float)
                tm_to_ref = 0.5 * (float(res.tm_norm_chain1) + float(res.tm_norm_chain2))
            _write_superposed_pdb(pdb_by_acc[acc], u, t, superposed_dir / f"{acc}.pdb")
            members.append(
                {
                    "accession": acc,
                    "is_reference": acc == reference,
                    "transform": _transform_4x4(u, t),
                    "tm_to_reference": round(tm_to_ref, 4),
                    "mean_plddt": _mean_ca_plddt(pdb_by_acc[acc]),
                    "domains": domains.get(acc, []),
                }
            )

        # Re-gate: TM-align can fail per member (bad geometry, RuntimeError), and
        # those are `continue`d above. If too few survived, skip rather than emit a
        # degenerate 1- or 2-structure "alignment" claiming status ok.
        if len(members) < cfg.analysis.filters.min_members.with_structure:
            logger.warning(
                "%s: only %d members superposed after TM-align; skipping", og, len(members)
            )
            return {
                "orthogroup": og,
                "n_members": len(full_seqs),
                "n_with_structure": len(structured),
                "n_superposed": len(members),
                "skipped": False,
                "status": "too_few_superposed",
                "paths_written": [],
            }

        # ---- Focal-domain-centred transforms (superset of the whole-protein one) ----
        # For each base domain with > 3 carriers, a transform that co-aligns that
        # domain across members regardless of the rest of the chain. The brief's
        # 3D viewer uses the focal domain's transform so single- and multi-domain
        # members don't scatter (a whole-protein fit can only compromise between them).
        per_dom_tf, precomp_meta = _compute_domain_transforms(
            accs, ca_by_acc, seq_by_acc, domains, og
        )
        for m in members:
            dt = per_dom_tf.get(m["accession"])
            if dt:
                m["domain_transforms"] = {b: tf for b, (tf, _) in dt.items()}
                m["domain_tm"] = {b: tm for b, (_, tm) in dt.items()}

        # ---- Artifact A: transforms JSON ----
        record = {
            "orthogroup": og,
            "reference_accession": reference,
            "n_members": len(members),
            "domains_precomputed": precomp_meta,  # base_label -> {reference, abundance}
            "members": sorted(members, key=lambda m: (-m["tm_to_reference"], m["accession"])),
        }
        with bio_io.open_for_write(out_json, mode="w") as fh:
            json.dump(record, fh, indent=1)

        # ---- Artifact B: PyMOL bundle (superposed PDBs + view.pml) ----
        pml = _build_view_pml(og, [m["accession"] for m in members], reference)
        (superposed_dir / "view.pml").write_text(pml)
        buf = _stdlib_io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w:gz") as tar:
            for f in sorted(superposed_dir.iterdir()):
                tar.add(f, arcname=f"{og}_superposed/{f.name}")
        with bio_io.open_for_write(bundle, mode="wb") as fh:
            fh.write(buf.getvalue())

    return {
        "orthogroup": og,
        "n_members": len(full_seqs),
        "n_with_structure": len(structured),
        "n_superposed": len(members),
        "reference_accession": reference,
        "skipped": False,
        "status": "ok",
        "paths_written": [out_json, bundle],
    }


def _build_view_pml(og: str, accessions: list[str], reference: str) -> str:
    """A small PyMOL script: load every superposed PDB as its own object (already
    aligned), grey cartoon, tint the reference, and set a clean starting view."""
    lines = [
        f"# {og} — {len(accessions)} members, pre-superposed onto {reference}.",
        "# Structures are already in a common frame; no alignment needed.",
        "from glob import glob",
        "for f in sorted(glob('*.pdb')): cmd.load(f, f[:-4])",
        "hide everything",
        "show cartoon",
        "color grey70",
        "set cartoon_transparency, 0.5",
        f"color teal, {reference}",
        f"set cartoon_transparency, 0.0, {reference}",
        "bg_color white",
        "orient",
    ]
    return "\n".join(lines) + "\n"
