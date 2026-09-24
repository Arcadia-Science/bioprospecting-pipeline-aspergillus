"""Per-(OG, domain) scoping precomputes computed on every pipeline run.

Artifacts per domain, written to S3 under ``domain_scoping/``:

  * ``{og}_domain{n}_conservation.csv`` — per-alignment-column consensus,
    conservation, occupancy, and the full residue-count distribution (computed
    over ALL members). The source for "this column is 96.7% Asp" style facts
    and the alignment-figure renderer, without re-parsing the MSA.
  * ``{og}_domain{n}_divergent.csv`` — per-member divergent-conserved
    positions: the columns where a member carries a different residue than an
    otherwise-conserved column, at a couple of thresholds, with the member's
    own chain residue anchored. Makes the MCP ``analyze_domain_divergence`` a
    lookup instead of an on-the-fly MSA scan.

Divergence CSVs have independent ``.meta.csv`` generation bounds, including for
empty hit tables. Consumers reject queries outside those bounds or without them.

The conservation / divergence definitions mirror ``mcp/server.py`` and
``scripts/verify_divergence.py`` exactly (0-based ``alignment_col``;
conservation is the modal residue's frequency over the BACKGROUND — every
member except the target — with gaps counting against it; gap chars ``-`` and
``.``). Chain residues are anchored by the simple offset
``domain_start + local - 1`` and emitted only when the ungapped row length
matches the manifest span (the ``offset_validated`` case); otherwise left null.

A third artifact, ``{og}_domain{n}_struct_conservation.csv``, adds per-column
structural conservation (Cα dispersion across the members' superposed sliced
PDBs, on the same column index as the sequence profile). It is best-effort: it
needs the sliced PDBs + numpy, and is skipped silently if they are unavailable,
so it never blocks the sequence artifacts.
"""

from __future__ import annotations
import json
import logging
from collections import Counter

import pandas as pd
from asp_core.substitution import physchem_divergence

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib.domain_rf import find_domain_fastas

logger = logging.getLogger(__name__)

GAP_CHARS = "-."


def _parse_fasta(text: str) -> dict[str, str]:
    out: dict[str, str] = {}
    sid, buf = None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if sid is not None:
                out[sid] = "".join(buf)
            sid = line[1:].strip().split()[0]
            buf = []
        elif sid is not None:
            buf.append(line.strip())
    if sid is not None:
        out[sid] = "".join(buf)
    return out


def _accession_from_header(header: str) -> str:
    parts = header.split("|")
    return parts[1] if len(parts) >= 2 else header


def _conservation_profile(seqs: list[str]) -> list[dict]:
    """Per-column consensus / conservation / occupancy / counts over `seqs`."""
    n_total = len(seqs)
    ncol = max((len(s) for s in seqs), default=0)
    profile = []
    for c in range(ncol):
        col = [s[c] for s in seqs if c < len(s) and s[c] not in GAP_CHARS]
        if not col:
            profile.append({"consensus": None, "conservation": 0.0, "occupancy": 0.0, "counts": {}})
            continue
        counts = Counter(col)
        cons = max(counts, key=counts.get)
        profile.append(
            {
                "consensus": cons,
                "conservation": counts[cons] / n_total,
                "occupancy": len(col) / n_total,
                "counts": dict(counts),
            }
        )
    return profile


def _divergent_for_target(
    alignment: dict[str, str],
    target_id: str,
    threshold: float,
) -> list[dict]:
    """Columns where `target_id` breaks an otherwise-conserved column.
    Conservation is measured over the background (all members except target)."""
    background = [v for k, v in alignment.items() if k != target_id]
    profile = _conservation_profile(background)
    target = alignment[target_id]
    res_no, hits = 0, []
    for c, ch in enumerate(target):
        is_gap = ch in GAP_CHARS
        if not is_gap:
            res_no += 1
        if c >= len(profile):
            break
        col = profile[c]
        if col["consensus"] is None or col["conservation"] < threshold:
            continue
        if is_gap or ch != col["consensus"]:
            hits.append(
                {
                    "alignment_col": c,
                    "kind": "deletion" if is_gap else "substitution",
                    "consensus_aa": col["consensus"],
                    "target_aa": None if is_gap else ch,
                    "conservation": round(col["conservation"], 3),
                    "occupancy": round(col["occupancy"], 3),
                    "domain_local_residue": (res_no if res_no > 0 else 1) if is_gap else res_no,
                }
            )
    return hits


def _manifest_spans(og: str, domain_num: int, cfg: Config) -> dict[str, tuple[int, int]]:
    """{accession: (domain_start, domain_end)} from the OG manifest, for the
    given base domain. Multiple segments (copies) collapse to (min start,
    max end) so the span brackets the whole merged domain."""
    try:
        from aspergillus_bioutility.lib.domain_common import base_domain
    except Exception:  # noqa: BLE001

        def base_domain(label: str) -> str:  # type: ignore
            return str(label).split("_")[0]

    base = f"domain{domain_num}"
    out: dict[str, tuple[int, int]] = {}
    try:
        with bio_io.open_for_read(paths.domain_manifest(og, cfg=cfg), mode="r") as fh:
            df = pd.read_csv(fh, sep="\t", comment="#")
    except FileNotFoundError:
        return out
    except Exception as exc:  # noqa: BLE001
        logger.warning(
            "%s: manifest unreadable (%s); chain residues omitted", og, type(exc).__name__
        )
        return out
    for _, r in df.iterrows():
        if base_domain(str(r.get("domain_label", ""))) != base:
            continue
        acc = str(r.get("accession", ""))
        try:
            start, end = int(r["start"]), int(r["end"])
        except (KeyError, TypeError, ValueError):
            continue
        prev = out.get(acc)
        out[acc] = (min(start, prev[0]), max(end, prev[1])) if prev else (start, end)
    return out


def _parse_pdb_ca(text: str) -> tuple[list, list]:
    """Ordered Cα coordinates and pLDDT (B-factor) from a PDB string."""
    import numpy as np

    coords, plddt = [], []
    for line in text.splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
            try:
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
                plddt.append(float(line[60:66]))
            except ValueError:
                continue
    return np.array(coords, dtype=float) if coords else np.empty((0, 3)), plddt


def _superpose(mob, ref):
    """Kabsch fit of `mob` (Nx3) onto `ref` (Nx3). Returns (R, ref_centroid,
    mob_centroid); apply to any coords X by `(X - mob_centroid) @ R.T + ref_centroid`."""
    import numpy as np

    mc, rc = mob.mean(0), ref.mean(0)
    h = (mob - mc).T @ (ref - rc)
    u, _s, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    r = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    return r, rc, mc


def _col_to_ca_index(gapped: str) -> dict[int, int]:
    """Map each non-gap alignment column of a gapped row to the residue's
    0-based index among that member's ungapped residues (== its Cα index in the
    sliced PDB, which is ordered the same way)."""
    out, k = {}, 0
    for c, ch in enumerate(gapped):
        if ch not in GAP_CHARS:
            out[c] = k
            k += 1
    return out


def _structural_conservation(
    og: str,
    domain_num: int,
    alignment: dict[str, str],
    cfg: Config,
) -> tuple[list[dict], list[dict]]:
    """Structural conservation + per-member structural-divergent positions, on
    the same alignment-column index as the sequence profile. Returns
    ``(conservation_rows, divergent_rows)``.

    All members' sliced PDBs are superposed onto a reference (the most-complete
    model) using the columns where both have a residue. Then, treating the
    superposed Cα as a structural alignment:

      * conservation_rows: per column, the RMSF of the Cα across all members
        present (+ mean/min pLDDT) — the ensemble's structural conservation.
      * divergent_rows: per member, the columns where the OTHER members are
        structurally tight (background RMSF small) but THIS member's Cα sits far
        from their centroid — the structural analogue of a divergent-conserved
        sequence position. Each carries the member's own chain residue (anchored
        via the manifest), the deviation, and the background spread.

    Best-effort: members whose PDB is missing or whose Cα count doesn't match the
    ungapped row are skipped; columns with <2 structures are omitted.
    """
    import numpy as np

    struct_bg_rmsf_max = cfg.analysis.thresholds.domain_scoping.struct_bg_rmsf_max
    struct_dev_min = cfg.analysis.thresholds.domain_scoping.struct_dev_min

    try:
        from aspergillus_bioutility.lib.domain_common import base_domain
    except Exception:  # noqa: BLE001

        def base_domain(label: str) -> str:  # type: ignore
            return str(label).split("_")[0]

    # Resolve the sliced-PDB label per member from the manifest (handles _copyN);
    # default to the base label when the manifest has no row.
    base = f"domain{domain_num}"
    labels: dict[str, str] = {}
    try:
        with bio_io.open_for_read(paths.domain_manifest(og, cfg=cfg), mode="r") as fh:
            mdf = pd.read_csv(fh, sep="\t", comment="#")
        for _, r in mdf.iterrows():
            lab = str(r.get("domain_label", ""))
            if base_domain(lab) == base:
                labels.setdefault(str(r.get("accession", "")), lab)
    except Exception:  # noqa: BLE001
        pass

    # Load each member's Cα coords, indexed by alignment column.
    per_member: dict[str, tuple[dict[int, int], np.ndarray, list]] = {}
    for acc, gapped in alignment.items():
        label = labels.get(acc, base)
        pdb_uri = paths.domain_pdb(og, acc, label, cfg=cfg)
        try:
            with bio_io.open_for_read(pdb_uri, mode="r") as fh:
                ca, plddt = _parse_pdb_ca(fh.read())
        except FileNotFoundError:
            continue
        except Exception:  # noqa: BLE001
            continue
        col2idx = _col_to_ca_index(gapped)
        if len(ca) == 0 or len(ca) != len(col2idx):
            continue  # Cα count must match the ungapped row to map by index
        per_member[acc] = (col2idx, ca, plddt)

    if len(per_member) < 2:
        return [], []

    # Reference = the MEDIAN-length member, not the longest: a long structural
    # outlier must not become the frame everything is fit onto (that would mask
    # its own divergence). Median picks a typical fold.
    by_len = sorted(per_member, key=lambda a: len(per_member[a][1]))
    ref_acc = by_len[len(by_len) // 2]
    ref_col2idx, ref_ca, _ = per_member[ref_acc]

    # Superpose every member onto the reference; keep each member's placed Cα
    # and pLDDT per alignment column (member identity retained, so we can later
    # ask "where does THIS member break a structurally-tight column").
    placed_by_member: dict[str, dict[int, np.ndarray]] = {}
    plddt_by_member: dict[str, dict[int, float]] = {}
    for acc, (col2idx, ca, plddt) in per_member.items():
        if acc == ref_acc:
            placed = ca
        else:
            shared = [c for c in col2idx if c in ref_col2idx]
            if len(shared) < 3:
                continue
            mob = np.array([ca[col2idx[c]] for c in shared])
            ref = np.array([ref_ca[ref_col2idx[c]] for c in shared])
            r, rc, mc = _superpose(mob, ref)
            placed = (ca - mc) @ r.T + rc
        placed_by_member[acc] = {c: placed[idx] for c, idx in col2idx.items()}
        plddt_by_member[acc] = {c: plddt[idx] for c, idx in col2idx.items()}

    all_cols = sorted({c for m in placed_by_member.values() for c in m})

    # conservation_rows: ensemble RMSF per column (all members present).
    cons_rows = []
    for c in all_cols:
        pts = np.array([m[c] for m in placed_by_member.values() if c in m])
        if len(pts) < 2:
            continue
        rmsf = float(np.sqrt(((pts - pts.mean(0)) ** 2).sum(1).mean()))
        pls = [plddt_by_member[a][c] for a in placed_by_member if c in plddt_by_member[a]]
        cons_rows.append(
            {
                "orthogroup": og,
                "domain": f"domain{domain_num}",
                "alignment_col": c,
                "n_structures": len(pts),
                "struct_rmsf": round(rmsf, 3),
                "mean_plddt": round(sum(pls) / len(pls), 1),
                "min_plddt": round(min(pls), 1),
            }
        )

    # divergent_rows: per member, columns where the OTHERS are structurally tight
    # (background RMSF <= struct_bg_rmsf_max) but this member's Cα is far from
    # their centroid (deviation >= struct_dev_min, the inclusive base — the MCP
    # re-filters by a stricter cutoff). Chain residue anchored via manifest.
    spans = _manifest_spans(og, domain_num, cfg)
    div_rows = []
    for acc in placed_by_member:
        col2idx = per_member[acc][0]
        span = spans.get(acc)
        offset_ok = span is not None and len(col2idx) == span[1] - span[0] + 1
        for c, coord in placed_by_member[acc].items():
            others = np.array([m[c] for a, m in placed_by_member.items() if a != acc and c in m])
            if len(others) < 3:
                continue
            centroid = others.mean(0)
            bg_rmsf = float(np.sqrt(((others - centroid) ** 2).sum(1).mean()))
            dev = float(np.sqrt(((coord - centroid) ** 2).sum()))
            if bg_rmsf > struct_bg_rmsf_max or dev < struct_dev_min:
                continue
            local = col2idx[c] + 1
            div_rows.append(
                {
                    "orthogroup": og,
                    "domain": f"domain{domain_num}",
                    "accession": acc,
                    "alignment_col": c,
                    "domain_local_residue": local,
                    "chain_residue": (span[0] + local - 1) if offset_ok else None,
                    "coordinate_basis": "offset_validated" if offset_ok else None,
                    "target_deviation": round(dev, 3),
                    "background_rmsf": round(bg_rmsf, 3),
                    "deviation_ratio": round(dev / max(bg_rmsf, 0.1), 2),
                    "n_background": len(others),
                    "target_plddt": round(plddt_by_member[acc][c], 1),
                }
            )
    return cons_rows, div_rows


def _process_one_domain(
    og: str,
    domain_num: int,
    cfg: Config,
) -> tuple[list[dict], list[dict], list[dict], list[dict]]:
    """Return (conservation_rows, divergent_rows, struct_rows, struct_div_rows)
    for one domain, or ([],[],[],[]) if the domain MSA is missing. Structural
    rows are best-effort (empty if the sliced PDBs / numpy are unavailable)."""
    cons_thresholds = cfg.analysis.thresholds.domain_scoping.conservation
    aln_uri = paths.domain_alignment(og, domain_num, cfg=cfg)
    try:
        with bio_io.open_for_read(aln_uri, mode="r") as fh:
            raw = _parse_fasta(fh.read())
    except FileNotFoundError:
        logger.info("%s domain%d: no alignment; skipping", og, domain_num)
        return [], [], [], []
    alignment = {_accession_from_header(h): s for h, s in raw.items()}
    if not alignment:
        return [], [], [], []

    dom = f"domain{domain_num}"
    n_seqs = len(alignment)

    # A1 — per-column conservation profile (all members)
    profile = _conservation_profile(list(alignment.values()))
    cons_rows = [
        {
            "orthogroup": og,
            "domain": dom,
            "alignment_col": c,
            "consensus_aa": p["consensus"],
            "conservation": round(p["conservation"], 4),
            "occupancy": round(p["occupancy"], 4),
            "n_seqs": n_seqs,
            "residue_counts": json.dumps(p["counts"], separators=(",", ":")),
        }
        for c, p in enumerate(profile)
    ]

    # A2 — per-member divergent-conserved positions, chain-anchored via manifest.
    # Only claim a chain residue when the ungapped row length matches the
    # manifest span (the simple `start + local - 1` offset is valid then —
    # the alignment trimmed no insertions); otherwise leave it null rather than
    # emit a wrong number. Mirrors the server's `offset_validated` basis.
    spans = _manifest_spans(og, domain_num, cfg)
    div_rows: list[dict] = []
    for acc, gapped in alignment.items():
        ungapped_len = sum(1 for ch in gapped if ch not in GAP_CHARS)
        span = spans.get(acc)
        offset_ok = span is not None and ungapped_len == span[1] - span[0] + 1
        for thr in cons_thresholds:
            for p in _divergent_for_target(alignment, acc, thr):
                local = p["domain_local_residue"]
                chain = basis = None
                if offset_ok:
                    chain = span[0] + local - 1
                    basis = "offset_validated"
                phys = physchem_divergence(p.get("consensus_aa"), p.get("target_aa"))
                div_rows.append(
                    {
                        "orthogroup": og,
                        "domain": dom,
                        "accession": acc,
                        "threshold": thr,
                        **p,
                        "grantham": phys["grantham"],
                        "driver_divergence": phys["driver_divergence"],
                        "chain_residue": chain,
                        "coordinate_basis": basis,
                    }
                )

    # A3 — per-column structural conservation + per-member structural-divergent
    # positions (best-effort; never blocks A1/A2).
    try:
        struct_rows, struct_div_rows = _structural_conservation(og, domain_num, alignment, cfg)
    except Exception:
        logger.exception("%s %s: structural conservation failed", og, dom)
        struct_rows, struct_div_rows = [], []

    return cons_rows, div_rows, struct_rows, struct_div_rows


def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    threads: int = 1,
    force: bool = False,
) -> dict:
    """Precompute conservation + divergent-position tables for every domain of
    one OG. Returns the per-OG fragment summary dict."""
    cfg = cfg if cfg is not None else load_config()
    domain_files = find_domain_fastas(og, cfg=cfg)
    if not domain_files:
        logger.info("%s: no domain FASTAs; skipping", og)
        return {
            "orthogroup": og,
            "n_domains": 0,
            "skipped": True,
            "status": "no_domains",
            "paths_written": [],
        }

    written: list[str] = []
    n_ok = 0
    for domain_num, _ in domain_files:
        cons_uri = paths.domain_conservation(og, domain_num, cfg=cfg)
        div_uri = paths.domain_divergent_positions(og, domain_num, cfg=cfg)
        struct_uri = paths.domain_structural_conservation(og, domain_num, cfg=cfg)
        struct_div_uri = paths.domain_structural_divergent(og, domain_num, cfg=cfg)
        if not force and all(
            bio_io.exists(u)
            for u in (cons_uri, div_uri, div_uri + ".meta.csv", struct_div_uri + ".meta.csv")
        ):
            n_ok += 1
            continue
        try:
            cons_rows, div_rows, struct_rows, struct_div_rows = _process_one_domain(
                og, domain_num, cfg
            )
        except Exception:
            logger.exception("%s domain%d: scoping precompute failed", og, domain_num)
            continue
        if not cons_rows:
            continue
        with bio_io.open_for_write(cons_uri, mode="w") as fh:
            pd.DataFrame(cons_rows).to_csv(fh, index=False)
        with bio_io.open_for_write(div_uri, mode="w") as fh:
            # Stable column order even when a domain has zero divergent positions.
            pd.DataFrame(
                div_rows,
                columns=[
                    "orthogroup",
                    "domain",
                    "accession",
                    "threshold",
                    "alignment_col",
                    "kind",
                    "consensus_aa",
                    "target_aa",
                    "conservation",
                    "occupancy",
                    "grantham",
                    "driver_divergence",
                    "domain_local_residue",
                    "chain_residue",
                    "coordinate_basis",
                ],
            ).to_csv(fh, index=False)
        written += [cons_uri, div_uri]
        if struct_rows:
            with bio_io.open_for_write(struct_uri, mode="w") as fh:
                pd.DataFrame(struct_rows).to_csv(fh, index=False)
            written.append(struct_uri)
        if struct_rows:
            with bio_io.open_for_write(struct_div_uri, mode="w") as fh:
                pd.DataFrame(
                    struct_div_rows,
                    columns=[
                        "orthogroup",
                        "domain",
                        "accession",
                        "alignment_col",
                        "domain_local_residue",
                        "chain_residue",
                        "coordinate_basis",
                        "target_deviation",
                        "background_rmsf",
                        "deviation_ratio",
                        "n_background",
                        "target_plddt",
                    ],
                ).to_csv(fh, index=False)
            written.append(struct_div_uri)
        thresholds = cfg.analysis.thresholds.domain_scoping
        # Independent of hit rows: an empty table still has known query bounds.
        for uri, metadata in (
            (div_uri, {"conservation_min": min(thresholds.conservation), "available": True}),
            (
                struct_div_uri,
                {
                    "min_deviation": thresholds.struct_dev_min,
                    "background_rmsf_max": thresholds.struct_bg_rmsf_max,
                    "available": bool(struct_rows),
                },
            ),
        ):
            with bio_io.open_for_write(uri + ".meta.csv", mode="w") as fh:
                pd.DataFrame([metadata]).to_csv(fh, index=False)
            written.append(uri + ".meta.csv")
        n_ok += 1

    return {
        "orthogroup": og,
        "n_domains": len(domain_files),
        "n_domains_ok": n_ok,
        "skipped": False,
        "status": "ok",
        "paths_written": written,
    }
