#!/usr/bin/env python3
"""One command: build the full candidate brief for an outlier — figure + 3D
structure viewer + literature — gathering every mechanical input automatically.

Given (og, domain, accession), this resolves the run, pulls the per-domain MSA,
the precomputed divergence / structural tables, and the full-protein PDB from
the run's S3 outputs, derives the `analyze_domain_divergence` / `get_domain_detail`
/ `analyze_structural_divergence` JSONs, picks slice members, computes the model
pLDDT, and renders via `render_candidate_brief`. The ONLY hand-authored input is
the content `brief.json` (the verdict / evidence / literature / protocol / applied
judgment) — scaffold one with `--init-brief`.

Briefs are kept in a local, gitignored `briefs/` dir (content JSON + rendered HTML);
they are never committed, so point --init-brief / --brief / --out under `briefs/`.

  # 1. scaffold the judgment file (auto-fills provenance, leaves prose TODO)
  python scripts/build_candidate_brief.py --og OG0004809 --domain domain1 \
      --accession A0A3A2ZC54 --init-brief briefs/content.json
  # 2. fill briefs/content.json (title/thesis/evidence/literature/protocol/applied), then:
  python scripts/build_candidate_brief.py --og OG0004809 --domain domain1 \
      --accession A0A3A2ZC54 --brief briefs/content.json --out briefs/brief.html

Runs in the pipeline env (boto3 + the aspergillus_bioutility package + the
scripts/ renderers). Needs AWS access for the S3 / AFDB pulls.

IMPORTANT: run with the ``aspergillus-bioutility-env`` conda interpreter, e.g.
``conda run -n aspergillus-bioutility-env python scripts/build_candidate_brief.py …``
(``make brief`` already does). That env has Biopython (``Bio.PDB``) + ``tmtools``.
A bare ``python3`` without them still builds a brief, but the OG-wide
structural-alignment second viewer silently drops: ``og_structural_alignment``
falls back to ``PDBParser = None`` at import, so ``superpose_from_matrix`` raises
``'NoneType' object is not callable`` for every member and the viewer is omitted
once fewer than two members survive. If that viewer is missing, check the
interpreter before assuming the alignment artifact is absent on S3.
"""

from __future__ import annotations
import argparse
import csv as _csv
import functools as _ft
import hashlib
import io as _io
import json
import os
import random
import sys
from pathlib import Path

from asp_core import handoff
from asp_core.artifacts import ArtifactStore, default_cache
from asp_core.context import (
    DomainId,
    RunContext,
    explicit_run_id,
    latest_published_run,
    resolve_run,
)
from asp_core.inputs import full_model
from asp_core.properties import feature_definitions
from asp_core.selection import selected_flag, selected_score, selection_fields

sys.path.insert(0, "scripts")
sys.path.insert(0, "pipeline")

import boto3  # noqa: E402
import render_candidate_brief as rcb  # noqa: E402

# The run's S3 root + every artifact key come from `asp_core.layout` — one
# definition, shared with the pipeline's paths.py and mcp/server.py.
from asp_core import layout  # noqa: E402

# Compact driver labels keep their established emission order. Scientific
# explanations are shared with the explorer through asp_core.properties.
from asp_core.features import PHYS_DRIVER_FEATURES as _PHYS_DRIVER_FEATURES  # noqa: E402
from asp_core.modality import (  # noqa: E402
    MODALITY_ORDER,
    build_sibling_context,
    parse_protein_signature,
)

#: Shared scientific explanation per property, keyed by `prop`; shown on hover in the
#: "what made this domain an outlier" summary.
_PHYS_DRIVER_DESC = {f["key"]: f["description"] for f in feature_definitions()}

#: SwissProt-style accessions (reviewed) sort ahead as slice references.
_SWISSPROT = ("O", "P", "Q")


# --------------------------------------------------------------------------- #
# small helpers
# --------------------------------------------------------------------------- #
def _fnum(v):
    try:
        f = float(v)
        return None if f != f else f
    except (TypeError, ValueError):
        return None


def _fint(v):
    f = _fnum(v)
    return int(f) if f is not None else None


_ARTIFACT_STORE = None


def _s3_bytes(uri: str) -> bytes | None:
    value = _artifact_store().get(uri, optional=True)
    return value[0].read_bytes() if value is not None else None


def _artifact_store():
    global _ARTIFACT_STORE
    if _ARTIFACT_STORE is None:
        _ARTIFACT_STORE = ArtifactStore(boto3.client("s3"), default_cache())
    return _ARTIFACT_STORE


def _s3_text(uri: str) -> str | None:
    raw = _s3_bytes(uri)
    return raw.decode() if raw is not None else None


def _csv_rows(text: str | None) -> list[dict]:
    return list(_csv.DictReader(_io.StringIO(text or "")))


def _tsv_rows(text: str) -> list[dict]:
    """DictReader over a TSV, skipping `#` comment lines (the domain manifest)."""
    body = "\n".join(ln for ln in text.splitlines() if not ln.startswith("#"))
    return list(_csv.DictReader(_io.StringIO(body), delimiter="\t"))


def _chain_length(pdb_text: str) -> int | None:
    """Highest residue number in the first chain of a PDB (= full-chain length for
    a contiguous AlphaFold model). None if unreadable."""
    best = None
    for ln in pdb_text.splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            try:
                r = int(ln[22:26])
            except ValueError:
                continue
            best = r if best is None else max(best, r)
    return best


def resolve_protein_arch(og, acc, pipe, pdb_text) -> dict | None:
    """The focal protein's full domain architecture for the section-1 schematic:
    every annotated domain (label/start/end) from the per-OG manifest, plus the
    chain length. None when there's nothing to draw (no manifest domains)."""
    man = _s3_text(layout.join(pipe, layout.domain_manifest_key(og)))
    domains = []
    if man:
        for r in _tsv_rows(man):
            if r.get("accession") != acc:
                continue
            s, e = _fint(r.get("start")), _fint(r.get("end"))
            if s is not None and e is not None:
                domains.append({"label": r.get("domain_label", ""), "start": s, "end": e})
    if not domains:
        return None
    length = _chain_length(pdb_text) if pdb_text else None
    if length is None or length < max(d["end"] for d in domains):
        length = max(d["end"] for d in domains)  # fall back to last domain end
    return {"length": length, "domains": domains}


def _accession_from_header(h: str) -> str:
    parts = h.split("|")
    return parts[1] if len(parts) >= 2 else h.split()[0]


def _discover_run():
    import boto3

    return latest_published_run(boto3.client("s3"))


def _resolve_context(args) -> RunContext:
    """Pin a saved brief, otherwise use flag, environment, then published S3 run."""
    brief = getattr(args, "brief", None)
    saved = json.loads(Path(brief).read_text()) if brief else {}
    recorded = saved.get("run_context")
    if getattr(args, "cohort", None):
        cohort = handoff.load(args.cohort)
        matches = {
            d["run"]
            for d in cohort["datasets"]
            if d["og"] == args.og
            and d["domain"] == DomainId.parse(args.domain).label
            and any(r["accession"] == args.accession for r in d["records"])
        }
        explicit = args.run_id or (recorded or {}).get("run_root")
        if explicit:
            matches &= {RunContext.from_value(explicit).run_root}
        if len(matches) != 1:
            raise SystemExit(
                "Choose --run-id identifying exactly one matching candidate in --cohort"
            )
        cohort_context = RunContext.from_value(
            matches.pop(), resolved_from="saved-cohort"
        ).to_dict()
        if recorded and recorded["run_root"] != cohort_context["run_root"]:
            raise SystemExit("Saved brief and cohort runs differ")
        recorded = cohort_context
    elif saved.get("validation_reference"):
        raise SystemExit("This brief requires --cohort to restore its saved validation evidence")
    try:
        context = resolve_run(
            explicit=args.run_id,
            environment=os.environ.get("OUTLIER_RUN_ID"),
            recorded=recorded,
            discover=_discover_run,
        )
        explicit_run_id(context.run_root)  # brief inputs currently use the default root
    except ValueError as exc:
        raise SystemExit(str(exc)) from exc
    candidate = saved.get("candidate")
    if candidate and candidate != {
        "og": args.og,
        "domain": DomainId.parse(args.domain).label,
        "accession": args.accession,
    }:
        raise SystemExit("Requested candidate differs from the saved brief context")
    return context


def _resolve_run_id(args) -> str:
    return _resolve_context(args).run_id


_LOCAL_SUMMARY_CSV = "data/figures/outlier_summary.csv"
_LOCAL_SUMMARY_META = "data/figures/outlier_summary.meta.json"


@_ft.cache
def _summary_rows(run_id: str) -> tuple[dict, ...]:
    """Every `outlier_summary.csv` row FOR THIS RUN (z-scores, drivers, spans).

    Uses the local `data/figures/` copy only when its `.meta.json` records the
    same run_id; otherwise reads the run's own copy from S3. This used to read the
    local CSV unconditionally while every other input followed `--run-id`, so
    naming a run whose table wasn't the one on disk silently produced a brief that
    MIXED runs — stats and domain spans from the local run, sequences/structures
    from the requested one. Spans in particular are recomputed per run, so the
    figure could plot one run's coordinates against another's sequence."""
    local_csv, local_meta = Path(_LOCAL_SUMMARY_CSV), Path(_LOCAL_SUMMARY_META)
    local_run = None
    if local_meta.exists():
        try:
            local_run = json.loads(local_meta.read_text()).get("run_id")
        except Exception:  # noqa: BLE001
            local_run = None
    if local_csv.exists() and local_run == run_id:
        return tuple(_csv.DictReader(local_csv.open()))

    uri = layout.uri(run_id, layout.outlier_summary_key())
    text = _s3_text(uri)
    if text is None:
        raise SystemExit(
            f"No outlier_summary.csv for run_id={run_id!r}.\n"
            f"  local {_LOCAL_SUMMARY_CSV} records run_id={local_run!r}\n"
            f"  and {uri} was not readable.\n"
            "  Has the run's triage/figures stage finished? Check the run_id and AWS access."
        )
    print(f"  (outlier_summary for {run_id} read from S3)")
    return tuple(_csv_rows(text))


def _summary_row(og, domain, accession, run_id: str):
    """The `outlier_summary` row for this domain, from THIS run's table."""
    for r in _summary_rows(run_id):
        if r.get("og") == og and r.get("domain") == domain and r.get("accession") == accession:
            return r
    raise SystemExit(f"{accession} / {og} / {domain} not in outlier_summary.csv for {run_id}.")


def _plddt_over_span(pdb_text: str, s0: int | None, s1: int | None) -> dict | None:
    if s0 is None or s1 is None:
        return None
    plddts = []
    for line in pdb_text.splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
            try:
                resi = int(line[22:26])
                if s0 <= resi <= s1:
                    plddts.append(float(line[60:66]))
            except ValueError:
                continue
    if not plddts:
        return None
    return {
        "mean_plddt": round(sum(plddts) / len(plddts), 1),
        "min_plddt": round(min(plddts), 1),
        "n_residues_modeled": len(plddts),
        "source": "full_protein_pdb",
    }


# --------------------------------------------------------------------------- #
# functional sites for the brief's plots. PREFERRED source: the focal outlier's
# OWN UniProt record (active/binding/site/disulfide), used verbatim in its own
# chain frame. FALLBACK (focal unreviewed / no sites, or explicit --func-ref): a
# reviewed OG relative's sites projected onto the outlier via the per-domain MSA —
# walk the reference's .aln row to a column, then the outlier's row back to its
# chain residue (verified: TAA catalytic Asp/Glu land on the outlier's Asp/Glu).
# Live UniProt is the ONLY source — nothing is stored locally.
# --------------------------------------------------------------------------- #
#: UniProt feature type -> our kind. The generic "site" is intentionally excluded
#: (too vague to be informative); we keep active/binding/disulfide only.
_FUNC_TYPES = {"active site": "active", "binding site": "binding", "disulfide bond": "disulfide"}
_GAP = set("-.")


def _uniprot_go(acc: str) -> dict:
    """GO term names for the focal protein's OWN UniProt entry, grouped by aspect:
    {'F': [...molecular function...], 'P': [...biological process...],
    'C': [...cellular component...]}. Empty aspects are dropped. {} on any miss."""
    import urllib.request

    try:
        with urllib.request.urlopen(
            f"https://rest.uniprot.org/uniprotkb/{acc}.json", timeout=20
        ) as resp:
            rec = json.load(resp)
    except Exception as exc:  # noqa: BLE001 — degrade, don't crash the brief
        print(f"  (GO: UniProt miss for {acc}: {exc})", file=sys.stderr)
        return {}
    out: dict = {"F": [], "P": [], "C": []}
    for x in rec.get("uniProtKBCrossReferences", []):
        if x.get("database") != "GO":
            continue
        term = next(
            (p.get("value", "") for p in x.get("properties", []) if p.get("key") == "GoTerm"), ""
        )
        if len(term) > 2 and term[1] == ":" and term[0] in out and term[2:] not in out[term[0]]:
            out[term[0]].append(term[2:])
    return {k: v for k, v in out.items() if v}


def _uniprot_func_features(acc: str) -> tuple[list[tuple[str, int, int | None]], str]:
    """((kind, residue, partner)..., sequence) for a UniProt entry's active/binding/
    site/disulfide features. Ranges expand to individual residues; a disulfide bond
    emits BOTH cysteines, each carrying the other as `partner` so the pairing can be
    drawn. `partner` is None for non-disulfide residues. The canonical sequence is
    returned so callers can label a site with its residue letter. ([], "") on miss."""
    import urllib.request

    url = f"https://rest.uniprot.org/uniprotkb/{acc}.json"
    try:
        with urllib.request.urlopen(url, timeout=20) as resp:
            rec = json.load(resp)
    except Exception as exc:  # noqa: BLE001 — degrade, don't crash the brief
        print(f"  (func-sites: UniProt miss for {acc}: {exc})", file=sys.stderr)
        return [], ""
    out: list[tuple[str, int, int | None]] = []
    for f in rec.get("features", []):
        kind = _FUNC_TYPES.get((f.get("type") or "").lower())
        if not kind:
            continue
        loc = f.get("location", {}) or {}
        s = (loc.get("start") or {}).get("value")
        e = (loc.get("end") or {}).get("value")
        if s is None:
            continue
        if kind == "disulfide":  # two bonded cysteines, linked by `partner`
            s, e = int(s), (int(e) if e is not None else None)
            if e is not None and e != s:
                out.append((kind, s, e))
                out.append((kind, e, s))
            else:
                out.append((kind, s, None))
        else:
            for r in range(int(s), int(e or s) + 1):
                out.append((kind, r, None))
    return out, (rec.get("sequence") or {}).get("value", "")


def _alignment_path(cache, pipe, og, domain):
    return (
        RunContext.from_value(pipe).cache_directory(cache)
        / f"{og}_{DomainId.parse(domain).label}.aln"
    )


def _aln_rows(pipe: str, og: str, n: int | str, cache) -> dict:
    """{accession: aligned_seq} for a domain's MSA (cached from S3)."""
    p = _alignment_path(cache, pipe, og, n)
    text = _s3_text(layout.join(pipe, layout.domain_alignment_key(og, n)))
    if not text:
        return {}
    if not p.exists() or p.read_text() != text:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(text)
    rows, acc = {}, None
    for ln in text.splitlines():
        if ln.startswith(">"):
            acc = ln[1:].strip()
            rows[acc] = []
        elif acc is not None:
            rows[acc].append(ln.strip())
    return {a: "".join(v) for a, v in rows.items()}


def _spans_by_domain(og: str, run_id: str) -> dict:
    """{exact_domain_label: {accession: (start, end)}} from THIS run's outlier_summary."""
    out: dict = {}
    for r in _summary_rows(run_id):
        if r.get("og") != og:
            continue
        nd = DomainId.parse(r["domain"]).label
        s, e = _fint(r.get("domain_start")), _fint(r.get("domain_end"))
        if nd and s is not None and e is not None:
            out.setdefault(nd, {})[r["accession"]] = (s, e)
    return out


def _pick_func_ref(og: str, brief_n: int | str, pipe: str, cache) -> str | None:
    """Auto-pick a reviewed reference: a SwissProt-style member of THIS OG (present
    in the domain MSA) whose UniProt record carries active/binding sites. Prefer
    O/P/Q-prefixed accessions; cap the UniProt probes so it stays cheap."""
    rows = _aln_rows(pipe, og, brief_n, cache)
    cands = sorted(rows, key=lambda a: (a[:1] not in ("O", "P", "Q"), a))
    for a in cands[:6]:
        feats, _ = _uniprot_func_features(a)
        if any(k in ("active", "binding") for k, _, _ in feats):
            return a
    return None


def resolve_functional_sites(og, acc, brief_n, brief_span, pipe, cache, func_ref, run_id):
    """Functional sites for THIS outlier, preferring its OWN UniProt annotations.

    Order:
      1. If no explicit `--func-ref` and the focal accession's own UniProt record
         carries active/binding sites, use those DIRECTLY — they're already in the
         focal's chain frame, so no MSA projection (and no projection error).
      2. Otherwise project a reviewed OG relative's sites onto the focal via the
         per-domain MSA (`--func-ref`, or auto-picked by `_pick_func_ref`). Needed
         for unreviewed outliers whose own entry carries no sites.

    Returns (track_marks, viewer_marks, ref_used):
      * track_marks: sites inside the brief's domain (for the 2D domain track),
        [{resi, chain_residue, kind, label, partner}] (partner = disulfide bond
        partner residue in the SAME frame, else None)
      * viewer_marks: ALL sites across the chain (for the 3D viewer)
      * ref_used: the accession the sites came from (the focal itself in case 1)."""
    brief_n = DomainId.parse(brief_n).label
    s0, s1 = (brief_span or [None, None])[0], (brief_span or [None, None])[1]

    def _label(aa, r, kind):
        return f"{aa}{r} · {kind} site" if kind in ("active", "binding") else f"{aa}{r} · {kind}"

    # 1. The focal's own curated sites — no projection, so no alignment error, and
    #    the UniProt link points at the protein the reader is actually looking at.
    if not func_ref:
        own, own_seq = _uniprot_func_features(acc)
        if any(k in ("active", "binding") for k, _, _ in own):
            track, viewer, seen = [], [], set()
            for kind, r, partner in own:
                if (r, kind) in seen:
                    continue
                seen.add((r, kind))
                aa = own_seq[r - 1] if own_seq and 0 < r <= len(own_seq) else "?"
                mark = {
                    "resi": r,
                    "chain_residue": r,
                    "kind": kind,
                    "label": _label(aa, r, kind),
                    "partner": partner,
                }
                viewer.append(mark)
                if s0 is not None and s1 is not None and s0 <= r <= s1:
                    track.append(mark)
            return track, viewer, acc

    # 2. Project a reviewed relative's sites onto the focal via the domain MSA.
    ref = func_ref or _pick_func_ref(og, brief_n, pipe, cache)
    if not ref:
        return [], [], None
    feats, _ = _uniprot_func_features(ref)
    if not feats:
        return [], [], ref
    spans = _spans_by_domain(og, run_id)
    aln_cache: dict = {}

    def rows_for(n):
        if n not in aln_cache:
            aln_cache[n] = _aln_rows(pipe, og, n, cache)
        return aln_cache[n]

    def col_of(row, local):
        k = 0
        for j, ch in enumerate(row):
            if ch not in _GAP:
                k += 1
                if k == local:
                    return j
        return None

    def res_at(row, col):
        if col is None or col >= len(row) or row[col] in _GAP:
            return None, None
        return row[col], sum(1 for ch in row[: col + 1] if ch not in _GAP)

    def project(ref_res):
        """Reference chain residue -> (outlier resi, outlier aa, domain n), or Nones."""
        ndom = next(
            (n for n, m in spans.items() if ref in m and m[ref][0] <= ref_res <= m[ref][1]), None
        )
        if ndom is None:
            return None, None, None
        rows = rows_for(ndom)
        if ref not in rows or acc not in rows:
            return None, None, None
        out_start = spans.get(ndom, {}).get(acc, (None,))[0]
        if out_start is None:
            return None, None, None
        outc, outk = res_at(rows[acc], col_of(rows[ref], ref_res - spans[ndom][ref][0] + 1))
        if outk is None:
            return None, None, None
        return out_start + outk - 1, outc, ndom

    seen, track, viewer = set(), [], []
    for kind, r, partner in feats:
        resi, outc, ndom = project(r)
        if resi is None:
            continue
        key = (resi, kind)
        if key in seen:
            continue
        seen.add(key)
        part_resi = project(partner)[0] if (kind == "disulfide" and partner is not None) else None
        mark = {
            "resi": resi,
            "chain_residue": resi,
            "kind": kind,
            "label": _label(outc, resi, kind),
            "partner": part_resi,
        }
        viewer.append(mark)
        if ndom == brief_n:
            track.append(mark)
    return track, viewer, ref


# --------------------------------------------------------------------------- #
# derive the MCP-shaped JSONs from the run outputs
# --------------------------------------------------------------------------- #
def build_detail(row, span, plddt) -> dict:
    drivers = {
        prop: {
            "label": label,
            "tip": tip,
            "desc": _PHYS_DRIVER_DESC.get(prop, ""),
            "z": _fnum(row.get(f"{prop}_z")),
            # IsolationForest attribution share (0..1): the "true" driver signal
            # alongside z. None on runs predating the attribution columns.
            "attr_share": _fnum(row.get(f"{prop}_attr_share")),
        }
        for prop, label, tip in _PHYS_DRIVER_FEATURES
        if _fnum(row.get(f"{prop}_z")) is not None
    }
    return {
        "og": row["og"],
        "domain": row["domain"],
        "accession": row["accession"],
        "protein_name": row.get("protein_name", ""),
        "organism": row.get("organism", ""),
        "domain_span": {"start": span[0], "end": span[1]},
        **{
            f"{m}_{suffix}": row.get(f"{m}_{suffix}") or None
            for m in MODALITY_ORDER
            for suffix in ("source_domain", "rescaled_source_domain")
        },
        **{
            f"physchem_{suffix}": row.get(f"physchem_{suffix}") or None
            for suffix in ("source_protein_id", "rescaled_source_protein_id")
        },
        **{
            f"{m}_domain_{end}": _fint(row.get(f"{m}_domain_{end}"))
            for m in MODALITY_ORDER
            for end in ("start", "end")
        },
        "signature": selection_fields(row)["signature"],
        "score_basis": selection_fields(row)["score_basis"],
        "axes": {
            ax: {
                "z": selected_score(row, ax),
                "outlier_z": selected_flag(row, ax),
                "z_original": _fnum(row.get(f"{ax}_z")),
                "z_rescaled": _fnum(row.get(f"{ax}_z_rescaled")),
                "effect": _fnum(row.get(f"{ax}_effect")),
                "effect_pct": _fnum(row.get(f"{ax}_effect_pct")),
            }
            for ax in MODALITY_ORDER
        },
        "phys_drivers": drivers,
        # Cross-domain context: does this protein have OTHER flagged domains, and
        # for the same / different modalities? Parsed from the canonical
        # `protein_domain_signature` triage wrote (3-state o/-/·), so the brief
        # never recomputes it — rendered as the brief's per-domain glyph section.
        "sibling_summary": build_sibling_context(
            parse_protein_signature(row.get("protein_domain_signature", "")), row["domain"]
        ),
        "human_ortholog": (
            [
                {
                    "human_acc": row.get("human_acc", ""),
                    "gene": row.get("human_gene", ""),
                    "pident": _fnum(row.get("human_pident")),
                }
            ]
            if str(row.get("has_human_ortholog", "")).lower() in {"true", "1"}
            else None
        ),
        "structure_confidence": plddt,
    }


def build_divergence(div_rows, accession, og, domain, threshold, n_seqs, *, metadata=None) -> dict:
    from asp_core.scoping import require_scoping_bound

    require_scoping_bound(metadata, "conservation_min", threshold)
    acc_rows = [r for r in div_rows if r.get("accession") == accession]
    positions, seen = [], set()
    for r in acc_rows:
        cons = _fnum(r.get("conservation"))
        if cons is None or cons < threshold:
            continue
        col = _fint(r.get("alignment_col"))
        if col in seen:
            continue
        seen.add(col)
        is_del = r.get("kind") == "deletion"
        local = _fint(r.get("domain_local_residue"))
        positions.append(
            {
                "alignment_col": col,
                "kind": r.get("kind"),
                "consensus_aa": r.get("consensus_aa") or None,
                "target_aa": None if is_del else (r.get("target_aa") or None),
                "conservation": round(cons, 3),
                "occupancy": round(_fnum(r.get("occupancy")) or 0.0, 3),
                "target_residue": None if is_del else local,
                "near_residue": local if is_del else None,
                "domain_local_residue": local,
                "chain_residue": _fint(r.get("chain_residue")),
                "grantham": _fnum(r.get("grantham")),
                "driver_divergence": _fnum(r.get("driver_divergence")),
            }
        )
    positions.sort(key=lambda p: (p["alignment_col"] is None, p["alignment_col"] or 0))
    return {
        "og": og,
        "accession": accession,
        "domain": domain,
        "n_background": (n_seqs - 1) if n_seqs else None,
        "n_sequences": n_seqs,
        "conservation_threshold": threshold,
        "coordinate_basis": "offset_validated",
        "positions": positions,
        "source": "precomputed_domain_scoping",
    }


def build_struct(struct_rows, accession, og, domain, *, metadata=None) -> dict:
    from asp_core.scoping import require_scoping_bound

    floor = require_scoping_bound(metadata, "min_deviation", None)
    pos = []
    for r in struct_rows:
        if r.get("accession") != accession:
            continue
        pos.append(
            {
                "alignment_col": _fint(r.get("alignment_col")),
                "chain_residue": _fint(r.get("chain_residue")),
                "domain_local_residue": _fint(r.get("domain_local_residue")),
                "kind": "structural",
                "target_deviation": _fnum(r.get("target_deviation")),
                "background_rmsf": _fnum(r.get("background_rmsf")),
                "deviation_ratio": _fnum(r.get("deviation_ratio")),
                "target_plddt": _fnum(r.get("target_plddt")),
            }
        )
    return {
        "og": og,
        "accession": accession,
        "domain": domain,
        "positions": pos,
        "source": "precomputed_domain_scoping",
        "min_deviation": floor,
        "generation_bounds": metadata[0],
    }


def _load_domain_distmat(pipe: str, og: str, n: int | str) -> dict[str, dict[str, float]] | None:
    """Per-domain patristic distance matrix from the run (the domain-specific tree),
    as {row_accession: {col_accession: distance}}. None if unavailable."""
    txt = _s3_text(layout.join(pipe, layout.domain_patristic_matrix_key(og, n)))
    if not txt:
        return None
    lines = txt.splitlines()
    if len(lines) < 2:
        return None
    labels = lines[0].split(",")[1:]  # drop the empty corner cell
    mat: dict[str, dict[str, float]] = {}
    for ln in lines[1:]:
        cells = ln.split(",")
        row = {
            lab: f for lab, v in zip(labels, cells[1:], strict=False) if (f := _fnum(v)) is not None
        }
        mat[cells[0]] = row
    return mat


def _species_for_members(og: str, members, cfg) -> dict[str, str]:
    """Map each member accession to its species name (e.g. "Aspergillus fumigatus").

    Source is the orthogroup's full-length NovelTree FASTA headers (`Genus-species_tr|ACC|…`),
    the same always-available species source the pipeline uses for the `organism`
    column. The per-domain `.aln` used for the slice carries bare accessions, so we
    resolve species from saved-run FASTA inputs through the shared artifact cache."""
    from aspergillus_bioutility.lib import domain_common as ds

    want, out = set(members), {}
    text = None
    for prefix in cfg["noveltree"]["og_fasta_prefixes"]:
        text = _s3_text(f"{prefix.rstrip('/')}/{og}.fa")
        if text is not None:
            break
    if text is None:
        return out
    for ln in text.splitlines():
        if not ln.startswith(">"):
            continue
        h = ln[1:].strip()
        acc = _accession_from_header(h)
        if acc in want and acc not in out:
            name = ds._species_from_header(h).replace("-", " ").strip()
            genus, sep, rest = name.partition(" ")  # "Aspergillus clavatus" -> "A. clavatus"
            out[acc] = f"{genus[0]}. {rest}" if (sep and genus) else name
    return out


def pick_slice_members(
    aln_text: str,
    accession: str,
    *,
    og: str | None = None,
    n: int | str | None = None,
    pipe: str | None = None,
    k_each: int = 3,
) -> tuple[list[str], dict[str, str]]:
    """Choose the example rows shown in the alignment slice (focal always first).

    When the per-domain patristic tree is available, pick a spread relative to the
    focal in that domain-specific tree: the `k_each` phylogenetically nearest, the
    `k_each` most distant, and `k_each` from the middle band (seeded off the focal
    accession so a brief rebuilds identically). Falls back to a reviewed-preference
    pick when the distance matrix is missing (e.g. older runs).

    Returns ``(members, groups)`` where ``groups`` maps each non-focal accession to
    ``"near"`` / ``"mid"`` / ``"far"`` (its similarity band in the domain tree), so
    the figure can bracket the three groups. ``groups`` is empty for the fallback
    (no tree → no meaningful similarity ordering to bracket)."""
    accs = [_accession_from_header(h[1:]) for h in aln_text.splitlines() if h.startswith(">")]
    others = [a for a in accs if a != accession]
    if not others:
        return [accession], {}

    dm = _load_domain_distmat(pipe, og, n) if (og and n and pipe) else None
    focal_row = dm.get(accession) if dm else None
    if focal_row:
        ranked = sorted((a for a in others if a in focal_row), key=lambda a: focal_row[a])
        if len(ranked) >= 3 * k_each:
            nearest, farthest = ranked[:k_each], ranked[-k_each:]
            middle = ranked[k_each:-k_each]
            seed = int(hashlib.sha256(accession.encode()).hexdigest()[:8], 16)
            mid = random.Random(seed).sample(middle, k_each)
            chosen = sorted(set(nearest + mid + farthest), key=lambda a: focal_row[a])
            groups = {
                a: ("near" if a in nearest else "far" if a in farthest else "mid") for a in chosen
            }
            return [accession] + chosen, groups
        if ranked:  # small orthogroup: show every member, split into thirds by distance
            third = max(1, (len(ranked) + 2) // 3)
            groups = {
                a: ("near" if i < third else "far" if i >= 2 * third else "mid")
                for i, a in enumerate(ranked)
            }
            return [accession] + ranked, groups

    # Fallback: prefer SwissProt-style (reviewed) accessions, then fill.
    others.sort(key=lambda a: (not a.startswith(_SWISSPROT), a))
    return [accession] + others[: 3 * k_each], {}


def _validation_reference(packet):
    return {
        **{
            k: packet[k]
            for k in (
                "run",
                "og",
                "domain",
                "accession",
                "sequence_sha256",
                "domain_sequence_sha256",
            )
        },
        "data_fingerprint": packet["provenance"]["fingerprint"],
    }


def _check_validation_artifacts(packet, span, alignment, model=None):
    if span != packet["domain_span"]:
        raise ValueError("Saved cohort span differs from the triage row")
    from asp_core.cohort import sequence_hash
    from Bio import SeqIO

    rows = [(r.id, str(r.seq)) for r in SeqIO.parse(_io.StringIO(alignment), "fasta")]
    seqs = [
        seq.replace("-", "").replace(".", "").upper()
        for name, seq in rows
        if _accession_from_header(name) == packet["accession"]
    ]
    if len(seqs) != 1 or sequence_hash(seqs[0]) != packet["domain_sequence_sha256"]:
        raise ValueError("Saved cohort domain sequence differs from the run alignment")
    saved_model = packet["provenance"].get("model")
    if model and saved_model:
        from asp_core.artifacts import sha256

        if sha256(model) != saved_model["sha256"]:
            raise ValueError("Full model differs from the saved cohort model")


def _init_brief(detail, out_path):
    """Scaffold a content brief.json: auto-fill provenance, leave the judgment
    prose as TODO placeholders for the agent/human to complete."""
    pl = (detail.get("structure_confidence") or {}).get("mean_plddt")
    skeleton = {
        "eyebrow": f"{detail['og']} · candidate validation brief",
        "title": "TODO — verdict headline",
        "thesis": "TODO — one-line case for/against pulling this into the lab.",
        "evidence": [
            {"check": "Signature", "result": f"TODO — {detail.get('signature', '')}"},
            {"check": "Drivers", "result": "TODO"},
            {"check": "Not an artifact", "result": f"mean pLDDT {pl}"},
            {"check": "Mechanism", "result": "TODO"},
            {"check": "Recurrence", "result": "TODO"},
        ],
        "mechanism": "TODO — tie the residues to the driver.",
        # Two-axis schema (see asp_core.literature). The scaffold used to emit the
        # retired `stance` field, which the renderer now rejects — so filling in the
        # TODOs produced a brief that refused to build, and the error told you to
        # re-run the literature pass when the real fault was here.
        #
        # `specificity` must equal what `matched_on` implies (grade_from_matches):
        #   5 residue named · 4 + region · 3 family + genus/species · 2 family or
        #   organism alone · 1 tangential.
        # A verdict needs `claim_scope`: "finding" requires specificity >= 3,
        # "family" requires `family` in matched_on (any organism). Drop
        # concordance/claim_scope/claim_assessed entirely when no honest claim
        # attaches; a paper at grade >= 3 must be judged.
        "literature": [
            {
                "cite": "TODO — authors, title, journal, year, PMID",
                "url": "TODO — https://doi.org/…",
                "summary": "TODO — one line on what the paper shows",
                "matched_on": ["family"],
                "specificity": 2,
                "evidence": "TODO — the sentence justifying the strongest match",
                "evidence_source": "abstract",
                "concordance": "TODO — SUPPORTS | CONTRADICTS | ORTHOGONAL | INSUFFICIENT",
                "claim_scope": "TODO — family | finding",
                "claim_assessed": "TODO — the specific claim this bears on",
            }
        ],
        "protocol": [
            "TODO — express ...",
            "TODO — assay ...",
            "TODO — decisive reciprocal-mutant test",
        ],
        "caveats": [
            "Signatures use the recorded score basis and screening cutoffs; they do not establish statistical significance."
        ],
        "applied": [{"domain": "TODO", "note": "TODO — tie to the family's established role"}],
        "footer": f"Frame: {detail['og']} {detail['domain']}, accession {detail['accession']}.",
    }
    if detail.get("run_context"):
        skeleton["run_context"] = detail["run_context"]
        skeleton["candidate"] = {key: detail[key] for key in ("og", "domain", "accession")}
    if detail.get("validation_cohort"):
        skeleton["validation_reference"] = _validation_reference(detail["validation_cohort"])
    Path(out_path).write_text(json.dumps(skeleton, indent=2))
    print(f"wrote starter {out_path} — fill the TODOs, then re-run with --brief {out_path}")


# --------------------------------------------------------------------------- #
def _og_deps_ok() -> bool:
    """True iff Biopython (Bio.PDB) + tmtools are importable — both required to
    superpose members for the OG-wide structural-alignment viewer (section 5).
    When False the viewer MUST be skipped loudly (see caller), never silently:
    `og_structural_alignment` sets `PDBParser`/`tm_align` to None on failed import,
    so every `superpose_from_matrix` would otherwise raise a cryptic
    `'NoneType' object is not callable` per member and the viewer would just vanish."""
    from aspergillus_bioutility.lib import og_structural_alignment as oga

    return oga.PDBParser is not None and oga.tm_align is not None


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--og", required=True)
    ap.add_argument("--domain", required=True, help="e.g. domain1")
    ap.add_argument("--accession", required=True)
    ap.add_argument(
        "--run-id", help="default: OUTLIER_RUN_ID, saved brief context, or latest published S3 run"
    )
    ap.add_argument(
        "--cohort", help="Saved validation cohort JSON; adds exact saved property evidence"
    )
    ap.add_argument("--brief", help="content brief.json (the judgment); omit with --init-brief")
    ap.add_argument(
        "--init-brief", metavar="PATH", help="scaffold a starter content brief.json and exit"
    )
    ap.add_argument("--out", default="candidate_brief.html")
    ap.add_argument("--lib", default="scripts/assets/3Dmol-min.js")
    ap.add_argument("--cache-dir", default=".brief_cache")
    ap.add_argument("--highlight-threshold", type=float, default=0.95)
    ap.add_argument(
        "--threshold", type=float, default=0.7, help="divergence conservation threshold"
    )
    ap.add_argument("--metric", default="grantham")
    ap.add_argument(
        "--func-ref",
        default=None,
        help="reviewed OG member (UniProt accession) whose active/binding "
        "sites are projected onto this outlier and highlighted in the "
        "plots. Omit to auto-pick a SwissProt-style member with "
        "annotated sites; --func-ref none disables it.",
    )
    ap.add_argument("--no-structure", action="store_true", help="skip the 3D viewer")
    ap.add_argument(
        "--style",
        default="arcadia_accessible",
        choices=("default", "arcadia", "arcadia_accessible"),
        help="visual style: `arcadia_accessible` (arcadia re-tuned to WCAG 2.1 "
        "AA, the default), `arcadia` (Arcadia Science brand palette + embedded "
        "Atkinson fonts, matching the plotting style guide / "
        "arcadiascience.com), or `default` (legacy).",
    )
    args = ap.parse_args()

    import yaml

    og, dom, acc = args.og, args.domain, args.accession
    n = dom = DomainId.parse(dom).label
    context = _resolve_context(args)
    run_id, pipe = context.run_id, context.run_root
    cache = context.cache_directory(args.cache_dir)
    cache.mkdir(parents=True, exist_ok=True)
    print(f"run_id={run_id}  {og}/{dom}/{acc}")

    validation = None
    if args.cohort:
        validation = handoff.candidate(handoff.load(args.cohort), pipe, og, dom, acc)
    row = _summary_row(og, dom, acc, run_id)
    span = [_fint(row.get("domain_start")), _fint(row.get("domain_end"))]

    if validation and span != validation["domain_span"]:
        raise SystemExit("Saved cohort span differs from the triage row; do not mix these contexts")

    # --- pull the run artifacts -------------------------------------------------
    aln_text = _s3_text(layout.join(pipe, layout.domain_alignment_key(og, n)))
    div_text = _s3_text(layout.join(pipe, layout.domain_divergent_positions_key(og, n)))
    sdiv_text = _s3_text(layout.join(pipe, layout.domain_structural_divergent_key(og, n)))
    scons_text = _s3_text(layout.join(pipe, layout.domain_structural_conservation_key(og, n)))
    if not aln_text or not div_text:
        raise SystemExit("Missing MSA or divergent table on S3 — has the domain_scoping stage run?")
    aln_path = _alignment_path(args.cache_dir, pipe, og, n)
    aln_path.write_text(aln_text)
    n_seqs = sum(1 for ln in aln_text.splitlines() if ln.startswith(">"))

    config_path, _ = _artifact_store().get(layout.join(pipe, "provenance/pipeline.yaml"))
    saved_config = yaml.safe_load(config_path.read_text())
    pdb_path = None
    full_pdb = None
    if not args.no_structure:
        full_pdb = pdb_path = full_model(_artifact_store(), saved_config, acc)
        if full_pdb is None:
            print(
                "  (full-protein PDB unavailable — brief will omit the 3D viewer)", file=sys.stderr
            )

    # --- derive the MCP-shaped JSONs -------------------------------------------
    plddt = _plddt_over_span(pdb_path.read_text(), span[0], span[1]) if full_pdb else None
    if validation:
        _check_validation_artifacts(validation, span, aln_text, full_pdb)
        if args.brief:
            recorded = json.loads(Path(args.brief).read_text()).get("validation_reference")
            if recorded and recorded != _validation_reference(validation):
                raise SystemExit("Saved brief validation fingerprint differs from --cohort")
    detail = build_detail(row, span, plddt)
    detail["run_context"] = context.to_dict()
    if validation:
        detail["validation_cohort"] = validation
    if args.init_brief:
        _init_brief(detail, args.init_brief)
        return 0
    if not args.brief:
        raise SystemExit("Pass --brief briefs/content.json (or --init-brief to scaffold one).")

    div_meta = _csv_rows(
        _s3_text(layout.join(pipe, layout.domain_divergent_positions_key(og, n)) + ".meta.csv")
    )
    div = build_divergence(
        _csv_rows(div_text), acc, og, dom, args.threshold, n_seqs, metadata=div_meta
    )
    div["domain_span"] = span  # the figure places domain-track ticks within this span
    struct_meta = (
        _csv_rows(
            _s3_text(layout.join(pipe, layout.domain_structural_divergent_key(og, n)) + ".meta.csv")
        )
        if sdiv_text
        else None
    )
    struct = (
        build_struct(_csv_rows(sdiv_text), acc, og, dom, metadata=struct_meta)
        if sdiv_text
        else None
    )
    struct_cons = _csv_rows(scons_text) if scons_text else None
    members, slice_groups = pick_slice_members(aln_text, acc, og=og, n=n, pipe=pipe)
    slice_species = _species_for_members(og, members, saved_config)

    # --- render -----------------------------------------------------------------
    brief = json.loads(Path(args.brief).read_text())
    pdb_text = pdb_path.read_text() if full_pdb else None
    lib_js = Path(args.lib).read_text() if (full_pdb and Path(args.lib).exists()) else None

    # --- second viewer: the OG-wide full-protein structural alignment -----------
    # Reads Artifact A (paths.og_structural_alignment); picks a spread (focal +
    # reference + a few nearest + a few most-divergent by TM); re-superposes those
    # members with the stored transforms and embeds them. Absent artifact → no
    # second viewer (older runs / og_structural_alignment step not run).
    og_align_full = None
    if lib_js and not args.no_structure:
        align_text = _s3_text(layout.join(pipe, layout.og_structural_alignment_key(og)))
        if align_text and not _og_deps_ok():
            print(
                "  [WARN] OG structural-alignment viewer (section 5) SKIPPED — Biopython "
                "(Bio.PDB) / tmtools are not importable in this interpreter, so member "
                "structures cannot be superposed. The artifact IS present on S3; this is an "
                "environment problem. Rebuild with the aspergillus-bioutility-env conda env "
                "(e.g. `conda run -n aspergillus-bioutility-env python scripts/build_candidate_brief.py …`, "
                "or `make brief`).",
                file=sys.stderr,
            )
        elif align_text:
            import render_og_alignment_viewer as ov  # noqa: E402
            import render_structure_viewer as sv  # noqa: E402
            from aspergillus_bioutility.lib import og_structural_alignment as oga  # noqa: E402

            rec = json.loads(align_text)
            reference = rec.get("reference_accession", "")
            meta = rec.get("members", [])  # artifact is sorted by TM desc

            # Prefer the focal-domain-centred transform (fit on the focal domain
            # alone, so single- and multi-domain members co-align on it instead of
            # scattering under a whole-chain compromise). Requires the precompute
            # (og_structural_alignment ran with per-domain transforms) AND the focal
            # accession to carry that domain; otherwise fall back to whole-protein.
            precomp = rec.get("domains_precomputed", {})
            base_dom = oga._base_domain(dom)
            focal_carries = any(
                m["accession"] == acc and base_dom in (m.get("domain_transforms") or {})
                for m in meta
            )
            use_domain = base_dom in precomp and focal_carries
            if use_domain:
                viewer_ref = precomp[base_dom].get("reference", "")
                pool = [m for m in meta if base_dom in (m.get("domain_transforms") or {})]
                _tm = lambda m: (m.get("domain_tm") or {}).get(base_dom, 0)  # noqa: E731
                _tf = lambda m: (m.get("domain_transforms") or {}).get(base_dom)  # noqa: E731
                focal_domain_arg = base_dom
            else:
                viewer_ref = reference
                pool = meta
                _tm = lambda m: m.get("tm_to_reference", 0)  # noqa: E731
                _tf = lambda m: m.get("transform")  # noqa: E731
                focal_domain_arg = ""
                if base_dom not in precomp:
                    print(
                        f"  (OG align: no per-domain fit for {base_dom} — whole-protein "
                        "frame; rerun og_structural_alignment for the domain-centred viewer)",
                        file=sys.stderr,
                    )

            ordered = sorted(pool, key=lambda m: -_tm(m))
            others = [m for m in ordered if m["accession"] not in (acc, viewer_ref)]
            picked = {acc, viewer_ref} | {m["accession"] for m in others[:4] + others[-4:]}
            seq_hl = sv._seq_highlights(div, args.highlight_threshold) if div else []
            struct_hl = sv._struct_highlights(struct) if struct else []
            hl = [{"resi": r, "cls": "seq"} for r, _, _ in seq_hl] + [
                {"resi": r, "cls": "struct"} for r, _, _ in struct_hl
            ]
            sup_dir = cache / f"{og}_superposed"
            sup_dir.mkdir(exist_ok=True)
            oga_members = []
            for m in (x for x in pool if x["accession"] in picked):
                a = m["accession"]
                tf = _tf(m)
                if tf is None:
                    continue
                raw = full_model(_artifact_store(), saved_config, a)
                if raw is None:
                    continue
                supp = sup_dir / f"{a}.pdb"
                try:
                    oga.superpose_from_matrix(raw, tf, supp)
                except Exception as exc:  # noqa: BLE001
                    print(f"  [WARN] OG align: skipping {a}: {exc}", file=sys.stderr)
                    continue
                oga_members.append(
                    {
                        "accession": a,
                        "pdb_text": supp.read_text(),
                        "tm_to_reference": _tm(m),
                        "mean_plddt": m.get("mean_plddt"),
                        "domains": m.get("domains", []),
                        "highlights": hl if a == acc else [],
                    }
                )
            focal_present = any(mm["accession"] == acc for mm in oga_members)
            if len(oga_members) >= 2 and focal_present:
                # No PyMOL download for now. The only bundle on S3 is the WHOLE-CHAIN
                # superposition, which doesn't match the domain-centred frame the viewer
                # usually shows — and the download should always be the file on screen.
                # Embedding the matching (domain-fit) set as a data: URI would add ~10 MB
                # to a shareable brief. Deferred until the pipeline emits a domain-fit
                # bundle we can serve from a hosted link. (Viewer omits the link when
                # bundle_url is None.)
                og_align_full = ov.build(
                    oga_members,
                    lib_js=lib_js,
                    focal_accession=acc,
                    reference_accession=viewer_ref,
                    style=args.style,
                    bundle_url=None,
                    og=og,
                    domain=dom,
                    focal_domain=focal_domain_arg,
                )
            elif len(oga_members) >= 2:
                # Enough comparators, but the FOCAL protein isn't among them (absent
                # from the artifact, or its download/superposition failed). The viewer
                # centres its emphasis + residue highlights on the focal, and the lede
                # asserts "Focal <acc> is opaque…", so a focal-less viewer would lie.
                print(
                    f"  [WARN] OG structural-alignment viewer (section 5) OMITTED — the "
                    f"focal protein {acc} is not among the {len(oga_members)} superposed "
                    "members; the viewer's focal emphasis would be meaningless.",
                    file=sys.stderr,
                )
            else:
                print(
                    f"  [WARN] OG structural-alignment viewer (section 5) OMITTED — only "
                    f"{len(oga_members)} of {len(picked)} selected members superposed "
                    f"(need >=2); see the per-member skip reasons above.",
                    file=sys.stderr,
                )
        else:
            print(
                "  (no OG structural-alignment artifact on S3 — second viewer omitted; "
                "run the og_structural_alignment pipeline stage for this run to populate it)",
                file=sys.stderr,
            )

    # Functional-site projection: map a reviewed member's UniProt active/binding
    # sites onto this outlier and hand them to the plots (2D domain track + 3D viewer).
    fsites_track, fsites_viewer, fref = [], [], None
    if (args.func_ref or "").lower() != "none":
        fsites_track, fsites_viewer, fref = resolve_functional_sites(
            og, acc, n, span, pipe, Path(args.cache_dir), args.func_ref, run_id
        )
        if fref:
            print(
                f"  func-sites: {len(fsites_viewer)} site(s) from {fref} "
                f"({len(fsites_track)} inside {dom})",
                file=sys.stderr,
            )

    # Full-protein domain schematic for section 1 (this domain in context of the
    # whole chain + any other domains found). Auto-derived from the manifest + PDB.
    protein_arch = resolve_protein_arch(og, acc, pipe, pdb_text)
    if protein_arch:
        print(
            f"  protein-arch: {len(protein_arch['domains'])} domain(s) over "
            f"{protein_arch['length']} aa",
            file=sys.stderr,
        )

    # GO terms for the focal protein's OWN UniProt entry (exact match), shown in the
    # physchem panel's right column grouped by aspect.
    go_terms = _uniprot_go(acc)
    if go_terms:
        print(f"  GO: {sum(len(v) for v in go_terms.values())} term(s) for {acc}", file=sys.stderr)

    html = rcb.build(
        brief,
        div,
        detail,
        args.highlight_threshold,
        args.metric,
        aln_path=str(aln_path),
        slice_members=members,
        slice_species=slice_species,
        slice_groups=slice_groups,
        struct_cons=struct_cons,
        struct_div=struct,
        pdb_text=pdb_text,
        lib_js=lib_js,
        style=args.style,
        og_align_full=og_align_full,
        func_sites_track=fsites_track,
        func_sites_viewer=fsites_viewer,
        func_ref=fref,
        protein_arch=protein_arch,
        go_terms=go_terms,
    )
    Path(args.out).write_text(html, encoding="utf-8")
    print(
        f"wrote {args.out}  ({len(div['positions'])} divergent positions, "
        f"{len((struct or {}).get('positions', []))} structural, "
        f"{'3D viewer' if pdb_text else 'no viewer'}, {len(html)//1024} KB)"
    )
    print("Publish via the Artifact flow for a shareable link.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
