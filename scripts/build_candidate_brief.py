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

  # 1. scaffold the judgment file (auto-fills stats/provenance, leaves prose TODO)
  python scripts/build_candidate_brief.py --og OG0004809 --domain domain1 \
      --accession A0A3A2ZC54 --init-brief content.json
  # 2. fill content.json (title/thesis/evidence/literature/protocol/applied), then:
  python scripts/build_candidate_brief.py --og OG0004809 --domain domain1 \
      --accession A0A3A2ZC54 --brief content.json --out brief.html

Runs in the pipeline env (boto3 + the aspergillus_bioutility package + the
scripts/ renderers). Needs AWS access for the S3 / AFDB pulls.
"""
from __future__ import annotations
import argparse
import csv as _csv
import io as _io
import json
import sys
from pathlib import Path

sys.path.insert(0, "scripts")
sys.path.insert(0, "pipeline_refactor")

import boto3  # noqa: E402
import render_candidate_brief as rcb  # noqa: E402

_PIPE = ("s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/"
         "{run_id}")
_PHYS_KEYS = (
    "charge_at_pH_7", "isoelectric_point", "gravy_kyte_doolittle", "aromaticity",
    "flexibility_mean", "instability_index", "molar_ext_coeff_reduced",
)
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


def _s3_text(uri: str) -> str | None:
    bucket, _, key = uri.removeprefix("s3://").partition("/")
    try:
        return boto3.client("s3").get_object(Bucket=bucket, Key=key)["Body"].read().decode()
    except Exception as exc:  # noqa: BLE001
        print(f"  (S3 miss: {uri} — {exc})", file=sys.stderr)
        return None


def _csv_rows(text: str) -> list[dict]:
    return list(_csv.DictReader(_io.StringIO(text)))


def _accession_from_header(h: str) -> str:
    parts = h.split("|")
    return parts[1] if len(parts) >= 2 else h.split()[0]


def _resolve_run_id(args) -> str:
    if args.run_id:
        return args.run_id
    meta = Path("data/figures/outlier_summary.meta.json")
    if meta.exists():
        return json.loads(meta.read_text()).get("run_id", "")
    lock = Path("data/summaries/pipeline.lock")
    if lock.exists():
        return json.loads(lock.read_text()).get("run_id", "")
    raise SystemExit("Could not resolve run_id; pass --run-id.")


def _summary_row(og, domain, accession):
    """The outlier_summary.csv row for this domain (local, written by `make figures`)."""
    p = Path("data/figures/outlier_summary.csv")
    if not p.exists():
        raise SystemExit("data/figures/outlier_summary.csv not found — run `make figures` first.")
    for r in _csv.DictReader(p.open()):
        if r.get("og") == og and r.get("domain") == domain and r.get("accession") == accession:
            return r
    raise SystemExit(f"{accession} / {og} / {domain} not in outlier_summary.csv.")


def _plddt_over_span(pdb_text: str, s0: int, s1: int) -> dict | None:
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
    return {"mean_plddt": round(sum(plddts) / len(plddts), 1),
            "min_plddt": round(min(plddts), 1), "n_residues_modeled": len(plddts),
            "source": "full_protein_pdb"}


# --------------------------------------------------------------------------- #
# derive the MCP-shaped JSONs from the run outputs
# --------------------------------------------------------------------------- #
def build_detail(row, span, plddt) -> dict:
    drivers = {k: {"label": k, "z": _fnum(row.get(f"{k}_z"))}
               for k in _PHYS_KEYS if _fnum(row.get(f"{k}_z")) is not None}
    return {
        "og": row["og"], "domain": row["domain"], "accession": row["accession"],
        "protein_name": row.get("protein_name", ""), "organism": row.get("organism", ""),
        "domain_span": {"start": span[0], "end": span[1]},
        "signature": row.get("signature", ""),
        "axes": {ax: {"z": _fnum(row.get(f"{ax}_z")), "q": _fnum(row.get(f"{ax}_q"))}
                 for ax in ("patristic", "physchem", "structural")},
        "phys_drivers": drivers,
        "human_ortholog": ([{"human_acc": row.get("human_acc", ""),
                             "gene": row.get("human_gene", ""),
                             "pident": _fnum(row.get("human_pident"))}]
                           if str(row.get("has_human_ortholog", "")).lower() in {"true", "1"} else None),
        "structure_confidence": plddt,
    }


def build_divergence(div_rows, accession, og, domain, threshold, n_seqs) -> dict:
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
        positions.append({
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
        })
    positions.sort(key=lambda p: (p["alignment_col"] is None, p["alignment_col"] or 0))
    return {"og": og, "accession": accession, "domain": domain,
            "n_background": (n_seqs - 1) if n_seqs else None,
            "n_sequences": n_seqs, "conservation_threshold": threshold,
            "coordinate_basis": "offset_validated", "positions": positions,
            "source": "precomputed_domain_scoping"}


def build_struct(struct_rows, accession, og, domain) -> dict:
    pos = []
    for r in struct_rows:
        if r.get("accession") != accession:
            continue
        pos.append({"alignment_col": _fint(r.get("alignment_col")),
                    "chain_residue": _fint(r.get("chain_residue")),
                    "domain_local_residue": _fint(r.get("domain_local_residue")),
                    "kind": "structural",
                    "target_deviation": _fnum(r.get("target_deviation")),
                    "background_rmsf": _fnum(r.get("background_rmsf")),
                    "deviation_ratio": _fnum(r.get("deviation_ratio")),
                    "target_plddt": _fnum(r.get("target_plddt"))})
    return {"og": og, "accession": accession, "domain": domain, "positions": pos,
            "source": "precomputed_domain_scoping"}


def pick_slice_members(aln_text: str, accession: str, k: int = 4) -> list[str]:
    accs = [_accession_from_header(h[1:]) for h in aln_text.splitlines() if h.startswith(">")]
    others = [a for a in accs if a != accession]
    # Prefer SwissProt-style (reviewed) accessions as references, then fill.
    others.sort(key=lambda a: (not a.startswith(_SWISSPROT), a))
    return [accession] + others[:k]


def _init_brief(detail, out_path):
    """Scaffold a content brief.json: auto-fill stats + provenance, leave the
    judgment prose as TODO placeholders for the agent/human to complete."""
    ax = detail["axes"]
    drv = sorted(detail["phys_drivers"].values(), key=lambda d: -abs(d["z"] or 0))
    top = drv[0] if drv else {"label": "", "z": 0}
    pl = (detail.get("structure_confidence") or {}).get("mean_plddt")
    stats = [
        {"label": "modality signature", "value": detail.get("signature", "")},
        {"label": "model pLDDT", "value": str(pl) if pl else "n/a", "ok": bool(pl and pl >= 70)},
        {"label": "top physchem driver", "value": f"{top['label']} {top['z']:+.2f}" if top.get("z") else "n/a"},
        {"label": "physchem q-value", "value": f"{ax['physchem']['q']:.1e}" if ax['physchem']['q'] else "n/a"},
    ]
    skeleton = {
        "eyebrow": f"{detail['og']} · candidate validation brief",
        "title": "TODO — verdict headline",
        "thesis": "TODO — one-line case for/against pulling this into the lab.",
        "stats": stats,
        "evidence": [{"check": "Signature", "result": f"TODO — {detail.get('signature', '')}"},
                     {"check": "Drivers", "result": "TODO"},
                     {"check": "Not an artifact", "result": f"mean pLDDT {pl}"},
                     {"check": "Mechanism", "result": "TODO"},
                     {"check": "Recurrence", "result": "TODO"}],
        "mechanism": "TODO — tie the residues to the driver.",
        "literature": [{"stance": "SUPPORTED", "summary": "TODO", "cite": "TODO", "url": ""}],
        "protocol": ["TODO — express ...", "TODO — assay ...", "TODO — decisive reciprocal-mutant test"],
        "caveats": ["The signature is run-relative (BH over the run's OG set); z-scores are intrinsic."],
        "applied": [{"domain": "TODO", "note": "TODO — tie to the family's established role"}],
        "footer": f"Frame: {detail['og']} {detail['domain']}, accession {detail['accession']}.",
    }
    Path(out_path).write_text(json.dumps(skeleton, indent=2))
    print(f"wrote starter {out_path} — fill the TODOs, then re-run with --brief {out_path}")


# --------------------------------------------------------------------------- #
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--og", required=True)
    ap.add_argument("--domain", required=True, help="e.g. domain1")
    ap.add_argument("--accession", required=True)
    ap.add_argument("--run-id", help="default: from data/figures/outlier_summary.meta.json")
    ap.add_argument("--brief", help="content brief.json (the judgment); omit with --init-brief")
    ap.add_argument("--init-brief", metavar="PATH", help="scaffold a starter content brief.json and exit")
    ap.add_argument("--out", default="candidate_brief.html")
    ap.add_argument("--lib", default="scripts/assets/3Dmol-min.js")
    ap.add_argument("--cache-dir", default=".brief_cache")
    ap.add_argument("--highlight-threshold", type=float, default=0.95)
    ap.add_argument("--threshold", type=float, default=0.7, help="divergence conservation threshold")
    ap.add_argument("--metric", default="grantham")
    ap.add_argument("--no-structure", action="store_true", help="skip the 3D viewer")
    ap.add_argument("--style", default="default", choices=("default", "arcadia"),
                    help="visual style: `default` (legacy) or `arcadia` (Arcadia Science "
                         "brand palette + embedded Atkinson fonts, matching the plotting "
                         "style guide / arcadiascience.com).")
    args = ap.parse_args()

    from aspergillus_bioutility.config import load_config
    from aspergillus_bioutility.lib import domain_splitting as ds

    og, dom, acc = args.og, args.domain, args.accession
    n = "".join(ch for ch in dom if ch.isdigit())
    run_id = _resolve_run_id(args)
    pipe = _PIPE.format(run_id=run_id)
    cache = Path(args.cache_dir)
    cache.mkdir(parents=True, exist_ok=True)
    print(f"run_id={run_id}  {og}/{dom}/{acc}")

    row = _summary_row(og, dom, acc)
    span = [_fint(row.get("domain_start")), _fint(row.get("domain_end"))]

    # --- pull the run artifacts -------------------------------------------------
    aln_text = _s3_text(f"{pipe}/domain_tree_analysis/domain_alignments/{og}_domain{n}.aln")
    div_text = _s3_text(f"{pipe}/domain_scoping/{og}_domain{n}_divergent.csv")
    sdiv_text = _s3_text(f"{pipe}/domain_scoping/{og}_domain{n}_struct_divergent.csv")
    scons_text = _s3_text(f"{pipe}/domain_scoping/{og}_domain{n}_struct_conservation.csv")
    if not aln_text or not div_text:
        raise SystemExit("Missing MSA or divergent table on S3 — has the domain_scoping stage run?")
    aln_path = cache / f"{og}_domain{n}.aln"
    aln_path.write_text(aln_text)
    n_seqs = sum(1 for ln in aln_text.splitlines() if ln.startswith(">"))

    cfg = load_config()
    pdb_path = cache / f"{acc}.pdb"
    full_pdb = None
    if not args.no_structure:
        full_pdb = ds.download_pdb(acc, pdb_path, cfg=cfg)
        if full_pdb is None:
            print("  (full-protein PDB unavailable — brief will omit the 3D viewer)", file=sys.stderr)

    # --- derive the MCP-shaped JSONs -------------------------------------------
    plddt = _plddt_over_span(pdb_path.read_text(), span[0], span[1]) if full_pdb else None
    detail = build_detail(row, span, plddt)
    if args.init_brief:
        _init_brief(detail, args.init_brief)
        return 0
    if not args.brief:
        raise SystemExit("Pass --brief content.json (or --init-brief to scaffold one).")

    div = build_divergence(_csv_rows(div_text), acc, og, dom, args.threshold, n_seqs)
    div["domain_span"] = span  # the figure places domain-track ticks within this span
    struct = build_struct(_csv_rows(sdiv_text), acc, og, dom) if sdiv_text else None
    struct_cons = _csv_rows(scons_text) if scons_text else None
    members = pick_slice_members(aln_text, acc)

    # --- render -----------------------------------------------------------------
    brief = json.loads(Path(args.brief).read_text())
    pdb_text = pdb_path.read_text() if full_pdb else None
    lib_js = Path(args.lib).read_text() if (full_pdb and Path(args.lib).exists()) else None
    html = rcb.build(brief, div, detail, args.highlight_threshold, args.metric,
                     aln_path=str(aln_path), slice_members=members, struct_cons=struct_cons,
                     struct_div=struct, pdb_text=pdb_text, lib_js=lib_js, style=args.style)
    Path(args.out).write_text(html, encoding="utf-8")
    print(f"wrote {args.out}  ({len(div['positions'])} divergent positions, "
          f"{len((struct or {}).get('positions', []))} structural, "
          f"{'3D viewer' if pdb_text else 'no viewer'}, {len(html)//1024} KB)")
    print("Publish via the Artifact flow for a shareable link.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
