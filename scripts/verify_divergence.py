#!/usr/bin/env python3
"""Independently verify ``analyze_domain_divergence`` results against the raw MSA.

A standalone cross-check for the outlier-scope MCP tool. It deliberately
RE-IMPLEMENTS the conservation / divergent-column / chain-mapping logic from
scratch instead of importing ``mcp/server.py`` -- so a transcription, indexing,
or off-by-one bug on either side surfaces as a mismatch here rather than hiding.

For one ``(og, domain, accession)`` it pulls:

  * the per-domain MSA   ``.../domain_tree_analysis/domain_alignments/{og}_domain{n}.aln``
  * the OG full chains   ``.../{og}.fa``  (untrimmed, for chain-residue anchoring)

recomputes every divergent-conserved position, and prints a table. With
``--expect <analyze_domain_divergence.json>`` it diffs each position PASS/FAIL
against what the MCP server reported.

The definitions mirror the server exactly:
  * ``alignment_col`` is the 0-based MSA column index.
  * conservation is the modal residue's frequency over the BACKGROUND (every
    member except the target), with gaps counting against it.
  * occupancy is the background's non-gap fraction.
  * gap characters are ``-`` and ``.``.
  * ``chain_residue`` is the target's ungapped domain residues greedily matched
    onto its full chain, start-hinted at ``domain_start``.

Examples
--------
    # fetch from S3 and print the table
    python scripts/verify_divergence.py --og OG0000554 --domain domain2 \
        --accession A0A5N6UAI6

    # verify offline against files already pulled, diff vs the MCP output
    python scripts/verify_divergence.py --og OG0000554 --domain domain2 \
        --accession A0A5N6UAI6 --aln OG0000554_domain2.aln \
        --chains OG0000554.fa --expect mcp_out.json

    # emit the recomputed result as JSON for the figure renderer
    python scripts/verify_divergence.py --og OG0000554 --domain domain2 \
        --accession A0A5N6UAI6 --emit-json computed.json
"""

from __future__ import annotations
import argparse
import json
import os
import sys
from pathlib import Path

from asp_core import layout
from asp_core.context import DomainId

GAP_CHARS = "-."

# S3 layout comes from `asp_core.layout` — the one definition the pipeline's
# paths.py and mcp/server.py also read, so this oracle cannot drift from the
# objects the server resolves. The env overrides are still honoured (same vars
# as the server) for a copy of the outputs at a non-standard location.
DOMAIN_ALN_TEMPLATE = os.environ.get("OUTLIER_DOMAIN_ALN_URI_TEMPLATE")
OG_FASTA_PREFIXES = (
    os.environ.get(
        "OUTLIER_OG_FASTA_PREFIXES",
        "s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/orthofinder/mcl/"
        "species_tree_og_fas/{og}.fa,"
        "s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/orthofinder/mcl/"
        "gene_tree_og_fas/{og}.fa",
    )
).split(",")
DOMAIN_MANIFEST_TEMPLATE = os.environ.get(
    "OUTLIER_DOMAIN_MANIFEST_URI_TEMPLATE",
    layout.uri("{run_id}", layout.domain_manifest_key("{og}")),
)


# --------------------------------------------------------------------------- #
# parsing / fetching
# --------------------------------------------------------------------------- #
def parse_fasta(text: str) -> dict[str, str]:
    """Minimal FASTA -> {id: sequence}; id is the token after '>' up to space."""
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


def accession_from_header(header: str) -> str:
    """'>{species}_{source}|{accession}|...' -> the pipe field at index 1."""
    parts = header.split("|")
    return parts[1] if len(parts) >= 2 else header


def by_accession(raw: dict[str, str]) -> dict[str, str]:
    return {accession_from_header(h): s for h, s in raw.items()}


def alignment_uri(run_id: str, og: str, domain: str) -> str:
    identity = DomainId.parse(domain)
    if DOMAIN_ALN_TEMPLATE:
        if identity.copy is not None and "{label}" not in DOMAIN_ALN_TEMPLATE:
            raise ValueError("Copy-specific alignment templates must include {label}")
        return DOMAIN_ALN_TEMPLATE.format(
            run_id=run_id, og=og, n=identity.number, label=identity.label
        )
    return layout.uri(run_id, layout.domain_alignment_key(og, identity.label))


def read_s3(uri: str) -> str | None:
    try:
        import boto3
    except ImportError:
        sys.exit("boto3 not installed; pass --aln/--chains local paths instead.")
    bucket, _, key = uri.removeprefix("s3://").partition("/")
    try:
        return boto3.client("s3").get_object(Bucket=bucket, Key=key)["Body"].read().decode()
    except Exception as e:  # noqa: BLE001 -- report and fall through to next prefix
        print(f"  (miss: {uri} -> {e})", file=sys.stderr)
        return None


def load_alignment(args, run_id: str) -> dict[str, str]:
    if args.aln:
        return by_accession(parse_fasta(Path(args.aln).read_text()))
    uri = alignment_uri(run_id, args.og, args.domain)
    body = read_s3(uri)
    if not body:
        sys.exit(f"Could not fetch domain MSA: {uri}")
    return by_accession(parse_fasta(body))


def load_full_chains(args) -> dict[str, str]:
    if args.chains:
        return by_accession(parse_fasta(Path(args.chains).read_text()))
    for tmpl in OG_FASTA_PREFIXES:
        body = read_s3(tmpl.format(og=args.og))
        if body:
            return by_accession(parse_fasta(body))
    print("WARNING: no OG full-chain FASTA found; chain_residue will be null.", file=sys.stderr)
    return {}


def resolve_span(args, run_id: str, expect: dict | None) -> tuple[int, int] | None:
    """domain_start/end priority: --span > --expect json > manifest TSV."""
    if args.span:
        return (args.span[0], args.span[1])
    if expect and expect.get("domain_span"):
        ds = expect["domain_span"]
        if isinstance(ds, dict) and ds.get("start") is not None:
            return (int(ds["start"]), int(ds["end"]))
        if isinstance(ds, (list | tuple)) and ds[0] is not None:
            return (int(ds[0]), int(ds[1]))
    body = read_s3(DOMAIN_MANIFEST_TEMPLATE.format(run_id=run_id, og=args.og))
    if body:
        for line in body.splitlines()[1:]:
            f = line.split("\t")
            if len(f) >= 4 and f[0] == args.accession and f[1] == args.domain:
                return (int(f[2]), int(f[3]))
    return None


# --------------------------------------------------------------------------- #
# the computation under test (independent reimplementation)
# --------------------------------------------------------------------------- #
def conservation_profile(alignment: dict[str, str]) -> list[dict]:
    seqs = list(alignment.values())
    n_total = len(seqs)
    ncol = max((len(s) for s in seqs), default=0)
    profile = []
    for c in range(ncol):
        col = [s[c] for s in seqs if c < len(s) and s[c] not in GAP_CHARS]
        if not col:
            profile.append({"consensus": None, "conservation": 0.0, "occupancy": 0.0})
            continue
        counts: dict[str, int] = {}
        for aa in col:
            counts[aa] = counts.get(aa, 0) + 1
        cons = max(counts, key=counts.get)
        profile.append(
            {
                "consensus": cons,
                "conservation": counts[cons] / n_total,  # gaps count against
                "occupancy": len(col) / n_total,
            }
        )
    return profile


def map_ungapped_to_chain(ungapped: str, full_chain: str, start_hint: int = 1) -> list[int] | None:
    positions, ptr = [], max(0, start_hint - 1)
    for aa in ungapped:
        while ptr < len(full_chain) and full_chain[ptr] != aa:
            ptr += 1
        if ptr >= len(full_chain):
            return None
        positions.append(ptr + 1)
        ptr += 1
    return positions


def divergent_conserved(alignment, target_id, threshold) -> dict:
    background = {k: v for k, v in alignment.items() if k != target_id}
    profile = conservation_profile(background)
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
                    "target_residue": None if is_gap else res_no,
                    "near_residue": (res_no if res_no > 0 else 1) if is_gap else None,
                    "kind": "deletion" if is_gap else "substitution",
                    "consensus_aa": col["consensus"],
                    "target_aa": None if is_gap else ch,
                    "conservation": round(col["conservation"], 3),
                    "occupancy": round(col["occupancy"], 3),
                }
            )
    return {
        "n_columns": len(profile),
        "n_sequences": len(alignment),
        "n_background": len(background),
        "conservation_threshold": threshold,
        "n_divergent_conserved": len(hits),
        "positions": hits,
    }


def anchor_chain_residues(result, alignment, target_id, full_chains, span) -> str:
    ungapped = "".join(c for c in alignment[target_id] if c not in GAP_CHARS)
    chain_map, basis = None, "domain_local"
    if full_chains and target_id in full_chains:
        chain_map = map_ungapped_to_chain(ungapped, full_chains[target_id], span[0] if span else 1)
        basis = "chain_matched" if chain_map else "domain_local"
    if chain_map is None and span and len(ungapped) == span[1] - span[0] + 1:
        chain_map = [span[0] + i for i in range(len(ungapped))]
        basis = "offset_validated"
    for p in result["positions"]:
        local = p["target_residue"] or p.get("near_residue")
        p["domain_local_residue"] = local
        p["chain_residue"] = (
            chain_map[local - 1] if (chain_map and local and local <= len(chain_map)) else None
        )
    return basis


# --------------------------------------------------------------------------- #
# reporting
# --------------------------------------------------------------------------- #
def print_table(result: dict) -> None:
    hdr = (
        f"{'aln_col':>7} {'dom_loc':>7} {'chain':>6}  {'cons':^4} {'tgt':^4} "
        f"{'kind':<12} {'conserv':>7} {'occup':>6}"
    )
    print(hdr)
    print("-" * len(hdr))
    for p in result["positions"]:
        print(
            f"{p['alignment_col']:>7} {str(p['domain_local_residue']):>7} "
            f"{str(p['chain_residue']):>6}  {str(p['consensus_aa']):^4} "
            f"{str(p['target_aa']):^4} {p['kind']:<12} "
            f"{p['conservation']:>7.3f} {p['occupancy']:>6.3f}"
        )


def diff_against(result: dict, expect: dict) -> int:
    """Compare per-position vs the MCP output keyed on alignment_col. Returns
    the number of failures (0 == all PASS)."""
    exp = {p["alignment_col"]: p for p in expect.get("positions", [])}
    got = {p["alignment_col"]: p for p in result["positions"]}
    fields = ["consensus_aa", "target_aa", "conservation", "occupancy", "chain_residue"]
    fails = 0
    print("\nDIFF vs MCP output (keyed on alignment_col):")
    for col in sorted(set(exp) | set(got)):
        if col not in got:
            print(f"  FAIL col {col}: in MCP output but not recomputed")
            fails += 1
            continue
        if col not in exp:
            print(f"  FAIL col {col}: recomputed but absent from MCP output")
            fails += 1
            continue
        bad = []
        for f in fields:
            a, b = got[col].get(f), exp[col].get(f)
            if isinstance(a, float) and isinstance(b, float):
                if abs(a - b) > 5e-4:
                    bad.append(f"{f}: {a} != {b}")
            elif a != b:
                bad.append(f"{f}: {a!r} != {b!r}")
        if bad:
            print(f"  FAIL col {col}: " + "; ".join(bad))
            fails += 1
        else:
            print(
                f"  PASS col {col}  ({got[col]['consensus_aa']}->{got[col]['target_aa']} "
                f"@ chain {got[col]['chain_residue']})"
            )
    n_exp, n_got = len(exp), len(got)
    if n_exp != n_got:
        print(f"  FAIL count: recomputed {n_got} positions, MCP reported {n_exp}")
        fails += 1
    print(
        f"\n{'ALL PASS' if fails == 0 else f'{fails} FAILURE(S)'} "
        f"({n_got} recomputed / {n_exp} expected)"
    )
    return fails


def default_run_id() -> str:
    lock = Path("data/summaries/pipeline.lock")
    if lock.exists():
        try:
            return json.loads(lock.read_text())["run_id"]
        except Exception:  # noqa: BLE001
            pass
    return "2026_06_test10_v4"


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument("--og", required=True)
    ap.add_argument("--domain", required=True, help="e.g. domain2")
    ap.add_argument("--accession", required=True)
    ap.add_argument(
        "--threshold", type=float, default=0.9, help="conservation threshold (server default 0.9)"
    )
    ap.add_argument("--run-id", default=None)
    ap.add_argument("--aln", help="local .aln (skip S3 fetch)")
    ap.add_argument("--chains", help="local OG full-chain .fa (skip S3 fetch)")
    ap.add_argument(
        "--span",
        type=int,
        nargs=2,
        metavar=("START", "END"),
        help="domain_start domain_end (else from --expect / manifest)",
    )
    ap.add_argument("--expect", help="analyze_domain_divergence JSON to diff against")
    ap.add_argument("--emit-json", help="write the recomputed result here")
    args = ap.parse_args()
    args.domain = DomainId.parse(args.domain).label

    run_id = args.run_id or default_run_id()
    expect = json.loads(Path(args.expect).read_text()) if args.expect else None

    alignment = load_alignment(args, run_id)
    full_chains = load_full_chains(args)
    span = resolve_span(args, run_id, expect)

    target_id = (
        args.accession
        if args.accession in alignment
        else next((k for k in alignment if args.accession in k), None)
    )
    if target_id is None:
        sys.exit(f"{args.accession} not found among {len(alignment)} alignment ids.")

    result = divergent_conserved(alignment, target_id, args.threshold)
    basis = anchor_chain_residues(result, alignment, target_id, full_chains, span)
    result.update(
        {
            "og": args.og,
            "accession": args.accession,
            "domain": args.domain,
            "domain_span": list(span) if span else None,
            "source": "domain_alignment",
            "coordinate_basis": basis,
        }
    )

    print(f"# {args.og} / {args.domain} / {args.accession}")
    print(
        f"# MSA: {result['n_sequences']} seqs, {result['n_columns']} cols, "
        f"{result['n_background']} background; span={span}; basis={basis}; "
        f"threshold={args.threshold}"
    )
    print(f"# {result['n_divergent_conserved']} divergent-conserved position(s)\n")
    print_table(result)

    if args.emit_json:
        Path(args.emit_json).write_text(json.dumps(result, indent=2))
        print(f"\nwrote {args.emit_json}")

    if expect:
        return 1 if diff_against(result, expect) else 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
