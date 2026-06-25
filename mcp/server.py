"""
outlier-scope MCP server
=========================

Exposes a domain-level comparative-proteomics outlier triage set to an MCP
client (e.g. Claude Code) so an agent can scope study areas by combining the
outlier signal with literature / knowledge lookups.

Each domain in an orthogroup (OG) is scored on three independent axes:
  - patristic_z   : sequence-tree divergence (patristic distance)
  - physchem_z    : biochemical divergence across 7 physicochemical features
  - structural_z  : structural divergence (all-pairwise TM-score)

Each axis is flagged two ways: a z-threshold flag (|z| >= 3.5) and a
Benjamini-Hochberg FDR flag (q <= 0.05). The *combination* of which axes fire
is the interpretive key, captured here as a "modality signature".

PRIORITY SIGNAL — functional novelty
-------------------------------------
physchem_only  = physchem outlier AND NOT patristic AND NOT structural.
These domains sit in their expected tree position with a conserved fold but
have shifted biochemistry => candidate functional novelty (altered binding /
specificity / stability / localization), NOT mere "different on every axis".
This is treated as a first-class, high-priority class.

DATA TIERING (to keep agent context cheap)
------------------------------------------
Tier 1 (cheap, local, no creds): the triage table + summary + human-ortholog
        map + per-OG figure references, parsed once from the exported HTML
        index (or a JSON export). All triage/query/summary tools serve from here.
Tier 2 (heavy, lazy, on-demand): structure files, MSAs, trees, figure PNGs in
        S3, fetched by reference only when a single candidate is drilled into.

All tools return compact, bounded payloads. Nothing dumps the full 2,798-row
table into the model's context.

Configuration (env vars, highest priority first):
  OUTLIER_JSON_PATH   path to a JSON export of the gallery-data object
  OUTLIER_HTML_PATH   path to the exported HTML index (default: ./index.html)
  OUTLIER_S3_URI      s3://bucket/prefix for Tier-2 artifacts (optional)
"""

from __future__ import annotations

import json
import os
import re
from functools import lru_cache
from typing import Any, Optional

from fastmcp import FastMCP

mcp = FastMCP("outlier-scope")

# ----------------------------------------------------------------------------
# The 7 physicochemical features, in the canonical order used upstream.
# Keep in sync with `_PHYS_DRIVER_FEATURES` on the pipeline side.
# ----------------------------------------------------------------------------
PHYS_FEATURES = [
    ("charge_at_pH_7", "charge at pH 7"),
    ("isoelectric_point", "isoelectric point"),
    ("gravy_kyte_doolittle", "GRAVY hydropathy"),
    ("aromaticity", "aromaticity"),
    ("flexibility_mean", "flexibility (Vihinen)"),
    ("instability_index", "instability index"),
    ("molar_ext_coeff_reduced", "extinction coefficient (reduced)"),
]

# Human-readable meaning of each modality signature. The first two are the
# scoping money: physchem_only (functional novelty) and all_three (strong
# divergence). structural_only is the artifact-prone class.
SIGNATURE_NOTES = {
    "physchem_only": (
        "FUNCTIONAL NOVELTY candidate: conserved fold and expected tree "
        "position, but shifted biochemistry. Prioritize."
    ),
    "all_three": (
        "Strongly diverged on every axis: neofunctionalization candidate, "
        "but verify the structure is not a low-confidence model before trusting."
    ),
    "structural_only": (
        "Structural divergence without sequence/biochemical divergence: "
        "either real structural plasticity OR a predicted-structure / domain-"
        "segmentation artifact. CHECK MODEL CONFIDENCE FIRST."
    ),
    "patristic_only": (
        "Fast sequence evolution without chemical or structural consequence: "
        "usually drift / relaxed constraint. Lower priority."
    ),
    "physchem+structural": (
        "Chemistry and fold both shifted without unusual tree distance: "
        "possible convergent or compensated remodeling."
    ),
    "patristic+physchem": (
        "Diverged in sequence and chemistry but fold conserved: selection on "
        "surface properties is plausible."
    ),
    "patristic+structural": (
        "Diverged in sequence and fold but chemistry conserved."
    ),
    "none": "No modality flagged.",
}


# ----------------------------------------------------------------------------
# Data loading — Tier 1 (cheap, local)
# ----------------------------------------------------------------------------
def _extract_gallery_json(html_text: str) -> dict:
    m = re.search(
        r'<script id="gallery-data"[^>]*>(.*?)</script>', html_text, re.S
    )
    if not m:
        raise ValueError("Could not find <script id='gallery-data'> in HTML.")
    return json.loads(m.group(1))


@lru_cache(maxsize=1)
def _load_data() -> dict:
    """Load the gallery-data object once. JSON export > HTML index."""
    json_path = os.environ.get("OUTLIER_JSON_PATH")
    if json_path and os.path.exists(json_path):
        with open(json_path, encoding="utf-8") as fh:
            return json.load(fh)

    html_path = os.environ.get("OUTLIER_HTML_PATH", "index.html")
    if os.path.exists(html_path):
        with open(html_path, encoding="utf-8") as fh:
            return _extract_gallery_json(fh.read())

    raise FileNotFoundError(
        "No data source. Set OUTLIER_JSON_PATH or OUTLIER_HTML_PATH "
        f"(looked for HTML at '{html_path}')."
    )


def _signature(row: dict, fdr: bool = True) -> str:
    """Modality signature from the three axes. fdr=True uses q<=0.05 flags;
    fdr=False uses the |z|>=3.5 flags."""
    suffix = "_fdr" if fdr else ""
    p = row.get(f"is_patristic_outlier{suffix}", False)
    c = row.get(f"is_physchem_outlier{suffix}", False)
    s = row.get(f"is_structural_outlier{suffix}", False)
    parts = []
    if p:
        parts.append("patristic")
    if c:
        parts.append("physchem")
    if s:
        parts.append("structural")
    if not parts:
        return "none"
    if len(parts) == 3:
        return "all_three"
    if parts == ["physchem"]:
        return "physchem_only"
    if parts == ["structural"]:
        return "structural_only"
    if parts == ["patristic"]:
        return "patristic_only"
    return "+".join(parts)


def _top_phys_drivers(row: dict, k: int = 3, z_min: float = 2.0) -> list[dict]:
    drivers = row.get("phys_drivers") or {}
    scored = [
        {"feature": f, "label": lbl, "z": drivers[f]}
        for f, lbl in PHYS_FEATURES
        if f in drivers and drivers[f] is not None and abs(drivers[f]) >= z_min
    ]
    scored.sort(key=lambda d: -abs(d["z"]))
    return scored[:k]


def _r(x: Any, n: int = 2) -> Any:
    """Round, tolerating None/NaN (an axis can be n/a for a given domain)."""
    try:
        return round(x, n) if x is not None else None
    except TypeError:
        return None


def _compact(row: dict, fdr: bool = True) -> dict:
    """Small per-row payload for list/query results."""
    return {
        "og": row["og"],
        "domain": row["domain"],
        "accession": row["accession"],
        "organism": row["organism"],
        "protein_name": row["protein_name"],
        "signature": _signature(row, fdr),
        "patristic_z": _r(row["patristic_z"]),
        "physchem_z": _r(row["physchem_z"]),
        "structural_z": _r(row["structural_z"]),
        "n_mod": row["n_mod"],
        "n_mod_fdr": row["n_mod_fdr"],
        "domain_start": row.get("domain_start"),
        "domain_end": row.get("domain_end"),
        "has_human_ortholog": row["og"] in _load_data().get("human_orthologs", {}),
    }


# ----------------------------------------------------------------------------
# Data loading — Tier 2 (heavy, lazy, S3). Stubbed: fill in the bucket layout.
# ----------------------------------------------------------------------------
def _domain_pdb_uri(og: str, accession: str, domain: str, run_id: str) -> str:
    """The per-domain sliced PDB written by domain_splitting (one slice per
    OG/member/domain). Its B-factor column carries per-residue pLDDT and the
    slice already spans exactly the domain, so it is the natural source for
    model confidence. Layout matches `paths.domain_pdb` (pipeline.yaml's
    `s3.bucket` / `s3.prefix`); `domain` is the full label, e.g. 'domain2' or
    'domain3_copy1'. Override with OUTLIER_DOMAIN_PDB_URI_TEMPLATE (placeholders
    {run_id} {og} {accession} {label})."""
    tmpl = os.environ.get(
        "OUTLIER_DOMAIN_PDB_URI_TEMPLATE",
        "s3://alphafold-v6-aspergillus-structures/"
        "aspergillus_bioutility_pipeline/{run_id}/"
        "domain_splitting/domain_pdbs/{og}_{accession}_{label}.pdb",
    )
    return tmpl.format(run_id=run_id, og=og, accession=accession, label=domain)


def _fetch_structure_confidence(
    accession: str, og: str, domain: str
) -> Optional[dict]:
    """Return model-confidence stats for a domain's predicted structure, or None
    if S3/boto3 is unavailable or the slice isn't found.

    Reads the per-domain sliced PDB and summarises its CA B-factors, which for
    AlphaFold models are per-residue pLDDT (0-100). `coverage` is the fraction
    of the slice's residue range that is actually modelled (catches internal
    gaps). Use a low `mean_plddt` to discount a structural-only outlier as a
    likely model artifact rather than real plasticity. Tier-2 (lazy): triage
    never pays this cost; only get_domain_detail does."""
    try:
        import boto3
    except ImportError:
        return None
    run_id = _load_data().get("metadata", {}).get("run_id")
    if not run_id:
        return None
    uri = _domain_pdb_uri(og, accession, domain, run_id)
    bucket, _, key = uri.removeprefix("s3://").partition("/")
    try:
        body = boto3.client("s3").get_object(
            Bucket=bucket, Key=key
        )["Body"].read().decode()
    except Exception:
        return None

    plddts, resnums = [], []
    for line in body.splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
            try:
                plddts.append(float(line[60:66]))
                resnums.append(int(line[22:26]))
            except ValueError:
                continue
    if not plddts:
        return None
    span = max(resnums) - min(resnums) + 1
    return {
        "mean_plddt": round(sum(plddts) / len(plddts), 1),
        "min_plddt": round(min(plddts), 1),
        "coverage": round(len(plddts) / span, 3) if span else None,
        "n_residues_modeled": len(plddts),
        "source": "domain_sliced_pdb",
    }


def _og_fasta_prefixes() -> list[str]:
    """S3 URI templates (with {og}) to try IN ORDER. Neither is a strict
    superset, so we fall through to the second if the first lacks the OG.
    Override with OUTLIER_OG_FASTA_PREFIXES (comma-separated)."""
    env = os.environ.get("OUTLIER_OG_FASTA_PREFIXES")
    if env:
        return [p.strip() for p in env.split(",") if p.strip()]
    base = ("s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/"
            "orthofinder/mcl")
    return [
        f"{base}/species_tree_og_fas/{{og}}.fa",
        f"{base}/gene_tree_og_fas/{{og}}.fa",
    ]


def _accession_from_header(header: str) -> str:
    """Header is '>{species-with-hyphens}_{source}|{accession}|...'; the UniProt
    accession is the pipe-delimited field at index 1."""
    parts = header.split("|")
    return parts[1] if len(parts) >= 2 else header


def _fetch_og_alignment(og: str, domain: Optional[str] = None) -> Optional[dict]:
    """Fetch the OG's sequences from S3 as {accession: sequence}. These are FULL
    UNTRIMMED CHAINS (same coordinate system as the TED env_from/env_to that
    domain_start/domain_end use) — i.e. NOT a gapped MSA. `analyze_domain_
    divergence` aligns them on the fly. Returns None if boto3/S3 unavailable or
    the OG is in neither prefix. Tier-2 (lazy)."""
    try:
        import boto3
    except ImportError:
        return None
    try:
        s3 = boto3.client("s3")
    except Exception:
        return None
    for tmpl in _og_fasta_prefixes():
        uri = tmpl.format(og=og)
        bucket, _, key = uri.removeprefix("s3://").partition("/")
        try:
            body = s3.get_object(Bucket=bucket, Key=key)["Body"].read().decode()
        except Exception:
            continue  # not in this prefix; try the next
        raw = _parse_fasta(body)
        if raw:
            return {_accession_from_header(h): seq for h, seq in raw.items()}
    return None


def _ensure_aligned(seqs: dict) -> tuple[dict, bool]:
    """Return (alignment, did_align_on_the_fly). Pass through if `seqs` are
    already a gapped MSA (all equal length, gaps present); otherwise align the
    chains in-process with FAMSA. FAMSA only inserts gaps, so each sequence's
    ungapped residues keep their native chain numbering — the frame
    domain_start/domain_end and projected feature positions live in."""
    if not seqs:
        return seqs, False
    lengths = {len(s) for s in seqs.values()}
    has_gaps = any(("-" in s) or ("." in s) for s in seqs.values())
    if len(lengths) == 1 and has_gaps:
        return seqs, False  # already aligned
    from pyfamsa import Aligner, Sequence  # lazy; only when alignment is needed

    cleaned = [
        Sequence(k.encode(), v.replace("-", "").replace(".", "").encode())
        for k, v in seqs.items()
    ]
    aln = Aligner(threads=1).align(cleaned)
    return {s.id.decode(): s.sequence.decode() for s in aln}, True


def _parse_fasta(text: str) -> dict:
    """Minimal FASTA -> {id: sequence}. id is the token after '>' up to whitespace."""
    out, sid, buf = {}, None, []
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


def _domain_number(domain: str) -> Optional[str]:
    m = re.search(r"(\d+)", domain or "")
    return m.group(1) if m else None


def _domain_alignment_uri(og: str, domain: str, run_id: str) -> Optional[str]:
    """Pre-aligned per-domain MSA. Override the template with
    OUTLIER_DOMAIN_ALN_URI_TEMPLATE (placeholders {run_id} {og} {n})."""
    n = _domain_number(domain)
    if n is None:
        return None
    tmpl = os.environ.get(
        "OUTLIER_DOMAIN_ALN_URI_TEMPLATE",
        # Matches `pipeline.yaml`'s `s3.bucket` / `s3.prefix` — `domain_rf`
        # writes the per-domain MSAs under this layout. Confirmed against a
        # real run URI (e.g. .../2026_06_test10_v4/domain_properties/...).
        "s3://alphafold-v6-aspergillus-structures/"
        "aspergillus_bioutility_pipeline/{run_id}/"
        "domain_tree_analysis/domain_alignments/{og}_domain{n}.aln",
    )
    return tmpl.format(run_id=run_id, og=og, n=n)


def _fetch_domain_alignment(og: str, domain: str) -> Optional[dict]:
    """Fetch the pre-aligned per-domain MSA as {accession: gapped_seq}, or None.
    Preferred over full-chain+FAMSA: it is the alignment the trees were built
    from, at the outlier's own granularity. Tier-2 (lazy)."""
    try:
        import boto3
    except ImportError:
        return None
    run_id = _load_data().get("metadata", {}).get("run_id")
    if not run_id:
        return None
    uri = _domain_alignment_uri(og, domain, run_id)
    if not uri:
        return None
    bucket, _, key = uri.removeprefix("s3://").partition("/")
    try:
        body = boto3.client("s3").get_object(
            Bucket=bucket, Key=key
        )["Body"].read().decode()
    except Exception:
        return None
    raw = _parse_fasta(body)
    return {_accession_from_header(h): seq for h, seq in raw.items()} or None


def _map_ungapped_to_chain(
    ungapped: str, full_chain: str, start_hint: int = 1
) -> Optional[list[int]]:
    """Map each residue of `ungapped` (a domain's residues, in order) to its
    1-based position in `full_chain`, by greedy in-order matching from
    start_hint. Robust to insertion-trimming in the domain alignment (residues
    removed from the alignment are simply skipped over in the chain). Returns
    one chain position per ungapped residue, or None if matching breaks."""
    positions = []
    ptr = max(0, start_hint - 1)
    for aa in ungapped:
        while ptr < len(full_chain) and full_chain[ptr] != aa:
            ptr += 1
        if ptr >= len(full_chain):
            return None  # could not place this residue — give up, signal caller
        positions.append(ptr + 1)
        ptr += 1
    return positions


def _conservation_profile(alignment: dict, gap_chars: str = "-.") -> list[dict]:
    """Per-column consensus, conservation, and occupancy. Conservation is the
    modal residue's frequency over ALL sequences (gaps count against it), so a
    column where only one sequence has a residue does NOT read as conserved.
    Occupancy is the non-gap fraction."""
    if not alignment:
        return []
    seqs = list(alignment.values())
    n_total = len(seqs)
    ncol = max(len(s) for s in seqs)
    profile = []
    for c in range(ncol):
        col = [s[c] for s in seqs if c < len(s) and s[c] not in gap_chars]
        if not col:
            profile.append({"consensus": None, "conservation": 0.0,
                            "occupancy": 0.0})
            continue
        counts: dict[str, int] = {}
        for aa in col:
            counts[aa] = counts.get(aa, 0) + 1
        consensus = max(counts, key=counts.get)
        profile.append({
            "consensus": consensus,
            "conservation": counts[consensus] / n_total,   # gaps count against
            "occupancy": len(col) / n_total,
        })
    return profile


def _divergent_conserved_positions(
    alignment: dict,
    target_id: str,
    conservation_threshold: float = 0.9,
    domain_span: Optional[tuple[int, int]] = None,
    gap_chars: str = "-.",
) -> dict:
    """Where does `target_id` break otherwise-conserved columns of its OG MSA?

    Returns positions that are conserved across the group (modal-residue freq >=
    threshold) but where the target carries a different residue. Each is mapped
    to the target's own 1-based residue number (ungapped), so it is reported in
    the target protein's coordinates — no cross-species numbering. If domain_span
    (start, end in target residue numbers) is given, restrict to the domain.

    This is the species-agnostic, within-tree confirmation primitive: the same
    columns can carry a functional-site annotation projected from ANY member, so
    overlap is checked in the alignment frame, not against a human reference.
    """
    if target_id not in alignment:
        return {"error": f"{target_id} not in alignment", "positions": []}
    # Conservation is measured over the BACKGROUND (every member except the
    # target). Including the target would let its own deviation lower the column
    # and hide the very signal we want — especially in small orthogroups.
    background = {k: v for k, v in alignment.items() if k != target_id}
    profile = _conservation_profile(background, gap_chars)
    target = alignment[target_id]
    res_no = 0
    hits = []
    for c, ch in enumerate(target):
        is_gap = ch in gap_chars
        if not is_gap:
            res_no += 1
        if c >= len(profile):
            break
        col = profile[c]
        if col["consensus"] is None or col["conservation"] < conservation_threshold:
            continue
        if is_gap or ch != col["consensus"]:
            kind = "deletion" if is_gap else "substitution"
            # Substitutions map to the residue itself; deletions to the flanking
            # N-terminal residue (so the domain-span filter still applies).
            pos = res_no if (not is_gap or res_no > 0) else 1
            if domain_span and not (domain_span[0] <= pos <= domain_span[1]):
                continue
            hits.append({
                "alignment_col": c,                       # universal frame
                "target_residue": None if is_gap else res_no,
                "near_residue": pos if is_gap else None,  # flank for deletions
                "kind": kind,
                "consensus_aa": col["consensus"],
                "target_aa": None if is_gap else ch,
                "conservation": round(col["conservation"], 3),
                "occupancy": round(col["occupancy"], 3),
            })
    return {
        "n_columns": len(profile),
        "n_sequences": len(alignment),
        "n_background": len(background),
        "conservation_threshold": conservation_threshold,
        "n_divergent_conserved": len(hits),
        "positions": hits,
    }


# ============================================================================
# TOOLS
# ============================================================================
@mcp.tool
def get_outlier_summary() -> dict:
    """Orient before drilling in. Returns run metadata and counts of domains by
    modality signature and by orthogroup — NOT the rows themselves. Cheap.
    Start here, then narrow with query_outlier_domains."""
    data = _load_data()
    triage = data["triage"]
    by_sig_fdr: dict[str, int] = {}
    by_og: dict[str, int] = {}
    for r in triage:
        sig = _signature(r, fdr=True)
        by_sig_fdr[sig] = by_sig_fdr.get(sig, 0) + 1
        if r["n_mod_fdr"] > 0:
            by_og[r["og"]] = by_og.get(r["og"], 0) + 1
    return {
        "metadata": data.get("metadata", {}),
        "n_domains": len(triage),
        "n_orthogroups": len({r["og"] for r in triage}),
        "n_with_human_ortholog_map": len(data.get("human_orthologs", {})),
        "signature_counts_fdr": dict(
            sorted(by_sig_fdr.items(), key=lambda kv: -kv[1])
        ),
        "flagged_domains_per_og_fdr": dict(
            sorted(by_og.items(), key=lambda kv: -kv[1])
        ),
        "signature_notes": SIGNATURE_NOTES,
    }


@mcp.tool
def query_outlier_domains(
    signature: Optional[str] = None,
    og: Optional[str] = None,
    organism: Optional[str] = None,
    min_max_z: Optional[float] = None,
    has_human_ortholog: Optional[bool] = None,
    fdr: bool = True,
    limit: int = 40,
    offset: int = 0,
) -> dict:
    """Filtered, paginated, compact list of outlier domains.

    signature: one of the modality signatures, e.g. 'physchem_only' (functional
        novelty), 'all_three', 'structural_only', 'patristic_only',
        'physchem+structural', 'patristic+physchem', 'patristic+structural'.
    fdr: True ranks/flags by BH q<=0.05; False uses |z|>=3.5.
    Returns at most `limit` rows plus a `total_matched` count for paging."""
    data = _load_data()
    rows = data["triage"]
    humans = data.get("human_orthologs", {})

    def keep(r: dict) -> bool:
        if signature and _signature(r, fdr) != signature:
            return False
        if og and r["og"] != og:
            return False
        if organism and organism.lower() not in r["organism"].lower():
            return False
        if min_max_z is not None and (r["max_z"] is None or r["max_z"] < min_max_z):
            return False
        if has_human_ortholog is not None:
            if (r["og"] in humans) != has_human_ortholog:
                return False
        return True

    matched = [r for r in rows if keep(r)]
    matched.sort(key=lambda r: -(r["max_z"] if r["max_z"] is not None else float("-inf")))
    page = matched[offset : offset + limit]
    return {
        "total_matched": len(matched),
        "offset": offset,
        "limit": limit,
        "returned": len(page),
        "domains": [_compact(r, fdr) for r in page],
    }


@mcp.tool
def list_functional_novelty_candidates(
    fdr: bool = True, limit: int = 40, offset: int = 0
) -> dict:
    """Convenience: the priority class. physchem-outlier domains that are NOT
    patristic or structural outliers — conserved fold + expected tree position +
    shifted biochemistry => candidate functional novelty. Each row includes the
    top physicochemical drivers so you can say *which* properties moved."""
    data = _load_data()
    cand = [r for r in data["triage"] if _signature(r, fdr) == "physchem_only"]
    cand.sort(key=lambda r: -(r["physchem_z"] if r["physchem_z"] is not None else float("-inf")))
    page = cand[offset : offset + limit]
    out = []
    for r in page:
        c = _compact(r, fdr)
        c["top_phys_drivers"] = _top_phys_drivers(r)
        out.append(c)
    return {
        "rationale": SIGNATURE_NOTES["physchem_only"],
        "total_matched": len(cand),
        "offset": offset,
        "limit": limit,
        "returned": len(page),
        "domains": out,
    }


@mcp.tool
def get_domain_detail(
    accession: str, og: Optional[str] = None, domain: Optional[str] = None
) -> dict:
    """Full evidence for ONE domain: all three z-scores AND their q-values, the
    modality signature with interpretation, the full per-feature physicochemical
    driver breakdown, the human ortholog (if any), and structure confidence
    (Tier-2 S3: mean/min pLDDT + coverage from the domain's sliced model; null
    only if S3/boto3 is unavailable) so you can discount low-confidence
    structural outliers. Disambiguate with og/domain if accession repeats."""
    data = _load_data()
    matches = [
        r
        for r in data["triage"]
        if r["accession"] == accession
        and (og is None or r["og"] == og)
        and (domain is None or r["domain"] == domain)
    ]
    if not matches:
        return {"error": f"No domain found for accession={accession} "
                         f"(og={og}, domain={domain})."}
    if len(matches) > 1:
        return {
            "error": "Ambiguous; pass og and domain to disambiguate.",
            "candidates": [
                {"og": r["og"], "domain": r["domain"]} for r in matches
            ],
        }
    r = matches[0]
    sig = _signature(r, fdr=True)
    drivers = r.get("phys_drivers") or {}
    return {
        "og": r["og"],
        "domain": r["domain"],
        "accession": r["accession"],
        "gene": r.get("gene", ""),
        "protein_name": r["protein_name"],
        "organism": r["organism"],
        "domain_span": {"start": r.get("domain_start"), "end": r.get("domain_end")},
        "signature": sig,
        "interpretation": SIGNATURE_NOTES.get(sig, ""),
        "axes": {
            "patristic": {"z": r["patristic_z"], "q": r["patristic_q"],
                          "outlier_z": r["is_patristic_outlier"],
                          "outlier_fdr": r["is_patristic_outlier_fdr"]},
            "physchem": {"z": r["physchem_z"], "q": r["physchem_q"],
                         "outlier_z": r["is_physchem_outlier"],
                         "outlier_fdr": r["is_physchem_outlier_fdr"]},
            "structural": {"z": r["structural_z"], "q": r["structural_q"],
                           "outlier_z": r["is_structural_outlier"],
                           "outlier_fdr": r["is_structural_outlier_fdr"]},
        },
        "phys_drivers": {
            f: {"label": lbl, "z": drivers.get(f)} for f, lbl in PHYS_FEATURES
        },
        "human_ortholog": data.get("human_orthologs", {}).get(r["og"]),
        "structure_confidence": _fetch_structure_confidence(
            r["accession"], r["og"], r["domain"]
        ),
    }


@mcp.tool
def get_orthogroup_context(
    og: str,
    fdr: bool = True,
    limit: int = 40,
    offset: int = 0,
    include_figures: bool = False,
) -> dict:
    """All flagged domains in one orthogroup, with signatures and the OG's human
    ortholog. Use this to spot RECURRING signals across species within an OG,
    which are far harder to dismiss as artifacts than a single flagged domain.

    The `signature_counts` / `organisms_flagged` summary already shows recurrence
    without paging rows. `flagged_domains` is sorted by max_z and paginated
    (`limit`/`offset`); `n_flagged` is the full count. Per-OG figure URLs (large
    presigned S3 links) are omitted unless `include_figures=True`."""
    data = _load_data()
    rows = [r for r in data["triage"] if r["og"] == og]
    if not rows:
        return {"error": f"No orthogroup '{og}' in triage set."}
    flagged = [r for r in rows if r["n_mod_fdr" if fdr else "n_mod"] > 0]
    flagged.sort(key=lambda r: -(r["max_z"] if r["max_z"] is not None else float("-inf")))
    sig_counts: dict[str, int] = {}
    for r in flagged:
        s = _signature(r, fdr)
        sig_counts[s] = sig_counts.get(s, 0) + 1
    page = flagged[offset : offset + limit]
    out = {
        "og": og,
        "n_domains_total": len(rows),
        "n_flagged": len(flagged),
        "offset": offset,
        "limit": limit,
        "returned": len(page),
        "signature_counts": sig_counts,
        "organisms_flagged": sorted({r["organism"] for r in flagged}),
        "human_ortholog": data.get("human_orthologs", {}).get(og),
        "flagged_domains": [_compact(r, fdr) for r in page],
    }
    if include_figures:
        out["figures"] = data.get("per_og_figures", {}).get(og)
    return out


def _parse_uniprot_features(rec: dict) -> list[dict]:
    """Pull functional features out of a UniProtKB JSON record. Separated from
    the network call so it can be unit-tested with a synthetic record."""
    feats = []
    for f in rec.get("features", []):
        loc = f.get("location", {}) or {}
        start = (loc.get("start") or {}).get("value")
        end = (loc.get("end") or {}).get("value")
        feats.append({
            "type": f.get("type"),
            "start": start,
            "end": end,
            "description": f.get("description", "") or "",
        })
    return feats


@mcp.tool
def get_uniprot_features(
    accession: str, types: Optional[list[str]] = None
) -> dict:
    """CONFIRMATION tool. Fetch curated functional annotations for a UniProt
    accession — works for your fungal accessions AND their human orthologs:
    active sites, binding sites, domains, regions, modified residues, natural
    variants (with residue positions). Use it to test whether an outlier
    coincides with known functional machinery: pull the human ortholog's
    features, then ask whether the kind of change you flagged plausibly relates
    to one. Network call to UniProt REST; returns an empty feature list (not an
    error) on failure so the agent can degrade gracefully. Optionally filter by
    `types`, e.g. ['Active site', 'Binding site', 'Modified residue']."""
    import urllib.request

    url = f"https://rest.uniprot.org/uniprotkb/{accession}.json"
    try:
        with urllib.request.urlopen(url, timeout=20) as resp:
            rec = json.load(resp)
    except Exception as e:  # network/parse/4xx — degrade, don't crash
        return {"accession": accession, "features": [], "error": str(e)}
    feats = _parse_uniprot_features(rec)
    if types:
        wanted = {t.lower() for t in types}
        feats = [f for f in feats if (f["type"] or "").lower() in wanted]
    name = (
        rec.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value")
    )
    return {
        "accession": accession,
        "protein_name": name,
        "n_features": len(feats),
        "features": feats,
    }


@mcp.tool
def get_human_ortholog(og: str) -> dict:
    """The human ortholog mapping for an orthogroup (UniProt acc, gene, percent
    identity, coverage, confidence). The bridge for literature grounding: search
    the human gene's known biology, then ask whether the fungal divergence maps
    onto an annotated functional region."""
    data = _load_data()
    hit = data.get("human_orthologs", {}).get(og)
    if hit is None:
        return {"og": og, "human_ortholog": None,
                "note": "No human ortholog mapped for this orthogroup."}
    return {"og": og, "human_ortholog": hit}


@mcp.tool
def list_orthogroup_members(
    og: str, annotated_first: bool = True, limit: int = 40, offset: int = 0
) -> dict:
    """Members of an orthogroup (Tier-1, local) so confirmation references stay
    WITHIN your tree instead of defaulting to human. Use this to pick a
    well-characterized member of the same OG as the annotation reference, then
    call get_uniprot_features on it. `annotated_first` sorts likely-reviewed
    (SwissProt-style) accessions ahead of unreviewed ones as a cheap heuristic;
    confirm with get_uniprot_features. The human ortholog is a LAST resort, to
    be labelled with its distance, not the default anchor.

    One row per protein (domains collapsed; `n_domains` and `is_outlier_fdr`
    aggregate across them), sorted then paginated (`limit`/`offset`); `n_members`
    is the full unique-accession count. A large OG can have hundreds of
    members — page rather than raising `limit`."""
    data = _load_data()
    rows = [r for r in data["triage"] if r["og"] == og]
    if not rows:
        return {"error": f"No orthogroup '{og}' in triage set."}

    def likely_reviewed(acc: str) -> bool:
        # SwissProt accessions are 6 chars; TrEMBL are often 10 (e.g. A0A...).
        return len(acc) == 6

    # Collapse domains -> one entry per protein; the tool's job is picking a
    # reference member, not enumerating every domain (that bloated the payload).
    by_acc: dict[str, dict] = {}
    for r in rows:
        m = by_acc.get(r["accession"])
        if m is None:
            by_acc[r["accession"]] = {
                "accession": r["accession"], "organism": r["organism"],
                "protein_name": r["protein_name"], "n_domains": 1,
                "is_outlier_fdr": r["n_mod_fdr"] > 0,
                "likely_reviewed": likely_reviewed(r["accession"])}
        else:
            m["n_domains"] += 1
            m["is_outlier_fdr"] = m["is_outlier_fdr"] or r["n_mod_fdr"] > 0
    members = list(by_acc.values())
    if annotated_first:
        members.sort(key=lambda m: (not m["likely_reviewed"], m["is_outlier_fdr"]))
    page = members[offset : offset + limit]
    return {
        "og": og,
        "n_members": len(members),
        "offset": offset,
        "limit": limit,
        "returned": len(page),
        "note": "Prefer a non-outlier, characterized member of THIS OG as the "
                "annotation reference. get_uniprot_features works on any of these "
                "accessions; the OG MSA maps their feature positions onto the "
                "outlier via analyze_domain_divergence.",
        "members": page,
    }


@mcp.tool
def analyze_domain_divergence(
    accession: str,
    og: str,
    domain: Optional[str] = None,
    conservation_threshold: float = 0.9,
    max_positions: int = 60,
) -> dict:
    """CONFIRMATION core, in the orthogroup's OWN frame. Prefers the pre-aligned
    per-domain MSA (the alignment your trees were built from); falls back to the
    full OG chains aligned in-process with FAMSA. Reports the columns conserved
    across the group but where this outlier carries a different residue, as
    substitutions/deletions with conservation and occupancy. Two coordinates are
    given per hit: `alignment_col` (the universal frame for overlap — a feature
    from ANY member that lands on the same column overlaps) and `chain_residue`
    (the outlier's full-chain residue number, anchored back to the chain so it
    matches domain_start/domain_end and UniProt positions). To confirm at residue
    level: list_orthogroup_members -> get_uniprot_features on a characterized
    member -> a feature whose residues map to a divergent column is a CONFIRMED
    hit. No human anchoring, no cross-species numbering. `coordinate_basis` tells
    you how chain residues were resolved. Empty/with-note if S3 is unavailable."""
    row = next(
        (r for r in _load_data()["triage"]
         if r["accession"] == accession and r["og"] == og
         and (domain is None or r["domain"] == domain)),
        None,
    )
    dom = domain or (row["domain"] if row else None)
    span = None
    if row and row.get("domain_start") is not None and row.get("domain_end") is not None:
        span = (row["domain_start"], row["domain_end"])

    # --- Source 1 (preferred): pre-aligned per-domain MSA -------------------
    dom_aln = _fetch_domain_alignment(og, dom) if dom else None
    source, did_align = None, False
    full_chains = _fetch_og_alignment(og)  # used for coordinate anchoring / fallback

    if dom_aln:
        alignment, source = dom_aln, "domain_alignment"
        domain_span_for_filter = None  # the alignment IS the domain already
    elif full_chains:
        alignment, did_align = _ensure_aligned(full_chains)
        source = "full_chain_famsa"
        domain_span_for_filter = span  # restrict full-chain analysis to the domain
    else:
        return {"og": og, "accession": accession, "positions": [],
                "note": "No domain alignment and no OG chains available — needs "
                        "boto3 + S3 access."}

    target_id = (
        accession if accession in alignment
        else next((sid for sid in alignment if accession in sid), None)
    )
    if target_id is None:
        return {"og": og, "accession": accession, "positions": [],
                "error": "Accession not found among alignment sequence ids.",
                "source": source}

    result = _divergent_conserved_positions(
        alignment, target_id, conservation_threshold, domain_span_for_filter
    )

    # --- Anchor positions to full-chain coordinates -------------------------
    coordinate_basis = "full_chain_native"  # FAMSA path: res_no is already chain
    if source == "domain_alignment":
        ungapped = "".join(c for c in alignment[target_id] if c not in "-.")
        chain_map = None
        if full_chains and target_id in full_chains:
            chain_map = _map_ungapped_to_chain(
                ungapped, full_chains[target_id], span[0] if span else 1
            )
            coordinate_basis = "chain_matched" if chain_map else "domain_local"
        if chain_map is None and span and len(ungapped) == span[1] - span[0] + 1:
            chain_map = [span[0] + i for i in range(len(ungapped))]
            coordinate_basis = "offset_validated"
        elif chain_map is None:
            coordinate_basis = "domain_local"  # could not anchor; positions are domain-local
        for p in result.get("positions", []):
            local = p["target_residue"] or p.get("near_residue")
            p["chain_residue"] = (
                chain_map[local - 1] if (chain_map and local and local <= len(chain_map))
                else None
            )
            p["domain_local_residue"] = local
    else:
        for p in result.get("positions", []):
            p["chain_residue"] = p["target_residue"] or p.get("near_residue")

    if len(result.get("positions", [])) > max_positions:
        result["truncated_to"] = max_positions
        result["positions"] = result["positions"][:max_positions]
    result.update({"og": og, "accession": accession, "domain": dom,
                   "source": source, "aligned_on_the_fly": did_align,
                   "domain_span": span, "coordinate_basis": coordinate_basis})
    return result


if __name__ == "__main__":
    import sys

    if "--selftest" in sys.argv:
        # Exercise the loaders against the configured local source, no MCP loop.
        s = get_outlier_summary()
        print("metadata:", s["metadata"])
        print("n_domains:", s["n_domains"], "n_ogs:", s["n_orthogroups"])
        print("signature_counts_fdr:", json.dumps(s["signature_counts_fdr"]))
        fn = list_functional_novelty_candidates(limit=5)
        print(f"\nfunctional-novelty candidates (physchem_only): "
              f"{fn['total_matched']} total; top {fn['returned']}:")
        for d in fn["domains"]:
            drv = ", ".join(f"{x['label']}({x['z']:+.1f})"
                            for x in d["top_phys_drivers"])
            print(f"  {d['og']} {d['domain']:8} {d['accession']:11} "
                  f"physchem_z={d['physchem_z']:5.1f}  drivers=[{drv}]  "
                  f"{d['protein_name'][:42]}")
    else:
        mcp.run()  # stdio transport
