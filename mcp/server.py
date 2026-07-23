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

REPRODUCIBILITY NOTE — the q-values (and hence the FDR flags and the modality
signature) are RUN-RELATIVE: BH is applied across all domains in the run, so a
domain's q depends on which OTHER orthogroups were triaged alongside it. The
z-scores and raw p-values are intrinsic to the domain (and reproducible across
runs once IQ-TREE is seeded; see lib/domain_rf.run_iqtree). The q / FDR-flag /
signature are stable across runs ONLY when the same OG set is triaged each time
— always triage the same set when comparing runs.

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
from typing import Any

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
    # added 2026 — sequence-derived
    ("acid_charge_shift", "acid charge shift (pH3 − pH7)"),
    ("cys_fraction", "cysteine fraction"),
    ("glyc_sequon_density", "N-glycosylation sequon density"),
    # added 2026 — structure-derived (present when the sliced PDB was available)
    ("surface_charge_at_pH7", "surface charge at pH 7"),
    ("surface_gravy", "surface hydropathy"),
    ("frac_charged_surface", "charged surface fraction"),
    ("n_salt_bridges_per100", "salt bridges per 100 aa"),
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
    "patristic+structural": ("Diverged in sequence and fold but chemistry conserved."),
    "none": "No modality flagged.",
}


# ----------------------------------------------------------------------------
# Data loading — Tier 1 (cheap, local)
# ----------------------------------------------------------------------------
def _extract_gallery_json(html_text: str) -> dict:
    m = re.search(r'<script id="gallery-data"[^>]*>(.*?)</script>', html_text, re.S)
    if not m:
        raise ValueError("Could not find <script id='gallery-data'> in HTML.")
    return json.loads(m.group(1))


#: Physchem driver feature keys, in the fixed order the pipeline emits them as
#: `{feature}_z` columns in outlier_summary.csv. Derived from PHYS_FEATURES so the
#: labelled list and the key list can't drift. Mirrors figures._PHYS_DRIVER_FEATURES;
#: a feature missing from outlier_summary.csv (e.g. structure features on a run
#: built without PDBs) is simply absent from each row's `phys_drivers`.
_PHYS_FEATURE_KEYS = tuple(k for k, _label in PHYS_FEATURES)


def _csv_float(v):
    try:
        f = float(v)
        return None if f != f else f  # NaN -> None
    except (TypeError, ValueError):
        return None


def _csv_bool(v) -> bool:
    return str(v).strip().lower() in {"true", "1", "1.0", "yes"}


def _csv_int(v):
    f = _csv_float(v)
    return int(f) if f is not None else None


def _load_from_csv(csv_path: str) -> dict:
    """Build the gallery-data dict from outlier_summary.csv (+ .meta.json).

    The structured CSV the figures stage writes alongside index.html. Reading it
    is cheaper and cleaner than scraping the HTML `<script>` blob, and it carries
    the physchem drivers as numeric `{feature}_z` columns (reconstructed into the
    per-row `phys_drivers` dict the tools expect). Figures are not in the CSV, so
    figure-returning fields are empty under this source — fine for scoping."""
    import csv as _csv

    meta_path = re.sub(r"\.csv$", ".meta.json", csv_path)
    metadata: dict = {}
    if os.path.exists(meta_path):
        with open(meta_path, encoding="utf-8") as fh:
            metadata = json.load(fh)

    triage: list[dict] = []
    human_orthologs: dict[str, list[dict]] = {}
    with open(csv_path, encoding="utf-8", newline="") as fh:
        for r in _csv.DictReader(fh):
            og = r.get("og", "")
            drivers = {
                k: _csv_float(r.get(f"{k}_z"))
                for k in _PHYS_FEATURE_KEYS
                if _csv_float(r.get(f"{k}_z")) is not None
            }
            # IsolationForest attribution share (0..1) per feature — the "true"
            # driver signal alongside the univariate z. Absent for runs predating
            # the attribution columns (empty dict → no attribution reported).
            drivers_attr = {
                k: _csv_float(r.get(f"{k}_attr_share"))
                for k in _PHYS_FEATURE_KEYS
                if _csv_float(r.get(f"{k}_attr_share")) is not None
            }
            triage.append(
                {
                    "og": og,
                    "domain": r.get("domain", ""),
                    "accession": r.get("accession", ""),
                    "gene": r.get("gene", "") or "",
                    "protein_name": r.get("protein_name", "") or "",
                    "organism": r.get("organism", "") or "",
                    "physchem_z": _csv_float(r.get("physchem_z")),
                    "patristic_z": _csv_float(r.get("patristic_z")),
                    "structural_z": _csv_float(r.get("structural_z")),
                    "physchem_q": _csv_float(r.get("physchem_q")),
                    "patristic_q": _csv_float(r.get("patristic_q")),
                    "structural_q": _csv_float(r.get("structural_q")),
                    "is_physchem_outlier": _csv_bool(r.get("is_physchem_outlier")),
                    "is_patristic_outlier": _csv_bool(r.get("is_patristic_outlier")),
                    "is_structural_outlier": _csv_bool(r.get("is_structural_outlier")),
                    "is_physchem_outlier_fdr": _csv_bool(r.get("is_physchem_outlier_fdr")),
                    "is_patristic_outlier_fdr": _csv_bool(r.get("is_patristic_outlier_fdr")),
                    "is_structural_outlier_fdr": _csv_bool(r.get("is_structural_outlier_fdr")),
                    # Coerce the modality counts to 0 (never None) — a blank cell
                    # must not crash the `> 0` comparisons in the summary/context tools.
                    "n_mod": _csv_int(r.get("n_mod")) or 0,
                    "n_mod_fdr": _csv_int(r.get("n_mod_fdr")) or 0,
                    "max_z": _csv_float(r.get("max_z")),
                    "min_q": _csv_float(r.get("min_q")),
                    "phys_drivers": drivers,
                    "phys_drivers_attr_share": drivers_attr,
                    # Cross-domain (sibling) context: the 3-state per-domain glyph
                    # map (o/-/·), parsed on demand in get_domain_detail.
                    "protein_domain_signature": r.get("protein_domain_signature", "") or "",
                    "domain_start": _csv_int(r.get("domain_start")),
                    "domain_end": _csv_int(r.get("domain_end")),
                }
            )
            if og not in human_orthologs and _csv_bool(r.get("has_human_ortholog")):
                human_orthologs[og] = [
                    {
                        "human_acc": r.get("human_acc", "") or "",
                        "gene": r.get("human_gene", "") or "",
                        "all_genes": r.get("human_all_genes", "") or "",
                        "protein_name": r.get("human_protein_name", "") or "",
                        "pident": _csv_float(r.get("human_pident")),
                        "qcov": _csv_float(r.get("human_qcov")),
                        "tcov": _csv_float(r.get("human_tcov")),
                        "confidence": r.get("human_confidence", "") or "",
                    }
                ]
    return {
        "metadata": metadata,
        "aggregate_figures": [],
        "triage": triage,
        "per_og_figures": {},
        "human_orthologs": human_orthologs,
    }


# mtime-aware file cache: re-read a source only when its (mtime, size) changes,
# so a pipeline re-run that rewrites outlier_summary.csv / index.html / the
# literature sidecar is picked up automatically — no reconnect needed. (lru_cache
# had no invalidation path and silently served the stale run.)
_FILE_CACHE: dict[str, tuple] = {}


def _load_cached(path: str, loader):
    st = os.stat(path)
    key = (st.st_mtime_ns, st.st_size)
    hit = _FILE_CACHE.get(path)
    if hit is not None and hit[:2] == key:
        return hit[2]
    value = loader(path)
    _FILE_CACHE[path] = (*key, value)
    return value


def _read_json(path: str) -> dict:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def _read_html(path: str) -> dict:
    with open(path, encoding="utf-8") as fh:
        return _extract_gallery_json(fh.read())


def _load_data() -> dict:
    """Load the gallery-data object, re-reading only when the source file
    changes. Priority: explicit JSON export, then the structured
    outlier_summary.csv (explicit OUTLIER_CSV_PATH or a sibling of the HTML),
    then scraping the HTML index."""
    json_path = os.environ.get("OUTLIER_JSON_PATH")
    if json_path and os.path.exists(json_path):
        return _load_cached(json_path, _read_json)

    html_path = os.environ.get("OUTLIER_HTML_PATH", "index.html")
    csv_path = os.environ.get("OUTLIER_CSV_PATH")
    if not csv_path:  # auto-detect a sibling of the HTML index
        sibling = os.path.join(os.path.dirname(html_path), "outlier_summary.csv")
        if os.path.exists(sibling):
            csv_path = sibling
    if csv_path and os.path.exists(csv_path):
        return _load_cached(csv_path, _load_from_csv)

    if os.path.exists(html_path):
        return _load_cached(html_path, _read_html)

    raise FileNotFoundError(
        "No data source. Set OUTLIER_CSV_PATH, OUTLIER_JSON_PATH or "
        f"OUTLIER_HTML_PATH (looked for HTML at '{html_path}')."
    )


def _read_literature(path: str) -> list[dict]:
    try:
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    except Exception:  # noqa: BLE001
        return []
    return data if isinstance(data, list) else data.get("references", [])


def _literature_path() -> str | None:
    """Resolve the literature.json target used for BOTH read and write:
    OUTLIER_LITERATURE_PATH if set, else a `literature.json` sibling of the
    JSON/CSV/HTML source. Returns the path even when the file does not yet exist
    (so save_literature can create it); None only if no source base is known."""
    path = os.environ.get("OUTLIER_LITERATURE_PATH")
    if path:
        return path
    base = (
        os.environ.get("OUTLIER_CSV_PATH")
        or os.environ.get("OUTLIER_JSON_PATH")
        or os.environ.get("OUTLIER_HTML_PATH", "index.html")
    )
    return os.path.join(os.path.dirname(base), "literature.json")


def _load_literature() -> list[dict]:
    """Curated literature references (a JSON list), each tying a paper to a
    finding with a brief `summary` + citation. Read from OUTLIER_LITERATURE_PATH,
    else a `literature.json` sibling of the CSV/HTML source; empty if none.
    Agent-curated by the concordance pass (via save_literature) or by hand;
    re-read on file change like the triage data."""
    path = _literature_path()
    if not path or not os.path.exists(path):
        return []
    return _load_cached(path, _read_literature)


def _current_run_id() -> str | None:
    """The run_id of the currently-loaded triage source; None if unavailable.
    Used to run-scope the literature cache."""
    try:
        return _load_data().get("metadata", {}).get("run_id")
    except Exception:  # noqa: BLE001
        return None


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


#: Modality order for the compact 3-char per-domain outlier glyph. Mirrors
#: `lib.triage.MODALITY_GLYPH_ORDER`; glyph chars o / - / · match its
#: OUTLIER_/CLEAN_/UNSCORED_GLYPH — keep in sync.
_MODALITY_GLYPH_ORDER = ("patristic", "physchem", "structural")
_OUTLIER_GLYPH, _CLEAN_GLYPH, _UNSCORED_GLYPH = "o", "-", "·"


def _domain_key(d: str):
    m = re.search(r"(\d+)", str(d))
    return (int(m.group(1)) if m else 0, str(d))


def _protein_domain_context(
    all_rows: list[dict], og: str, accession: str, focal_domain: str
) -> dict:
    """Cross-domain context for ONE protein: every domain of the protein with its
    3-char modality glyph (o = outlier, - = tested-clean, · = not scored), plus a
    focal-vs-siblings summary (does another domain carry the SAME or a DIFFERENT
    modality signal?).

    Parses the canonical `protein_domain_signature` written by triage
    (`lib.triage.annotate_sibling_domains`), so it inherits the full 3-state map
    including domains that no modality scored. Falls back to the per-row outlier
    booleans (2-state, scored domains only) for runs predating that column."""
    mods = _MODALITY_GLYPH_ORDER
    focal = str(focal_domain)

    signature = ""
    for r in all_rows:
        if (
            r.get("og") == og
            and r.get("accession") == accession
            and r.get("protein_domain_signature")
        ):
            signature = str(r["protein_domain_signature"])
            break

    states: dict[str, dict[str, str]] = {}
    if signature:  # canonical: parse the 3-state glyph string
        for seg in signature.split("|"):
            if ":" not in seg:
                continue
            dom, glyph = seg.split(":", 1)
            dom = dom.strip()
            if dom:
                states[dom] = {
                    m: (glyph[i] if i < len(glyph) else _UNSCORED_GLYPH) for i, m in enumerate(mods)
                }
    else:  # fallback: 2-state from booleans (older runs, no signature column)
        for r in all_rows:
            if r.get("og") != og or r.get("accession") != accession:
                continue
            d = str(r.get("domain", ""))
            if d and d not in states:
                states[d] = {
                    m: (_OUTLIER_GLYPH if bool(r.get(f"is_{m}_outlier")) else _CLEAN_GLYPH)
                    for m in mods
                }

    domains = sorted(states, key=_domain_key)
    focal_flagged = {m for m in mods if states.get(focal, {}).get(m) == _OUTLIER_GLYPH}
    breakdown = []
    other_union: set[str] = set()
    n_sib_flagged = 0
    for d in domains:
        st = states[d]
        flagged = [m for m in mods if st.get(m) == _OUTLIER_GLYPH]
        scored = [m for m in mods if st.get(m) in (_OUTLIER_GLYPH, _CLEAN_GLYPH)]
        is_focal = d == focal
        breakdown.append(
            {
                "domain": d,
                "is_focal": is_focal,
                "glyph": "".join(st.get(m, _UNSCORED_GLYPH) for m in mods),
                "flagged_modalities": flagged,
                "scored_modalities": scored,
                "n_modalities": len(flagged),
            }
        )
        if not is_focal:
            if flagged:
                n_sib_flagged += 1
            other_union.update(flagged)
    same = [m for m in mods if m in focal_flagged and m in other_union]
    diff = [m for m in mods if m in other_union and m not in focal_flagged]
    return {
        "glyph_legend": (
            "3 chars = (patristic, physicochemical, structural); "
            "o = outlier, - = tested-clean, · = not scored"
        ),
        "protein_domains": breakdown,
        "n_protein_domains": len(domains),
        "n_sibling_domains_flagged": n_sib_flagged,
        "has_flagged_sibling": n_sib_flagged > 0,
        "same_modalities": same,
        "different_modalities": diff,
        "signature": "|".join(f"{b['domain']}:{b['glyph']}" for b in breakdown),
    }


def _top_phys_drivers(row: dict, k: int = 3, z_min: float = 2.0) -> list[dict]:
    """Top physchem drivers carrying BOTH signals per feature: the univariate
    `z` (marginal deviation) and `attr_share` (IsolationForest attribution — the
    feature's share of the toward-outlier signal, 0..1, or None on older runs).

    Ranks by iForest attribution when available (it answers "what actually made
    this domain an outlier"), falling back to |z| when no attribution is present.
    """
    drivers = row.get("phys_drivers") or {}
    attr = row.get("phys_drivers_attr_share") or {}
    present = [
        {"feature": f, "label": lbl, "z": drivers[f], "attr_share": attr.get(f)}
        for f, lbl in PHYS_FEATURES
        if f in drivers and drivers[f] is not None
    ]
    has_attr = any(d["attr_share"] is not None for d in present)
    if has_attr:
        # Rank by attribution share (the "true" driver signal); those below the
        # share floor drop behind, then sort the remainder by |z| as a tiebreak.
        present.sort(key=lambda d: (-(d["attr_share"] or 0.0), -abs(d["z"])))
        scored = [d for d in present if (d["attr_share"] or 0.0) >= 0.15]
    else:
        present.sort(key=lambda d: -abs(d["z"]))
        scored = [d for d in present if abs(d["z"]) >= z_min]
    # A flagged domain whose outlier-ness is a combination of weak features would
    # otherwise show an empty driver panel — fall back to the top few so the
    # "which properties moved" promise is never blank.
    return (scored or present)[:k]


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


def _fetch_structure_confidence(accession: str, og: str, domain: str) -> dict | None:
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
        body = boto3.client("s3").get_object(Bucket=bucket, Key=key)["Body"].read().decode()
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
    base = "s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/" "orthofinder/mcl"
    return [
        f"{base}/species_tree_og_fas/{{og}}.fa",
        f"{base}/gene_tree_og_fas/{{og}}.fa",
    ]


def _accession_from_header(header: str) -> str:
    """Header is '>{species-with-hyphens}_{source}|{accession}|...'; the UniProt
    accession is the pipe-delimited field at index 1."""
    parts = header.split("|")
    return parts[1] if len(parts) >= 2 else header


def _fetch_og_alignment(og: str, domain: str | None = None) -> dict | None:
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
        Sequence(k.encode(), v.replace("-", "").replace(".", "").encode()) for k, v in seqs.items()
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


def _domain_number(domain: str) -> str | None:
    # Anchor on the `domain` token so a composite label can't pick a stray digit
    # run; fall back to any digit run for bare numeric inputs.
    m = re.search(r"domain(\d+)", domain or "") or re.search(r"(\d+)", domain or "")
    return m.group(1) if m else None


def _domain_alignment_uri(og: str, domain: str, run_id: str) -> str | None:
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


def _fetch_domain_alignment(og: str, domain: str) -> dict | None:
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
        body = boto3.client("s3").get_object(Bucket=bucket, Key=key)["Body"].read().decode()
    except Exception:
        return None
    raw = _parse_fasta(body)
    return {_accession_from_header(h): seq for h, seq in raw.items()} or None


def _map_ungapped_to_chain(ungapped: str, full_chain: str, start_hint: int = 1) -> list[int] | None:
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
            profile.append({"consensus": None, "conservation": 0.0, "occupancy": 0.0})
            continue
        counts: dict[str, int] = {}
        for aa in col:
            counts[aa] = counts.get(aa, 0) + 1
        consensus = max(counts, key=counts.get)
        profile.append(
            {
                "consensus": consensus,
                "conservation": counts[consensus] / n_total,  # gaps count against
                "occupancy": len(col) / n_total,
            }
        )
    return profile


# ---------------------------------------------------------------------------
# Physicochemical distance between the consensus and the target residue, so a
# consumer can rank/colour a substitution by HOW different the swap is — not
# just that it differs. Two complementary metrics are emitted per position:
#   * grantham           — Grantham (1974) on the conventional 0..215 scale
#                          (side-chain composition, polarity, volume). Standard,
#                          but barely registers a change in formal charge.
#   * driver_divergence  — 0..100, Euclidean over standardized charge,
#                          hydropathy, aromaticity, volume — charge-sensitive,
#                          aligned to the physchem axis's own feature families.
# Self-contained (the server is deployed without the pipeline/scripts on path).
# ---------------------------------------------------------------------------
_GRANTHAM_PROPS = {
    "S": (1.42, 9.2, 32.0),
    "R": (0.65, 10.5, 124.0),
    "L": (0.0, 4.9, 111.0),
    "P": (0.39, 8.0, 32.5),
    "T": (0.71, 8.6, 61.0),
    "A": (0.0, 8.1, 31.0),
    "V": (0.0, 5.9, 84.0),
    "G": (0.74, 9.0, 3.0),
    "I": (0.0, 5.2, 111.0),
    "F": (0.0, 5.2, 132.0),
    "Y": (0.20, 6.2, 136.0),
    "C": (2.75, 5.5, 55.0),
    "H": (0.58, 10.4, 96.0),
    "Q": (0.89, 10.5, 85.0),
    "N": (1.33, 11.6, 56.0),
    "K": (0.33, 11.3, 119.0),
    "D": (1.38, 13.0, 54.0),
    "E": (0.92, 12.3, 83.0),
    "M": (0.0, 5.7, 105.0),
    "W": (0.13, 5.4, 170.0),
}
_G_ALPHA, _G_BETA, _G_GAMMA, _G_SCALE = 1.833, 0.1018, 0.000399, 50.723
_KD_HYDRO = {
    "A": 1.8,
    "R": -4.5,
    "N": -3.5,
    "D": -3.5,
    "C": 2.5,
    "E": -3.5,
    "Q": -3.5,
    "G": -0.4,
    "H": -3.2,
    "I": 4.5,
    "L": 3.8,
    "K": -3.9,
    "M": 1.9,
    "F": 2.8,
    "P": -1.6,
    "S": -0.8,
    "T": -0.7,
    "W": -0.9,
    "Y": -1.3,
    "V": 4.2,
}
_CHG = {"D": -1.0, "E": -1.0, "K": 1.0, "R": 1.0, "H": 0.1}
_AROM = set("FWY")


def _grantham(a: str | None, b: str | None) -> float | None:
    pa, pb = _GRANTHAM_PROPS.get(a or ""), _GRANTHAM_PROPS.get(b or "")
    if pa is None or pb is None:
        return None
    dc, dp, dv = pa[0] - pb[0], pa[1] - pb[1], pa[2] - pb[2]
    return (_G_ALPHA * dc * dc + _G_BETA * dp * dp + _G_GAMMA * dv * dv) ** 0.5 * _G_SCALE


def _driver_vectors() -> dict[str, list[float]]:
    import statistics as _st

    aas = list(_GRANTHAM_PROPS)
    cols = {
        "charge": [_CHG.get(a, 0.0) for a in aas],
        "hydropathy": [_KD_HYDRO[a] for a in aas],
        "aromaticity": [1.0 if a in _AROM else 0.0 for a in aas],
        "volume": [_GRANTHAM_PROPS[a][2] for a in aas],
    }
    z = {
        n: [(v - _st.fmean(vals)) / (_st.pstdev(vals) or 1.0) for v in vals]
        for n, vals in cols.items()
    }
    return {a: [z[n][i] for n in cols] for i, a in enumerate(aas)}


_DRIVER_VEC = _driver_vectors()


def _driver_raw(a: str | None, b: str | None) -> float | None:
    va, vb = _DRIVER_VEC.get(a or ""), _DRIVER_VEC.get(b or "")
    if va is None or vb is None:
        return None
    return sum((x - y) ** 2 for x, y in zip(va, vb, strict=False)) ** 0.5


_DRIVER_MAX = max(_driver_raw(a, b) for a in _DRIVER_VEC for b in _DRIVER_VEC)


def _physchem_divergence(cons: str | None, tgt: str | None) -> dict:
    """`grantham` (0..215) and `driver_divergence` (0..100) for a consensus->
    target swap. Both None for a gap/indel or non-standard residue."""
    g = _grantham(cons, tgt)
    d = _driver_raw(cons, tgt)
    return {
        "grantham": None if g is None else round(g, 1),
        "driver_divergence": None if d is None else round(d / _DRIVER_MAX * 100, 1),
    }


def _divergent_conserved_positions(
    alignment: dict,
    target_id: str,
    conservation_threshold: float = 0.9,
    domain_span: tuple[int, int] | None = None,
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
            hits.append(
                {
                    "alignment_col": c,  # universal frame
                    "target_residue": None if is_gap else res_no,
                    "near_residue": pos if is_gap else None,  # flank for deletions
                    "kind": kind,
                    "consensus_aa": col["consensus"],
                    "target_aa": None if is_gap else ch,
                    "conservation": round(col["conservation"], 3),
                    "occupancy": round(col["occupancy"], 3),
                    **_physchem_divergence(col["consensus"], None if is_gap else ch),
                }
            )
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
        if (r.get("n_mod_fdr") or 0) > 0:
            by_og[r["og"]] = by_og.get(r["og"], 0) + 1
    return {
        "metadata": data.get("metadata", {}),
        "n_domains": len(triage),
        "n_orthogroups": len({r["og"] for r in triage}),
        "n_with_human_ortholog_map": len(data.get("human_orthologs", {})),
        "signature_counts_fdr": dict(sorted(by_sig_fdr.items(), key=lambda kv: -kv[1])),
        "flagged_domains_per_og_fdr": dict(sorted(by_og.items(), key=lambda kv: -kv[1])),
        "signature_notes": SIGNATURE_NOTES,
    }


@mcp.tool
def query_outlier_domains(
    signature: str | None = None,
    og: str | None = None,
    organism: str | None = None,
    min_max_z: float | None = None,
    has_human_ortholog: bool | None = None,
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
def list_functional_novelty_candidates(fdr: bool = True, limit: int = 40, offset: int = 0) -> dict:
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
def get_domain_detail(accession: str, og: str | None = None, domain: str | None = None) -> dict:
    """Full evidence for ONE domain: all three z-scores AND their q-values, the
    modality signature with interpretation, the full per-feature physicochemical
    driver breakdown, **cross-domain context** (`protein_domains` — every analysed
    domain of this protein with a 3-char modality-outlier glyph, plus a
    `sibling_summary` flagging whether other domains of the protein carry the same
    or a different modality signal), the human ortholog (if any), and structure
    confidence (Tier-2 S3: mean/min pLDDT + coverage from the domain's sliced
    model; null only if S3/boto3 is unavailable) so you can discount low-confidence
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
        return {
            "error": f"No domain found for accession={accession} " f"(og={og}, domain={domain})."
        }
    if len(matches) > 1:
        return {
            "error": "Ambiguous; pass og and domain to disambiguate.",
            "candidates": [{"og": r["og"], "domain": r["domain"]} for r in matches],
        }
    r = matches[0]
    sig = _signature(r, fdr=True)
    drivers = r.get("phys_drivers") or {}
    attr_share = r.get("phys_drivers_attr_share") or {}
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
            "patristic": {
                "z": r["patristic_z"],
                "q": r["patristic_q"],
                "outlier_z": r["is_patristic_outlier"],
                "outlier_fdr": r["is_patristic_outlier_fdr"],
            },
            "physchem": {
                "z": r["physchem_z"],
                "q": r["physchem_q"],
                "outlier_z": r["is_physchem_outlier"],
                "outlier_fdr": r["is_physchem_outlier_fdr"],
            },
            "structural": {
                "z": r["structural_z"],
                "q": r["structural_q"],
                "outlier_z": r["is_structural_outlier"],
                "outlier_fdr": r["is_structural_outlier_fdr"],
            },
        },
        # Both driver signals per feature: `z` = univariate marginal deviation;
        # `attr_share` = IsolationForest attribution (share of the toward-outlier
        # signal, 0..1, or None on runs predating the attribution columns).
        "phys_drivers": {
            f: {"label": lbl, "z": drivers.get(f), "attr_share": attr_share.get(f)}
            for f, lbl in PHYS_FEATURES
        },
        "sibling_summary": _protein_domain_context(
            data["triage"], r["og"], r["accession"], r["domain"]
        ),
        "human_ortholog": data.get("human_orthologs", {}).get(r["og"]),
        "structure_confidence": _fetch_structure_confidence(r["accession"], r["og"], r["domain"]),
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
    flagged = [r for r in rows if (r.get("n_mod_fdr" if fdr else "n_mod") or 0) > 0]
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
        feats.append(
            {
                "type": f.get("type"),
                "start": start,
                "end": end,
                "description": f.get("description", "") or "",
            }
        )
    return feats


@mcp.tool
def get_uniprot_features(accession: str, types: list[str] | None = None) -> dict:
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
        return {
            "og": og,
            "human_ortholog": None,
            "note": "No human ortholog mapped for this orthogroup.",
        }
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
                "accession": r["accession"],
                "organism": r["organism"],
                "protein_name": r["protein_name"],
                "n_domains": 1,
                "is_outlier_fdr": r["n_mod_fdr"] > 0,
                "likely_reviewed": likely_reviewed(r["accession"]),
            }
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


# ----------------------------------------------------------------------------
# Gene-family -> orthogroup lookup. Bridges the FULL OrthoFinder universe (the
# master Orthogroups.txt) to the OG ids the triage tools use, so you can go from
# "I care about enzyme X" to "here's the OG, and is it in my run".
# ----------------------------------------------------------------------------
def _orthogroups_uri() -> str:
    """S3 URI (or local path) of the OrthoFinder master membership file
    (Orthogroups.txt: one line per OG, `OG#######: <member tokens>`). Override
    with OUTLIER_ORTHOGROUPS_URI."""
    return os.environ.get(
        "OUTLIER_ORTHOGROUPS_URI",
        "s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/"
        "orthofinder/mcl/complete_dataset/Results_Inflation_1.5/"
        "Orthogroups/Orthogroups.txt",
    )


def _cache_dir() -> str:
    d = os.path.expanduser(os.environ.get("OUTLIER_CACHE_DIR", "~/.cache/aspergillus-bioutility"))
    os.makedirs(d, exist_ok=True)
    return d


def _ensure_orthogroups_local() -> str | None:
    """Local path to the OrthoFinder master, downloaded from S3 once and cached
    (atomic write via a .tmp rename). None if the source is S3 but boto3/S3 is
    unavailable, or a local override doesn't exist."""
    uri = _orthogroups_uri()
    if not uri.startswith("s3://"):
        return uri if os.path.exists(uri) else None
    dest = os.path.join(_cache_dir(), "Orthogroups.txt")
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return dest
    try:
        import boto3
    except ImportError:
        return None
    bucket, _, key = uri.removeprefix("s3://").partition("/")
    tmp = dest + ".tmp"
    try:
        boto3.client("s3").download_file(bucket, key, tmp)
        os.replace(tmp, dest)
    except Exception:
        try:
            os.remove(tmp)
        except OSError:
            pass
        return None
    return dest


_EC_RE = re.compile(r"\d+\.\d+\.\d+\.(\d+|-)")


def _uniprot_search_accessions(
    query: str,
    organism_scope: str | None,
    reviewed_only: bool,
    size: int,
) -> tuple[str, dict[str, dict]]:
    """Resolve a function query to seed accessions. Returns (uniprot_query,
    {accession: {protein_name, organism}}). An EC number queries the `ec` field;
    anything else queries `protein_name`. Network call; returns an empty map (not
    an error) on failure so the tool degrades gracefully."""
    import urllib.parse
    import urllib.request

    q = query.strip()
    term = f"(ec:{q})" if _EC_RE.fullmatch(q) else f'(protein_name:"{q}")'
    if organism_scope:
        term += f' AND (taxonomy_name:"{organism_scope}")'
    if reviewed_only:
        term += " AND (reviewed:true)"
    params = urllib.parse.urlencode(
        {
            "query": term,
            "fields": "accession,protein_name,organism_name",
            "format": "tsv",
            "size": min(max(size, 1), 500),
        }
    )
    url = f"https://rest.uniprot.org/uniprotkb/search?{params}"
    out: dict[str, dict] = {}
    try:
        with urllib.request.urlopen(url, timeout=30) as resp:
            text = resp.read().decode()
    except Exception:
        return term, out
    for line in text.splitlines()[1:]:  # skip TSV header
        cols = line.split("\t")
        if cols and cols[0]:
            out[cols[0]] = {
                "protein_name": cols[1] if len(cols) > 1 else "",
                "organism": cols[2] if len(cols) > 2 else "",
            }
    return term, out


def _species_of(token: str) -> str:
    """`Aspergillus-kawachii_tr|A0A...|...` -> 'Aspergillus kawachii'."""
    return token.split("|", 1)[0].rsplit("_", 1)[0].replace("-", " ")


@mcp.tool
def find_orthogroups_by_function(
    query: str,
    organism_scope: str | None = "Aspergillus",
    reviewed_only: bool = False,
    seed_size: int = 300,
    limit: int = 10,
) -> dict:
    """Find which orthogroup(s) a gene/enzyme family maps to — the bridge from a
    functional name to the OG ids the rest of these tools use.

    The triage tools only know the OGs in THIS run; this one searches the FULL
    OrthoFinder universe. Pipeline:
      1. resolve `query` (an EC number like '3.2.1.3', or a protein-name keyword
         like 'glucoamylase') to UniProt seed accessions, scoped to
         `organism_scope`;
      2. map those seeds to OGs via the OrthoFinder master membership
         (Orthogroups.txt, cached from S3 on first use — the first call pays a
         one-time download, then it's a fast local scan);
      3. rank OGs by how many seeds they contain and report each OG's size,
         species composition, example members, and `is_in_run` (whether it's
         already in the current run's triaged set).

    Returns a RANKED LIST, not a single answer. Seed overlap is partial — the
    dataset uses specific proteome versions, so a low match count or a miss is
    NOT proof of absence. Real families often split across several OGs (paralogs,
    distinct CAZy families), so several hits is normal; confirm the top one is
    the family you meant (e.g. via list_orthogroup_members + get_uniprot_features)
    before scoping it. `reviewed_only=True` seeds only from curated SwissProt
    entries (cleaner, fewer). `is_in_run=false` means you'd add the OG to a run
    to triage it."""
    interp = "EC number" if _EC_RE.fullmatch(query.strip()) else "protein-name keyword"
    term, seeds = _uniprot_search_accessions(query, organism_scope, reviewed_only, seed_size)
    if not seeds:
        return {
            "query": query,
            "interpreted_as": interp,
            "uniprot_query": term,
            "n_seed_accessions": 0,
            "orthogroups": [],
            "note": "No UniProt seed accessions (no hits, or UniProt "
            "unreachable). Try a different keyword/EC, widen "
            "organism_scope, or check connectivity.",
        }
    path = _ensure_orthogroups_local()
    if path is None:
        return {
            "query": query,
            "interpreted_as": interp,
            "uniprot_query": term,
            "n_seed_accessions": len(seeds),
            "orthogroups": [],
            "note": "Found seed accessions but the OrthoFinder master "
            "(Orthogroups.txt) is unavailable (S3/boto3). Point "
            "OUTLIER_ORTHOGROUPS_URI at a reachable copy.",
        }

    seed_set = set(seeds)
    matches: dict[str, dict] = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            head, sep, rest = line.partition(":")
            if not sep or not rest.strip():
                continue
            tokens = rest.split()
            hits = [t.split("|")[1] for t in tokens if "|" in t and t.split("|")[1] in seed_set]
            if not hits:
                continue
            matches[head.strip()] = {
                "og": head.strip(),
                "n_seed_matches": len(hits),
                "n_members": len(tokens),
                "species": sorted({_species_of(t) for t in tokens}),
                "_hits": hits,
            }

    try:
        data = _load_data()
        run_ogs = {r["og"] for r in data.get("triage", [])}
        run_id = data.get("metadata", {}).get("run_id")
    except Exception:
        run_ogs, run_id = set(), None

    ranked = sorted(matches.values(), key=lambda m: (-m["n_seed_matches"], -m["n_members"]))
    page = ranked[:limit]
    for m in page:
        hits = m.pop("_hits")
        m["n_species"] = len(m["species"])
        m["is_in_run"] = m["og"] in run_ogs
        m["example_matches"] = [{"accession": a, **seeds.get(a, {})} for a in hits[:3]]
    return {
        "query": query,
        "interpreted_as": interp,
        "uniprot_query": term,
        "n_seed_accessions": len(seeds),
        "run_id": run_id,
        "total_orthogroups_matched": len(matches),
        "returned": len(page),
        "orthogroups": page,
        "note": "Ranked by seed-accession matches, then OG size. Partial "
        "overlap is expected (dataset uses specific proteome versions) — "
        "a low count or a miss is NOT proof of absence. Families often "
        "split across OGs (paralogs / distinct CAZy families); confirm "
        "the top hit before scoping. is_in_run=false => add it to a run "
        "to triage it.",
    }


def _domain_scoping_uri(kind: str, og: str, domain: str, run_id: str) -> str | None:
    """Precomputed per-(OG, domain) scoping table written by lib/domain_scoping.
    `kind` is 'divergent' or 'conservation'. Override with
    OUTLIER_DOMAIN_SCOPING_URI_TEMPLATE (placeholders {run_id} {og} {n} {kind})."""
    n = _domain_number(domain)
    if n is None:
        return None
    tmpl = os.environ.get(
        "OUTLIER_DOMAIN_SCOPING_URI_TEMPLATE",
        "s3://alphafold-v6-aspergillus-structures/"
        "aspergillus_bioutility_pipeline/{run_id}/"
        "domain_scoping/{og}_domain{n}_{kind}.csv",
    )
    return tmpl.format(run_id=run_id, og=og, n=n, kind=kind)


def _read_csv_rows(uri: str) -> list[dict] | None:
    """Read a CSV (S3 or local) into a list of dict rows, or None if absent."""
    import csv as _csv
    import io as _io

    if uri.startswith("s3://"):
        try:
            import boto3
        except ImportError:
            return None
        bucket, _, key = uri.removeprefix("s3://").partition("/")
        try:
            body = boto3.client("s3").get_object(Bucket=bucket, Key=key)["Body"].read().decode()
        except Exception:
            return None
        return list(_csv.DictReader(_io.StringIO(body)))
    if os.path.exists(uri):
        with open(uri, encoding="utf-8", newline="") as fh:
            return list(_csv.DictReader(fh))
    return None


def _fetch_precomputed_divergence(
    og: str,
    domain: str,
    accession: str,
    threshold: float,
) -> dict | None:
    """analyze_domain_divergence-shaped result from the precomputed
    domain_scoping divergent table, or None to fall back to the on-the-fly MSA
    scan.

    The table tags each position by the conservation threshold it was generated
    at (domain_scoping.CONS_THRESHOLDS); a position's conservation value is
    identical across its tags, so we dedup by alignment_col and re-filter by the
    requested threshold — robust to whatever thresholds the run precomputed (no
    hard-coded base, no fragile float-equality on the tag). Returns None (not an
    empty result) when the table/accession is absent — so a genuinely-zero member
    or an id-form mismatch re-verifies against the MSA — or when the request is
    MORE inclusive than the most inclusive precomputed threshold (we'd miss
    positions), in which case the MSA scan is authoritative."""
    run_id = _load_data().get("metadata", {}).get("run_id")
    if not run_id:
        return None
    div_uri = _domain_scoping_uri("divergent", og, domain, run_id)
    rows = _read_csv_rows(div_uri) if div_uri else None
    if rows is None:
        return None

    def fnum(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    acc_rows = [r for r in rows if r.get("accession") == accession]
    if not acc_rows:
        return None  # accession not in table → verify against the MSA instead
    tags = [fnum(r.get("threshold")) for r in acc_rows if fnum(r.get("threshold")) is not None]
    if tags and threshold < min(tags) - 1e-9:
        return None  # table not inclusive enough for this request → use the MSA

    positions, bases, seen = [], [], set()
    for r in acc_rows:
        cons = fnum(r.get("conservation"))
        if cons is None or cons < threshold:
            continue
        col = int(float(r["alignment_col"]))
        if col in seen:  # one row per qualifying threshold tag — keep the column once
            continue
        seen.add(col)
        local = r.get("domain_local_residue")
        local = int(float(local)) if local not in (None, "") else None
        chain = r.get("chain_residue")
        chain = int(float(chain)) if chain not in (None, "") else None
        is_del = r.get("kind") == "deletion"
        cons_aa = r.get("consensus_aa") or None
        tgt_aa = None if is_del else (r.get("target_aa") or None)
        positions.append(
            {
                "alignment_col": col,
                "target_residue": None if is_del else local,
                "near_residue": local if is_del else None,
                "kind": r.get("kind"),
                "consensus_aa": cons_aa,
                "target_aa": tgt_aa,
                "conservation": round(cons, 3),
                "occupancy": round(fnum(r.get("occupancy")) or 0.0, 3),
                "chain_residue": chain,
                "domain_local_residue": local,
                **_physchem_divergence(cons_aa, tgt_aa),
            }
        )
        if r.get("coordinate_basis"):
            bases.append(r["coordinate_basis"])
    positions.sort(key=lambda p: p["alignment_col"])

    # n_seqs / n_columns from the conservation table, if present.
    n_seqs = n_cols = None
    cons_uri = _domain_scoping_uri("conservation", og, domain, run_id)
    cons_rows = _read_csv_rows(cons_uri) if cons_uri else None
    if cons_rows:
        n_cols = len(cons_rows)
        ns = fnum(cons_rows[0].get("n_seqs"))
        n_seqs = int(ns) if ns is not None else None

    return {
        "n_columns": n_cols,
        "n_sequences": n_seqs,
        "n_background": (n_seqs - 1) if n_seqs else None,
        "conservation_threshold": threshold,
        "n_divergent_conserved": len(positions),
        "positions": positions,
        "coordinate_basis": bases[0] if bases else "domain_local",
        "source": "precomputed_domain_scoping",
    }


@mcp.tool
def analyze_domain_divergence(
    accession: str,
    og: str,
    domain: str | None = None,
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
    you how chain residues were resolved. Empty/with-note if S3 is unavailable.

    Each position also carries the physicochemical size of the swap, so it can be
    ranked/coloured by HOW different the substitution is (not just that it
    differs): `grantham` (Grantham 1974, 0..215 — composition/polarity/volume,
    the standard) and `driver_divergence` (0..100 over standardized charge,
    hydropathy, aromaticity, volume — charge-sensitive, unlike Grantham, which
    barely registers a charge change such as Asp->Asn). Both are null for a
    gap/indel."""
    row = next(
        (
            r
            for r in _load_data()["triage"]
            if r["accession"] == accession
            and r["og"] == og
            and (domain is None or r["domain"] == domain)
        ),
        None,
    )
    dom = domain or (row["domain"] if row else None)
    span = None
    if row and row.get("domain_start") is not None and row.get("domain_end") is not None:
        span = (row["domain_start"], row["domain_end"])

    # --- Source 0 (cheapest): precomputed domain_scoping table --------------
    # A lookup in the per-domain divergent table the pipeline writes — no MSA
    # fetch / FAMSA. Returns None (→ fall through) if the table is absent, the
    # threshold is below what was precomputed, or the member has no rows there.
    if dom:
        pre = _fetch_precomputed_divergence(og, dom, accession, conservation_threshold)
        if pre and pre["positions"]:
            if len(pre["positions"]) > max_positions:
                pre["truncated_to"] = max_positions
                pre["positions"] = pre["positions"][:max_positions]
            pre.update(
                {
                    "og": og,
                    "accession": accession,
                    "domain": dom,
                    "aligned_on_the_fly": False,
                    "domain_span": list(span) if span else None,
                }
            )
            return pre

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
        return {
            "og": og,
            "accession": accession,
            "positions": [],
            "note": "No domain alignment and no OG chains available — needs " "boto3 + S3 access.",
        }

    target_id = (
        accession
        if accession in alignment
        else next((sid for sid in alignment if accession in sid), None)
    )
    if target_id is None:
        return {
            "og": og,
            "accession": accession,
            "positions": [],
            "error": "Accession not found among alignment sequence ids.",
            "source": source,
        }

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
                chain_map[local - 1] if (chain_map and local and local <= len(chain_map)) else None
            )
            p["domain_local_residue"] = local
    else:
        for p in result.get("positions", []):
            p["chain_residue"] = p["target_residue"] or p.get("near_residue")

    if len(result.get("positions", [])) > max_positions:
        result["truncated_to"] = max_positions
        result["positions"] = result["positions"][:max_positions]
    result.update(
        {
            "og": og,
            "accession": accession,
            "domain": dom,
            "source": source,
            "aligned_on_the_fly": did_align,
            "domain_span": list(span) if span else None,  # match the fast path's shape
            "coordinate_basis": coordinate_basis,
        }
    )
    return result


def _fetch_precomputed_struct_divergence(
    og: str,
    domain: str,
    accession: str,
    min_deviation: float,
    max_positions: int,
) -> dict | None:
    """Per-member structural-divergent positions from the precomputed
    domain_scoping/{og}_domain{n}_struct_divergent.csv, or None to signal the
    table (or the accession's rows) is absent."""
    run_id = _load_data().get("metadata", {}).get("run_id")
    if not run_id:
        return None
    uri = _domain_scoping_uri("struct_divergent", og, domain, run_id)
    rows = _read_csv_rows(uri) if uri else None
    if rows is None:
        return None

    def fnum(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    def fint(v):
        f = fnum(v)
        return int(f) if f is not None else None

    # Resolve the accession exactly, else by substring (versioned/prefixed ids) —
    # there is no MSA fallback for the structural path, so recover here.
    acc_rows = [r for r in rows if r.get("accession") == accession]
    if not acc_rows:
        acc_rows = [r for r in rows if accession in (r.get("accession") or "")]
    if not acc_rows:
        return None
    positions = []
    for r in acc_rows:
        dev = fnum(r.get("target_deviation"))
        if dev is None or dev < min_deviation:
            continue
        positions.append(
            {
                "alignment_col": fint(r.get("alignment_col")),
                "chain_residue": fint(r.get("chain_residue")),
                "domain_local_residue": fint(r.get("domain_local_residue")),
                "kind": "structural",
                "target_deviation": round(dev, 3),
                "background_rmsf": fnum(r.get("background_rmsf")),
                "deviation_ratio": fnum(r.get("deviation_ratio")),
                "n_background": fint(r.get("n_background")),
                "target_plddt": fnum(r.get("target_plddt")),
            }
        )
    # `... or 0` so two null alignment_cols never trigger `None < None`.
    positions.sort(key=lambda p: (p["alignment_col"] is None, p["alignment_col"] or 0))
    result = {
        "min_deviation": min_deviation,
        "n_structural_divergent": len(positions),
        "positions": positions,
        "source": "precomputed_domain_scoping",
    }
    if len(positions) > max_positions:
        result["truncated_to"] = max_positions
        result["positions"] = positions[:max_positions]
    return result


@mcp.tool
def analyze_structural_divergence(
    accession: str,
    og: str,
    domain: str | None = None,
    min_deviation: float = 2.0,
    max_positions: int = 60,
) -> dict:
    """STRUCTURAL counterpart of analyze_domain_divergence. Treats the members'
    superposed sliced-domain Cα as a structural alignment over the SAME
    alignment columns and reports where THIS outlier's backbone breaks away from
    a structurally-conserved column: the other members' Cα are tight but the
    outlier sits `target_deviation` Angstrom from their centroid (filter with
    `min_deviation`; `deviation_ratio` = deviation / background spread). Same
    `alignment_col` / `chain_residue` frame as the sequence divergence, so the
    two overlay directly.

    Reading the pair is the point: a sequence divergent-conserved position that
    is NOT flagged here = fold conserved, chemistry moved (functional-novelty);
    one that IS flagged here = genuine backbone remodeling. Discount hits with a
    low `target_plddt` as possible model artifacts.

    Precomputed lookup (domain_scoping). Returns a `note` if the table or the
    domain's sliced PDBs are unavailable — run the pipeline to populate it."""
    row = next(
        (
            r
            for r in _load_data()["triage"]
            if r["accession"] == accession
            and r["og"] == og
            and (domain is None or r["domain"] == domain)
        ),
        None,
    )
    dom = domain or (row["domain"] if row else None)
    span = None
    if row and row.get("domain_start") is not None and row.get("domain_end") is not None:
        span = (row["domain_start"], row["domain_end"])
    if not dom:
        return {
            "og": og,
            "accession": accession,
            "positions": [],
            "error": "Could not resolve a domain for this accession.",
        }
    res = _fetch_precomputed_struct_divergence(og, dom, accession, min_deviation, max_positions)
    if res is None:
        return {
            "og": og,
            "accession": accession,
            "domain": dom,
            "positions": [],
            "note": "No precomputed structural-divergence table for this domain "
            "(or its sliced PDBs were unavailable). Run the domain_scoping "
            "pipeline stage to populate domain_scoping/*_struct_divergent.csv.",
        }
    res.update(
        {
            "og": og,
            "accession": accession,
            "domain": dom,
            "domain_span": list(span) if span else None,
        }
    )
    return res


@mcp.tool
def get_literature(
    og: str | None = None,
    accession: str | None = None,
) -> dict:
    """Publications relevant to the run's findings — the source for a report's
    references section. Each entry ties a paper to an OG (and optionally a
    domain/accession) with a brief `summary` and a citation (title, authors,
    year, journal, pmid/doi/url). Filter by `og` and/or `accession`.

    These are agent-curated (from the PubMed / bioRxiv concordance pass, saved
    via `save_literature`) or hand-written, kept in a `literature.json` sidecar
    — NOT auto-derived from the data. An entry with no `og` is treated as
    run-global and always returned. (Entries may carry a `stance`:
    CONFIRMED/SUPPORTED/NOVEL_GAP/CONTRADICTED/UNCLEAR.)

    Serves as the concordance-pass CACHE: re-building the same brief reuses these
    instead of re-scraping PubMed/bioRxiv. The cache is run-scoped — an entry
    stamped with a `run_id` is returned only when it matches the currently-loaded
    run, so a genuinely fresh run misses the cache and re-scrapes. Entries with no
    `run_id` (hand-written / global) are always returned."""
    refs = _load_literature()
    run_id = _current_run_id()
    out = []
    for r in refs:
        rid = r.get("run_id")
        if run_id and rid and rid != run_id:
            continue  # cached under a different run — stale, force a re-scrape
        if og and r.get("og") and r["og"] != og:
            continue
        if accession and r.get("accession") and r["accession"] != accession:
            continue
        out.append(r)
    return {
        "n": len(out),
        "references": out,
        "note": None
        if refs
        else (
            "No literature.json found (nothing cached yet). Run the concordance "
            "pass and persist it with save_literature."
        ),
    }


@mcp.tool
def save_literature(entries: list[dict], replace_scope: bool = False) -> dict:
    """Persist literature-concordance results into the `literature.json` sidecar
    so a later `get_literature` (e.g. re-building the same brief on the same run)
    reuses them instead of re-scraping PubMed/bioRxiv. Call this ONCE after the
    concordance pass for a candidate, with the same entries you put in the brief's
    `literature` field.

    Each entry ties a paper to a finding: `og` (and optionally `accession`,
    `domain`), a `stance` (CONFIRMED/SUPPORTED/NOVEL_GAP/CONTRADICTED/UNCLEAR), a
    one-line `summary`, a `cite`, and a `url` (DOI/PMID). Entries with no `og` are
    run-global. Each is stamped with the current `run_id` and merged into the
    sidecar keyed by (run_id, og, accession, url|cite) — re-saving the same
    candidate updates entries in place rather than duplicating.

    Set `replace_scope=True` to first drop all cached entries for the
    (og, accession) scopes in this batch under the current run — use when redoing
    a candidate's pass from scratch so removed papers don't linger."""
    path = _literature_path()
    if not path:
        return {"saved": 0, "error": "No source base; set OUTLIER_LITERATURE_PATH."}
    run_id = _current_run_id()

    def _key(r: dict):
        return (r.get("run_id"), r.get("og"), r.get("accession"), r.get("url") or r.get("cite"))

    incoming = []
    for e in entries:
        e = dict(e)
        e.setdefault("run_id", run_id)
        incoming.append(e)

    if os.path.exists(path):
        # Read strictly here (NOT via _read_literature, which swallows parse
        # errors and returns []): merging onto [] and os.replace-ing would
        # atomically destroy a present-but-corrupt sidecar's curated entries.
        try:
            with open(path, encoding="utf-8") as fh:
                _loaded = json.load(fh)
            existing = _loaded if isinstance(_loaded, list) else _loaded.get("references", [])
        except Exception as exc:  # noqa: BLE001
            return {
                "saved": 0,
                "error": f"Existing literature at {path} is present but unreadable "
                f"({type(exc).__name__}: {exc}); refusing to overwrite it. "
                "Fix or remove the file, then retry.",
            }
    else:
        existing = []
    if replace_scope:
        scopes = {(e.get("run_id"), e.get("og"), e.get("accession")) for e in incoming}
        existing = [
            r for r in existing if (r.get("run_id"), r.get("og"), r.get("accession")) not in scopes
        ]

    merged: dict = {_key(r): r for r in existing}
    for e in incoming:
        merged[_key(e)] = e
    out = list(merged.values())

    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2, ensure_ascii=False)
    os.replace(tmp, path)
    _FILE_CACHE.pop(path, None)  # force get_literature to re-read on next call
    return {"saved": len(incoming), "total": len(out), "path": path, "run_id": run_id}


@mcp.tool
def reload() -> dict:
    """Force a re-read of the triage source + literature sidecar on the next
    call. The data normally auto-reloads when the source file's mtime/size
    changes; use this only to force a refresh after an in-place rewrite that kept
    the same mtime, or to confirm which run is loaded."""
    _FILE_CACHE.clear()
    meta = _load_data().get("metadata", {})
    return {
        "reloaded": True,
        "run_id": meta.get("run_id"),
        "n_domains": len(_load_data().get("triage", [])),
    }


if __name__ == "__main__":
    import sys

    if "--selftest" in sys.argv:
        # Exercise the loaders against the configured local source, no MCP loop.
        s = get_outlier_summary()
        print("metadata:", s["metadata"])
        print("n_domains:", s["n_domains"], "n_ogs:", s["n_orthogroups"])
        print("signature_counts_fdr:", json.dumps(s["signature_counts_fdr"]))
        fn = list_functional_novelty_candidates(limit=5)
        print(
            f"\nfunctional-novelty candidates (physchem_only): "
            f"{fn['total_matched']} total; top {fn['returned']}:"
        )
        for d in fn["domains"]:
            drv = ", ".join(
                f"{x['label']}(z{x['z']:+.1f}"
                + (f", {x['attr_share'] * 100:.0f}%" if x.get("attr_share") is not None else "")
                + ")"
                for x in d["top_phys_drivers"]
            )
            print(
                f"  {d['og']} {d['domain']:8} {d['accession']:11} "
                f"physchem_z={d['physchem_z']:5.1f}  drivers=[{drv}]  "
                f"{d['protein_name'][:42]}"
            )
    elif "--findtest" in sys.argv:
        # Live test of find_orthogroups_by_function (needs network + S3).
        i = sys.argv.index("--findtest")
        q = sys.argv[i + 1] if len(sys.argv) > i + 1 else "glucoamylase"
        res = find_orthogroups_by_function(q, limit=5)
        print(
            f"query={q!r} interpreted_as={res.get('interpreted_as')} "
            f"seeds={res.get('n_seed_accessions')} "
            f"matched_ogs={res.get('total_orthogroups_matched')}"
        )
        for m in res.get("orthogroups", []):
            ex = m["example_matches"][0] if m.get("example_matches") else {}
            print(
                f"  {m['og']}  seed_matches={m['n_seed_matches']:3d}  "
                f"members={m['n_members']:3d}  species={m['n_species']:3d}  "
                f"in_run={m['is_in_run']}  e.g. {ex.get('protein_name','')[:48]}"
            )
        if res.get("note"):
            print("note:", res["note"][:120])
    else:
        mcp.run()  # stdio transport
