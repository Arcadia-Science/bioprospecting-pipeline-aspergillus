"""
outlier-scope MCP server
=========================

Exposes a domain-level comparative-proteomics outlier triage set to an MCP
client (e.g. Claude Code) so an agent can scope study areas by combining the
outlier signal with literature / knowledge lookups.

Each domain in an orthogroup (OG) is scored on three complementary axes:
  - patristic_z   : sequence-tree divergence (patristic distance)
  - physchem_z    : biochemical divergence across 7 physicochemical features
  - structural_z  : structural divergence (all-pairwise TM-score)

Each axis is flagged using its configured one-sided score cutoff. These are
screening rules, not statistical significance tests. The selected original or
rescaled score basis is recorded per row. Modality agreement is descriptive.
Legacy p/q fields are ignored when reading older outputs.

PRIORITY SIGNAL — functional novelty
-------------------------------------
physchem_only  = physchem outlier AND NOT patristic AND NOT structural.
The shortlist requires all three modalities to be scored. Unflagged structural
and patristic comparisons do not establish conservation; this is a candidate
class for functional follow-up, not a demonstrated functional change.

DATA TIERING (to keep agent context cheap)
------------------------------------------
Tier 1 (cheap, local, no creds): the triage table + summary + human-ortholog
        map + per-OG figure references, parsed once from the exported HTML
        index (or a JSON export). All triage/query/summary tools serve from here.
Tier 2 (heavy, lazy, on-demand): domain structures and precomputed scoping
        tables in S3, fetched when a tool requests detailed evidence.

All tools return compact, bounded payloads. Nothing dumps the full 2,798-row
table into the model's context.

Configuration (env vars):
  OUTLIER_RUN_ID      run name or full s3://bucket/prefix/run URI
  OUTLIER_JSON_PATH   optional local gallery-data JSON
  OUTLIER_CSV_PATH    optional local outlier summary CSV with metadata sidecar
  OUTLIER_HTML_PATH   optional local gallery HTML
"""

from __future__ import annotations
import hashlib
import json
import math
import os
import re
from typing import Any

from asp_core import layout
from asp_core.artifacts import ArtifactStore, default_cache, sha256
from asp_core.context import DomainId, RunContext, latest_published_run
from asp_core.features import (
    PHYS_FEATURE_KEYS as _PHYS_FEATURE_KEYS,
)
from asp_core.features import (
    PHYS_FEATURE_LABELS as PHYS_FEATURES,
)
from asp_core.features import (
    property_class,
)
from asp_core.literature import (
    MIN_GRADE_FOR_CONCORDANCE,
    assessment_notes,
    grade_from_matches,
    novelty_statement,
    validate_assessment,
    validate_paper,
)
from asp_core.literature import sort_key as lit_sort_key
from asp_core.modality import (
    CLEAN_GLYPH as _CLEAN_GLYPH,
)
from asp_core.modality import (
    GLYPH_LEGEND,
    SIGNATURE_NOTES,
    build_sibling_context,
    parse_protein_signature,
)
from asp_core.modality import (
    MODALITY_ORDER as _MODALITY_GLYPH_ORDER,
)
from asp_core.modality import (
    OUTLIER_GLYPH as _OUTLIER_GLYPH,
)
from asp_core.properties import PROPERTY_SCHEMA_VERSION
from asp_core.scoping import require_scoping_bound
from asp_core.selection import (
    evidence_fields,
    is_probability_field,
    ranking_key,
    score_suffix,
    selected_flag,
    selected_score,
    selection_fields,
)
from asp_core.thresholds import (
    DRIVER_ATTR_SHARE_THRESHOLD,
    DRIVER_TOP_N,
    DRIVER_Z_THRESHOLD,
)
from fastmcp import FastMCP

mcp = FastMCP("outlier-scope")


# ----------------------------------------------------------------------------
# Data loading — Tier 1 (cheap, local)
# ----------------------------------------------------------------------------
def _extract_gallery_json(html_text: str) -> dict:
    m = re.search(r'<script id="gallery-data"[^>]*>(.*?)</script>', html_text, re.S)
    if not m:
        raise ValueError("Could not find <script id='gallery-data'> in HTML.")
    return json.loads(m.group(1))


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


def _copy_source_fields(row: dict) -> dict:
    """Retain score provenance; missing legacy fields remain unknown."""
    sources = {
        f"{m}_{suffix}": row.get(f"{m}_{suffix}") or None
        for m in ("physchem", "patristic", "structural")
        for suffix in ("source_domain", "rescaled_source_domain")
    }
    sources.update(
        {
            f"physchem_{suffix}": row.get(f"physchem_{suffix}") or None
            for suffix in ("source_protein_id", "rescaled_source_protein_id")
        }
    )
    sources.update(
        {
            f"{m}_domain_{end}": _csv_int(row.get(f"{m}_domain_{end}"))
            for m in ("physchem", "patristic", "structural")
            for end in ("start", "end")
        }
    )
    return sources


def _csv_sidecar(csv_path: str) -> str:
    return re.sub(r"\.csv$", ".meta.json", csv_path)


def _read_csv_metadata(csv_path: str) -> dict:
    try:
        with open(_csv_sidecar(csv_path), encoding="utf-8") as fh:
            return json.load(fh)
    except FileNotFoundError:
        return {}


def _load_from_csv(csv_path: str) -> dict:
    """Build the gallery-data dict from outlier_summary.csv (+ .meta.json).

    The structured CSV the figures stage writes alongside index.html. Reading it
    is cheaper and cleaner than scraping the HTML `<script>` blob, and it carries
    the physchem drivers as numeric `{feature}_z` columns (reconstructed into the
    per-row `phys_drivers` dict the tools expect). Figures are not in the CSV, so
    figure-returning fields are empty under this source — fine for scoping."""
    import csv as _csv

    metadata = _read_csv_metadata(csv_path)
    if metadata.get("csv_sha256") and metadata["csv_sha256"] != sha256(csv_path):
        raise ValueError(f"Outlier summary checksum differs from its sidecar: {csv_path}")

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
                    "is_physchem_outlier": _csv_bool(r.get("is_physchem_outlier")),
                    "is_patristic_outlier": _csv_bool(r.get("is_patristic_outlier")),
                    "is_structural_outlier": _csv_bool(r.get("is_structural_outlier")),
                    # Coerce the modality counts to 0 (never None) — a blank cell
                    # must not crash the `> 0` comparisons in the summary/context tools.
                    "n_mod": _csv_int(r.get("n_mod")) or 0,
                    "max_z": _csv_float(r.get("max_z")),
                    "score_basis": r.get("score_basis") or "z",
                    "sort_by": r.get("sort_by") or "z",
                    "max_z_rescaled": _csv_float(r.get("max_z_rescaled")),
                    "max_effect_pct": _csv_float(r.get("max_effect_pct")),
                    **{
                        f"{m}_{suffix}": _csv_float(r.get(f"{m}_{suffix}"))
                        for m in _MODALITY_GLYPH_ORDER
                        for suffix in ("z_rescaled", "effect", "effect_pct")
                    },
                    **{
                        f"is_{m}_outlier_rescaled": _csv_bool(r.get(f"is_{m}_outlier_rescaled"))
                        for m in _MODALITY_GLYPH_ORDER
                    },
                    **{
                        f"{m}_degenerate_scale": _csv_bool(r.get(f"{m}_degenerate_scale"))
                        for m in _MODALITY_GLYPH_ORDER
                    },
                    "phys_drivers": drivers,
                    "phys_drivers_attr_share": drivers_attr,
                    # Cross-domain (sibling) context: the 3-state per-domain glyph
                    # map (o/-/·), parsed on demand in get_domain_detail.
                    "protein_domain_signature": r.get("protein_domain_signature", "") or "",
                    "domain_start": _csv_int(r.get("domain_start")),
                    "domain_end": _csv_int(r.get("domain_end")),
                    **_copy_source_fields(r),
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
    if loader is _load_from_csv:
        try:
            meta = os.stat(_csv_sidecar(path))
        except FileNotFoundError:
            pass
        else:
            key += (meta.st_mtime_ns, meta.st_size)
    hit = _FILE_CACHE.get(path)
    if hit is not None and hit[0] == key:
        return hit[1]
    value = loader(path)
    if isinstance(value, dict) and "triage" in value:
        for row in value["triage"]:
            for key in list(row):
                if is_probability_field(key):
                    del row[key]
            row.update(selection_fields(row))
        value["triage"].sort(key=ranking_key, reverse=True)
    _FILE_CACHE[path] = (key, value)
    return value


def _read_json(path: str) -> dict:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def _read_html(path: str) -> dict:
    with open(path, encoding="utf-8") as fh:
        return _extract_gallery_json(fh.read())


def _requested_run() -> RunContext | None:
    value = os.environ.get("OUTLIER_RUN_ID", "").strip()
    source = "explicit" if value.startswith("s3://") else "named"
    return RunContext.from_value(value, resolved_from=source) if value else None


def _metadata_run(metadata: dict) -> RunContext | None:
    run_id = metadata.get("run_id")
    root = metadata.get("run_root")
    if root:
        if not isinstance(root, str) or not root.startswith("s3://"):
            raise ValueError("Outlier summary run_root must be a full S3 run URI")
        if not run_id:
            raise ValueError("Outlier summary with run_root must record a run ID")
        return RunContext.from_value(root, resolved_from="loaded", run_id=run_id)
    return RunContext.from_value(run_id, resolved_from="loaded") if run_id else None


def _matches_run(metadata: dict, run: RunContext, *, fetched=False) -> bool:
    loaded = _metadata_run(metadata)
    if loaded is None:
        return False
    if metadata.get("run_root"):
        return loaded.run_root == run.run_root and (
            run.resolved_from not in {"named", "discovered"} or loaded.run_id == run.run_id
        )
    # A legacy export lacks the full root. Only a fetch from this root can
    # establish which bucket supplied it when the root is custom.
    return loaded.run_id == run.run_id and (fetched or loaded.run_root == run.run_root)


_LATEST_RUN: list = []  # process-lifetime memo for _discover_latest_run_id


def _discover_latest_run_id() -> str | None:
    """The most recently published run on S3, or None if S3 is unreachable.

    This server serves RUN OUTPUT, which lives on S3 — the pipeline's reduces run
    on Batch and leave nothing on the machine you are sitting at. So with no
    explicit OUTLIER_RUN_ID we ask S3 which run is newest rather than reading a
    local tree, whose contents are whatever run last happened to execute here.

    Cheap: one delimited listing to enumerate run prefixes, then one HEAD per run
    against its Tier-1 object (runs number in the tens). Memoised per process;
    `reload()` clears it."""
    if _LATEST_RUN:
        return _LATEST_RUN[0]
    try:
        import boto3
    except ImportError:
        return None
    try:
        newest_run = latest_published_run(boto3.client("s3"))
    except Exception:  # noqa: BLE001 — no incomplete discovery result is used
        return None
    if newest_run:
        _LATEST_RUN.append(newest_run)
    return newest_run


# A session pins its Tier-1 snapshot. reload() revalidates remote revisions.
_TIER1: dict[str, str] = {}


def _fetch_tier1_for_run(run: RunContext) -> str | None:
    """Resolve verified Tier-1 bytes once per session, with no stale disk fallback."""
    root = run.run_root
    if root in _TIER1:
        return _TIER1[root]
    for key in (layout.outlier_summary_key(), layout.figure_gallery_key()):
        path = _artifact_path(layout.join(root, key))
        if path is None:
            continue
        if key.endswith(".csv"):
            sidecar = _artifact_path(layout.join(root, layout.outlier_summary_meta_key()))
            meta = (
                json.loads(sidecar.read_text())
                if sidecar
                else {"run_id": run.run_id, "source": "s3-fetch"}
            )
            if not _matches_run(meta, run, fetched=True):
                raise ValueError("Tier-1 sidecar run differs from the requested run")
            meta["run_root"] = root
            # Immutable CSV revisions may share bytes across runs; keep the run
            # metadata in a separate run-scoped projection, never in the object cache.
            import shutil
            import uuid

            folder = run.cache_directory(_cache_dir())
            folder.mkdir(parents=True, exist_ok=True)
            metadata_hash = hashlib.sha256(json.dumps(meta, sort_keys=True).encode()).hexdigest()
            dest = folder / (path.stem + "-" + metadata_hash + ".csv")
            temp = dest.with_name(dest.name + "." + uuid.uuid4().hex + ".tmp")
            try:
                shutil.copyfile(path, temp)
                temp.replace(dest)
            finally:
                temp.unlink(missing_ok=True)
            meta_dest = dest.with_suffix(".meta.json")
            try:
                temp.write_text(json.dumps(meta))
                temp.replace(meta_dest)
            finally:
                temp.unlink(missing_ok=True)
            path = dest
        return str(path)
    return None


def _load_local_summary(path: str | None, loader, run: RunContext | None) -> dict | None:
    if not path or not os.path.exists(path):
        return None
    if run and loader is _load_from_csv:
        try:
            metadata = _read_csv_metadata(path)
        except (OSError, ValueError):
            return None
        if not _matches_run(metadata, run):
            return None
    data = _load_cached(path, loader)
    return data if run is None or _matches_run(data.get("metadata", {}), run) else None


def _load_data() -> dict:
    """Load explicit local data or a verified summary from the selected S3 run."""
    requested = _requested_run()
    for variable, loader in (
        ("OUTLIER_JSON_PATH", _read_json),
        ("OUTLIER_CSV_PATH", _load_from_csv),
    ):
        data = _load_local_summary(os.environ.get(variable), loader, requested)
        if data is not None:
            return data

    run = requested
    if run is None and (run_id := _discover_latest_run_id()):
        run = RunContext.from_value(run_id, resolved_from="discovered")
    html_path = os.environ.get("OUTLIER_HTML_PATH")
    if run:
        if html_path:
            local = os.path.join(os.path.dirname(html_path), "outlier_summary.csv")
            data = _load_local_summary(local, _load_from_csv, run)
            if data is not None:
                return data
        fetched = _fetch_tier1_for_run(run)
        if fetched is not None:
            loader = _load_from_csv if fetched.endswith(".csv") else _read_html
            data = _load_cached(fetched, loader)
            metadata = data.get("metadata", {})
            if not _matches_run(metadata, run, fetched=True):
                raise ValueError("Tier-1 summary run differs from the requested run")
            _TIER1[run.run_root] = fetched
            return {**data, "metadata": {**metadata, "run_root": run.run_root}}

    data = _load_local_summary(html_path, _read_html, requested)
    if data is not None:
        return data

    root = run.run_root if run else layout.run_root("<run_id>")
    expected = layout.join(root, layout.outlier_summary_key())
    raise FileNotFoundError(
        f"No run data. Expected Tier-1 output at {expected}. Check AWS credentials and "
        "that the run finished triage. Set OUTLIER_RUN_ID to the run name or full S3 run URI."
    )


#: Sidecar schema version. v1 was a flat list of `stance` entries; v2 normalizes
#: into papers (bibliography, reusable) + assessments (judgement, per finding) +
#: searches (so a negative result is auditable). v1 files are NOT migrated: they
#: carry no `matched_on`, so grading them would mean inventing the evidence.
LITERATURE_SCHEMA_VERSION = 2

_EMPTY_LIBRARY: dict = {
    "schema_version": LITERATURE_SCHEMA_VERSION,
    "papers": {},
    "assessments": [],
    "searches": [],
}


def _read_literature(path: str) -> dict:
    """Parse the sidecar into the v2 shape. A v1 flat list yields an empty library
    plus a `legacy` count, so callers can report it instead of silently serving
    ungradeable entries."""
    try:
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    except Exception:  # noqa: BLE001
        return dict(_EMPTY_LIBRARY)
    if isinstance(data, list) or "references" in data:
        refs = data if isinstance(data, list) else data.get("references", [])
        return {**_EMPTY_LIBRARY, "legacy": len(refs)}
    return {
        "schema_version": data.get("schema_version", LITERATURE_SCHEMA_VERSION),
        "papers": data.get("papers") or {},
        "assessments": data.get("assessments") or [],
        "searches": data.get("searches") or [],
    }


def _literature_path() -> str | None:
    """Resolve the literature.json target used for BOTH read and write:
    OUTLIER_LITERATURE_PATH if set, else a `literature.json` sibling of the
    JSON/CSV source. Returns the path even when the file does not yet exist
    (so save_literature can create it)."""
    path = os.environ.get("OUTLIER_LITERATURE_PATH")
    if path:
        return path
    base = os.environ.get("OUTLIER_CSV_PATH") or os.environ.get("OUTLIER_JSON_PATH")
    if base:
        return os.path.join(os.path.dirname(base), "literature.json")
    # Curated notes are hand/agent-authored, NOT run output, so they stay on this
    # machine and are deliberately not resolved against the run's S3 prefix or the
    # per-run fetch cache (which is disposable). Anchored to a fixed local path so
    # dropping the local Tier-1 pointer doesn't scatter them into the cwd.
    return os.path.join("data", "figures", "literature.json")


def _load_literature() -> dict:
    """The curated library: papers + assessments + recorded searches.

    NOT keyed on run_id. Papers do not change when a pipeline re-runs, and the old
    run-scoped cache meant a fresh run started with nothing (trial40 opened with an
    empty cache despite months of curation). Staleness is instead per-finding, via
    each assessment's `packet_hash`."""
    path = _literature_path()
    if not path or not os.path.exists(path):
        return dict(_EMPTY_LIBRARY)
    return _load_cached(path, _read_literature)


def _write_literature(library: dict) -> dict:
    """Atomically persist the library. Refuses to write over a present-but-corrupt
    sidecar: merging onto an empty library and os.replace-ing would destroy curated
    work."""
    path = _literature_path()
    if not path:
        return {"error": "No source base; set OUTLIER_LITERATURE_PATH."}
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(
            {**library, "schema_version": LITERATURE_SCHEMA_VERSION},
            fh,
            indent=2,
            ensure_ascii=False,
        )
    os.replace(tmp, path)
    _FILE_CACHE.pop(path, None)
    return {"path": path}


def _load_library_strict() -> tuple[dict, str | None]:
    """(library, error). Reads without swallowing parse failures, for the write
    path — see `_write_literature`."""
    path = _literature_path()
    if not path:
        return dict(_EMPTY_LIBRARY), "No source base; set OUTLIER_LITERATURE_PATH."
    if not os.path.exists(path):
        return dict(_EMPTY_LIBRARY), None
    try:
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    except Exception as exc:  # noqa: BLE001
        return dict(_EMPTY_LIBRARY), (
            f"Existing literature at {path} is present but unreadable "
            f"({type(exc).__name__}: {exc}); refusing to overwrite it. "
            "Fix or remove the file, then retry."
        )
    if isinstance(data, list) or "references" in data:
        return dict(_EMPTY_LIBRARY), (
            f"{path} is a v1 (flat `stance`) sidecar. v1 entries record no "
            "`matched_on` and cannot be graded, so they are not migrated. Move the "
            "file aside to start a v2 library, then re-run the literature pass."
        )
    return _read_literature(path), None


def _paper_ref(ref: str | None) -> str:
    """Normalise an assessment's `paper` reference exactly as `_paper_key` normalises
    the paper's own key. DOIs are case-insensitive by spec, so without this a caller
    passing `10.1128/AAC.00263-15` alongside the paper it names is told the paper is
    unknown — a confusing rejection for a valid batch."""
    ref = (ref or "").strip()
    if ref.lower().startswith("pmid:"):
        return ref.lower()
    return ref.removeprefix("https://doi.org/").lower()


def _paper_key(paper: dict) -> str | None:
    """DOI (preferred, lowercased) or PMID. One key per paper, so a citation fix
    propagates to every assessment that references it."""
    doi = (paper.get("doi") or "").strip().lower()
    if doi:
        return doi.removeprefix("https://doi.org/")
    pmid = (paper.get("pmid") or "").strip()
    return f"pmid:{pmid}" if pmid else None


def _current_run_id() -> str | None:
    """The run_id of the currently-loaded triage source; None if unavailable.
    Used to run-scope the literature cache."""
    try:
        return _load_data().get("metadata", {}).get("run_id")
    except Exception:  # noqa: BLE001
        return None


def _finite_score(value) -> bool:
    try:
        return math.isfinite(float(value))
    except (TypeError, ValueError):
        return False


def _interpretation(row: dict) -> str:
    if not all(selected_score(row, m) is not None for m in _MODALITY_GLYPH_ORDER):
        return "Incomplete modality evidence; unscored comparisons do not establish conservation."
    return SIGNATURE_NOTES.get(_signature(row), "")


def _signature(row: dict) -> str:
    """Modality signature on the row's selected score basis."""
    return selection_fields(row)["signature"]


def _protein_domain_context(
    all_rows: list[dict], og: str, accession: str, focal_domain: str
) -> dict:
    """Cross-domain context for ONE protein: every domain of the protein with its
    3-char modality glyph (o = outlier, - = tested-clean, · = not scored), plus a
    focal-vs-siblings summary (does another domain carry the SAME or a DIFFERENT
    modality signal?).

    Parses the canonical `protein_domain_signature` written by triage via
    `asp_core.parse_protein_signature`, so it inherits the full 3-state map
    including domains that no modality scored. Falls back to the per-row outlier
    booleans (2-state, scored domains only) for runs predating that column. The
    sibling summary itself comes from the shared `asp_core.build_sibling_context`."""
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

    states: dict[str, dict[str, str]]
    if signature:
        states = parse_protein_signature(signature)
    else:
        states = {}
        for r in all_rows:
            if r.get("og") != og or r.get("accession") != accession:
                continue
            d = str(r.get("domain", ""))
            if d and d not in states:
                states[d] = {
                    m: (
                        _OUTLIER_GLYPH
                        if selected_flag(r, m)
                        else (_CLEAN_GLYPH if selected_score(r, m) is not None else "·")
                    )
                    for m in _MODALITY_GLYPH_ORDER
                }

    return {"glyph_legend": GLYPH_LEGEND, **build_sibling_context(states, focal)}


def _top_phys_drivers(
    row: dict, k: int = DRIVER_TOP_N, z_min: float = DRIVER_Z_THRESHOLD
) -> list[dict]:
    """Top physchem drivers carrying BOTH signals per feature: the univariate
    `z` (marginal deviation) and `attr_share` (IsolationForest attribution — the
    feature's share of the toward-outlier signal, 0..1, or None on older runs).

    Ranks by iForest attribution when available (it describes the forest
    path-length attribution), falling back to |z| when no attribution is present.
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
        # Rank by attribution share (the model attribution signal); those below the
        # share floor drop behind, then sort the remainder by |z| as a tiebreak.
        present.sort(key=lambda d: (-(d["attr_share"] or 0.0), -abs(d["z"])))
        scored = [d for d in present if (d["attr_share"] or 0.0) >= DRIVER_ATTR_SHARE_THRESHOLD]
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


def _compact(row: dict) -> dict:
    """Small per-row payload for list/query results."""
    return {
        "og": row["og"],
        "domain": row["domain"],
        "accession": row["accession"],
        "organism": row["organism"],
        "protein_name": row["protein_name"],
        **evidence_fields(row),
        **selection_fields(row),
        "sort_by": row.get("sort_by", "z"),
        "patristic_z": _r(row["patristic_z"]),
        "physchem_z": _r(row["physchem_z"]),
        "structural_z": _r(row["structural_z"]),
        "domain_start": row.get("domain_start"),
        "domain_end": row.get("domain_end"),
        **_copy_source_fields(row),
        "has_human_ortholog": row["og"] in _load_data().get("human_orthologs", {}),
    }


# ----------------------------------------------------------------------------
# Data loading — Tier 2 (heavy, lazy, S3).
#
# The S3 tree is NOT spelled out here: `asp_core.layout` is its one definition,
# shared with the pipeline's `paths.py` (which this env cannot import — separate
# conda env, by design) and with the brief/verify scripts. Parity between layout
# and the pipeline resolvers is asserted in `pipeline/tests/test_paths.py`; the
# literal URIs are additionally pinned in `test_server.py` as an independent
# oracle. The OUTLIER_*_URI_TEMPLATE env vars still win when set, so a copy of
# the outputs at a non-standard location stays reachable without a code change.
# ----------------------------------------------------------------------------
def _domain_pdb_uri(og: str, accession: str, domain: str, run: RunContext) -> str:
    """The per-domain sliced PDB written by domain_splitting (one slice per
    OG/member/domain). Its B-factor column carries per-residue pLDDT and the
    slice already spans exactly the domain, so it is the natural source for
    model confidence. `domain` is the full label, e.g. 'domain2' or
    'domain3_copy1'. Override with OUTLIER_DOMAIN_PDB_URI_TEMPLATE (placeholders
    {run_id} {og} {accession} {label})."""
    tmpl = os.environ.get("OUTLIER_DOMAIN_PDB_URI_TEMPLATE")
    if tmpl:
        return tmpl.format(run_id=run.run_id, og=og, accession=accession, label=domain)
    return layout.join(run.run_root, layout.domain_pdb_key(og, accession, domain))


def _artifact_path(uri: str):
    """Verified Tier-2 read. Only confirmed absence is represented by None."""
    import boto3

    override = os.environ.get("OUTLIER_CACHE_DIR")
    cache = os.path.join(override, "artifacts") if override else default_cache()
    value = ArtifactStore(boto3.client("s3"), cache).get(uri, optional=True)
    return value[0] if value is not None else None


def _fetch_structure_confidence(accession: str, og: str, domain: str) -> dict | None:
    """Return model-confidence stats for a domain's predicted structure, or None
    if boto3 is unavailable or the slice is confirmed absent.

    Reads the per-domain sliced PDB and summarises its CA B-factors, which for
    AlphaFold models are per-residue pLDDT (0-100). `coverage` is the fraction
    of the slice's residue range that is actually modelled (catches internal
    gaps). Use a low `mean_plddt` to discount a structural-only outlier as a
    likely model artifact rather than real plasticity. Tier-2 (lazy): triage
    never pays this cost; only get_domain_detail does."""
    try:
        import boto3  # noqa: F401 — optional dependency check
    except ImportError:
        return None
    run = _metadata_run(_load_data().get("metadata", {}))
    if run is None:
        return None
    uri = _domain_pdb_uri(og, accession, domain, run)
    path = _artifact_path(uri)
    if path is None:
        return None
    body = path.read_text()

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


def _domain_number(domain: str) -> str | None:
    # Anchor on the `domain` token so a composite label can't pick a stray digit
    # run; fall back to any digit run for bare numeric inputs.
    m = re.search(r"domain(\d+)", domain or "") or re.search(r"(\d+)", domain or "")
    return m.group(1) if m else None


@mcp.tool
def get_outlier_summary() -> dict:
    """Orient before drilling in. Returns run metadata and counts of domains by
    modality signature and by orthogroup — NOT the rows themselves. Cheap.
    Start here, then narrow with query_outlier_domains."""
    data = _load_data()
    triage = data["triage"]
    by_sig: dict[str, int] = {}
    by_og: dict[str, int] = {}
    for r in triage:
        sig = _signature(r)
        by_sig[sig] = by_sig.get(sig, 0) + 1
        if (selection_fields(r)["n_mod"] or 0) > 0:
            by_og[r["og"]] = by_og.get(r["og"], 0) + 1
    metadata = data.get("metadata", {})
    run = _metadata_run(metadata)
    return {
        "metadata": metadata,
        "run_context": run.to_dict() if run else None,
        "property_schema_version": PROPERTY_SCHEMA_VERSION,
        "n_domains": len(triage),
        "n_orthogroups": len({r["og"] for r in triage}),
        "n_with_human_ortholog_map": len(data.get("human_orthologs", {})),
        "signature_counts": dict(sorted(by_sig.items(), key=lambda kv: -kv[1])),
        "flagged_domains_per_og": dict(sorted(by_og.items(), key=lambda kv: -kv[1])),
        "signature_notes": SIGNATURE_NOTES,
    }


@mcp.tool
def query_outlier_domains(
    signature: str | None = None,
    og: str | None = None,
    organism: str | None = None,
    min_max_z: float | None = None,
    has_human_ortholog: bool | None = None,
    limit: int = 40,
    offset: int = 0,
) -> dict:
    """Filtered, paginated, compact list of outlier domains.

    signature: one of the modality signatures, e.g. 'physchem_only' (functional
        novelty), 'all_three', 'structural_only', 'patristic_only',
        'physchem+structural', 'patristic+physchem', 'patristic+structural'.
    Flags and min_max_z use the recorded score basis (rescaled for new runs;
    original for legacy files without a recorded basis).
    Returns at most `limit` rows plus a `total_matched` count for paging."""
    data = _load_data()
    rows = data["triage"]
    humans = data.get("human_orthologs", {})

    def keep(r: dict) -> bool:
        if signature and _signature(r) != signature:
            return False
        if og and r["og"] != og:
            return False
        if organism and organism.lower() not in r["organism"].lower():
            return False
        if min_max_z is not None and (
            selection_fields(r)["max_selected_z"] is None
            or selection_fields(r)["max_selected_z"] < min_max_z
        ):
            return False
        if has_human_ortholog is not None:
            if (r["og"] in humans) != has_human_ortholog:
                return False
        return True

    matched = [r for r in rows if keep(r)]
    matched.sort(key=ranking_key, reverse=True)
    page = matched[offset : offset + limit]
    return {
        "total_matched": len(matched),
        "offset": offset,
        "limit": limit,
        "returned": len(page),
        "domains": [_compact(r) for r in page],
    }


@mcp.tool
def list_functional_novelty_candidates(limit: int = 40, offset: int = 0) -> dict:
    """Physchem outliers with scored, unflagged patristic and structural comparisons.
    This suggests candidates for follow-up, not proof of conservation or novelty.
    Each row includes the
    top physicochemical drivers so you can say *which* properties moved."""
    data = _load_data()
    cand = [
        r
        for r in data["triage"]
        if _signature(r) == "physchem_only"
        and all(selected_score(r, m) is not None for m in _MODALITY_GLYPH_ORDER)
    ]
    cand.sort(key=ranking_key, reverse=True)
    page = cand[offset : offset + limit]
    out = []
    for r in page:
        c = _compact(r)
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
    """Full evidence for ONE domain: both score scales and original-copy effects, the
    modality signature with interpretation, the full per-feature physicochemical
    driver breakdown, **cross-domain context** (`protein_domains` — every analysed
    domain of this protein with a 3-char modality-outlier glyph, plus a
    `sibling_summary` flagging whether other domains of the protein carry the same
    or a different modality signal), the human ortholog (if any), and structure
    confidence (Tier-2 S3: mean/min pLDDT + coverage from the domain's sliced
    model; null only if S3/boto3 is unavailable) so you can discount low-confidence
    structural outliers. Score cutoffs are screening rules. Copy source fields identify which
    original domain supplied each score. Disambiguate with og/domain if accession repeats."""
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
    sig = _signature(r)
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
        **_copy_source_fields(r),
        "signature": sig,
        "interpretation": _interpretation(r),
        "score_basis": selection_fields(r)["score_basis"],
        "axes": {
            m: {
                "z": selected_score(r, m),
                "z_original": r.get(f"{m}_z"),
                "z_rescaled": r.get(f"{m}_z_rescaled"),
                "effect": r.get(f"{m}_effect"),
                "effect_pct": r.get(f"{m}_effect_pct"),
                "degenerate_scale": r.get(f"{m}_degenerate_scale"),
                "outlier_z": selected_flag(r, m),
            }
            for m in _MODALITY_GLYPH_ORDER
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
        "structure_confidence": _fetch_structure_confidence(
            r["accession"],
            r["og"],
            r.get(f"structural{score_suffix(r)}_source_domain") or r["domain"],
        ),
    }


@mcp.tool
def get_orthogroup_context(
    og: str,
    limit: int = 40,
    offset: int = 0,
    include_figures: bool = False,
) -> dict:
    """All flagged domains in one orthogroup, with signatures and the OG's human
    ortholog. Use this to spot RECURRING signals across species within an OG,
    which are far harder to dismiss as artifacts than a single flagged domain.

    The `signature_counts` / `organisms_flagged` summary already shows recurrence
    without paging rows. `flagged_domains` follows the selected ranking and paginated
    (`limit`/`offset`); `n_flagged` is the full count. Per-OG figure URLs (large
    presigned S3 links) are omitted unless `include_figures=True`."""
    data = _load_data()
    rows = [r for r in data["triage"] if r["og"] == og]
    if not rows:
        return {"error": f"No orthogroup '{og}' in triage set."}
    flagged = [r for r in rows if (selection_fields(r)["n_mod"] or 0) > 0]
    flagged.sort(key=ranking_key, reverse=True)
    sig_counts: dict[str, int] = {}
    for r in flagged:
        s = _signature(r)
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
        "flagged_domains": [_compact(r) for r in page],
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

    One row per protein (domains collapsed; `n_domains` and `is_outlier`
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
                "is_outlier": selection_fields(r)["n_mod"] > 0,
                "likely_reviewed": likely_reviewed(r["accession"]),
            }
        else:
            m["n_domains"] += 1
            m["is_outlier"] = m["is_outlier"] or selection_fields(r)["n_mod"] > 0
    members = list(by_acc.values())
    if annotated_first:
        members.sort(key=lambda m: (not m["likely_reviewed"], m["is_outlier"]))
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
def _orthogroups_uri(run: RunContext | None) -> str | None:
    """S3 URI (or local path) of the OrthoFinder master membership file
    (Orthogroups.txt: one line per OG, `OG#######: <member tokens>`). Override
    with OUTLIER_ORTHOGROUPS_URI."""
    if uri := os.environ.get("OUTLIER_ORTHOGROUPS_URI", "").strip():
        return uri
    if run and run.run_root != layout.run_root(run.run_id):
        return None
    return (
        "s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/"
        "orthofinder/mcl/complete_dataset/Results_Inflation_1.5/"
        "Orthogroups/Orthogroups.txt"
    )


def _cache_dir() -> str:
    d = os.path.expanduser(os.environ.get("OUTLIER_CACHE_DIR", "~/.cache/aspergillus-bioutility"))
    os.makedirs(d, exist_ok=True)
    return d


def _ensure_orthogroups_local(run: RunContext | None) -> str | None:
    """Resolve the configured membership source through the shared revision cache."""
    uri = _orthogroups_uri(run)
    if uri is None:
        return None
    if not uri.startswith("s3://"):
        return uri if os.path.exists(uri) else None
    path = _artifact_path(uri)
    return str(path) if path is not None else None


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
    try:
        data = _load_data()
    except FileNotFoundError:
        if _requested_run() is not None:
            raise
        data = {}
    run = _metadata_run(data.get("metadata", {}))
    path = _ensure_orthogroups_local(run)
    if path is None:
        return {
            "query": query,
            "interpreted_as": interp,
            "uniprot_query": term,
            "n_seed_accessions": len(seeds),
            "orthogroups": [],
            "note": "Set OUTLIER_ORTHOGROUPS_URI to a readable Orthogroups.txt "
            "from the NovelTree dataset used for this run.",
        }

    seed_set = set(seeds)
    run_members: dict[str, set[str]] = {}
    for row in data.get("triage", []):
        if row.get("accession"):
            run_members.setdefault(row["og"], set()).add(row["accession"])
    matches: dict[str, dict] = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            head, sep, rest = line.partition(":")
            if not sep or not rest.strip():
                continue
            tokens = rest.split()
            accessions = [token.split("|")[1] for token in tokens if "|" in token]
            hits = [accession for accession in accessions if accession in seed_set]
            if not hits:
                continue
            og = head.strip()
            if og in run_members and not run_members[og].issubset(accessions):
                raise ValueError(
                    f"Orthogroups.txt membership for {og} disagrees with the selected run. "
                    "Set OUTLIER_ORTHOGROUPS_URI to the matching NovelTree membership file."
                )
            matches[og] = {
                "og": og,
                "n_seed_matches": len(hits),
                "n_members": len(tokens),
                "species": sorted({_species_of(t) for t in tokens}),
                "_hits": hits,
            }

    ranked = sorted(matches.values(), key=lambda m: (-m["n_seed_matches"], -m["n_members"]))
    page = ranked[:limit]
    for m in page:
        hits = m.pop("_hits")
        m["n_species"] = len(m["species"])
        m["is_in_run"] = m["og"] in run_members
        m["example_matches"] = [{"accession": a, **seeds.get(a, {})} for a in hits[:3]]
    return {
        "query": query,
        "interpreted_as": interp,
        "uniprot_query": term,
        "n_seed_accessions": len(seeds),
        "run_id": run.run_id if run else None,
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


def _domain_scoping_uri(kind: str, og: str, domain: str, run: RunContext) -> str | None:
    """Precomputed per-(OG, domain) scoping table written by lib/domain_scoping.
    `kind` is 'divergent' or 'conservation'. Override with
    OUTLIER_DOMAIN_SCOPING_URI_TEMPLATE supports {run_id} {og} {label} {n} {kind};
    {label} preserves copies."""
    try:
        identity = DomainId.parse(domain)
    except ValueError:
        return None
    tmpl = os.environ.get("OUTLIER_DOMAIN_SCOPING_URI_TEMPLATE")
    if tmpl:
        if identity.copy is not None and "{label}" not in tmpl:
            raise ValueError("Copy-specific scoping templates must use {label}, not domain{n}")
        return tmpl.format(
            run_id=run.run_id, og=og, n=identity.number, label=identity.label, kind=kind
        )
    return layout.join(run.run_root, layout.domain_scoping_key(og, identity.label, kind))


def _read_csv_rows(uri: str) -> list[dict] | None:
    """Read a CSV (S3 or local) into a list of dict rows, or None if absent."""
    import csv as _csv
    import io as _io

    if uri.startswith("s3://"):
        try:
            import boto3  # noqa: F401 — optional dependency check
        except ImportError:
            return None
        path = _artifact_path(uri)
        if path is None:
            return None
        body = path.read_text()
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
    """analyze_domain_divergence-shaped result from the precomputed domain_scoping
    divergent table. There is no on-the-fly recompute: this returns None ONLY when
    the table cannot be located (no run_id / URI / readable CSV) so the caller can
    hard-stop. A member with no divergent positions returns a valid empty result.
    `grantham`/`driver_divergence` are read from the persisted columns.

    Position rows can recur across generation thresholds; deduplicate by
    alignment_col and filter by the requested threshold. Generation bounds come
    from the independent .meta.csv sidecar, including for empty tables. Raises if
    the CSV predates the grantham columns, or if the request
    is MORE inclusive than the most inclusive precomputed threshold (the CSV can't
    answer it and there is no recompute)."""
    run = _metadata_run(_load_data().get("metadata", {}))
    if run is None:
        return None
    div_uri = _domain_scoping_uri("divergent", og, domain, run)
    rows = _read_csv_rows(div_uri) if div_uri else None
    if rows is None:
        return None
    if rows and "grantham" not in rows[0]:
        raise ValueError(
            f"Divergent table for {og} {domain} predates the grantham/driver_divergence "
            "columns; re-run the domain_scoping stage to regenerate it."
        )

    def fnum(v):
        try:
            return float(v)
        except (TypeError, ValueError):
            return None

    acc_rows = [r for r in rows if r.get("accession") == accession]
    require_scoping_bound(_read_csv_rows(div_uri + ".meta.csv"), "conservation_min", threshold)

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
                "grantham": fnum(r.get("grantham")),
                "driver_divergence": fnum(r.get("driver_divergence")),
            }
        )
        if r.get("coordinate_basis"):
            bases.append(r["coordinate_basis"])
    positions.sort(key=lambda p: p["alignment_col"])

    # n_seqs / n_columns from the conservation table, if present.
    n_seqs = n_cols = None
    cons_uri = _domain_scoping_uri("conservation", og, domain, run)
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
    """CONFIRMATION core, in the orthogroup's OWN frame. Reads the precomputed
    domain_scoping divergent table: the columns conserved across the group but
    where this outlier carries a different residue, as substitutions/deletions
    with conservation, occupancy, and the physicochemical size of the swap. Two
    coordinates per hit: `alignment_col` (the universal overlap frame) and
    `chain_residue` (the outlier's full-chain residue number). To confirm at
    residue level: list_orthogroup_members -> get_uniprot_features on a
    characterized member -> a feature whose residues map to a divergent column is
    a CONFIRMED hit.

    Each position carries `grantham` (Grantham 1974, 0..215 —
    composition/polarity/volume) and `driver_divergence` (0..100 over standardized
    charge, hydropathy, aromaticity, volume — charge-sensitive), both null for a
    gap/indel.

    REQUIRES the precomputed table; there is no on-the-fly recompute. Raises if the
    table is absent (run the domain_scoping stage) or predates the grantham
    columns (re-run to regenerate)."""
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
    if not dom:
        raise ValueError(
            f"Could not resolve a domain for {accession} in {og}; pass domain= explicitly."
        )
    span = None
    if row and row.get("domain_start") is not None and row.get("domain_end") is not None:
        span = (row["domain_start"], row["domain_end"])

    pre = _fetch_precomputed_divergence(og, dom, accession, conservation_threshold)
    if pre is None:
        raise FileNotFoundError(
            f"No precomputed divergent table for {og} {dom} (run_id={_current_run_id()!r}). "
            "analyze_domain_divergence requires the domain_scoping output; run that stage "
            "to generate domain_scoping/*_divergent.csv."
        )
    if len(pre["positions"]) > max_positions:
        pre["truncated_to"] = max_positions
        pre["positions"] = pre["positions"][:max_positions]
    pre.update(
        {
            "og": og,
            "accession": accession,
            "domain": dom,
            "domain_span": list(span) if span else None,
        }
    )
    return pre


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
    run = _metadata_run(_load_data().get("metadata", {}))
    if run is None:
        return None
    uri = _domain_scoping_uri("struct_divergent", og, domain, run)
    rows = _read_csv_rows(uri) if uri else None
    if rows is None:
        return None
    metadata = _read_csv_rows(uri + ".meta.csv")
    require_scoping_bound(metadata, "min_deviation", min_deviation)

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
        "generation_bounds": metadata[0],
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
        raise ValueError(
            f"Could not resolve a domain for {accession} in {og}; pass domain= explicitly."
        )
    res = _fetch_precomputed_struct_divergence(og, dom, accession, min_deviation, max_positions)
    if res is None:
        raise FileNotFoundError(
            f"No precomputed structural-divergence table for {og} {dom} "
            f"(run_id={_current_run_id()!r}). analyze_structural_divergence requires the "
            "domain_scoping output; run that stage to populate "
            "domain_scoping/*_struct_divergent.csv."
        )
    res.update(
        {
            "og": og,
            "accession": accession,
            "domain": dom,
            "domain_span": list(span) if span else None,
        }
    )
    return res


def _packet_hash(packet: dict) -> str:
    """Stable digest of the parts of a packet a literature assessment depends on.

    Deliberately excludes run_id, z-score decimals and anything cosmetic: the
    question "does this paper bear on this finding" turns on the family, the
    taxon, the region and which residues/properties moved. So re-running the
    pipeline does not invalidate curated literature, but a genuinely different
    finding (new residues, different drivers/directions or modality signature) does."""
    material = {
        "family": sorted(packet["family"]["codes"]),
        "protein_name": (packet["family"].get("protein_name") or "").lower(),
        "species": packet["taxon"].get("species"),
        "region": [packet["region"].get("start"), packet["region"].get("end")],
        "signature": packet["finding"].get("signature"),
        "drivers": sorted((d["feature"], d["direction"]) for d in packet["finding"]["drivers"]),
        "residues": sorted(r["label"] for r in packet["residues"]),
    }
    blob = json.dumps(material, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(blob.encode()).hexdigest()[:16]


def _uniprot_family_codes(accession: str) -> dict:
    """InterPro/Pfam codes + the UniProt protein name for one accession, or empty
    on any failure (network, unknown accession). Family identity is what a
    literature search keys on, so it is worth one REST call."""
    try:
        import urllib.request

        url = (
            f"https://rest.uniprot.org/uniprotkb/{accession}.json"
            "?fields=accession,protein_name,gene_names,xref_pfam,xref_interpro,cc_function"
        )
        with urllib.request.urlopen(url, timeout=20) as fh:  # noqa: S310 (fixed host)
            rec = json.loads(fh.read().decode())
    except Exception:  # noqa: BLE001
        return {}
    desc = rec.get("proteinDescription") or {}
    name = ((desc.get("recommendedName") or {}).get("fullName") or {}).get("value")
    if not name:
        subs = desc.get("submissionNames") or []
        name = ((subs[0] if subs else {}).get("fullName") or {}).get("value")
    codes = [
        x["id"]
        for x in rec.get("uniProtKBCrossReferences", [])
        if x.get("database") in ("Pfam", "InterPro")
    ]
    genes = [g.get("geneName", {}).get("value") for g in rec.get("genes", [])]
    functions = [
        t["value"]
        for c in rec.get("comments", [])
        if c.get("commentType") == "FUNCTION"
        for t in c.get("texts", [])
    ]
    return {
        "protein_name": name,
        "codes": codes,
        "genes": [g for g in genes if g],
        "known_function": functions[0] if functions else None,
    }


@mcp.tool
def build_literature_packet(og: str, domain: str, accession: str) -> dict:
    """STAGE 1 of the literature pass: assemble the searchable description of one
    finding. Deterministic — no judgement, no scoring, no network searching.

    This is the object the other two stages are defined against: the specificity
    grade (`asp_core.literature.grade_from_matches`) records which of ITS fields a
    paper matched, and the concordance verdict names which of ITS claims a paper
    bears on. It is also the cache key: `packet_hash` covers the family, taxon,
    region, drivers and residues, so curated literature survives a pipeline
    re-run but is marked stale when the finding itself changes.

    Returns taxonomy, family identity (name/genes/InterPro/Pfam/CATH + any UniProt
    FUNCTION text), the finding (modality signature in plain words + which
    properties moved, with z), the region and its functional-site overlap, the
    specific residue changes with Grantham distances, recurrence across species,
    and `suggested_queries` derived from those fields so two passes over the same
    candidate search the same things.

    `known_function` is often absent: these fungal proteomes are largely
    UniProt-unreviewed, and that absence is itself worth knowing before writing a
    brief that leans on function."""
    data = _load_data()
    rows = data.get("triage", [])
    focal = None
    for r in rows:
        if r.get("og") == og and r.get("accession") == accession and str(r.get("domain")) == domain:
            focal = r
            break
    if focal is None:
        return {
            "error": f"{accession} / {og} / {domain} not in the loaded run "
            f"(run_id={_current_run_id()!r})."
        }

    organism = (focal.get("organism") or "").strip()
    parts = organism.split()
    genus = parts[0] if parts else None
    species = " ".join(parts[:2]) if len(parts) >= 2 else genus

    # Family identity comes from InterPro/Pfam only. The CATH code is NOT included:
    # it lives in the domain manifest rather than the Tier-1 table (so it would cost
    # an extra S3 read per packet), and papers describe families by name or Pfam/
    # InterPro accession, never by CATH superfamily number — it would add a field no
    # search can match on.
    uni = _uniprot_family_codes(accession)
    codes = list(uni.get("codes") or [])
    focal_name = uni.get("protein_name") or focal.get("protein_name")
    search_name, name_source = _best_family_name(focal_name, rows, og)

    drivers = [
        {
            "feature": d["feature"],
            "label": d["label"],
            "z": _r(d.get("z")),
            "attr_share": _r(d.get("attr_share")),
            "direction": "higher" if (d.get("z") or 0) > 0 else "lower",
        }
        for d in _top_phys_drivers(focal)
    ]

    n = _domain_number(domain)
    residues: list[dict] = []
    run = _metadata_run(data.get("metadata", {}))
    div_uri = _domain_scoping_uri("divergent", og, domain, run) if run else None
    div_rows = _read_csv_rows(div_uri) if div_uri else None
    for row in div_rows or []:
        if row.get("accession") != accession:
            continue
        cons, tgt = row.get("consensus_aa"), row.get("target_aa")
        chain = _csv_int(row.get("chain_residue"))
        if not cons or chain is None:
            continue
        label = f"{cons}{chain}{tgt}" if tgt else f"{cons}{chain}del"
        if any(r["label"] == label for r in residues):
            continue  # the same position recurs across thresholds
        residues.append(
            {
                "label": label,
                "consensus_aa": cons,
                "target_aa": tgt,
                "chain_residue": chain,
                "alignment_col": _csv_int(row.get("alignment_col")),
                "grantham": _csv_float(row.get("grantham")),
                "conservative": (_csv_float(row.get("grantham")) or 999) < 60,
            }
        )

    sig = _signature(focal)
    recurrence = [
        {
            "accession": r.get("accession"),
            "organism": r.get("organism"),
            "z": _r(r.get("physchem_z")),
        }
        for r in rows
        if r.get("og") == og and str(r.get("domain")) == domain and _signature(r) == sig
    ]

    packet = {
        "id": f"{og}/{domain}/{accession}",
        "run_id": run.run_id if run else None,
        "taxon": {"organism": organism, "genus": genus, "species": species},
        "family": {
            "protein_name": search_name,
            "protein_name_focal": focal_name,
            "name_source": name_source,
            "gene": focal.get("gene") or (uni.get("genes") or [None])[0],
            "codes": codes,
            "known_function": uni.get("known_function"),
        },
        "finding": {
            "signature": sig,
            "signature_plain": _interpretation(focal),
            "modality_z": {
                "physchem": _r(focal.get("physchem_z")),
                "patristic": _r(focal.get("patristic_z")),
                "structural": _r(focal.get("structural_z")),
            },
            "drivers": drivers,
            "property_classes": sorted({property_class(d["feature"]) for d in drivers}),
        },
        "region": {
            "domain": domain,
            "start": _csv_int(focal.get("domain_start")),
            "end": _csv_int(focal.get("domain_end")),
            "description": f"domain {n} of {accession}" if n else domain,
        },
        "residues": residues,
        "recurrence": {
            "n_members": len(recurrence),
            "n_species": len({r["organism"] for r in recurrence if r["organism"]}),
            "members": sorted(recurrence, key=lambda r: -(r["z"] or 0))[:12],
        },
    }
    packet["packet_hash"] = _packet_hash(packet)
    packet["suggested_queries"] = _suggested_queries(packet)
    packet["note"] = (
        "Stage 1 output. Grade candidate papers against these fields with "
        "asp_core.literature.grade_from_matches, then assess concordance only at "
        f"grade >= {MIN_GRADE_FOR_CONCORDANCE}."
    )
    return packet


#: Residue -> the property classes a substitution touching it plausibly changes.
#: Used to rank which residues are worth a literature query: the ones that explain
#: the driver that actually moved. Classes come from `asp_core.features`, so this
#: map and the driver->class partition speak one vocabulary (asserted by
#: `test_residue_classes_use_the_shared_vocabulary`). "stability" has no residue
#: entry on purpose: no single residue is "stability", so a stability-led finding
#: ranks on Grantham severity alone.
_AA_CLASSES = {
    "C": {"disulfides"},
    "F": {"aromatic content", "hydrophobicity"},
    "W": {"aromatic content", "hydrophobicity"},
    "Y": {"aromatic content"},
    "D": {"charge"},
    "E": {"charge"},
    "K": {"charge"},
    "R": {"charge"},
    "H": {"charge"},
    "A": {"hydrophobicity"},
    "V": {"hydrophobicity"},
    "L": {"hydrophobicity"},
    "I": {"hydrophobicity"},
    "M": {"hydrophobicity"},
    "P": {"flexibility"},
    "G": {"flexibility"},
    "N": {"glycosylation"},
    "T": {"glycosylation"},
    "S": {"glycosylation"},
}


def _residue_classes(res: dict) -> set[str]:
    """Property classes implicated by one substitution (either side of it)."""
    out: set[str] = set()
    for aa in (res.get("consensus_aa"), res.get("target_aa")):
        out |= _AA_CLASSES.get((aa or "").upper(), set())
    return out


def _rank_residues(packet: dict) -> list[dict]:
    """Residues most worth searching for, best first.

    Table order is the wrong order. On a Pus1 candidate whose top driver was
    `cys_fraction`, the first four rows were M474L (Grantham 4.9-ish) and friends
    while C481A/C483A — Grantham 195, cysteine, and the very thing the driver
    reports — never got a query. Rank by whether the substitution explains a driver
    that moved, then by how radical it is."""
    drivers = set(packet["finding"]["property_classes"])
    return sorted(
        packet["residues"],
        key=lambda r: (
            -len(_residue_classes(r) & drivers),  # explains the driver first
            -(r.get("grantham") or 0.0),  # then the most radical change
            r.get("chain_residue") or 0,  # stable order for equal candidates
        ),
    )


def _suggested_queries(packet: dict) -> list[dict]:
    """Search strings derived from the packet, tagged with the highest match
    field each can plausibly establish. Deriving them (rather than improvising)
    is what makes a pass repeatable and a negative result meaningful."""
    fam = packet["family"]
    name = (fam.get("protein_name") or "").replace("-containing protein", "").strip()
    gene = fam.get("gene")
    species = packet["taxon"].get("species") or ""
    genus = packet["taxon"].get("genus") or ""
    out: list[dict] = []
    if name:
        out.append({"query": name, "targets": "family"})
        if genus:
            out.append({"query": f"{name} AND {genus}", "targets": "family+genus"})
        if species and species != genus:
            out.append({"query": f"{name} AND {species}", "targets": "family+species"})
    if gene:
        out.append({"query": f"{gene} AND {genus or 'fungi'}", "targets": "family+genus"})
    for cls in packet["finding"]["property_classes"]:
        if name and cls != "other":
            out.append({"query": f"{name} AND {cls}", "targets": "family+property_class"})
    for res in _rank_residues(packet)[:4]:
        base = name or genus or "kinase"
        out.append({"query": f"{base} AND {res['label']}", "targets": "residue"})
        out.append(
            {
                "query": f"{base} AND {res['consensus_aa']}{res['chain_residue']}",
                "targets": "residue",
            }
        )
    seen, uniq = set(), []
    for q in out:
        if q["query"].lower() in seen:
            continue
        seen.add(q["query"].lower())
        uniq.append(q)
    return uniq


#: Split on sentence enders, but NOT after an abbreviated genus ("A. fumigatus")
#: or a common abbreviation. Getting this wrong truncates the evidence snippet
#: mid-clause, and those snippets ARE the audit trail for a grade.
#: Each lookbehind must include the period: at the split point the preceding
#: character IS the ".", so a bare `(?<![A-Z])` always passes and splits anyway.
_SENT_SPLIT = re.compile(
    r"(?<![A-Z]\.)(?<!et al\.)(?<!e\.g\.)(?<!i\.e\.)(?<!vs\.)(?<=[.!?])\s+|\n+"
)


def _sentences(text: str) -> list[str]:
    """Sentence split for quoting one line as evidence. Tolerant of the abbreviated
    binomials these abstracts are full of."""
    return [t.strip() for t in _SENT_SPLIT.split(text or "") if t and t.strip()]


def _find_snippet(sentences: list[str], patterns: list[str]) -> tuple[str | None, str | None]:
    """First (sentence, matched_text) where any pattern hits, else (None, None)."""
    for sent in sentences:
        for pat in patterns:
            m = re.search(pat, sent, re.I)
            if m:
                trimmed = sent if len(sent) <= 300 else sent[:297] + "…"
                return trimmed, m.group(0)
    return None, None


def _residue_patterns(res: dict) -> list[str]:
    """Ways a paper might write one substitution. Deliberately several: `Y113F`,
    `Y113`, `Tyr113`, `tyrosine 113`, `Tyr-113`."""
    cons, num = res.get("consensus_aa") or "", res.get("chain_residue")
    tgt = res.get("target_aa") or ""
    three = {
        "A": "Ala",
        "R": "Arg",
        "N": "Asn",
        "D": "Asp",
        "C": "Cys",
        "Q": "Gln",
        "E": "Glu",
        "G": "Gly",
        "H": "His",
        "I": "Ile",
        "L": "Leu",
        "K": "Lys",
        "M": "Met",
        "F": "Phe",
        "P": "Pro",
        "S": "Ser",
        "T": "Thr",
        "W": "Trp",
        "Y": "Tyr",
        "V": "Val",
    }
    full = {
        "Y": "tyrosine",
        "F": "phenylalanine",
        "W": "tryptophan",
        "C": "cysteine",
        "H": "histidine",
        "K": "lysine",
        "R": "arginine",
        "D": "aspartate",
        "E": "glutamate",
    }
    pats = []
    if cons and num is not None:
        pats += [
            rf"\b{cons}{num}{tgt}\b" if tgt else rf"\b{cons}{num}\b",
            rf"\b{cons}{num}\b",
            rf"\b{three.get(cons, cons)}[- ]?{num}\b",
        ]
        if cons in full:
            pats.append(rf"\b{full[cons]}\s+{num}\b")
    return pats


#: Generic enzyme heads. A phrase made only of these (plus a numeral) identifies a
#: whole class, not a family: "synthase 1" would hit ATP synthase, and "kinase 3"
#: most of signalling.
_GENERIC_HEADS = {
    "synthase",
    "synthetase",
    "kinase",
    "phosphatase",
    "reductase",
    "oxidase",
    "transferase",
    "hydrolase",
    "ligase",
    "isomerase",
    "dehydrogenase",
    "protease",
    "peptidase",
    "polymerase",
    "nuclease",
    "esterase",
    "lyase",
    "mutase",
    "carboxylase",
    "decarboxylase",
    "oxidoreductase",
    "hydratase",
}


def _is_gene_like(token: str) -> bool:
    """`gsk3`, `pus1`, `cdk1` — letters followed by digits. Short but highly
    specific, and exactly how papers refer to these proteins, so they count as
    distinctive despite failing a length test."""
    return bool(re.fullmatch(r"[A-Za-z]{2,}\d+[A-Za-z]?", token))


def _has_distinctive(tokens: list[str]) -> bool:
    """True if any token names something specific rather than an enzyme class."""
    return any(
        (len(t) >= 6 and t.lower() not in _GENERIC_HEADS) or _is_gene_like(t) for t in tokens
    )


def _token_pattern(token: str) -> str:
    """Regex for one name token. Gene-like tokens tolerate a separator between the
    letters and the digits, because `gsk3` is written `GSK-3`, `GSK 3` and `GSK3`."""
    if _is_gene_like(token):
        m = re.fullmatch(r"([A-Za-z]+)(\d+)([A-Za-z]?)", token)
        if m:
            head, num, tail = m.groups()
            return rf"\b{re.escape(head)}[\W_]?{num}{re.escape(tail)}"
    return re.escape(token)


#: Words in a protein name that carry no family identity, so a match on them alone
#: means nothing. Dropped when building flexible patterns.
_NAME_NOISE = {
    "putative",
    "probable",
    "uncharacterized",
    "protein",
    "domain",
    "containing",
    "family",
    "like",
    "isoform",
    "subunit",
    "chain",
    "fragment",
}


def _significant_tokens(name: str) -> frozenset:
    """Lowercased content words of a protein name, qualifiers dropped."""
    return frozenset(
        t.lower()
        for t in re.split(r"[^A-Za-z0-9]+", name or "")
        if t and t.lower() not in _NAME_NOISE
    )


def _best_family_name(focal_name: str | None, rows: list[dict], og: str) -> tuple[str | None, str]:
    """The most searchable protein name for this orthogroup, and where it came from.

    Many members are annotated generically ("Protein kinase domain-containing
    protein") and yield no usable search pattern, while a sibling in the same
    orthogroup carries the real one. The family is shared by construction, so
    borrowing is legitimate — but it is *reported*, so a brief never implies the
    focal protein itself was annotated that way.

    Choosing is not simply "most common": on a GSK-3 orthogroup the modal usable
    name was `Regulator of ime2` (14 members, a real but obscure synonym) while the
    canonical name was split across `Glycogen synthase kinase`, `… kinase-3`,
    `… kinase 1` and `Putative …` variants. So score name *clusters*: a name is
    backed by every other name whose content words are a subset or superset of its
    own. That also suppresses annotation junk (`Contig An15c0020…`, `DNA, SC111`)
    without a hand-maintained blocklist, since junk has no cluster partners."""
    if focal_name and _family_patterns({"protein_name": focal_name, "codes": [], "gene": None}):
        return focal_name, "focal accession"

    from collections import Counter

    counts = Counter(
        (r.get("protein_name") or "").strip()
        for r in rows
        if r.get("og") == og and (r.get("protein_name") or "").strip()
    )
    usable = {
        name: (n, _significant_tokens(name))
        for name, n in counts.items()
        if _family_patterns({"protein_name": name, "codes": [], "gene": None})
    }
    if not usable:
        return focal_name, "focal accession (no searchable name in this orthogroup)"

    def backing(name: str) -> int:
        _, toks = usable[name]
        return sum(
            n
            for other, (n, other_toks) in usable.items()
            if toks <= other_toks or other_toks <= toks
        )

    # Most-backed cluster first, then the most concise form of it (the canonical
    # name rather than a variant carrying a strain suffix or EC number).
    best = min(usable, key=lambda name: (-backing(name), len(usable[name][1]), name))
    n_members, _ = usable[best]
    return best, (
        f"orthogroup sibling annotation ({n_members} of {sum(counts.values())} members "
        f"exactly, {backing(best)} counting name variants)"
    )


def _family_patterns(family: dict) -> list[str]:
    """Regexes that recognise this family in prose, tolerant of how papers write it.

    A rigid full-name match fails constantly: our name is
    "tRNA pseudouridine synthase 1" while the literature writes
    "tRNA:pseudouridine synthase" (punctuation) and "yeast pseudouridine synthase 1"
    (different qualifier). So build progressively shorter *suffixes* of the
    significant tokens, joined by any non-word run, which catches both. Suffixes
    only: dropping a leading qualifier is safe, dropping the head noun is not.

    Every pattern must contain a DISTINCTIVE token (>= 6 chars and not a generic
    enzyme head), so "synthase 1" or "kinase 3" — which would match half of
    metabolism — are never emitted."""
    pats: list[str] = []
    name = (family.get("protein_name") or "").replace("-containing protein", " ")
    tokens = [t for t in re.split(r"[^A-Za-z0-9]+", name) if t and t.lower() not in _NAME_NOISE]
    for start in range(len(tokens)):
        sub = tokens[start:]
        if not _has_distinctive(sub):
            continue
        # A single token stands alone only if it is long or gene-like; otherwise a
        # bare word would match far too much.
        if len(sub) < 2 and not (len(sub[0]) >= 10 or _is_gene_like(sub[0])):
            continue
        pats.append(r"[\W_]+".join(_token_pattern(t) for t in sub))
        # ... and the same phrase without a trailing numeral ("synthase 1" -> "synthase"),
        # since papers often name the family generically.
        if len(sub) > 2 and sub[-1].isdigit():
            pats.append(r"[\W_]+".join(_token_pattern(t) for t in sub[:-1]))
    pats += [re.escape(c) for c in family.get("codes") or []]
    gene = (family.get("gene") or "").strip()
    if gene:
        pats.append(rf"\b{re.escape(gene)}\b")
    seen, out = set(), []
    for pat in pats:
        if pat.lower() in seen:
            continue
        seen.add(pat.lower())
        out.append(pat)
    return out


@mcp.tool
def grade_paper(packet_hash: str, text: str, og: str, domain: str, accession: str) -> dict:
    """STAGE 2, mechanical half: propose which packet fields a paper matched.

    Searches `text` (an abstract, or full text once a paper has reached grade 3)
    for the things that can be checked literally — the family name, the genus, the
    species, and each residue change in several notations — and returns the
    proposed `matched_on` WITH the sentence that justifies each hit. Those snippets
    are what `save_literature` requires as `evidence` at grade >= 4, so the audit
    trail comes for free.

    IT PROPOSES, IT DOES NOT DECIDE. Two limits make the model's confirmation
    mandatory:
      * residue numbering is not portable. A paper may use precursor, mature or
        construct numbering, so a real match can be missed and an unrelated
        protein's Y113 can hit. Anything under `residue` must be eyeballed.
      * `region` and `property_class` are judgement (does "the ATP pocket" mean
        this domain? is "more hydrophobic surface" the same class of change?) and
        are returned in `judgement_needed`, never proposed.

    So: take `proposed`, add what the patterns missed, drop false hits, decide the
    judgement fields, then compute the grade from the final set. `provisional_grade`
    is what the mechanical set alone implies."""
    packet = build_literature_packet(og, domain, accession)
    if "error" in packet:
        return packet
    if packet["packet_hash"] != packet_hash:
        return {
            "error": f"packet_hash mismatch: you passed {packet_hash!r} but "
            f"{og}/{domain}/{accession} now hashes to {packet['packet_hash']!r}. The finding "
            "changed; rebuild the packet before grading against it."
        }

    sentences = _sentences(text)
    proposed: list[str] = []
    snippets: dict[str, str] = {}
    matched_text: dict[str, str] = {}

    fam_pats = _family_patterns(packet["family"])
    for field, pats in (
        ("family", fam_pats),
        (
            "species",
            [re.escape(packet["taxon"]["species"] or "")] if packet["taxon"].get("species") else [],
        ),
        (
            "genus",
            [rf"\b{re.escape(packet['taxon']['genus'])}\b"] if packet["taxon"].get("genus") else [],
        ),
    ):
        if not pats:
            continue
        sent, hit = _find_snippet(sentences, pats)
        if sent:
            proposed.append(field)
            snippets[field], matched_text[field] = sent, hit

    residue_hits = []
    for res in packet["residues"]:
        sent, hit = _find_snippet(sentences, _residue_patterns(res))
        if sent:
            residue_hits.append({"label": res["label"], "matched": hit, "snippet": sent})
    if residue_hits:
        proposed.append("residue")
        snippets["residue"] = residue_hits[0]["snippet"]

    return {
        "packet_hash": packet_hash,
        "proposed": sorted(set(proposed)),
        "snippets": snippets,
        "matched_text": matched_text,
        "residue_hits": residue_hits,
        "residue_note": (
            "No literal residue match. Numbering may differ (precursor / mature / "
            "construct), so check the text yourself before concluding this is not a 5."
            if not residue_hits
            else "Literal match found; confirm it refers to THIS protein, not a homolog's "
            "same-numbered residue."
        ),
        "judgement_needed": ["region", "property_class"],
        "region_hint": packet["region"],
        "property_classes": packet["finding"]["property_classes"],
        "provisional_grade": grade_from_matches(sorted(set(proposed))),
        "note": (
            "Mechanical proposal only. Confirm/extend `proposed`, decide the judgement "
            "fields, then save with the grade implied by the final matched_on."
        ),
    }


@mcp.tool
def get_literature(
    og: str | None = None,
    accession: str | None = None,
    packet_hash: str | None = None,
    min_specificity: int = 1,
) -> dict:
    """STAGE 2/3 CACHE: what we already know, and how well it matched.

    Returns assessments joined to their papers, each with its `specificity` (1-5,
    derived from `matched_on`), its `concordance` verdict when it was specific
    enough to have one, the evidence snippet, and any non-blocking `notes` (e.g. a
    grade 5 resting on an abstract alone).

    Pass `packet_hash` (from `build_literature_packet`) to get exactly the
    assessments made against THIS finding, with `stale: true` on any judged
    against a different version of it — a paper is still a paper, but a verdict
    made against different residues has to be re-made. Without it, filter loosely
    by `og` / `accession`.

    NOT run-scoped: papers do not change when the pipeline re-runs, so curated
    literature survives a new run_id. `searched` reports which queries have already
    been run, so a fruitless search is not repeated and 'nothing found' is a
    statement you can audit rather than an assumption."""
    lib = _load_literature()
    if lib.get("legacy"):
        return {
            "n": 0,
            "references": [],
            "note": (
                f"{lib['legacy']} legacy v1 entries found and NOT loaded: they record no "
                "`matched_on`, so they cannot be graded. Move literature.json aside and "
                "re-run the literature pass to build a v2 library."
            ),
        }
    papers = lib["papers"]
    out = []
    for a in lib["assessments"]:
        if og and a.get("og") and a["og"] != og:
            continue
        if accession and a.get("accession") and a["accession"] != accession:
            continue
        grade = a.get("specificity")
        if _is_intlike(grade) and int(grade) < int(min_specificity):
            continue
        paper = papers.get(_paper_ref(a.get("paper")), {})
        row = {**paper, **a, "notes": assessment_notes(a)}
        if packet_hash:
            row["stale"] = a.get("packet_hash") != packet_hash
        out.append(row)
    out.sort(key=lit_sort_key)
    fresh = [r for r in out if not r.get("stale")]
    searched = [
        sr for sr in lib["searches"] if not packet_hash or sr.get("packet_hash") == packet_hash
    ]
    return {
        "n": len(out),
        "n_stale": len(out) - len(fresh),
        "references": out,
        "searched": searched,
        "novelty": novelty_statement(fresh, searched=searched),
        "note": None
        if out
        else "Nothing cached for this scope. Run the three-stage pass and persist it.",
    }


@mcp.tool
def save_literature(
    papers: list[dict],
    assessments: list[dict],
    replace_packet: str | None = None,
) -> dict:
    """Persist STAGE 2/3 results: papers (bibliography) and assessments (judgement).

    Split on purpose. The same paper is a 4 for the species it studied and a 3 for
    a sibling species in the same family, so the citation is stored ONCE keyed by
    DOI (or PMID) and the grades hang off it per finding. Fixing a DOI then fixes
    every brief at once.

    `papers`: `cite` (required — PubMed/bioRxiv terms require attribution) plus a
    `doi` or `pmid` as the key, optionally `title`/`year`/`journal`.
    `assessments`: `paper` (that key), `packet_hash`, `matched_on` (a subset of
    genus/species/family/region/property_class/residue), `specificity` (must equal
    what `matched_on` implies — grades are derived, not assigned), `evidence` +
    `evidence_source` at grade >= 4, and `concordance` + `claim_assessed` at grade
    >= 3 (and null below it). Optionally `og`/`accession`/`summary` for filtering.

    Rejects the whole batch if any record is invalid, naming each problem, rather
    than half-writing a library. `replace_packet=<hash>` first drops existing
    assessments for that finding — use when redoing a pass so dropped papers do
    not linger."""
    lib, err = _load_library_strict()
    if err:
        return {"saved": 0, "error": err}

    problems: list[str] = []
    for i, pr in enumerate(papers):
        for msg in validate_paper(pr):
            problems.append(f"papers[{i}]: {msg}")
        if _paper_key(pr) is None:
            problems.append(f"papers[{i}]: could not derive a key (need doi or pmid)")
    known = set(lib["papers"]) | {k for k in (_paper_key(pr) for pr in papers) if k}
    for i, a in enumerate(assessments):
        for msg in validate_assessment(a):
            problems.append(f"assessments[{i}]: {msg}")
        if a.get("paper") and _paper_ref(a["paper"]) not in known:
            problems.append(
                f"assessments[{i}]: references unknown paper {a['paper']!r}; "
                "include it in `papers` in the same call"
            )
    if problems:
        return {"saved": 0, "rejected": len(papers) + len(assessments), "problems": problems}

    for pr in papers:
        key = _paper_key(pr)
        lib["papers"][key] = {**lib["papers"].get(key, {}), **pr, "key": key}

    kept = lib["assessments"]
    if replace_packet:
        kept = [a for a in kept if a.get("packet_hash") != replace_packet]
    merged = {(a.get("paper"), a.get("packet_hash")): a for a in kept}
    for a in assessments:
        norm = {**a, "paper": _paper_ref(a.get("paper")), "run_id": _current_run_id()}
        merged[(norm["paper"], norm.get("packet_hash"))] = norm
    lib["assessments"] = list(merged.values())

    res = _write_literature(lib)
    if "error" in res:
        return {"saved": 0, **res}
    return {
        "saved_papers": len(papers),
        "saved_assessments": len(assessments),
        "total_papers": len(lib["papers"]),
        "total_assessments": len(lib["assessments"]),
        "path": res["path"],
    }


@mcp.tool
def record_search(packet_hash: str, source: str, query: str, n_hits: int, max_grade: int) -> dict:
    """Record that a query was run, so 'nothing found' becomes auditable.

    Without this, a fruitless search leaves no trace: every rebuild re-scrapes, and
    a novelty claim in a brief rests on nothing a reader can check. With it,
    `get_literature` can say which queries were run, when, and the best grade they
    returned — which is what makes "no paper names this change" a finding rather
    than an absence of effort.

    `source` is 'pubmed' or 'biorxiv'; `max_grade` is the best specificity any hit
    reached (0 if none were worth assessing). Pass the date-free facts only: the
    date is stamped here."""
    import datetime as _dt

    lib, err = _load_library_strict()
    if err:
        return {"recorded": 0, "error": err}
    rec = {
        "packet_hash": packet_hash,
        "source": source,
        "query": query,
        "n_hits": int(n_hits),
        "max_grade": int(max_grade),
        "date": _dt.date.today().isoformat(),
        "run_id": _current_run_id(),
    }
    by_key = {(s.get("packet_hash"), s.get("source"), s.get("query")): s for s in lib["searches"]}
    by_key[(rec["packet_hash"], rec["source"], rec["query"])] = rec
    lib["searches"] = list(by_key.values())
    res = _write_literature(lib)
    if "error" in res:
        return {"recorded": 0, **res}
    return {"recorded": 1, "total_searches": len(lib["searches"]), "date": rec["date"]}


def _is_intlike(v) -> bool:
    try:
        int(v)
    except (TypeError, ValueError):
        return False
    return True


@mcp.tool
def get_validation_cohort(path: str, offset: int = 0, limit: int = 20) -> dict:
    """Index a local saved explorer cohort (up to 100 contexts per page), offline.

    Does not change the current triage run. Use the returned exact run root,
    OG and domain with get_validation_candidate. Sequences stay in the file.
    """
    from asp_core.handoff import load, summary

    return summary(load(path), offset=offset, limit=limit)


@mcp.tool
def list_validation_members(
    path: str, run: str, og: str, domain: str, offset: int = 0, limit: int = 50
) -> dict:
    """Page saved cohort identities and selected/avoid status, without properties or sequences.

    Use get_validation_candidate for properties of one returned accession.
    """
    from asp_core.handoff import load, members

    return members(load(path), run, og, domain, offset=offset, limit=limit)


@mcp.tool
def get_validation_candidate(path: str, run: str, og: str, domain: str, accession: str) -> dict:
    """Saved domain/full-protein properties, background ranks and flags for one member.

    Reads the versioned cohort without AWS or recalculation, including selected,
    avoided and background members. Exact domain copies are preserved. This is
    saved validation evidence, not the current triage summary or a significance test.
    """
    from asp_core.handoff import candidate, load

    return candidate(load(path), run, og, domain, accession)


@mcp.tool
def reload(refetch: bool = False) -> dict:
    """Reload local sources and revalidate the S3 Tier-1 snapshot and latest run.

    Every reload checks remote revisions; unchanged bytes reuse the verified
    artifact cache. refetch is retained for compatibility and has the same effect.
    Failed access does not serve a stale snapshot.
    """
    requested = _requested_run()
    _FILE_CACHE.clear()
    _TIER1.clear()
    _LATEST_RUN.clear()
    data = _load_data()
    run = _metadata_run(data.get("metadata", {}))
    return {
        "reloaded": True,
        "refetched": requested.run_id if refetch and requested else None,
        "requested_run_id": requested.run_id if requested else None,
        "run_id": data.get("metadata", {}).get("run_id"),
        "run_context": run.to_dict() if run else None,
        "n_domains": len(data.get("triage", [])),
    }


if __name__ == "__main__":
    import sys

    if "--selftest" in sys.argv:
        # Exercise the loaders against the configured local source, no MCP loop.
        s = get_outlier_summary()
        print("metadata:", s["metadata"])
        print("n_domains:", s["n_domains"], "n_ogs:", s["n_orthogroups"])
        print("signature_counts:", json.dumps(s["signature_counts"]))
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
