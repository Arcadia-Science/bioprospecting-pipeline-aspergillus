"""Local figure gallery generator + S3 mirror.

`make figures` runs the figures notebook, which renders matplotlib figures for
every OG to `data/figures/` (the gallery's source) AND mirrors each PNG to the
run's S3 figures prefix for durable, shareable storage. It drops a single static
HTML gallery next to the local PNGs; `open data/figures/index.html` browses the
whole set with plain relative `<img>` paths — no credentials, nothing expires.

  * `mirror_figure_to_s3(local_path, uri)` — copy an already-rendered local PNG
    to its S3 (or local) URI via `bio_io.open_for_write` (atomic on S3 via the
    `.partial` rename).
  * `generate_gallery(...)` — build the static HTML index page over the local
    figure paths. Pure function over the path lists, easy to unit-test.
"""

from __future__ import annotations
import html
import json
import logging
import os
import re
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd
from asp_core import colors as _colors
from asp_core.features import PHYS_DRIVER_FEATURES as _PHYS_DRIVER_FEATURES
from asp_core.modality import MODALITY_ORDER, classify_signature
from asp_core.thresholds import (
    ATTR_SHARE_VMAX,
    DRIVER_ATTR_SHARE_THRESHOLD,
    Z_VMAX,
)
from asp_core.thresholds import (
    DRIVER_Z_THRESHOLD as _PHYS_DRIVER_Z_THRESHOLD,
)

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config

logger = logging.getLogger(__name__)


def mirror_figure_to_s3(local_path: Path, uri: str) -> None:
    """Copy an already-rendered local figure to `uri` so the run's S3 figures
    prefix carries a durable copy of every PNG. Atomic on S3 (writes to
    `<key>.partial` then renames; see `bio_io.open_for_write`). The local file
    stays the gallery's source — this mirrors, it does not move.

    No-op when ``ASP_NO_S3_MIRROR`` is set in the environment: the local
    figure-parity harness renders with this flag so a render can never
    overwrite the run's real S3 figures."""
    if os.environ.get("ASP_NO_S3_MIRROR"):
        return
    data = Path(local_path).read_bytes()
    with bio_io.open_for_write(uri, mode="wb") as fh:
        fh.write(data)


def _gallery_img_src(uri: str, *, output_dir: Path) -> tuple[str, str]:
    """Return `(url, label)` for an `<img>` tag: the figure's path made relative
    to the gallery HTML's directory."""
    # Resolve to absolute first so relative-input paths (e.g. cwd-relative
    # `data/figures/...`) round-trip cleanly through `relative_to` / `as_uri`.
    # `Path.relative_to` and `.as_uri` both require absolute input.
    p = Path(uri).resolve()
    try:
        url = p.relative_to(output_dir.resolve()).as_posix()
    except ValueError:
        # Different roots — fall back to absolute file:// URI.
        url = p.as_uri()
    return url, p.stem


def _safe_float(v) -> float | None:
    """Convert pandas/numpy scalar to JSON-safe float (None for NaN)."""
    if v is None:
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    if pd.isna(f):
        return None
    return f


def _safe_bool(v) -> bool:
    """Convert pandas/numpy scalar to bool (False for NaN/None).

    Plain `bool(nan)` returns True (truthy float), which would silently flag
    every row whose source cell was missing.
    """
    if v is None:
        return False
    try:
        if pd.isna(v):
            return False
    except (TypeError, ValueError):
        pass
    return bool(v)


def _safe_int(v, default: int = 0) -> int:
    """Convert pandas/numpy scalar to int (default for NaN/None).

    Plain `int(nan or 0)` raises because `nan or 0` evaluates to `nan`
    (truthy float) and `int(nan)` fails.
    """
    if v is None:
        return default
    try:
        if pd.isna(v):
            return default
    except (TypeError, ValueError):
        pass
    try:
        return int(v)
    except (TypeError, ValueError):
        return default


#: Default location of the human → Aspergillus ortholog TSV produced by the
#: AFDB ortholog-search step. The path is repo-root relative; pass an explicit
#: `human_orthologs_tsv` to `generate_gallery` to override.
_DEFAULT_HUMAN_ORTHOLOG_TSV = Path(
    "data/protein_structures/alphafold/afdb_check_output/"
    "human_ortholog_search/human_to_aspergillus_full.tsv"
)


def _load_human_orthologs(tsv_path: Path | None) -> dict[str, list[dict]]:
    """Read the human → Aspergillus ortholog TSV and return {og: [hits, ...]}.

    The TSV's `top_orthogroup` column carries an alignment-method suffix
    (e.g. `OG0001778_famsa`); we split on the first `_` to recover the
    canonical OG ID, so any suffix the producer adds works without code
    changes. Multiple human proteins can map to the same OG (paralog
    families) → each OG keeps a list sorted by `top_pident` descending.
    Missing fields fall back to empty strings / None.
    """
    if tsv_path is None or not tsv_path.exists():
        return {}
    try:
        df = pd.read_csv(tsv_path, sep="\t")
    except Exception as exc:  # noqa: BLE001
        logger.warning(
            "human ortholog TSV unreadable at %s (%s); skipping",
            tsv_path,
            type(exc).__name__,
            exc_info=True,
        )
        return {}
    out: dict[str, list[dict]] = {}
    for _, r in df.iterrows():
        raw_og = r.get("top_orthogroup")
        if not isinstance(raw_og, str) or not raw_og.startswith("OG"):
            continue
        # Strip the alignment-method suffix (e.g. `_famsa`).
        og = raw_og.split("_", 1)[0]
        gene_field = str(r.get("Gene Names", "")) if pd.notna(r.get("Gene Names")) else ""
        # UniProt `Gene Names` is space-separated; the FIRST symbol is the
        # primary name. Keep the rest in `all_genes` for the detail panel.
        primary_gene = gene_field.split()[0] if gene_field else ""
        out.setdefault(og, []).append(
            {
                "human_acc": str(r.get("human", "")) if pd.notna(r.get("human")) else "",
                "gene": primary_gene,
                "all_genes": gene_field,
                "protein_name": (
                    str(r.get("Protein names", "")) if pd.notna(r.get("Protein names")) else ""
                ),
                "pident": _safe_float(r.get("top_pident")),
                "qcov": _safe_float(r.get("top_qcov")),
                "tcov": _safe_float(r.get("top_tcov")),
                "confidence": (
                    str(r.get("confidence", "")) if pd.notna(r.get("confidence")) else ""
                ),
            }
        )
    for hits in out.values():
        hits.sort(key=lambda h: -(h["pident"] or 0))
    return out


def _load_domain_spans(
    triage_rows: list[dict],
    cfg,
) -> dict[tuple[str, str, str], dict[str, int | None]]:
    """Resolve scored copies' spans; a shared span exists only when they agree.

    Legacy rows without source labels are usable only when the manifest has one
    matching slice. An envelope spanning several copies is not a domain slice.
    """
    from aspergillus_bioutility.lib.domain_common import base_domain

    by_og: dict[str, list[dict]] = {}
    for row in triage_rows:
        if row.get("og") and row.get("domain") and row.get("accession"):
            by_og.setdefault(row["og"], []).append(row)
    out = {}
    for og, rows in by_og.items():
        try:
            with bio_io.open_for_read(paths.domain_manifest(og, cfg=cfg), mode="r") as fh:
                df = pd.read_csv(fh, sep="\t", comment="#")
        except FileNotFoundError:
            continue
        except Exception as exc:  # noqa: BLE001
            logger.warning(
                "domain manifest unreadable for %s (%s); spans omitted", og, type(exc).__name__
            )
            continue
        if df.empty or not {"accession", "domain_label", "start", "end"} <= set(df.columns):
            continue
        for col in ("start", "end"):
            df[col] = pd.to_numeric(df[col], errors="coerce")
        df = df.dropna(subset=["start", "end"]).copy()
        df["_base"] = df["domain_label"].astype(str).map(base_domain)
        for row in rows:
            dom, acc = str(row["domain"]), row["accession"]
            sub = df[(df["_base"] == dom) & (df["accession"].astype(str) == acc)]
            spans = []
            fields = {"domain_start": None, "domain_end": None}
            for modality in ("physchem", "patristic", "structural"):
                span = None
                if _safe_float(row.get(f"{modality}_z")) is not None:
                    label = row.get(f"{modality}_source_domain")
                    match = sub[sub["domain_label"] == label] if label else sub
                    # A base label from an old score is not evidence for which
                    # copy was scored; only an unambiguous manifest can fill it.
                    if match.empty and (not label or label == dom) and len(sub) == 1:
                        match = sub
                    unidentified_copy = label == dom and (
                        modality == "patristic"
                        or (modality == "physchem" and not row.get("physchem_source_protein_id"))
                    )
                    if len(match) == 1 and not (unidentified_copy and len(sub) > 1):
                        span = (int(match.iloc[0]["start"]), int(match.iloc[0]["end"]))
                    spans.append(span)
                fields[f"{modality}_domain_start"] = span[0] if span else None
                fields[f"{modality}_domain_end"] = span[1] if span else None
            if spans and spans[0] is not None and all(s == spans[0] for s in spans):
                fields["domain_start"], fields["domain_end"] = spans[0]
            elif not spans and len(sub) == 1:
                fields["domain_start"], fields["domain_end"] = (
                    int(sub.iloc[0]["start"]),
                    int(sub.iloc[0]["end"]),
                )
            out[(og, dom, acc)] = fields
    return out


def _load_phys_drivers(
    triage_rows: list[dict],
    cfg,
) -> dict[tuple[str, str, str], dict[str, dict[str, float]]]:
    """Per-(OG, base_domain, accession) physchem driver vectors, lazy-loaded from
    the per-domain outlier-analysis TSVs that `domain_properties` writes to S3.

    Returns `{(og, "domainN", accession): {"z": {prop: z}, "attr": {prop: attr}}}`
    for properties in `_PHYS_DRIVER_FEATURES`, carrying BOTH driver signals:

      * ``z``    — the univariate standardized deviation (marginal: "how unusual
                   is this one property"), from the `<feature>_z` columns.
      * ``attr`` — the SHAP IsolationForest attribution (multivariate: "how much
                   did the fitted forest use this property to isolate THIS member"),
                   from the `<feature>_attr` columns. Absent for runs predating the
                   attribution columns (renders as a hollow lower-left triangle).

    NOTE: reads `paths.domain_outlier_table` (the output of `run_outlier_analysis`),
    NOT `paths.domain_property_table` (the raw BioPython values). Reads each TSV
    once per unique (og, N) seen in the triage table — at gallery scale
    (≤ few thousand rows, ≤ hundreds of OG/domain pairs) that's a bounded
    number of small TSV reads. Missing files / parse errors are tolerated
    silently (a row whose vectors are absent renders as all-hollow circles).
    """
    # Lazy import — `lib.domain_properties` imports from this module's siblings
    # but not from `figures` itself, so a top-level import would be fine; doing
    # it here keeps `lib.figures` cheaper to import (e.g. from notebooks that
    # don't need the dashboard's physchem-driver enrichment).
    from aspergillus_bioutility.lib.domain_properties import parse_parent_protein_id

    needed: set[tuple[str, int]] = set()
    for r in triage_rows:
        og = r.get("og")
        dom = r.get("domain")
        if not og or not dom:
            continue
        m = re.match(r"^domain(\d+)$", str(dom))
        if not m:
            continue
        needed.add((og, int(m.group(1))))

    props = [p for p, _, _ in _PHYS_DRIVER_FEATURES]
    out: dict[tuple[str, str, str], dict[str, dict[str, float]]] = {}
    for og, d in sorted(needed):
        uri = paths.domain_outlier_table(og, d, cfg=cfg)
        try:
            with bio_io.open_for_read(uri, mode="r") as fh:
                df = pd.read_csv(fh, sep="\t")
        except FileNotFoundError:
            continue
        except Exception as exc:  # noqa: BLE001
            logger.warning(
                "physchem outlier TSV unreadable for %s domain%d (%s); "
                "drivers omitted for these rows",
                og,
                d,
                type(exc).__name__,
            )
            continue
        if df.empty or "protein_id" not in df.columns:
            continue
        dom_label = f"domain{d}"
        df["_accession"] = df["protein_id"].astype(str).map(parse_parent_protein_id)
        for triage_row in triage_rows:
            if triage_row.get("og") != og or triage_row.get("domain") != dom_label:
                continue
            acc = triage_row.get("accession")
            source_id = triage_row.get("physchem_source_protein_id")
            matches = (
                df[df["protein_id"] == source_id] if source_id else df[df["_accession"] == acc]
            )
            if len(matches) != 1:
                continue  # Legacy copy ambiguity cannot identify the score's drivers.
            row = matches.iloc[0]
            z_vec: dict[str, float] = {}
            attr_vec: dict[str, float] = {}
            for prop in props:
                zc, ac = f"{prop}_z", f"{prop}_attr"
                if zc in df.columns and pd.notna(row[zc]):
                    z_vec[prop] = float(row[zc])
                if ac in df.columns and pd.notna(row[ac]):
                    attr_vec[prop] = float(row[ac])
            if z_vec or attr_vec:
                out[(og, dom_label, acc)] = {"z": z_vec, "attr": attr_vec}
    return out


def reconcile_run_id_with_gallery_meta(cfg):
    """Reconcile ``cfg.run_id`` with the run recorded by the last figures render.

    ``load_config()`` resolves ``run_id`` from the YAML / the sticky
    ``pipeline.lock``, which can point at a DIFFERENT run than the figures/triage
    data currently on disk — e.g. a Nextflow ``domain_only`` render layered over
    an older full run's leftover ``summaries/pipeline.lock``. The gallery meta
    sidecar (``outlier_summary.meta.json``) records the run_id of whoever last
    rendered the data on disk, so it is the authoritative anchor for which S3
    driver tables (``paths.domain_outlier_table``) match the displayed rows.
    Using the wrong run_id silently reads a different run's tables (or a run
    predating the ``*_attr`` columns), so the physchem-driver squares come up
    empty even though the data exists.

    Returns ``(cfg, note)``: when the meta records a different run_id, a cfg
    pointing at it (with ``s3_prefix`` re-resolved to match) plus a human-readable
    warning string; otherwise the original cfg and ``None``. A missing or
    unreadable meta sidecar is a silent no-op (returns the cfg unchanged).
    """
    from dataclasses import replace

    meta_path = paths.figure_gallery_local(cfg=cfg).parent / "outlier_summary.meta.json"
    if not meta_path.exists():
        return cfg, None
    try:
        meta_run = json.loads(meta_path.read_text()).get("run_id")
    except (OSError, ValueError):
        return cfg, None
    if not meta_run or meta_run == cfg.run_id:
        return cfg, None
    note = (
        f"config run_id={cfg.run_id!r} (from pipeline.lock/YAML) differs from the "
        f"last render's meta run_id={meta_run!r}; rendering against {meta_run!r} to "
        f"match the figures/triage data on disk (set ASPERGILLUS_OVERRIDE_RUN_ID to "
        f"force a specific run)."
    )
    cfg = replace(cfg, run_id=meta_run, s3_prefix=cfg.s3_prefix.replace(cfg.run_id, meta_run))
    return cfg, note


_COPY_SOURCE_FIELDS = tuple(
    f"{modality}_{suffix}"
    for modality in ("physchem", "patristic", "structural")
    for suffix in ("source_domain", "rescaled_source_domain")
) + ("physchem_source_protein_id", "physchem_rescaled_source_protein_id")
_COPY_SPAN_FIELDS = tuple(
    f"{modality}_domain_{end}"
    for modality in ("physchem", "patristic", "structural")
    for end in ("start", "end")
)


def _load_triage_rows(triage_csv_path: Path | None) -> list[dict]:
    """Read `cross_modality.csv` and return a list of JSON-ready dicts.

    Returns an empty list if the file is missing — the gallery still renders,
    just without the searchable candidate table.
    """
    if triage_csv_path is None or not triage_csv_path.exists():
        return []
    try:
        df = pd.read_csv(triage_csv_path)
    except Exception as exc:  # noqa: BLE001
        logger.warning(
            "triage CSV unreadable at %s (%s); table will be empty",
            triage_csv_path,
            type(exc).__name__,
            exc_info=True,
        )
        return []

    def _safe_str(val) -> str:
        # `str(NaN)` returns "nan" (truthy), so `str(val) or ""` doesn't
        # catch NaN-valued IDs. Use pd.isna so missing IDs render as "".
        return "" if pd.isna(val) else str(val)

    rows: list[dict] = []
    for _, r in df.iterrows():
        rows.append(
            {
                "og": _safe_str(r.get("orthogroup")),
                "domain": _safe_str(r.get("domain")),
                "accession": _safe_str(r.get("accession")),
                **{field: _safe_str(r.get(field)) for field in _COPY_SOURCE_FIELDS},
                "gene": (str(r.get("gene_primary", "")) or "")
                if pd.notna(r.get("gene_primary"))
                else "",
                "protein_name": (str(r.get("protein_name", "")) or "")
                if pd.notna(r.get("protein_name"))
                else "",
                "organism": (str(r.get("organism", "")) or "")
                if pd.notna(r.get("organism"))
                else "",
                "physchem_z": _safe_float(r.get("physchem_z")),
                "patristic_z": _safe_float(r.get("patristic_z")),
                "structural_z": _safe_float(r.get("structural_z")),
                "is_physchem_outlier": _safe_bool(r.get("is_physchem_outlier", False)),
                "is_patristic_outlier": _safe_bool(r.get("is_patristic_outlier", False)),
                "is_structural_outlier": _safe_bool(r.get("is_structural_outlier", False)),
                # Heuristic BH flags + q-values (BH across the whole modality).
                # `_safe_bool` returns False for NaN; backward-compat with
                # cross_modality CSVs from before the FDR machinery was added.
                "is_physchem_outlier_fdr": _safe_bool(r.get("is_physchem_outlier_fdr", False)),
                "is_patristic_outlier_fdr": _safe_bool(r.get("is_patristic_outlier_fdr", False)),
                "is_structural_outlier_fdr": _safe_bool(r.get("is_structural_outlier_fdr", False)),
                "physchem_q": _safe_float(r.get("physchem_q")),
                "patristic_q": _safe_float(r.get("patristic_q")),
                "structural_q": _safe_float(r.get("structural_q")),
                "n_mod": _safe_int(r.get("n_modalities_flagging")),
                "n_mod_fdr": _safe_int(r.get("n_modalities_flagging_fdr")),
                "max_z": _safe_float(r.get("max_z")),
                "min_q": _safe_float(r.get("min_q")),
                # The additive scoring layers — see `triage.cross_modality`.
                # Emitted ALONGSIDE max_z / min_q, which keep their meaning and
                # their place in the default ordering.
                "max_z_rescaled": _safe_float(r.get("max_z_rescaled")),
                "max_effect_pct": _safe_float(r.get("max_effect_pct")),
                **{
                    f"{m}_effect": _safe_float(r.get(f"{m}_effect"))
                    for m in ("physchem", "patristic", "structural")
                },
                # Cross-domain context (from lib.triage.annotate_sibling_domains):
                # does this protein have OTHER flagged domains, same/different modality?
                "sibling_flagged": _safe_bool(r.get("sibling_flagged", False)),
                "sibling_same_modalities": _safe_str(r.get("sibling_same_modalities")),
                "sibling_diff_modalities": _safe_str(r.get("sibling_diff_modalities")),
                "protein_domain_signature": _safe_str(r.get("protein_domain_signature")),
            }
        )
    return rows


_PER_DOMAIN_RE = re.compile(r"^(domain\d+)(?:_(.+))?$")


def _resolve_fig(uri: str, *, output_dir: Path) -> dict:
    """Turn a local figure path into a `{url, label, og, domain, fig_kind}` dict.

    Per-domain figures follow `<OG>_domain<N>[_<rest>].png` — the trailing
    digit is mandatory. Without that requirement, OG-wide figures like
    `<OG>_domain_outlier_pca.png` would be mis-tagged as belonging to a
    bogus `domain="domain"` and get shunted into the detail panel's
    collapsed "Other figures" section.
    """
    url, label = _gallery_img_src(uri, output_dir=output_dir)
    fig_kind = ""
    og = ""
    domain = ""
    # Filename convention: `<OG>_<rest>.png`. Most per-OG figures follow this.
    stem = label
    if "_" in stem:
        og_candidate = stem.split("_", 1)[0]
        if og_candidate.startswith("OG"):
            og = og_candidate
            tail = stem.split("_", 1)[1]
            m = _PER_DOMAIN_RE.match(tail)
            if m:
                domain = m.group(1)
                fig_kind = m.group(2) or ""
            else:
                fig_kind = tail
    return {
        "url": url,
        "label": label,
        "og": og,
        "domain": domain,
        "fig_kind": fig_kind,
    }


# Embedded HTML template. The `{...}` placeholders are interpolated via
# str.format AT THE END of generate_gallery, so JS/CSS curly braces are
# escaped as `{{ }}` throughout.
def _gallery_arcadia_css() -> str:
    """Arcadia-brand override for the gallery chrome, injected at the end of the
    page <style> when FIGURE_STYLE=arcadia — overrides the :root vars + fonts so
    the gallery PAGE (not just the plot PNGs) matches the Arcadia palette /
    arcadiascience.com. Uses the Atkinson font-family stack rather than embedding
    (the gallery already loads external DataTables CSS and the fonts are
    installed locally). Returns "" for the default style, leaving the
    gallery unchanged (fully revertible)."""
    return (
        ":root{"
        "--bg:#FFFFFF;--fg:#09090A;--muted:#8F8885;--border:#EBEDE8;"
        "--accent:#3B9886;--accent-dark:#2B7566;"
        "--warn-bg:#F5E4BE;--warn-border:#F7B846;"
        "--hi-2:#FFE0D2;--hi-3:#F8C5C1;--row-hover:#F5F7F6;}"
        "body{font-family:'Atkinson Hyperlegible Next','Atkinson Hyperlegible',"
        "-apple-system,BlinkMacSystemFont,'Segoe UI',sans-serif;}"
        "code,kbd,pre{font-family:'Atkinson Hyperlegible Mono',ui-monospace,Menlo,monospace;}"
    )


_GALLERY_TEMPLATE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>{title}</title>
<link rel="stylesheet" href="https://cdn.datatables.net/1.13.7/css/jquery.dataTables.min.css">
<style>
:root {{
    --bg: #ffffff;
    --fg: #1a1a1a;
    --muted: #6b7280;
    --border: #e5e7eb;
    --accent: #2563eb;
    --accent-dark: #1e40af;
    --warn-bg: #fef3c7;
    --warn-border: #f59e0b;
    --hi-2: #fde68a;
    --hi-3: #fecaca;
    --row-hover: #f9fafb;
}}
* {{ box-sizing: border-box; }}
body {{
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", system-ui, sans-serif;
    color: var(--fg);
    background: var(--bg);
    margin: 0;
    padding: 0;
    line-height: 1.5;
    font-size: 14px;
}}
header {{
    position: sticky;
    top: 0;
    background: var(--bg);
    border-bottom: 1px solid var(--border);
    padding: 14px 24px;
    z-index: 20;
    box-shadow: 0 1px 3px rgba(0,0,0,0.04);
}}
header h1 {{ margin: 0 0 4px 0; font-size: 18px; font-weight: 600; }}
header .meta {{ color: var(--muted); font-size: 12px; }}
header .meta code {{ background: #f3f4f6; padding: 1px 5px; border-radius: 3px; font-size: 11px; }}
.filter-bar {{ margin-top: 10px; display: flex; gap: 6px; flex-wrap: wrap; align-items: center; }}
.filter-bar > strong {{ font-size: 12px; color: var(--muted); margin-right: 4px; }}
.chip {{
    border: 1px solid var(--border);
    background: #f9fafb;
    padding: 4px 12px;
    border-radius: 16px;
    font-size: 12px;
    cursor: pointer;
    user-select: none;
    transition: background 120ms, color 120ms;
    font-family: inherit;
}}
.chip:hover {{ background: #f3f4f6; }}
.chip.active {{ background: var(--accent); color: #fff; border-color: var(--accent); }}
.chip.active:hover {{ background: var(--accent-dark); }}
main {{ padding: 20px 24px 60px; max-width: 1600px; margin: 0 auto; }}
section {{ margin-bottom: 28px; }}
section h2 {{ font-size: 15px; font-weight: 600; margin: 0 0 10px 0; color: #374151; }}
section .hint {{ font-size: 12px; color: var(--muted); margin: -4px 0 12px 0; }}
.aggregate-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(320px, 1fr)); gap: 10px; }}
.aggregate-grid figure, .og-grid figure {{ margin: 0; cursor: pointer; }}
.aggregate-grid img, .og-grid img {{
    width: 100%; height: auto; display: block;
    border: 1px solid var(--border); border-radius: 4px;
    transition: border-color 120ms;
}}
.aggregate-grid figure:hover img, .og-grid figure:hover img {{ border-color: var(--accent); }}
.aggregate-grid figcaption, .og-grid figcaption {{
    color: var(--muted); font-size: 11px; padding: 4px 2px;
    word-break: break-word; font-family: ui-monospace, monospace;
}}
table.dataTable {{ width: 100% !important; font-size: 13px; border-collapse: collapse; }}
table.dataTable thead th {{ font-weight: 600; background: #f9fafb; }}
table.dataTable tbody tr {{ cursor: pointer; }}
table.dataTable tbody tr:hover td {{ background: var(--row-hover); }}
table.dataTable tbody td.num {{ text-align: right; font-variant-numeric: tabular-nums; font-family: ui-monospace, monospace; }}
table.dataTable tbody td.acc {{ font-family: ui-monospace, monospace; font-size: 12px; }}
a.og-link {{ color: var(--accent); text-decoration: none; font-family: ui-monospace, monospace; }}
a.og-link:hover {{ text-decoration: underline; }}
a.og-link::after {{ content: " ↓"; font-size: 10px; opacity: 0.5; }}
.outlier-row td {{ background: var(--hi-2) !important; }}
.three-mod-row td {{ background: var(--hi-3) !important; font-weight: 500; }}
.sparkline {{ display: inline-flex; gap: 2px; align-items: center; vertical-align: middle; }}
.spark-cell {{ width: 13px; height: 13px; border-radius: 2px; display: inline-block; }}
/* Significant-modality outlier: black outline. `outline` (not `border`) so the
 * cell's pixel size doesn't change — keeps the row vertical rhythm consistent
 * and makes "above threshold" visually obvious vs. "near-significant". */
/* Outline encodes WHICH test fired:
 *   .z-only    red    — z >= 3.5 but BH q > 0.05 (fixed-threshold flag only)
 *   .q-only    blue   — BH q <= 0.05 but z < 3.5 (FDR-only)
 *   .both      purple — both fired (the strong signal; "gold tier")
 *   (neither)         — no outline
 * Same scheme used for tree-tip rings in cell 22 of make_figures.ipynb. */
.spark-cell.z-only {{ outline: 2px solid #d62728; outline-offset: 0; }}   /* red */
.spark-cell.q-only {{ outline: 2px solid #1f77b4; outline-offset: 0; }}   /* blue */
.spark-cell.both   {{ outline: 2px solid #7e2eb1; outline-offset: 0; }}   /* purple */
/* Legacy class name kept for older HTML snapshots — same as `.both`. */
.spark-cell.outlier {{ outline: 2px solid #7e2eb1; outline-offset: 0; }}
.spark-cell.nan {{ background: #e5e7eb; }}
/* Diagonally-split physchem-driver cell: TOP-RIGHT triangle = univariate z
 * (marginal deviation), BOTTOM-LEFT triangle = IsolationForest SHAP attribution
 * (what the forest actually keyed on). Both triangles fill CONTINUOUSLY with the
 * magnitude of their signal; a small dot marks a triangle whose signal crosses
 * the "driver" threshold (|z| >= 2 top-right, attribution share >= 15% bottom-
 * left). A thin diagonal divider separates them so an all-hollow cell still reads
 * as "split", not "one empty square". */
.drv-cell {{ position: relative; width: 13px; height: 13px; border-radius: 2px;
    display: inline-block; overflow: hidden; outline: 1px solid var(--muted);
    outline-offset: -1px; }}
.drv-cell .tri {{ position: absolute; inset: 0; }}
.drv-cell .tri-tr {{ clip-path: polygon(0 0, 100% 0, 100% 100%); }}   /* top-right = z */
.drv-cell .tri-bl {{ clip-path: polygon(0 0, 100% 100%, 0 100%); }}   /* bottom-left = attr */
.drv-cell .diag {{ position: absolute; inset: 0; background: linear-gradient(
    to top right, transparent calc(50% - 0.5px), var(--muted) calc(50% - 0.5px),
    var(--muted) calc(50% + 0.5px), transparent calc(50% + 0.5px)); opacity: .5; }}
/* Threshold markers: white dot + dark ring so it reads on any fill hue AND on the
 * near-transparent faint fills, centred in each triangle's centroid. */
.drv-cell .drv-dot {{ position: absolute; width: 3px; height: 3px; border-radius: 50%;
    background: #fff; box-shadow: 0 0 0 0.5px rgba(0,0,0,.6); }}
.drv-cell .dot-tr {{ top: 3px; right: 3px; }}       /* |z| >= 2 */
.drv-cell .dot-bl {{ bottom: 3px; left: 3px; }}     /* attribution share >= 15% */
.note {{
    background: var(--warn-bg); border: 1px solid var(--warn-border);
    padding: 10px 14px; border-radius: 4px; margin: 0 0 16px 0; font-size: 13px;
}}
details.og-section {{
    border: 1px solid var(--border); border-radius: 4px;
    padding: 8px 12px; margin: 4px 0; background: #fff;
}}
details.og-section[open] {{ background: #fafafa; }}
details.og-section summary {{
    cursor: pointer; padding: 4px 0; font-weight: 500; user-select: none;
    font-family: ui-monospace, monospace; font-size: 13px;
}}
details.og-section summary::-webkit-details-marker {{ display: none; }}
details.og-section summary::before {{ content: "▸ "; color: var(--muted); }}
details.og-section[open] summary::before {{ content: "▾ "; }}
.og-grid {{ display: grid; grid-template-columns: repeat(auto-fill, minmax(380px, 1fr)); gap: 8px; margin-top: 10px; }}
.lightbox {{
    display: none; position: fixed; top: 0; left: 0;
    width: 100vw; height: 100vh; background: rgba(0,0,0,0.88);
    z-index: 100; padding: 24px; align-items: center; justify-content: center;
}}
.lightbox.open {{ display: flex; }}
.lightbox img {{ max-width: 100%; max-height: 100%; }}
.lightbox .close, .detail-panel .close {{
    position: absolute; cursor: pointer; user-select: none;
    color: #fff; font-size: 36px; line-height: 1; font-weight: 200;
    background: rgba(0,0,0,0.4); border-radius: 50%;
    width: 40px; height: 40px; display: flex; align-items: center; justify-content: center;
}}
.lightbox .close {{ top: 12px; right: 16px; }}
.detail-panel {{
    position: fixed; top: 80px; right: 16px;
    width: 460px; max-height: calc(100vh - 100px); overflow-y: auto;
    background: #fff; border: 1px solid var(--border); border-radius: 8px;
    box-shadow: 0 8px 30px rgba(0,0,0,0.18); padding: 16px;
    z-index: 50; display: none;
}}
.detail-panel.open {{ display: block; }}
.detail-panel .close {{
    position: relative; top: 0; right: 0; float: right;
    color: var(--muted); font-size: 20px; background: transparent;
    width: 24px; height: 24px;
}}
.detail-panel h3 {{ margin: 0 0 4px 0; font-size: 14px; font-weight: 600; font-family: ui-monospace, monospace; }}
.detail-panel .panel-meta {{ font-size: 11px; color: var(--muted); margin: 0 0 12px 0; font-family: ui-monospace, monospace; }}
.detail-panel .panel-meta strong {{ color: var(--fg); font-weight: 600; }}
.detail-panel .z-summary {{ display: flex; gap: 12px; margin: 8px 0 12px 0; padding: 8px 10px; background: #f9fafb; border-radius: 4px; font-size: 12px; }}
.detail-panel .z-summary .z-item {{ display: flex; align-items: center; gap: 6px; }}
.detail-panel .z-summary .spark-cell {{ width: 16px; height: 16px; }}
.detail-panel .caption {{ font-size: 11px; color: var(--muted); margin: 8px 0 2px 0; font-family: ui-monospace, monospace; }}
.detail-panel img {{ width: 100%; height: auto; border: 1px solid var(--border); border-radius: 4px; cursor: pointer; }}
.empty-state {{ text-align: center; color: var(--muted); padding: 40px; font-style: italic; }}
.dataTables_filter input {{ padding: 4px 8px; border: 1px solid var(--border); border-radius: 4px; font-size: 13px; min-width: 280px; }}
.dataTables_paginate .paginate_button {{ padding: 4px 8px !important; margin: 0 2px !important; }}
.dataTables_info, .dataTables_length {{ font-size: 12px; color: var(--muted); }}
{style_css}
</style>
</head>
<body>

<header>
    <h1>{title}</h1>
    <p class="meta">{meta}</p>
    <p class="meta">These scores are uncalibrated; q ≤ 0.05 does not establish 5% FDR. Modality agreement is descriptive.</p>
    <div class="filter-bar">
        <strong>Heuristic BH filter (modalities at q ≤ 0.05):</strong>
        <button class="chip active" data-filter="all">All</button>
        <button class="chip" data-filter="3">3-of-3</button>
        <button class="chip" data-filter="2">2-of-3</button>
        <button class="chip" data-filter="1">1-of-3</button>
        <button class="chip" data-filter="0">0</button>
        <span style="margin-left:16px;font-size:11px;color:var(--muted)">
            sparkline outline:
            <span style="display:inline-block;width:11px;height:11px;border-radius:2px;background:#fff;outline:2px solid #d62728;vertical-align:middle"></span>
            z-only ·
            <span style="display:inline-block;width:11px;height:11px;border-radius:2px;background:#fff;outline:2px solid #1f77b4;vertical-align:middle"></span>
            q-only ·
            <span style="display:inline-block;width:11px;height:11px;border-radius:2px;background:#fff;outline:2px solid #7e2eb1;vertical-align:middle"></span>
            both
        </span>
    </div>
</header>

<main>
{summary_section}
{triage_section}
{per_og_section}
</main>

<div id="detail-panel" class="detail-panel">
    <span class="close" onclick="closeDetail()">×</span>
    <div id="detail-content"></div>
</div>

<div id="lightbox" class="lightbox" onclick="if(event.target===this)closeLightbox()">
    <span class="close" onclick="closeLightbox()">×</span>
    <img id="lightbox-img">
</div>

<script id="gallery-data" type="application/json">{json_data}</script>
<script id="gallery-constants" type="application/json">{constants_json}</script>

<script src="https://code.jquery.com/jquery-3.7.1.min.js"></script>
<script src="https://cdn.datatables.net/1.13.7/js/jquery.dataTables.min.js"></script>

<script>
const DATA = JSON.parse(document.getElementById('gallery-data').textContent);
const CONST = JSON.parse(document.getElementById('gallery-constants').textContent);

// ---------- Triage-table column layout ----------
// Column order MUST match the row array assembled below in tableData.map().
// Centralizing the indices here makes adding/removing columns a one-line
// change instead of hunting through targets/order/createdRow/chip-filter.
const COL = {{
    OG:              0,
    DOMAIN:          1,
    ACCESSION:       2,
    DOMAIN_SPAN:     3,
    GENE:            4,
    PROTEIN_NAME:    5,
    ORGANISM:        6,
    HUMAN_GENE:      7,
    PATRISTIC_Z:     8,
    PHYSCHEM_Z:      9,
    STRUCTURAL_Z:   10,
    N_MOD:          11,
    N_MOD_FDR:      12,
    MAX_Z:          13,
    MIN_Q:          14,
    MAX_Z_RESCALED: 15,
    EFFECT_PCT:     16,
    SPARKLINE:      17,
    PHYS_DRIVERS:   18,
    FLAGS_INDEX:    19,  // hidden — searchable text index of modality flags
}};
const NUMERIC_COLS = [
    COL.PATRISTIC_Z, COL.PHYSCHEM_Z, COL.STRUCTURAL_Z,
    COL.N_MOD, COL.N_MOD_FDR, COL.MAX_Z, COL.MIN_Q,
    COL.MAX_Z_RESCALED, COL.EFFECT_PCT,
];

// Physchem driver features — display order, short label, hover tooltip.
// Must match `_PHYS_DRIVER_FEATURES` on the Python side so reader-learned
// "first dot = charge" actually holds across every row.
// Physchem-driver display constants, from asp-core via the gallery-constants
// script (features/thresholds/vmax/colours) — one source, no transcription.
const PHYS_DRIVER_FEATURES = CONST.features;
const PHYS_DRIVER_Z_THRESHOLD = CONST.zThreshold;
const PHYS_DRIVER_ATTR_SHARE_THRESHOLD = CONST.attrShareThreshold;
const ATTR_SHARE_VMAX = CONST.attrShareVmax;
const Z_VMAX = CONST.zVmax;
function zColor(z) {{
    if (z === null || z === undefined || isNaN(z)) return null;
    const intensity = Math.min(1, Math.abs(z) / Z_VMAX);
    const alpha = 0.25 + 0.75 * intensity;
    if (z >= 0) return `rgba(${{CONST.colors.zPos}}, ${{alpha}})`;
    return `rgba(${{CONST.colors.zNeg}}, ${{alpha}})`;
}}
function zCell(z, isZFlag, isQFlag, qValue) {{
    if (z === null || z === undefined || isNaN(z)) {{
        return '<span class="spark-cell nan" title="n/a"></span>';
    }}
    // Outline color encodes which test(s) flagged this cell:
    //   red    z-only  (z ≥ 3.5 but q > 0.05)
    //   blue   q-only  (q ≤ 0.05 but z < 3.5)
    //   purple both    (the "gold tier" signal)
    let cls = "spark-cell";
    if (isZFlag && isQFlag) cls = "spark-cell both";
    else if (isZFlag)       cls = "spark-cell z-only";
    else if (isQFlag)       cls = "spark-cell q-only";
    let tip = `z=${{z.toFixed(2)}}`;
    if (qValue !== null && qValue !== undefined && !isNaN(qValue)) {{
        tip += `  q=${{qValue.toExponential(2)}}`;
    }}
    if (isZFlag && isQFlag) tip += "  [z+q]";
    else if (isZFlag)       tip += "  [z-only]";
    else if (isQFlag)       tip += "  [q-only]";
    return `<span class="${{cls}}" style="background:${{zColor(z)}}" title="${{tip}}"></span>`;
}}
function sparkline(row) {{
    // Same modality order as the multi-modality tree: patristic (closest to
    // tree) → physchem (middle) → structural (closest to label). Outline
    // color per cell follows the (z, q) combination above.
    return `<span class="sparkline">` +
        zCell(row.patristic_z,  row.is_patristic_outlier,  row.is_patristic_outlier_fdr,  row.patristic_q) +
        zCell(row.physchem_z,   row.is_physchem_outlier,   row.is_physchem_outlier_fdr,   row.physchem_q) +
        zCell(row.structural_z, row.is_structural_outlier, row.is_structural_outlier_fdr, row.structural_q) +
        `</span>`;
}}

// Fill colour for the marginal-z (top-right) triangle: continuous — red if higher
// than the length-matched bulk, blue if lower, alpha scaling with |z|. Filled for
// any non-null z (however small); the |z|>=2 crossing is marked by a dot, not the
// fill. Transparent only when z is missing.
function zTriFill(z) {{
    if (z === null || z === undefined || isNaN(z)) return "transparent";
    const a = CONST.colors.zAlpha[0] + CONST.colors.zAlpha[1] * Math.min(1, Math.abs(z) / Z_VMAX);
    if (z >= 0) return `rgba(${{CONST.colors.zPos}}, ${{a}})`;
    return `rgba(${{CONST.colors.zNeg}}, ${{a}})`;
}}
// Fill colour for the iForest-attribution (bottom-left) triangle: a GREYSCALE
// intensity carrying MAGNITUDE only — fills for ANY feature the forest keyed on
// (positive toward-outlier share), darker with a larger share. Direction lives on
// the z (top-right) triangle alone; the bottom-left deliberately does NOT repeat
// it. The share>=15% crossing is marked by a dot, not the fill. Transparent only
// when the feature carries no positive attribution. (z is unused, kept for a
// stable call signature.)
function attrTriFill(share, z) {{
    if (share === null || share === undefined || isNaN(share) || share <= 0) {{
        return "transparent";
    }}
    const a = CONST.colors.attrAlpha[0] + CONST.colors.attrAlpha[1] * Math.min(1, share / ATTR_SHARE_VMAX);
    return `rgba(${{CONST.colors.attrGrey}}, ${{a}})`;  // greyscale intensity = attribution magnitude
}}
// Normalise an attribution vector to each feature's share of the POSITIVE
// (toward-outlier) mass — mirrors `figures.phys_attr_share` on the Python side.
function attrShares(attrObj) {{
    const out = {{}};
    if (!attrObj) return out;
    let total = 0;
    for (const k in attrObj) {{
        const v = attrObj[k];
        if (v !== null && v !== undefined && !isNaN(v) && v > 0) total += v;
    }}
    if (total <= 0) return out;
    for (const k in attrObj) {{
        const v = attrObj[k];
        if (v !== null && v !== undefined && !isNaN(v) && v > 0) out[k] = v / total;
    }}
    return out;
}}
// One diagonally-split square per outlier-detector feature (PHYS_DRIVER_FEATURES
// order): TOP-RIGHT = univariate z (marginal), BOTTOM-LEFT = iForest attribution
// share (what the forest keyed on). Both fill continuously (see the fill helpers
// above); a dot marks a triangle whose signal crosses the driver threshold
// (|z|>=2 top-right, share>=15% bottom-left).
function driverCell(prop, tip, z, share) {{
    const zStr = (z === null || z === undefined || isNaN(z)) ? "n/a"
        : z.toFixed(2) + (z > 0 ? " ↑" : (z < 0 ? " ↓" : ""));
    const shStr = (share === null || share === undefined || isNaN(share)) ? "n/a"
        : (share * 100).toFixed(0) + "%";
    const title = `${{tip}} — marginal z=${{zStr}}; iForest ${{shStr}} of outlier signal`;
    const zDot = (z !== null && z !== undefined && !isNaN(z) && Math.abs(z) >= PHYS_DRIVER_Z_THRESHOLD)
        ? '<span class="drv-dot dot-tr"></span>' : '';
    const shDot = (share !== null && share !== undefined && !isNaN(share) && share >= PHYS_DRIVER_ATTR_SHARE_THRESHOLD)
        ? '<span class="drv-dot dot-bl"></span>' : '';
    return `<span class="drv-cell" title="${{title}}">`
        + `<span class="tri tri-tr" style="background:${{zTriFill(z)}}"></span>`
        + `<span class="tri tri-bl" style="background:${{attrTriFill(share, z)}}"></span>`
        + `<span class="diag"></span>${{zDot}}${{shDot}}</span>`;
}}
function driverSparkline(row) {{
    const z = row.phys_drivers || {{}};
    const shares = attrShares(row.phys_drivers_attr);
    const cells = PHYS_DRIVER_FEATURES.map(
        ([prop, , tip]) => driverCell(prop, tip, z[prop], shares[prop])
    ).join("");
    return `<span class="sparkline">` + cells + `</span>`;
}}
function fmtQ(q) {{
    if (q === null || q === undefined || isNaN(q)) return '—';
    if (q < 1e-3) return q.toExponential(1);
    return q.toFixed(3);
}}
function fmtZ(z) {{
    if (z === null || z === undefined || isNaN(z)) return '—';
    return z.toFixed(2);
}}
// The raw difference from the family median, in that modality's own units (TM,
// substitutions/site, isolation-forest score) — hence no unit suffix. It answers
// "by how much?", which z cannot: a z of 400 in a tightly conserved family and a
// z of 4 in a loose one can describe the same physical difference.
function fmtEffect(e) {{
    if (e === null || e === undefined || isNaN(e)) return '—';
    return Math.abs(e) < 0.01 ? e.toExponential(1) : e.toFixed(3);
}}
// The within-modality percentile of that difference. Shown as a percentile
// because the three modalities measure in different units, so a single column of
// raw effects would not be comparable down the page.
function fmtPct(p) {{
    if (p === null || p === undefined || isNaN(p)) return '—';
    return (100 * p).toFixed(1);
}}
function fmtSpan(start, end) {{
    if (start === null || start === undefined || end === null || end === undefined) {{
        return '';
    }}
    // En-dash separator + length in parens makes the size of the domain
    // visible at a glance (vs. just the residue range).
    return `${{start}}–${{end}} (${{end - start + 1}} aa)`;
}}

// ---------- DataTable init ----------
let dt = null;
$(document).ready(function() {{
    if (DATA.triage.length === 0) {{
        $('#triage-section').remove();
    }} else {{
        // Per-OG human ortholog summary for the table cell. Detail panel
        // shows the full list (with the verbose human protein names); the
        // table just shows the top-hit gene with a "+N" badge when paralogs
        // exist, since the full human protein name was usually >60 chars
        // and made the row too tall.
        function humanGeneCell(og) {{
            const hits = DATA.human_orthologs && DATA.human_orthologs[og];
            if (!hits || hits.length === 0) return "";
            const top = hits[0];
            const moreCount = hits.length - 1;
            return (top.gene || "") + (moreCount > 0 ? ` +${{moreCount}}` : "");
        }}
        const tableData = DATA.triage.map(r => {{
            return [
                r.og, r.domain, r.accession,
                fmtSpan(r.domain_start, r.domain_end),
                r.gene, r.protein_name, r.organism,
                humanGeneCell(r.og),
                fmtZ(r.patristic_z), fmtZ(r.physchem_z), fmtZ(r.structural_z),
                r.n_mod, r.n_mod_fdr, fmtZ(r.max_z), fmtQ(r.min_q),
                r.max_z_rescaled, r.max_effect_pct,
                sparkline(r), driverSparkline(r),
                // Hidden field for filtering — searchable index of the modalities flagged.
                (r.is_physchem_outlier ? 'physchem ' : '') +
                (r.is_patristic_outlier ? 'patristic ' : '') +
                (r.is_structural_outlier ? 'structural ' : '')
            ];
        }});
        dt = $('#triage-table').DataTable({{
            data: tableData,
            pageLength: 25,
            lengthMenu: [10, 25, 50, 100, 250],
            // Default sort: n_mod_fdr desc (most BH flags first),
            // then n_mod desc (z-threshold tiebreaker), then max_z desc.
            order: [[COL.N_MOD_FDR, 'desc'], [COL.N_MOD, 'desc'], [COL.MAX_Z, 'desc']],
            columnDefs: [
                // Make the OG cell a link that scrolls to + opens that OG's
                // per-OG section. Raw string is preserved for sort/search;
                // only the rendered display is wrapped.
                {{ targets: [COL.OG], render: function(data, type) {{
                    if (type === 'display') {{
                        return `<a class="og-link" href="#og-${{data}}" onclick="return openOgSection(event, '${{data}}')">${{data}}</a>`;
                    }}
                    return data;
                }} }},
                {{ targets: [COL.ACCESSION], className: 'acc' }},
                // Searchable text columns: OG / domain / accession / gene /
                // protein name / organism / human gene / human protein /
                // hidden modality-flags index. Numeric + sparkline columns
                // are sortable but NOT searchable — otherwise typing e.g. "3"
                // matched every z-score row, drowning out name hits.
                {{ targets: NUMERIC_COLS, className: 'num', searchable: false }},
                // Sort the original numbers; rounding is for display only.
                {{ targets: [COL.MAX_Z_RESCALED], type: 'num', render: function(data, type) {{
                    return type === 'display' ? fmtZ(data) : data;
                }} }},
                {{ targets: [COL.EFFECT_PCT], type: 'num', render: function(data, type) {{
                    return type === 'display' ? fmtPct(data) : data;
                }} }},
                {{ targets: [COL.SPARKLINE, COL.PHYS_DRIVERS], orderable: false, searchable: false }},
                // Domain-span cell — monospace, searchable (so the user can
                // type a start residue), but NOT orderable; the display
                // string "234–512 (279 aa)" would sort alphanumerically and
                // put "1000–…" before "234–…".
                {{ targets: [COL.DOMAIN_SPAN], className: 'acc', orderable: false }},
                {{ targets: [COL.FLAGS_INDEX], visible: false, searchable: true }},
                // Per-modality z columns hidden by default — the checkboxes above
                // the table reveal them. Keeps the default view from squashing
                // (the aggregate n_mod / max z / modalities columns stay visible).
                {{ targets: [COL.PATRISTIC_Z, COL.PHYSCHEM_Z, COL.STRUCTURAL_Z], visible: false }},
            ],
            createdRow: function(row, data) {{
                const nMod = data[COL.N_MOD], nModFdr = data[COL.N_MOD_FDR];
                // Gold tier: 3-of-3 FDR-flagged (descriptive agreement across all modalities).
                if (nModFdr === 3) $(row).addClass('three-mod-row');
                else if (nModFdr >= 2 || nMod >= 2) $(row).addClass('outlier-row');
            }},
            language: {{
                search: "Search:",
                searchPlaceholder: "OG, accession, gene, protein name, organism, human gene...",
            }},
        }});
        // Per-modality column visibility: each checkbox shows/hides its z column.
        // Columns start hidden (columnDefs visible:false), so the boxes start
        // unchecked and checking one reveals that column.
        [['patristic', COL.PATRISTIC_Z], ['physchem', COL.PHYSCHEM_Z],
         ['structural', COL.STRUCTURAL_Z]].forEach(function(pair) {{
            var cb = document.getElementById('colvis-' + pair[0]);
            if (cb) cb.addEventListener('change', function() {{
                dt.column(pair[1]).visible(cb.checked);
            }});
        }});
        $('#triage-table tbody').on('click', 'tr', function() {{
            const data = dt.row(this).data();
            if (data) openDetail(data[0], data[1], data[2]);
        }});
    }}
    // Candidate filter chips
    $('.chip').on('click', function() {{
        $('.chip').removeClass('active');
        $(this).addClass('active');
        if (!dt) return;
        const f = $(this).data('filter');
        // n_mod_fdr (heuristic BH count). Filtering on the FDR variant
        // rather than the raw z-threshold count surfaces the
        // candidates with more BH flags first.
        if (f === 'all') dt.column(COL.N_MOD_FDR).search('').draw();
        else dt.column(COL.N_MOD_FDR).search('^' + f + '$', true, false).draw();
    }});
    renderPerOgSections();
}});

// ---------- Detail panel ----------
function findTriageRow(og, domain, accession) {{
    return DATA.triage.find(r =>
        r.og === og && r.domain === domain && r.accession === accession
    );
}}
function openDetail(og, domain, accession) {{
    const r = findTriageRow(og, domain, accession);
    const figs = DATA.per_og_figures[og] || [];
    // Prefer figures relevant to this domain when known.
    const focal = domain ? figs.filter(f => !f.domain || f.domain === domain) : figs;
    const others = domain ? figs.filter(f => f.domain && f.domain !== domain) : [];
    const html = [];
    // Wrap the OG label in the same scroll-to-section link the table uses,
    // so clicking it from the panel jumps down to that OG's full thumbnail grid.
    html.push(`<h3><a class="og-link" href="#og-${{og}}" onclick="return openOgSection(event, '${{og}}')">${{og}}</a> · ${{domain}}</h3>`);
    if (r) {{
        const parts = [];
        if (r.gene) parts.push(`<strong>${{r.gene}}</strong>`);
        if (r.protein_name) parts.push(r.protein_name);
        if (r.organism) parts.push(`<em>${{r.organism}}</em>`);
        const span = fmtSpan(r.domain_start, r.domain_end);
        const accLine = span ? `${{accession}} · <code>${{span}}</code>` : accession;
        html.push(`<p class="panel-meta">${{accLine}}${{parts.length ? ' · ' + parts.join(' · ') : ''}}</p>`);
        // Z summary with sparkline
        html.push('<div class="z-summary">');
        html.push(`<div class="z-item">${{zCell(r.patristic_z, r.is_patristic_outlier, r.is_patristic_outlier_fdr, r.patristic_q)}}<span>patristic ${{fmtZ(r.patristic_z)}} (q=${{fmtQ(r.patristic_q)}}, Δ ${{fmtEffect(r.patristic_effect)}})</span></div>`);
        html.push(`<div class="z-item">${{zCell(r.physchem_z, r.is_physchem_outlier, r.is_physchem_outlier_fdr, r.physchem_q)}}<span>physchem ${{fmtZ(r.physchem_z)}} (q=${{fmtQ(r.physchem_q)}}, Δ ${{fmtEffect(r.physchem_effect)}})</span></div>`);
        html.push(`<div class="z-item">${{zCell(r.structural_z, r.is_structural_outlier, r.is_structural_outlier_fdr, r.structural_q)}}<span>structural ${{fmtZ(r.structural_z)}} (q=${{fmtQ(r.structural_q)}}, Δ ${{fmtEffect(r.structural_effect)}})</span></div>`);
        html.push('</div>');
        html.push(`<p style="font-size:12px;color:var(--muted);margin:0 0 8px 0"><strong>${{r.n_mod}}</strong>/3 modalities flagged</p>`);
        // Per-property physchem driver breakdown — same split-square sparkline as
        // in the table row, plus a labelled list below it for every property that
        // qualifies on EITHER signal: a marginal z driver (|z| >= threshold) OR an
        // iForest attribution driver (share >= threshold). Each entry reports both
        // numbers so a marginal-but-unused or used-but-not-marginal property is
        // visible, not hidden.
        const v = r.phys_drivers || {{}};
        const sh = attrShares(r.phys_drivers_attr);
        const drivers = PHYS_DRIVER_FEATURES
            .map(([prop, label, tip]) => [prop, label, tip, v[prop], sh[prop]])
            .filter(([, , , z, share]) =>
                (z !== undefined && Math.abs(z) >= PHYS_DRIVER_Z_THRESHOLD) ||
                (share !== undefined && share >= PHYS_DRIVER_ATTR_SHARE_THRESHOLD));
        html.push('<div style="margin:6px 0 2px 0;display:flex;align-items:center;gap:8px">');
        html.push(`<span style="font-size:12px;color:var(--muted)">physchem drivers</span>`);
        html.push(driverSparkline(r));
        html.push('</div>');
        html.push('<p style="font-size:11px;color:var(--muted);margin:0 0 6px 0">'
            + '◥ top-right = marginal z (red = higher, blue = lower, dot = |z| ≥ 2) · '
            + '◣ bottom-left = IsolationForest attribution (greyscale, darker = larger '
            + 'positive path-length attribution, dot = ≥ 15%). Hover a square for exact values.</p>');
        if (drivers.length > 0) {{
            html.push('<ul style="margin:0 0 8px 0;padding-left:18px;font-size:12px">');
            for (const [, label, tip, z, share] of drivers) {{
                const hasZ = z !== undefined && !isNaN(z);
                const zStr = hasZ
                    ? `z=${{z.toFixed(2)}} ${{z >= 0 ? '↑' : '↓'}}`
                    : 'z n/a';
                const colour = hasZ ? (z >= 0 ? '#d62728' : '#1f77b4') : '#777';
                const shStr = (share !== undefined && !isNaN(share))
                    ? `${{(share * 100).toFixed(0)}}% of outlier signal`
                    : 'not used by forest';
                html.push(`<li><strong style="color:${{colour}}">${{label}}</strong> ${{tip}}: `
                    + `${{zStr}} · iForest ${{shStr}}</li>`);
            }}
            html.push('</ul>');
        }}
        // Cross-domain context: does this protein have OTHER flagged domains, and
        // for the same/different modalities? (from lib.triage.annotate_sibling_domains)
        const sig = r.protein_domain_signature || "";
        const sigParts = sig ? sig.split("|") : [];
        if (sigParts.length > 1) {{
            html.push('<div style="margin:8px 0 4px 0;font-size:12px;color:var(--muted)">cross-domain context</div>');
            let sib;
            if (r.sibling_flagged) {{
                const bits = [];
                if (r.sibling_same_modalities) bits.push('same modality (' + r.sibling_same_modalities + ')');
                if (r.sibling_diff_modalities) bits.push('different modality (' + r.sibling_diff_modalities + ')');
                sib = 'Other domain(s) of this protein are also flagged' + (bits.length ? ' — ' + bits.join(', ') : '') + '.';
            }} else {{
                sib = 'No other domain of this protein is flagged — signal localised to this domain.';
            }}
            html.push(`<p style="font-size:12px;margin:0 0 6px 0">${{sib}}</p>`);
            html.push('<div style="font-family:ui-monospace,monospace;font-size:12px;line-height:1.5">');
            for (const p of sigParts) {{
                const dm = p.split(":")[0], gl = p.split(":")[1] || "";
                const focal = (dm === domain);
                html.push(`<div${{focal ? ' style="font-weight:600"' : ''}}>${{dm}} <span style="letter-spacing:2px">${{gl}}</span>${{focal ? ' ★' : ''}}</div>`);
            }}
            html.push('</div>');
            html.push('<p style="font-size:11px;color:var(--muted);margin:4px 0 0 0">3 chars = (patristic, physicochemical, structural); o = outlier, - = tested-clean, · = not scored</p>');
        }}
    }}
    // Human ortholog section (when available for this OG). Lists every hit
    // with gene / protein name / % identity. Sorted top → bottom by pident
    // server-side; here we just render.
    const orthologs = (DATA.human_orthologs && DATA.human_orthologs[og]) || [];
    if (orthologs.length > 0) {{
        html.push(`<div style="margin:12px 0 8px 0;padding:8px 10px;background:#f0f4ff;border-radius:4px">`);
        html.push(`<div style="font-size:12px;color:var(--muted);margin-bottom:4px">Human ortholog${{orthologs.length > 1 ? 's' : ''}} (${{orthologs.length}}):</div>`);
        for (const h of orthologs) {{
            const pid = (h.pident !== null && h.pident !== undefined) ? `${{h.pident.toFixed(1)}}%` : '—';
            html.push('<div style="font-size:12px;margin:2px 0;line-height:1.4">');
            html.push(`<strong style="font-family:ui-monospace,monospace">${{h.gene || '(no gene)'}}</strong>`);
            html.push(` <span style="color:var(--muted);font-family:ui-monospace,monospace">${{h.human_acc}}</span>`);
            html.push(` · <span style="color:var(--muted)">${{pid}} identity</span>`);
            if (h.protein_name) html.push(`<br><span style="color:#444">${{h.protein_name}}</span>`);
            html.push('</div>');
        }}
        html.push('</div>');
    }}
    if (!r) {{
        // Triage row missing for this (og, domain, accession) — still show
        // the accession so the caller knows what was clicked.
        html.push(`<p class="panel-meta">${{accession}}</p>`);
    }}
    if (focal.length === 0 && others.length === 0) {{
        html.push('<p class="empty-state">No figures available for this OG.</p>');
    }} else {{
        for (const f of focal) {{
            html.push(`<div class="caption">${{f.label}}</div>`);
            html.push(`<img src="${{f.url}}" loading="lazy" onclick="openLightbox('${{f.url}}')">`);
        }}
        if (others.length > 0) {{
            html.push(`<details style="margin-top:12px"><summary style="font-size:12px;color:var(--muted);cursor:pointer">Other ${{others.length}} OG figure(s)</summary>`);
            for (const f of others) {{
                html.push(`<div class="caption">${{f.label}}</div>`);
                html.push(`<img src="${{f.url}}" loading="lazy" onclick="openLightbox('${{f.url}}')">`);
            }}
            html.push('</details>');
        }}
    }}
    document.getElementById('detail-content').innerHTML = html.join('');
    document.getElementById('detail-panel').classList.add('open');
}}
function closeDetail() {{
    document.getElementById('detail-panel').classList.remove('open');
}}

// ---------- OG link → scroll to + open the per-OG section ----------
// Called by the OG-column link in each triage row. Returning false from the
// inline handler stops the table-row click (which opens the detail panel) AND
// prevents the browser from honouring the href, so we control the scroll.
function openOgSection(evt, og) {{
    if (evt) {{
        evt.stopPropagation();
        evt.preventDefault();
    }}
    const el = document.getElementById('og-' + og);
    if (!el) return false;
    el.open = true;  // expand the <details>
    // Wait one frame so the details element actually renders before scrolling,
    // otherwise the scroll target sits in the wrong place.
    requestAnimationFrame(() => {{
        el.scrollIntoView({{behavior: 'smooth', block: 'start'}});
    }});
    return false;
}}

// ---------- Lightbox ----------
function openLightbox(url) {{
    document.getElementById('lightbox-img').src = url;
    document.getElementById('lightbox').classList.add('open');
}}
function closeLightbox() {{
    document.getElementById('lightbox').classList.remove('open');
    document.getElementById('lightbox-img').src = '';
}}
document.addEventListener('keydown', e => {{
    if (e.key === 'Escape') {{ closeLightbox(); closeDetail(); }}
}});

// ---------- Per-OG sections (collapsed by default) ----------
function renderPerOgSections() {{
    const container = document.getElementById('og-sections');
    if (!container) return;
    const ogs = Object.keys(DATA.per_og_figures).sort();
    if (ogs.length === 0) {{
        container.innerHTML = '<p class="empty-state">No per-OG figures yet.</p>';
        return;
    }}
    const html = [];
    for (const og of ogs) {{
        const figs = DATA.per_og_figures[og];
        html.push(`<details class="og-section" id="og-${{og}}">`);
        html.push(`<summary>${{og}} — ${{figs.length}} figure(s)</summary>`);
        html.push('<div class="og-grid">');
        for (const f of figs) {{
            html.push(`<figure onclick="openLightbox('${{f.url}}')"><img src="${{f.url}}" loading="lazy"><figcaption>${{f.label}}</figcaption></figure>`);
        }}
        html.push('</div></details>');
    }}
    container.innerHTML = html.join('');
}}
</script>
</body>
</html>
"""


#: Basename of the flat key-outlier CSV the MCP server reads instead of
#: scraping the HTML gallery blob. Written as a sibling of the gallery HTML.
OUTLIER_SUMMARY_BASENAME = "outlier_summary.csv"


def _phys_dir(z, thresh: float = _PHYS_DRIVER_Z_THRESHOLD):
    """Binarise a physchem-driver z to the dashboard circle's direction:
    +1 (red, z >= +T), -1 (blue, z <= -T), 0 (hollow), or None if missing."""
    if z is None or pd.isna(z):
        return None
    if z >= thresh:
        return 1
    if z <= -thresh:
        return -1
    return 0


def phys_attr_share(attr_by_feature: dict[str, float]) -> dict[str, float]:
    """Normalise an iForest-attribution vector to each feature's SHARE of the
    member's POSITIVE (toward-outlier) attribution mass.

    A feature's share is its fraction of positive, sign-oriented isolation-path-
    length attribution. It is not a fraction of the anomaly score or a causal effect. Features with non-positive attribution (they
    pulled toward the bulk) get 0.0. Returns `{}` if there is no positive mass
    or no attribution at all — so a run without the `*_attr` columns yields an
    empty share map and the lower-left triangles render hollow.
    """
    pos = {f: v for f, v in attr_by_feature.items() if v is not None and not pd.isna(v) and v > 0}
    total = sum(pos.values())
    if total <= 0:
        return {}
    return {f: v / total for f, v in pos.items()}


def _gallery_constants_json() -> str:
    """Physchem-driver display constants serialized from asp-core for the gallery
    JS, so the embedded page derives the feature list, thresholds, and colours
    from one source instead of transcribing them into JavaScript literals."""
    consts = {
        "features": [list(f) for f in _PHYS_DRIVER_FEATURES],
        "zThreshold": _PHYS_DRIVER_Z_THRESHOLD,
        "attrShareThreshold": DRIVER_ATTR_SHARE_THRESHOLD,
        "attrShareVmax": ATTR_SHARE_VMAX,
        "zVmax": Z_VMAX,
        "modalityOrder": list(MODALITY_ORDER),
        "colors": {
            "zPos": ", ".join(str(x) for x in _colors.Z_POS_RGB),
            "zNeg": ", ".join(str(x) for x in _colors.Z_NEG_RGB),
            "attrGrey": ", ".join(str(x) for x in _colors.ATTR_GREY_RGB),
            "zAlpha": [_colors.Z_ALPHA_MIN, _colors.Z_ALPHA_SPAN],
            "attrAlpha": [_colors.ATTR_ALPHA_MIN, _colors.ATTR_ALPHA_SPAN],
        },
    }
    return json.dumps(consts, ensure_ascii=False).replace("</", "<\\/")


def _row_signature(row: dict, fdr: bool = True) -> str:
    """Modality signature class from the three axis flags. Delegates to
    `asp_core.classify_signature` so the CSV `signature` column and the MCP
    server share one classifier."""
    sfx = "_fdr" if fdr else ""
    return classify_signature(
        bool(row.get(f"is_patristic_outlier{sfx}")),
        bool(row.get(f"is_physchem_outlier{sfx}")),
        bool(row.get(f"is_structural_outlier{sfx}")),
    )


def write_outlier_summary_csv(
    triage_rows: list[dict],
    human_orthologs: dict[str, list[dict]],
    csv_path: Path,
    *,
    cfg: Config,
    effective_mode: str = "",
) -> Path:
    """Write the flat key-outlier summary CSV (+ a tiny `.meta.json` sidecar).

    One row per triage domain (all of them) carrying, as plain values rather
    than the HTML's coloured circles:

      * identity (og, domain, accession, gene, protein_name, organism, span);
      * modality `signature` (FDR) and `signature_z` (|z|>=3.5), plus each
        axis's z, q, and both flag flavours;
      * every physchem driver in BOTH signals: the univariate `{feature}_z` +
        binarised `{feature}_dir` (+1 red / 0 hollow / -1 blue — the marginal
        circle, as a number), AND the IsolationForest `{feature}_attr` (raw SHAP
        attribution) + `{feature}_attr_share` (0..1 share of the toward-outlier
        mass — the lower-left triangle, as a number);
      * the OG's top human ortholog (acc / gene / pident / qcov / tcov / conf).

    This is the structured form the MCP server reads directly, so it never has
    to parse the HTML `<script id="gallery-data">` blob. The `.meta.json`
    sidecar carries run_id / mode / config_hash (the server needs run_id for
    its Tier-2 S3 fetches).
    """
    feat_keys = [p for p, _, _ in _PHYS_DRIVER_FEATURES]
    records: list[dict] = []
    for r in triage_rows:
        og = r.get("og", "")
        drivers = r.get("phys_drivers") or {}
        attrs = r.get("phys_drivers_attr") or {}
        attr_share = phys_attr_share(attrs)
        hits = human_orthologs.get(og) or []
        top = hits[0] if hits else {}
        rec = {
            "og": og,
            "domain": r.get("domain", ""),
            "accession": r.get("accession", ""),
            "gene": r.get("gene", ""),
            "protein_name": r.get("protein_name", ""),
            "organism": r.get("organism", ""),
            "domain_start": r.get("domain_start"),
            "domain_end": r.get("domain_end"),
            **{field: r.get(field) for field in (*_COPY_SOURCE_FIELDS, *_COPY_SPAN_FIELDS)},
            "signature": _row_signature(r, fdr=True),
            "signature_z": _row_signature(r, fdr=False),
            "patristic_z": r.get("patristic_z"),
            "physchem_z": r.get("physchem_z"),
            "structural_z": r.get("structural_z"),
            "patristic_q": r.get("patristic_q"),
            "physchem_q": r.get("physchem_q"),
            "structural_q": r.get("structural_q"),
            "is_patristic_outlier": bool(r.get("is_patristic_outlier")),
            "is_physchem_outlier": bool(r.get("is_physchem_outlier")),
            "is_structural_outlier": bool(r.get("is_structural_outlier")),
            "is_patristic_outlier_fdr": bool(r.get("is_patristic_outlier_fdr")),
            "is_physchem_outlier_fdr": bool(r.get("is_physchem_outlier_fdr")),
            "is_structural_outlier_fdr": bool(r.get("is_structural_outlier_fdr")),
            "n_mod": r.get("n_mod"),
            "n_mod_fdr": r.get("n_mod_fdr"),
            "max_z": r.get("max_z"),
            "min_q": r.get("min_q"),
            "max_z_rescaled": r.get("max_z_rescaled"),
            "max_effect_pct": r.get("max_effect_pct"),
            # Cross-domain (sibling) context — the `protein_domain_signature` 3-state
            # glyph is the canonical carrier the MCP + brief parse (o/-/·).
            "sibling_flagged": bool(r.get("sibling_flagged")),
            "sibling_same_modalities": r.get("sibling_same_modalities", ""),
            "sibling_diff_modalities": r.get("sibling_diff_modalities", ""),
            "protein_domain_signature": r.get("protein_domain_signature", ""),
            "has_human_ortholog": bool(hits),
            "human_acc": top.get("human_acc", ""),
            "human_gene": top.get("gene", ""),
            "human_all_genes": top.get("all_genes", ""),
            "human_protein_name": top.get("protein_name", ""),
            "human_pident": top.get("pident"),
            "human_qcov": top.get("qcov"),
            "human_tcov": top.get("tcov"),
            "human_confidence": top.get("confidence", ""),
        }
        for k in feat_keys:
            z = drivers.get(k)
            rec[f"{k}_z"] = z
            rec[f"{k}_dir"] = _phys_dir(z)
            a = attrs.get(k)
            rec[f"{k}_attr"] = a
            rec[f"{k}_attr_share"] = round(attr_share[k], 4) if k in attr_share else None
        records.append(rec)

    csv_path.parent.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame.from_records(records)
    bio_io.atomic_write_dataframe(df, csv_path, index=False)

    meta = {
        "run_id": cfg.run_id,
        "mode": effective_mode,
        "config_hash": cfg.fingerprint(),
        "n_rows": len(records),
        "schema_version": 1,
    }
    bio_io.atomic_write_text(csv_path.with_suffix(".meta.json"), json.dumps(meta, indent=2))
    logger.info("wrote outlier summary CSV: %s (%d rows)", csv_path, len(records))
    return csv_path


def infer_effective_mode(cfg: Config, driver_source: str = "local") -> str:
    """`full` if the whole-protein-only summaries exist, else `domain_only` —
    the same "inferred from which summary CSVs exist" rule the figures notebook
    uses to label the run, so the CSV's `.meta.json` mode matches either way.
    `driver_source='s3'` checks the run's S3 mirror instead of the local tree
    (the Batch reduces have no local `data/`)."""
    names = ("properties_outlier_index.csv", "tm_run_summary.csv")
    for name in names:
        if driver_source == "local":
            if (cfg.local_results_dir / "summaries" / name).exists():
                return "full"
        elif bio_io.exists(paths.result_s3("summaries", name, cfg=cfg)):
            return "full"
    return "domain_only"


def _infer_effective_mode(cfg: Config) -> str:
    return infer_effective_mode(cfg, "local")


def _assemble_triage_rows(
    cfg: Config,
    *,
    triage_csv_path: Path | None = None,
    human_orthologs_tsv: Path | None = None,
) -> tuple[list[dict], dict[str, list[dict]]]:
    """Load `cross_modality.csv`, enrich each row with its physchem-driver
    z-vector + parent-protein domain span, and load the {og: human-ortholog
    hits} map. Shared by :func:`generate_gallery` (HTML blob + CSV) and
    :func:`export_outlier_summary` (the triage step) so the two can't drift."""
    if triage_csv_path is None:
        # Resolve THIS run's shortlist: the local copy when the triage step just
        # wrote it (stamped with the run_id), else the run's copy on S3. Reading
        # `data/triage/` blind would serve a previous local run's candidates on a
        # Batch run, where triage never touched this machine.
        triage_csv_path = paths.fetch_triage_table("cross_modality.csv", cfg=cfg)
    rows = _load_triage_rows(triage_csv_path)
    if rows:
        drivers_by_key = _load_phys_drivers(rows, cfg)
        spans_by_key = _load_domain_spans(rows, cfg)
        for r in rows:
            key = (r.get("og", ""), str(r.get("domain", "")), r.get("accession", ""))
            d = drivers_by_key.get(key, {})
            r["phys_drivers"] = d.get("z", {})  # marginal z (per-property)
            r["phys_drivers_attr"] = d.get("attr", {})  # iForest SHAP attribution
            r.update(spans_by_key.get(key, {"domain_start": None, "domain_end": None}))
    if human_orthologs_tsv is None and _DEFAULT_HUMAN_ORTHOLOG_TSV.exists():
        human_orthologs_tsv = _DEFAULT_HUMAN_ORTHOLOG_TSV
    return rows, _load_human_orthologs(human_orthologs_tsv)


def export_outlier_summary(
    *,
    cfg: Config,
    effective_mode: str | None = None,
    csv_path: Path | None = None,
    triage_csv_path: Path | None = None,
    human_orthologs_tsv: Path | None = None,
) -> Path | None:
    """Assemble the enriched triage rows + human orthologs and write
    `outlier_summary.csv` (+ `.meta.json`) — the structured data handoff the MCP
    server reads.

    Extracted so the **triage step** can produce it directly, which decouples the
    MCP's data source from the (optional, expensive) figures/gallery step: a run
    can skip per-OG figures entirely and the MCP still has every domain's data.
    `generate_gallery` builds the same rows for its HTML blob via the shared
    :func:`_assemble_triage_rows`, so the two outputs can't drift.

    Writes to ``<local_results_dir>/figures/outlier_summary.csv`` by default (the
    sibling of the gallery index the MCP auto-detects). `effective_mode` defaults
    to the summary-presence inference. Returns the CSV path, or None if there are
    no triage rows (nothing to export)."""
    rows, human_orthologs = _assemble_triage_rows(
        cfg, triage_csv_path=triage_csv_path, human_orthologs_tsv=human_orthologs_tsv
    )
    if not rows:
        logger.warning(
            "export_outlier_summary: no triage rows found — nothing written "
            "(has triage run and written cross_modality.csv?)"
        )
        return None
    if csv_path is None:
        csv_path = cfg.local_results_dir / "figures" / OUTLIER_SUMMARY_BASENAME
    if effective_mode is None:
        effective_mode = _infer_effective_mode(cfg)
    return write_outlier_summary_csv(
        rows, human_orthologs, csv_path, cfg=cfg, effective_mode=effective_mode
    )


def generate_gallery(
    *,
    cfg: Config,
    aggregate_uris: list[str],
    per_og_uris: dict[str, list[str]],
    output_path: Path,
    title: str = "Aspergillus bio-utility — figure index",
    effective_mode: str = "",
    extra_metadata: dict | None = None,
    triage_csv_path: Path | None = None,
    human_orthologs_tsv: Path | None = None,
    disable_triage_table: bool = False,
) -> Path:
    """Write a self-contained interactive HTML gallery.

    Three sections:
      1. **Aggregate plots** — CSS-grid of summary figures (corpus-wide stats).
      2. **Cross-modality candidate table** (when `cross_modality.csv` is
         present) — DataTables.js-powered sortable / filterable / searchable
         table. Per-row sparkline of (physchem_z, patristic_z, structural_z)
         using the coolwarm convention; rows colour-coded by
         `n_modalities_flagging` (3-of-3 red, 2-of-3 amber). Click a row to
         open the detail panel with that OG's figures.
      3. **Per-OG sections** — every OG's full figure list in collapsible
         `<details>` blocks with a CSS-grid thumbnail layout.

    All images use `loading="lazy"`; a 2000-OG corpus is handled by the
    DataTables paginator + lazy loading. The detail panel + lightbox use
    vanilla JS — only dependency is DataTables.js from CDN.

    `triage_csv_path` defaults to `paths.triage_cross_modality_local(cfg)`
    when not passed; the table is auto-loaded if that file exists. To suppress
    the table even when a default CSV exists (e.g. when rendering a snapshot
    for a different run_id), pass `disable_triage_table=True`.
    """
    output_path.parent.mkdir(parents=True, exist_ok=True)
    extra_metadata = extra_metadata or {}

    # Resolve image paths once, attaching og/domain/fig_kind tags so the JS
    # detail panel can filter to the focal domain.
    aggregate_figs = [_resolve_fig(u, output_dir=output_path.parent) for u in aggregate_uris]
    per_og_figs: dict[str, list[dict]] = {
        og: [_resolve_fig(u, output_dir=output_path.parent) for u in uris]
        for og, uris in per_og_uris.items()
    }

    # Load + enrich the triage rows (physchem z-vector per row, parent-protein
    # domain span) and the human-ortholog map. Shared with the triage step's
    # `export_outlier_summary` via `_assemble_triage_rows` so the gallery's HTML
    # blob and the MCP's CSV can't drift. `disable_triage_table` (snapshot build)
    # keeps both empty so it never clobbers a real run's CSV.
    if disable_triage_table:
        triage_rows: list[dict] = []
        human_orthologs: dict[str, list[dict]] = {}
    else:
        triage_rows, human_orthologs = _assemble_triage_rows(
            cfg, triage_csv_path=triage_csv_path, human_orthologs_tsv=human_orthologs_tsv
        )

    # Header metadata strip
    meta_parts = [
        f"<code>run_id={html.escape(cfg.run_id)}</code>",
        f"<code>mode={html.escape(effective_mode)}</code>" if effective_mode else "",
        f"<code>config_hash={html.escape(cfg.fingerprint())}</code>",
        *(
            f"<code>{html.escape(k)}={html.escape(str(v))}</code>"
            for k, v in extra_metadata.items()
        ),
        f"generated {datetime.now(UTC):%Y-%m-%d %H:%M UTC}",
        f"{len(triage_rows)} triage row(s) · {len(per_og_figs)} OG(s) · "
        f"{sum(len(v) for v in per_og_figs.values())} per-OG figures",
        (f"{len(human_orthologs)} OG(s) with human ortholog annotation" if human_orthologs else ""),
    ]
    meta = " · ".join(m for m in meta_parts if m)

    # Aggregate (summary) section
    if aggregate_figs:
        summary_items = "\n".join(
            f'<figure onclick="openLightbox(\'{html.escape(f["url"])}\')">'
            f'<img src="{html.escape(f["url"])}" loading="lazy">'
            f'<figcaption>{html.escape(f["label"])}</figcaption></figure>'
            for f in aggregate_figs
        )
        summary_section = (
            f"<section><h2>Summary plots ({len(aggregate_figs)})</h2>"
            f'<div class="aggregate-grid">{summary_items}</div></section>'
        )
    else:
        summary_section = ""

    # Triage table section (always emit container; JS removes if empty)
    driver_legend = ", ".join(f"{label} = {tip}" for _, label, tip in _PHYS_DRIVER_FEATURES)
    triage_section = (
        '<section id="triage-section">'
        f"<h2>Cross-modality candidate table ({len(triage_rows)} rows)</h2>"
        '<p class="hint">Click any row to open the detail panel with that protein\'s OG figures. '
        "Sort by column header; the search box top-right matches across "
        "OG / accession / gene / protein name / organism / domain / human gene "
        '(z-score numeric columns are excluded so a literal "3" doesn\'t match every row). '
        "Filter chips in the header limit to n-of-3 flagged. "
        "The full <em>human protein name</em> per row is in the detail panel rather than the table — it was usually too long to fit cleanly.</p>"
        f'<p class="hint"><strong>physchem drivers</strong> — one <em>diagonally-split</em> square '
        f"per physchem feature, in fixed left→right order: {driver_legend}. "
        "Each square carries TWO signals. "
        "<strong>◥ Top-right triangle = univariate z</strong> (how unusual this one property is on "
        "its own): filled continuously — red = higher than the length-matched bulk, blue = lower, "
        "deeper = more extreme; a <strong>dot</strong> marks |z| ≥ 2 (marginally extreme). "
        "<strong>◣ Bottom-left triangle = IsolationForest attribution</strong> (share of positive "
        "isolation-path-length attribution, not an additive anomaly-score contribution "
        "or a biochemical causal effect): a <strong>greyscale</strong> intensity, darker = larger share "
        "(magnitude only, no direction); a <strong>dot</strong> marks share ≥ 15% (a driver). "
        "The two can disagree: a dotted top-right with an undotted bottom-left is a property that "
        "<em>looks</em> unusual on its own but did not drive the model; a dotted bottom-left with an "
        "undotted top-right is a driver the model relied on that is not marginally extreme. "
        "Hover any square for both exact values.</p>"
        '<div class="colvis-controls" style="margin:6px 0 12px;font-size:13px;'
        'display:flex;gap:16px;align-items:center;flex-wrap:wrap">'
        '<span style="color:#667;font-weight:600">show per-modality z columns:</span>'
        '<label style="cursor:pointer"><input type="checkbox" id="colvis-patristic"> patristic</label>'
        '<label style="cursor:pointer"><input type="checkbox" id="colvis-physchem"> physchem</label>'
        '<label style="cursor:pointer"><input type="checkbox" id="colvis-structural"> structural</label>'
        "</div>"
        '<table id="triage-table" class="display compact"><thead><tr>'
        "<th>OG</th><th>domain</th><th>accession</th>"
        '<th title="domain start–end in the parent protein (residue positions)">domain span (aa)</th>'
        "<th>gene</th><th>protein name</th><th>organism</th>"
        "<th>human gene</th>"
        "<th>patristic</th><th>physchem</th><th>structural</th>"
        '<th title="modalities flagging at z >= 3.5 (standardized-score threshold)">z-sig-mod</th>'
        '<th title="modalities flagging at BH q <= 0.05 (heuristic BH)">fdr-sig-mod</th>'
        "<th>max z</th><th>min q</th>"
        '<th title="max z across modalities on the rescaled basis (structural log(1-TM), patristic sqrt) — reported alongside max z, which remains the default ordering">max z (rescaled)</th>'
        '<th title="within-modality percentile of the raw difference from the family median, maxed across modalities — unit-free, so it is comparable across the three axes">effect %</th>'
        "<th>modalities</th>"
        '<th title="per-physchem-feature drivers — split square: top-right = marginal z (red higher / blue lower, dot at |z| ≥ 2), bottom-left = IsolationForest attribution share (greyscale, darker = larger, dot at ≥ 15%)">physchem drivers</th>'
        '<th class="hidden-col">flags</th>'
        "</tr></thead><tbody></tbody></table></section>"
    )

    per_og_section = (
        f"<section><h2>Per-OG figures ({len(per_og_figs)} orthogroup(s))</h2>"
        '<p class="hint">Click a thumbnail for full-size. Sections start '
        "collapsed so the page scrolls quickly even on 1000+ OG corpora.</p>"
        '<div id="og-sections"></div></section>'
    )

    # Embed data as JSON
    data = {
        "metadata": {
            "run_id": cfg.run_id,
            "mode": effective_mode,
            "config_hash": cfg.fingerprint(),
            **{k: str(v) for k, v in extra_metadata.items()},
        },
        "aggregate_figures": aggregate_figs,
        "triage": triage_rows,
        "per_og_figures": per_og_figs,
        "human_orthologs": human_orthologs,
    }
    # Also emit the flat key-outlier CSV (+ meta sidecar) next to the HTML, so
    # the MCP server reads structured values instead of scraping this blob.
    # Guard on triage_rows: a snapshot build (disable_triage_table) must not
    # clobber a real run's CSV with an empty one.
    if triage_rows:
        write_outlier_summary_csv(
            triage_rows,
            human_orthologs,
            output_path.parent / OUTLIER_SUMMARY_BASENAME,
            cfg=cfg,
            effective_mode=effective_mode,
        )

    # Escape `</script` inside the JSON so embedded HTML strings can't break out.
    json_data = json.dumps(data, ensure_ascii=False).replace("</", "<\\/")

    _fig_style = os.environ.get("FIGURE_STYLE", "default").strip().lower()
    html_out = _GALLERY_TEMPLATE.format(
        title=html.escape(title),
        meta=meta,  # already HTML-escaped above
        summary_section=summary_section,
        triage_section=triage_section,
        per_og_section=per_og_section,
        json_data=json_data,
        constants_json=_gallery_constants_json(),
        # Arcadia brand override for the page chrome (empty for default style).
        style_css=(_gallery_arcadia_css() if _fig_style == "arcadia" else ""),
    )
    # Atomic write: a crash or two concurrent gallery builds must not leave a
    # truncated index.html that the next browser load sees as the canonical page.
    bio_io.atomic_write_text(output_path, html_out)

    n_per_og_total = sum(len(v) for v in per_og_figs.values())
    logger.info(
        "wrote gallery: %s (%d summary, %d per-OG across %d OG(s), %d triage rows)",
        output_path,
        len(aggregate_figs),
        n_per_og_total,
        len(per_og_figs),
        len(triage_rows),
    )
    return output_path
