#!/usr/bin/env python3
"""Extract the three peripherality modalities from a run's S3 outputs into three tidy
parquet tables — one per modality, never joined.

Pure ETL. No statistics are computed here; the diagnostics in ../diagnostics do that.
The point of this step is to get each modality's RAW statistic alongside the pipeline's
z, because assessing whether the z-scoring is appropriate needs both.

    conda run -n aspergillus-bioutility-env python testbed/extract/fetch_modality_tables.py

Sources (confirmed against 2026_08_human473):

  physchem    domain_properties/{og}_domain{n}_outliers.tsv          -> iso_score
              domain_properties/{og}_physchem_peripherality_by_domain.csv -> the z
              (two files, joined on protein_id: the outliers TSV carries the raw
              IsolationForest score but not the peripherality z)
  patristic   patristic_peripherality/{og}_patristic_peripherality.csv
              -> mean_dist, median_dist, n_leaves, z   (single file, self-contained)
  structural  structural_peripherality/{og}_structural_peripherality.csv
              -> mean_tm, median_tm, n_members, n_valid_members, length_filtered, z

Output, under testbed/data/:
  physchem.csv.gz  patristic.csv.gz  structural.csv.gz

(gzipped CSV rather than parquet deliberately: pyarrow is not in the pipeline conda env
and a diagnostics testbed should not require adding a dependency to it. These tables are
tens of thousands of rows, so the format costs nothing here.)

Common core columns in all three, so the diagnostics can be written once and applied
three times without ever pooling the data:

  modality orthogroup domain member raw raw_name z n_group

plus per-modality extras. Rows whose z is NaN are KEPT (e.g. structural members dropped
by the length window still have a mean_tm) — the diagnostics need to see them.

Idempotent: skips a modality whose table already exists unless --force. A failed run is
resumed by re-running; nothing partial is written (each table is written once, at the end,
from the fully assembled frame).
"""

from __future__ import annotations
import argparse
import io
import json
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "pipeline"))
sys.path.insert(0, str(REPO / "asp-core"))

import boto3  # noqa: E402
import pandas as pd  # noqa: E402
from asp_core import layout  # noqa: E402

OUT_DIR = Path(__file__).resolve().parents[1] / "data"

_RE_PHYS_OUTLIERS = re.compile(r"^(OG\d+)_domain(\d+)_outliers\.tsv$")
_RE_PHYS_PERIPH = re.compile(r"^(OG\d+)_physchem_peripherality_by_domain\.csv$")
_RE_PATRISTIC = re.compile(r"^(OG\d+)_patristic_peripherality\.csv$")
_RE_STRUCTURAL = re.compile(r"^(OG\d+)_structural_peripherality\.csv$")

CORE = ["modality", "orthogroup", "domain", "member", "raw", "raw_name", "z", "n_group"]


# --------------------------------------------------------------------------- #
# S3 plumbing
# --------------------------------------------------------------------------- #
def _client():
    return boto3.client("s3")


def _split(uri: str) -> tuple[str, str]:
    bucket, _, key = uri.removeprefix("s3://").partition("/")
    return bucket, key


def list_prefix(uri: str) -> list[str]:
    """Every object key under `uri`, paginated. Returns keys relative to the prefix."""
    bucket, prefix = _split(uri.rstrip("/") + "/")
    out: list[str] = []
    for page in _client().get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=prefix):
        for obj in page.get("Contents", []) or []:
            rel = obj["Key"][len(prefix) :]
            if rel and "/" not in rel:  # skip nested dirs (e.g. structural pairs/)
                out.append(rel)
    return out


def fetch_text(uri: str) -> str | None:
    bucket, key = _split(uri)
    try:
        return _client().get_object(Bucket=bucket, Key=key)["Body"].read().decode()
    except Exception as exc:  # noqa: BLE001 — a missing per-OG file is not fatal
        print(f"  (miss: {key} — {type(exc).__name__})", file=sys.stderr)
        return None


def fetch_many(uris: list[str], workers: int) -> dict[str, str]:
    """{uri: text} for everything that came back. Order is not preserved."""
    with ThreadPoolExecutor(max_workers=workers) as pool:
        texts = list(pool.map(fetch_text, uris))
    return {u: t for u, t in zip(uris, texts, strict=True) if t}


def _read(text: str, sep: str = ",") -> pd.DataFrame:
    return pd.read_csv(io.StringIO(text), sep=sep, low_memory=False)


# --------------------------------------------------------------------------- #
# run resolution
# --------------------------------------------------------------------------- #
def resolve_run_id(explicit: str | None) -> str:
    if explicit:
        return explicit
    import os

    if os.environ.get("OUTLIER_RUN_ID"):
        return os.environ["OUTLIER_RUN_ID"]
    meta = REPO / "data" / "figures" / "outlier_summary.meta.json"
    if meta.exists():
        return json.loads(meta.read_text())["run_id"]
    raise SystemExit("no run id: pass --run-id, or set OUTLIER_RUN_ID")


# --------------------------------------------------------------------------- #
# per-modality normalisation
# --------------------------------------------------------------------------- #
def build_physchem(pipe: str, workers: int) -> pd.DataFrame:
    """iso_score (raw) joined to physchem_peripherality_z on protein_id.

    `protein_id` looks like `A0A397H1Z6|domain1|foldseek_cath|253-487`; the accession is
    the first field. Group size is the row count per (orthogroup, domain), which is the
    N the detector actually saw after its own filtering.
    """
    prefix = layout.join(pipe, "domain_properties")
    names = list_prefix(prefix)
    out_files = [n for n in names if _RE_PHYS_OUTLIERS.match(n)]
    per_files = [n for n in names if _RE_PHYS_PERIPH.match(n)]
    print(f"  physchem: {len(out_files)} outlier tables, {len(per_files)} peripherality tables")

    # --- the z, keyed by (og, domain, protein_id)
    z_texts = fetch_many([f"{prefix}/{n}" for n in per_files], workers)
    z_rows = []
    for uri, text in z_texts.items():
        df = _read(text)
        if df.empty:
            continue
        keep = ["orthogroup", "domain", "protein_id", "physchem_peripherality_z"]
        extra = [c for c in ("is_domain_poor",) if c in df.columns]
        z_rows.append(df[[c for c in keep if c in df.columns] + extra])
    z_df = pd.concat(z_rows, ignore_index=True) if z_rows else pd.DataFrame()

    # --- the raw score, keyed the same way
    raw_texts = fetch_many([f"{prefix}/{n}" for n in out_files], workers)
    raw_rows = []
    for uri, text in raw_texts.items():
        m = _RE_PHYS_OUTLIERS.match(uri.rsplit("/", 1)[-1])
        og, dom_n = m.group(1), int(m.group(2))
        df = _read(text, sep="\t")
        if df.empty or "iso_score" not in df.columns:
            continue
        cols = ["protein_id", "iso_score"] + [
            c
            for c in ("pc1", "pc2", "flagged", "mahalanobis", "maha_outlier_ref")
            if c in df.columns
        ]
        sub = df[cols].copy()
        sub["orthogroup"] = og
        sub["domain"] = f"domain{dom_n}"
        raw_rows.append(sub)
    raw_df = pd.concat(raw_rows, ignore_index=True) if raw_rows else pd.DataFrame()

    if raw_df.empty:
        return pd.DataFrame(columns=CORE)

    df = raw_df.merge(z_df, on=["orthogroup", "domain", "protein_id"], how="left")
    df["member"] = df.protein_id.astype(str).str.split("|").str[0]
    df["modality"] = "physchem"
    df["raw"] = pd.to_numeric(df.iso_score, errors="coerce")
    df["raw_name"] = "iso_score"
    df["z"] = pd.to_numeric(df.get("physchem_peripherality_z"), errors="coerce")
    df["n_group"] = df.groupby(["orthogroup", "domain"]).member.transform("size")
    extras = [
        c
        for c in (
            "protein_id",
            "pc1",
            "pc2",
            "flagged",
            "mahalanobis",
            "maha_outlier_ref",
            "is_domain_poor",
        )
        if c in df.columns
    ]
    return df[CORE + extras]


def build_patristic(pipe: str, workers: int) -> pd.DataFrame:
    prefix = layout.join(pipe, "patristic_peripherality")
    names = [n for n in list_prefix(prefix) if _RE_PATRISTIC.match(n)]
    print(f"  patristic: {len(names)} tables")
    texts = fetch_many([f"{prefix}/{n}" for n in names], workers)
    rows = []
    for text in texts.values():
        df = _read(text)
        if df.empty or "mean_dist" not in df.columns:
            continue
        rows.append(df)
    if not rows:
        return pd.DataFrame(columns=CORE)
    df = pd.concat(rows, ignore_index=True)
    df["modality"] = "patristic"
    df["member"] = df.leaf
    df["raw"] = pd.to_numeric(df.mean_dist, errors="coerce")
    df["raw_name"] = "mean_dist"
    df["z"] = pd.to_numeric(df.patristic_peripherality_z, errors="coerce")
    df["n_group"] = pd.to_numeric(df.n_leaves, errors="coerce")
    extras = [c for c in ("median_dist", "is_patristic_outlier") if c in df.columns]
    return df[CORE + extras]


def build_structural(pipe: str, workers: int) -> pd.DataFrame:
    """`n_group` is n_valid_members — the length-matched, successfully-paired subset the
    MAD-z baseline was actually computed over. n_members (the full domain membership) is
    kept alongside so the survivorship gap is measurable.
    """
    prefix = layout.join(pipe, "structural_peripherality")
    names = [n for n in list_prefix(prefix) if _RE_STRUCTURAL.match(n)]
    print(f"  structural: {len(names)} tables")
    texts = fetch_many([f"{prefix}/{n}" for n in names], workers)
    rows = []
    for text in texts.values():
        df = _read(text)
        if df.empty or "mean_tm" not in df.columns:
            continue
        rows.append(df)
    if not rows:
        return pd.DataFrame(columns=CORE)
    df = pd.concat(rows, ignore_index=True)
    df["modality"] = "structural"
    df["member"] = df.accession
    df["raw"] = pd.to_numeric(df.mean_tm, errors="coerce")
    df["raw_name"] = "mean_tm"
    df["z"] = pd.to_numeric(df.structural_peripherality_z, errors="coerce")
    df["n_group"] = pd.to_numeric(df.n_valid_members, errors="coerce")
    extras = [
        c
        for c in ("median_tm", "n_members", "length_filtered", "is_structural_outlier")
        if c in df.columns
    ]
    return df[CORE + extras]


BUILDERS = {
    "physchem": build_physchem,
    "patristic": build_patristic,
    "structural": build_structural,
}


# --------------------------------------------------------------------------- #
def summarise(name: str, df: pd.DataFrame) -> None:
    if df.empty:
        print(f"  {name}: EMPTY")
        return
    g = df.groupby(["orthogroup", "domain"]).ngroups
    z = df.z.dropna()
    print(
        f"  {name:11s} rows={len(df):7,d}  groups={g:5,d}  OGs={df.orthogroup.nunique():4,d}  "
        f"z non-null={len(z):7,d}  z max={z.max():,.1f}"
        if len(z)
        else f"  {name:11s} rows={len(df):7,d}  groups={g:5,d}  (no z)"
    )
    raw = df.raw.dropna()
    if len(raw):
        print(
            f"              raw ({df.raw_name.iloc[0]}): min={raw.min():.6g} "
            f"median={raw.median():.6g} max={raw.max():.6g}  NaN z rows={df.z.isna().sum():,d}"
        )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--run-id", default=None)
    ap.add_argument(
        "--modality",
        action="append",
        choices=sorted(BUILDERS),
        help="restrict to one modality (repeatable); default all three",
    )
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--force", action="store_true", help="re-fetch even if the table exists")
    args = ap.parse_args()

    run_id = resolve_run_id(args.run_id)
    pipe = layout.run_root(run_id)  # single-sourced with the pipeline's own S3 layout
    print(f"run_id={run_id}\n  {pipe}")
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    for name in args.modality or list(BUILDERS):
        dest = OUT_DIR / f"{name}.csv.gz"
        if dest.exists() and not args.force:
            print(f"  {name}: {dest.name} exists — skipping (use --force to refetch)")
            continue
        df = BUILDERS[name](pipe, args.workers)
        if df.empty:
            print(f"  {name}: nothing extracted, not writing")
            continue
        df.attrs["run_id"] = run_id
        df.to_csv(dest, index=False, compression="gzip")
        summarise(name, df)
        print(f"  -> {dest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
