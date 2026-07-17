"""Acquire the TED domain-segmentation lookup (`ted_lookup.pkl`).

Unifies the two divergent TED downloaders in the notebooks (the canonical builder
in ``notebooks/domain/domain_splitting.ipynb`` cells 22-23; the stale QC dupe in
``notebooks/prep/afdb_download.ipynb`` cell 41) into one CLI.

Pipeline:
  1. Resumable HTTP-range download of the fixed Zenodo bulk TSV (~9.6 GB).
  2. Stream-filter to rows whose AFDB accession is in the union of the
     ``*_present_genes.txt`` files (the AFDB-present accessions).
  3. Build the ``{accession: [{index, segments, consensus, start, end, length,
     chain_length}]}`` lookup and pickle it to ``cfg.afdb_ted_lookup_pickle`` —
     the exact structure ``lib.domain_splitting.get_ted_lookup`` reads.
  4. Optionally upload the pickle to S3.

Idempotent: the bulk TSV, the filtered cache, and the pickle are each skipped
if already present (unless ``--force``).

Usage::

    python -m aspergillus_bioutility.steps.acquire.acquire_ted \\
        --config pipeline/pipeline.yaml
"""

from __future__ import annotations
import argparse
import gzip
import logging
import pickle
import re
import sys
import time
from pathlib import Path

import pandas as pd
import requests

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib.domain_splitting import (
    _PRESENT_GENES_GLOB,
    TED_CONSENSUS_LEVELS,
)

logger = logging.getLogger(__name__)

TED_BULK_URL = "https://zenodo.org/records/13369203/files/" "ted_214m_per_chain_segmentation.tsv.gz"
AFDB_ID_PAT = re.compile(r"^AF-([A-Z0-9]+)-F\d+-model_v\d+$")


def download_ted_bulk(url: str, dest: Path, *, force: bool = False) -> None:
    """Download the ~9.6 GB TED bulk segmentation TSV, with HTTP-range resume."""
    if not force and dest.exists() and dest.stat().st_size > 0:
        logger.info("bulk TSV already present at %s (%.2f GB)", dest, dest.stat().st_size / 1e9)
        return
    logger.info("downloading %s (~9.6 GB, resumable)", url)
    local_size = dest.stat().st_size if dest.exists() and not force else 0
    head = requests.head(url, allow_redirects=True, timeout=60)
    head.raise_for_status()
    total_size = int(head.headers.get("content-length", 0))
    accepts_range = head.headers.get("accept-ranges", "").lower() == "bytes"
    if local_size > 0 and accepts_range:
        logger.info("resuming from %.2f GB", local_size / 1e9)
        headers, mode = {"Range": f"bytes={local_size}-"}, "ab"
    else:
        headers, mode, local_size = {}, "wb", 0
    dest.parent.mkdir(parents=True, exist_ok=True)
    downloaded = local_size
    last_print = time.monotonic()
    with requests.get(url, headers=headers, stream=True, timeout=600) as r:
        r.raise_for_status()
        with dest.open(mode) as f:
            for chunk in r.iter_content(chunk_size=8 << 20):
                if not chunk:
                    continue
                f.write(chunk)
                downloaded += len(chunk)
                now = time.monotonic()
                if now - last_print >= 5:
                    pct = 100 * downloaded / total_size if total_size else 0
                    logger.info("  %.2f/%.2f GB (%.1f%%)", downloaded / 1e9, total_size / 1e9, pct)
                    last_print = now
    final = dest.stat().st_size
    logger.info("download complete: %.2f GB", final / 1e9)
    if total_size and final != total_size:
        logger.warning("size mismatch — expected %d, got %d", total_size, final)


def target_accessions(present_genes_dir: Path, *, skip_ups: set[str] | None = None) -> set[str]:
    """Union of accessions across all `*_present_genes.txt` files."""
    skip_ups = skip_ups or set()
    accs: set[str] = set()
    for pres_file in sorted(present_genes_dir.glob(_PRESENT_GENES_GLOB)):
        up_id = pres_file.stem.replace("_present_genes", "")
        if up_id in skip_ups:
            continue
        text = pres_file.read_text().strip()
        if text:
            accs.update(text.split())
    return accs


def filter_ted_bulk(
    bulk_path: Path, cache_path: Path, target_accs: set[str], *, force: bool = False
) -> pd.DataFrame:
    """Stream the bulk TSV, keep rows whose accession is in target_accs. Cached (TSV.gz)."""
    if not force and cache_path.exists():
        df = pd.read_csv(cache_path, sep="\t")
        logger.info("loaded cached filtered TED slice: %d rows from %s", len(df), cache_path)
        return df
    logger.info(
        "filtering %s against %d target accessions (~10-20 min)…", bulk_path, len(target_accs)
    )
    rows = []
    n_scanned = 0
    t0 = time.monotonic()
    with gzip.open(bulk_path, "rt") as fh:
        for line in fh:
            n_scanned += 1
            if n_scanned % 2_000_000 == 0:
                logger.info(
                    "  scanned %d kept %d %.0fs", n_scanned, len(rows), time.monotonic() - t0
                )
            tab1 = line.find("\t")
            if tab1 < 0:
                continue
            m = AFDB_ID_PAT.match(line[:tab1])
            if not m:
                continue
            acc = m.group(1)
            if acc not in target_accs:
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 10:
                continue
            # Schema: AFDB_id, md5, nres, n_high, n_med, n_low,
            #         high_consensus, med_consensus, low_consensus, proteome_id
            try:
                rows.append(
                    {
                        "accession": acc,
                        "length": int(cols[2]),
                        "n_high": int(cols[3]),
                        "n_med": int(cols[4]),
                        "n_low": int(cols[5]),
                        "high_consensus": cols[6],
                        "med_consensus": cols[7],
                        "low_consensus": cols[8],
                        "proteome_id": cols[9],
                    }
                )
            except ValueError:
                continue
    df = pd.DataFrame(rows)
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(cache_path, sep="\t", index=False, compression="gzip")
    logger.info("scanned %d rows in %.0fs; kept %d", n_scanned, time.monotonic() - t0, len(df))
    return df


def parse_chopping(s: str) -> list[list[tuple[int, int]]]:
    """`"45-180,220-450"` -> [[(45,180)], [(220,450)]]; underscores join segments."""
    if not isinstance(s, str) or not s or s == "-":
        return []
    domains = []
    for dom in s.split(","):
        segments = []
        for seg in dom.split("_"):
            if "-" not in seg:
                continue
            a, b = seg.split("-", 1)
            try:
                segments.append((int(a), int(b)))
            except ValueError:
                continue
        if segments:
            domains.append(segments)
    return domains


def build_ted_lookup(ted_df: pd.DataFrame) -> dict[str, list[dict]]:
    """Build `{accession: [domain-record dicts]}` picking the first consensus level with hits."""
    lookup: dict[str, list[dict]] = {}
    accessions = ted_df["accession"].to_numpy()
    lengths = ted_df["length"].to_numpy()
    consensus_cols = {
        level: ted_df[f"{level}_consensus"].to_numpy(dtype=object) for level in TED_CONSENSUS_LEVELS
    }
    for i in range(len(ted_df)):
        chosen = chosen_level = None
        for level in TED_CONSENSUS_LEVELS:
            doms = parse_chopping(consensus_cols[level][i])
            if doms:
                chosen, chosen_level = doms, level
                break
        if chosen is None:
            continue
        chain_length = int(lengths[i])
        records = []
        for idx, segments in enumerate(chosen):
            start = min(s for s, _ in segments)
            end = max(e for _, e in segments)
            records.append(
                {
                    "index": idx,
                    "segments": segments,
                    "consensus": chosen_level,
                    "start": start,
                    "end": end,
                    "length": end - start + 1,
                    "chain_length": chain_length,
                }
            )
        lookup[accessions[i]] = records
    return lookup


def _maybe_upload(local: Path, cfg) -> None:
    """Upload the pickle to S3 under the run's reference prefix (best-effort)."""
    uri = f"s3://{cfg.s3_bucket}/aspergillus_bioutility_pipeline/reference/{local.name}"
    logger.info("uploading %s -> %s", local, uri)
    with open(local, "rb") as src, bio_io.open_for_write(uri, mode="wb") as dst:
        dst.write(src.read())


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.acquire.acquire_ted",
        description="Download + filter TED bulk segmentation → build ted_lookup.pkl.",
    )
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument(
        "--present-genes-dir",
        type=Path,
        default=None,
        help="Dir of *_present_genes.txt (default afdb_present_genes_dir).",
    )
    p.add_argument("--zenodo-url", default=TED_BULK_URL, help="TED bulk TSV URL.")
    p.add_argument(
        "--skip-ups",
        nargs="*",
        default=[],
        help="UP IDs whose present-genes to ignore (e.g. non-UniProt proteomes).",
    )
    p.add_argument("--upload", action="store_true", help="Upload the pickle to S3.")
    p.add_argument("--force", action="store_true", help="Rebuild even if outputs exist.")
    p.add_argument(
        "--test",
        action="store_true",
        help="Skip the download; only (re)build the pickle from an existing "
        "filtered cache — cheap wiring check.",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg = load_config(args.config)

    pickle_path = Path(cfg.afdb_ted_lookup_pickle)
    ted_dir = pickle_path.parent
    bulk_path = ted_dir / "ted_214m_per_chain_segmentation.tsv.gz"
    cache_path = ted_dir / "ted_aspergillus_choppings.tsv.gz"
    present_dir = Path(args.present_genes_dir or cfg.afdb_present_genes_dir)

    if not args.force and pickle_path.exists():
        logger.info("ted_lookup.pkl already present at %s — skipping (use --force)", pickle_path)
        if args.upload:
            _maybe_upload(pickle_path, cfg)
        return 0

    if not args.test:
        download_ted_bulk(args.zenodo_url, bulk_path, force=args.force)
    elif not cache_path.exists() and not bulk_path.exists():
        logger.error(
            "--test needs an existing filtered cache (%s) or bulk TSV (%s)", cache_path, bulk_path
        )
        return 1

    accs = target_accessions(present_dir, skip_ups=set(args.skip_ups))
    logger.info("target accessions across proteomes: %d", len(accs))
    if not accs and not cache_path.exists():
        logger.error(
            "no target accessions found in %s and no cache — run acquire_structures "
            "first to produce *_present_genes.txt",
            present_dir,
        )
        return 1

    ted_df = filter_ted_bulk(bulk_path, cache_path, accs, force=args.force)
    logger.info("building ted_lookup from %d rows…", len(ted_df))
    lookup = build_ted_lookup(ted_df)
    pickle_path.parent.mkdir(parents=True, exist_ok=True)
    with open(pickle_path, "wb") as f:
        pickle.dump(lookup, f)
    n_multi = sum(1 for v in lookup.values() if len(v) >= 2)
    logger.info("wrote %s (%d accessions, %d with >=2 domains)", pickle_path, len(lookup), n_multi)

    if args.upload:
        _maybe_upload(pickle_path, cfg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
