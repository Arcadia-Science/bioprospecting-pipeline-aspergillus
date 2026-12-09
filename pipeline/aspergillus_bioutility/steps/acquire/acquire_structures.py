"""Acquire AlphaFold v6 structures for every NovelTree proteome → S3.

Ported from ``notebooks/prep/afdb_download.ipynb`` (sections 1-6). For each
proteome (UniProt UP ID) in the NovelTree sample sheet, this resolves the
proteome's accession list from UniProt, downloads each accession's AlphaFold v6
PDB from the AFDB API, validates it, and uploads it to
``s3://<bucket>/<structures_prefix>/<UPID>/<acc>.pdb``. It writes the per-proteome
``<UPID>_present_genes.txt`` that ``lib.domain_common.build_accession_to_upid``
reads, plus the missing-accession list and download log.

Idempotent/resumable: an append-only per-proteome checkpoint means a re-run only
fetches accessions that aren't already uploaded to the configured destination.
A completed inventory for that destination is skipped unless ``--force``.

Usage::

    python -m aspergillus_bioutility.steps.acquire.acquire_structures \\
        --samplesheet data/noveltree_inputs/noveltree_samplesheet_aspergillus_2026_04_20.csv \\
        --config pipeline/pipeline.yaml

    # cheap wiring check — smallest proteome only
    python -m aspergillus_bioutility.steps.acquire.acquire_structures \\
        --samplesheet <sheet> --test
"""

from __future__ import annotations
import argparse
import asyncio
import gzip
import io
import json
import logging
import math
import re
import sys
import time
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path

import boto3
import httpx
import pandas as pd
import requests

from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.io import atomic_write_text

logger = logging.getLogger(__name__)

# --- Fixed upstream endpoints (correctness-critical; do not change casually) ---
UNIPROT_API = "https://rest.uniprot.org/proteomes/{up}.json"
UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
UNIPROT_FASTA = "https://rest.uniprot.org/uniprotkb/{acc}.fasta"
PROTEOME_FIELDS = "accession,id,gene_names,gene_primary,protein_name,length"
AFDB_API_BASE = "https://alphafold.ebi.ac.uk/api/prediction"

# --- Download tuning defaults (overridable via CLI) ---
DEFAULT_CONCURRENCY = 50
DOWNLOAD_TIMEOUT_S = 60.0
RETRY_MAX_ATTEMPTS = 3
RETRY_BASE_DELAY_S = 0.5
PDB_MIN_REASONABLE_SIZE = 5000  # bytes; smaller => suspicious

# --- Default species→UP-ID overrides (sample sheet has stale/non-UP values) ---
DEFAULT_OVERRIDES: dict[str, str] = {
    "Aspergillus-spHF37": "UP000272442",
}

# --- Proteomes not in UniProt's stream API: UP_ID -> peptide FASTA URL ---
DEFAULT_NON_UNIPROT_PROTEOMES: dict[str, str] = {
    "UP000272442": (
        "https://ftp.ebi.ac.uk/ensemblgenomes/pub/fungi/release-62/fasta/"
        "fungi_ascomycota5_collection/aspergillus_sp_hf37_gca_003698115/pep/"
        "Aspergillus_sp_hf37_gca_003698115.ASM369811v1.pep.all.fa.gz"
    ),
}

_FASTA_UNIPROT_RE = re.compile(r"^>(?:tr|sp)\|([A-Z0-9]+)\|")

# Shared session for sync UniProt calls.
_session = requests.Session()


@dataclass(frozen=True)
class AcquireConfig:
    """Everything the async download path needs, lifted out of notebook globals."""

    s3_bucket: str
    structures_prefix: str
    sequences_prefix: str
    present_genes_dir: Path
    work_dir: Path
    concurrency: int
    overrides: dict[str, str]
    non_uniprot: dict[str, str]

    @property
    def proteome_tables_dir(self) -> Path:
        return self.work_dir / "proteome_tables"

    @property
    def tmp_sequences_dir(self) -> Path:
        return self.work_dir / "tmp_sequences"


# ---------------------------------------------------------------------------
# Checkpoint + validation primitives (ported verbatim, dir made explicit)
# ---------------------------------------------------------------------------


class AppendOnlyCheckpoint:
    """Per-proteome atomic append to a checkpoint file (O_APPEND fd)."""

    def __init__(self, path: Path):
        import os

        self.path = path
        path.parent.mkdir(parents=True, exist_ok=True)
        self._fd = os.open(path, os.O_WRONLY | os.O_APPEND | os.O_CREAT, 0o644)

    def add(self, accession: str, etag: str) -> None:
        import os

        os.write(self._fd, f"{accession}\t{etag}\n".encode("ascii"))

    def close(self) -> None:
        import os

        if self._fd is not None:
            os.close(self._fd)
            self._fd = None

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, tb):
        self.close()


def _checkpoint_path(cfg: AcquireConfig, up_id: str) -> Path:
    destination = f"s3://{cfg.s3_bucket}/{cfg.structures_prefix}"
    return (
        cfg.present_genes_dir
        / ".checkpoints"
        / sha256(destination.encode()).hexdigest()
        / f"{up_id}_completed_accessions.txt"
    )


def _load_checkpoint(cfg: AcquireConfig, up_id: str) -> dict[str, str]:
    p = _checkpoint_path(cfg, up_id)
    if not p.exists():
        return {}
    # Before ETags were recorded each line contained just the accession.
    return dict(
        line.strip().partition("\t")[::2] for line in p.read_text().splitlines() if line.strip()
    )


def _inventory_paths(cfg: AcquireConfig, up_id: str) -> tuple[Path, Path, Path]:
    directory = cfg.present_genes_dir
    return (
        directory / f"{up_id}_present_genes.txt",
        directory / f"{up_id}_missing_genes.txt",
        directory / f"{up_id}_inventory.json",
    )


def _inventory_record(cfg: AcquireConfig, present: str, missing: str) -> dict:
    return {
        "bucket": cfg.s3_bucket,
        "structures_prefix": cfg.structures_prefix,
        "sequences_prefix": cfg.sequences_prefix,
        "present_sha256": sha256(present.encode()).hexdigest(),
        "missing_sha256": sha256(missing.encode()).hexdigest(),
    }


def _read_inventory(cfg: AcquireConfig, up_id: str) -> tuple[dict, str, str] | None:
    present_path, missing_path, record_path = _inventory_paths(cfg, up_id)
    try:
        record = json.loads(record_path.read_text())
        present = present_path.read_text()
        missing = missing_path.read_text()
    except (FileNotFoundError, json.JSONDecodeError):
        return None
    expected = _inventory_record(cfg, present, missing)
    if not isinstance(record, dict) or any(record.get(k) != v for k, v in expected.items()):
        return None
    return record, present, missing


def _completed_inventory(
    cfg: AcquireConfig, up_id: str, *, verify_objects: bool = True
) -> tuple[int, int] | None:
    inventory = _read_inventory(cfg, up_id)
    if inventory is None:
        return None
    record, present, missing = inventory
    present_ids, missing_ids = set(present.split()), set(missing.split())
    table = cfg.proteome_tables_dir / f"{up_id}.tsv"
    if (
        up_id not in cfg.non_uniprot
        and table.exists()
        and present_ids | missing_ids != _tsv_accessions(cfg, up_id)
    ):
        return None
    if verify_objects:
        s3 = boto3.client("s3")
        revisions, duplicates = _s3_pdb_revisions(s3, cfg, up_id)
        if duplicates or not present_ids.issubset(revisions):
            return None
        if "pdb_etags" in record and record["pdb_etags"] != {
            acc: revisions[acc] for acc in present_ids
        }:
            return None
        fasta = _s3_fasta(s3, cfg, up_id) if missing_ids else None
        if "fasta_sha256" in record:
            if record["fasta_sha256"] != (sha256(fasta).hexdigest() if fasta is not None else None):
                return None
            if missing_ids and fasta is None:
                return None
        elif missing_ids and _fasta_accessions(fasta) != (missing_ids, []):
            return None
    return len(present_ids), len(missing_ids)


def _write_inventory(
    cfg: AcquireConfig,
    up_id: str,
    present: list[str],
    missing: list[str],
    *,
    pdb_etags: dict[str, str],
    fasta_sha256: str | None = None,
) -> None:
    present_path, missing_path, record_path = _inventory_paths(cfg, up_id)
    present_text = "".join(f"{acc}\n" for acc in sorted(present))
    missing_text = "".join(f"{acc}\n" for acc in sorted(missing))
    # Commit the inventory after both files are in place. Digests detect partial writes.
    atomic_write_text(present_path, present_text)
    atomic_write_text(missing_path, missing_text)
    record = _inventory_record(cfg, present_text, missing_text)
    record.update(pdb_etags=pdb_etags, fasta_sha256=fasta_sha256)
    atomic_write_text(record_path, json.dumps(record))


def _adopt_legacy_inventory(cfg: AcquireConfig, up_id: str) -> tuple[int, int] | None:
    present_path, missing_path, record_path = _inventory_paths(cfg, up_id)
    if record_path.exists():
        return None
    try:
        present = present_path.read_text()
        missing = missing_path.read_text()
    except FileNotFoundError:
        return None
    present_ids, missing_ids = set(present.split()), set(missing.split())
    if present_ids & missing_ids or not (present_ids or missing_ids):
        return None
    if up_id not in cfg.non_uniprot and present_ids | missing_ids != _tsv_accessions(cfg, up_id):
        return None
    s3 = boto3.client("s3")
    revisions, pdb_duplicates = _s3_pdb_revisions(s3, cfg, up_id)
    fasta = _s3_fasta(s3, cfg, up_id)
    if set(revisions) != present_ids or pdb_duplicates:
        return None
    if _fasta_accessions(fasta) != (missing_ids, []):
        return None
    record = _inventory_record(cfg, present, missing)
    record.update(
        pdb_etags=revisions, fasta_sha256=sha256(fasta).hexdigest() if fasta is not None else None
    )
    atomic_write_text(record_path, json.dumps(record))
    return len(present_ids), len(missing_ids)


def is_valid_pdb_bytes(data: bytes, min_size: int = PDB_MIN_REASONABLE_SIZE) -> tuple[bool, str]:
    if len(data) < min_size:
        return False, f"too small ({len(data)} B)"
    head = data[:8192]
    if not head.startswith(b"HEADER") and b"\nHEADER" not in head:
        return False, "no HEADER record in first 8 KB"
    if b"\nATOM  " not in data[:65536]:
        return False, "no ATOM record in first 64 KB"
    return True, ""


def parse_fasta_accession(header_line: str) -> str | None:
    if not header_line.startswith(">"):
        return None
    m = _FASTA_UNIPROT_RE.match(header_line)
    if m:
        return m.group(1)
    rest = header_line[1:].split()
    return rest[0] if rest else None


# ---------------------------------------------------------------------------
# Retry wrapper (ported verbatim)
# ---------------------------------------------------------------------------

try:
    from botocore.exceptions import ClientError as _BotoClientError
except Exception:  # pragma: no cover
    _BotoClientError = None

_RETRYABLE_S3_CODES = {
    "SlowDown",
    "RequestTimeout",
    "InternalError",
    "ServiceUnavailable",
    "ThrottlingException",
}


def _is_retryable(exc: BaseException) -> bool:
    if isinstance(
        exc,
        httpx.TimeoutException | httpx.ConnectError | httpx.ReadError | httpx.RemoteProtocolError,
    ):
        return True
    if isinstance(exc, httpx.HTTPStatusError):
        return exc.response.status_code >= 500 or exc.response.status_code == 429
    if _BotoClientError is not None and isinstance(exc, _BotoClientError):
        code = exc.response.get("Error", {}).get("Code", "")
        return code in _RETRYABLE_S3_CODES
    return False


async def with_retries(
    fn, *, attempts: int = RETRY_MAX_ATTEMPTS, base_delay: float = RETRY_BASE_DELAY_S
):
    last_exc: BaseException | None = None
    for i in range(attempts):
        try:
            return await fn()
        except BaseException as exc:
            if not _is_retryable(exc) or i == attempts - 1:
                raise
            last_exc = exc
            await asyncio.sleep(base_delay * (2**i))
    raise last_exc  # type: ignore[misc]


# ---------------------------------------------------------------------------
# Async fetch/upload path (ported; globals → cfg/args)
# ---------------------------------------------------------------------------


async def fetch_and_upload_one(
    client, accession, semaphore, s3_client, s3_bucket, s3_prefix, loop, checkpoint
) -> dict:
    """Fetch one accession from AFDB, validate, upload to S3, record checkpoint."""
    t0 = time.monotonic()
    meta_ms = dl_ms = ul_ms = 0.0
    size_bytes = 0
    etag = None
    status_code = -1
    found = False
    error = None

    async with semaphore:
        try:
            tm0 = time.monotonic()

            async def _meta():
                resp = await client.get(f"{AFDB_API_BASE}/{accession}")
                if resp.status_code == 404:
                    return resp
                resp.raise_for_status()
                return resp

            r = await with_retries(_meta)
            meta_ms = (time.monotonic() - tm0) * 1000
            status_code = r.status_code

            body = r.json() if r.status_code == 200 else None
            if not (isinstance(body, list) and body):
                return {
                    "accession": accession,
                    "status_code": status_code,
                    "meta_ms": round(meta_ms, 1),
                    "dl_ms": 0.0,
                    "ul_ms": 0.0,
                    "size_bytes": 0,
                    "total_ms": round((time.monotonic() - t0) * 1000, 1),
                    "found": False,
                    "skipped": False,
                    "error": "not_in_afdb",
                    "etag": None,
                }

            pdb_url = body[0]["pdbUrl"]
            s3_key = f"{s3_prefix}{accession}.pdb"

            async def _download():
                buf = io.BytesIO()
                async with client.stream("GET", pdb_url) as resp:
                    resp.raise_for_status()
                    async for chunk in resp.aiter_bytes(chunk_size=65536):
                        buf.write(chunk)
                return buf.getvalue()

            td0 = time.monotonic()
            data = await with_retries(_download)
            dl_ms = (time.monotonic() - td0) * 1000
            size_bytes = len(data)

            ok, why = is_valid_pdb_bytes(data)
            if not ok:
                return {
                    "accession": accession,
                    "status_code": status_code,
                    "meta_ms": round(meta_ms, 1),
                    "dl_ms": round(dl_ms, 1),
                    "ul_ms": 0.0,
                    "size_bytes": size_bytes,
                    "total_ms": round((time.monotonic() - t0) * 1000, 1),
                    "found": False,
                    "skipped": False,
                    "error": f"invalid_pdb: {why}",
                    "etag": None,
                }

            tu0 = time.monotonic()

            async def _upload():
                return await loop.run_in_executor(
                    None,
                    lambda: s3_client.put_object(Bucket=s3_bucket, Key=s3_key, Body=data),
                )

            uploaded = await with_retries(_upload)
            etag = uploaded["ETag"]
            ul_ms = (time.monotonic() - tu0) * 1000
            checkpoint.add(accession, etag)
            found = True

        except httpx.TimeoutException:
            error = "timeout_after_retries"
        except httpx.HTTPStatusError as e:
            error = f"http_{e.response.status_code}"
        except Exception as exc:
            error = f"{type(exc).__name__}: {exc}"

    return {
        "accession": accession,
        "status_code": status_code,
        "meta_ms": round(meta_ms, 1),
        "dl_ms": round(dl_ms, 1),
        "ul_ms": round(ul_ms, 1),
        "size_bytes": size_bytes,
        "total_ms": round((time.monotonic() - t0) * 1000, 1),
        "found": found,
        "skipped": False,
        "error": error,
        "etag": etag,
    }


async def download_proteome(
    cfg: AcquireConfig, up_id: str, *, limit: int | None = None
) -> pd.DataFrame:
    """Download all structures for one proteome to S3, with resume."""
    tsv_path = cfg.proteome_tables_dir / f"{up_id}.tsv"
    if not tsv_path.exists():
        raise FileNotFoundError(f"{tsv_path} not found — resolve proteome tables first.")

    all_accessions = pd.read_csv(tsv_path, sep="\t", usecols=["Entry"])["Entry"].dropna().tolist()
    if limit is not None:
        all_accessions = all_accessions[:limit]
    s3 = boto3.client("s3")
    checkpoint = _load_checkpoint(cfg, up_id)
    inventory = _read_inventory(cfg, up_id)
    recorded = inventory[0].get("pdb_etags", {}) if inventory else {}
    candidates = {
        acc: checkpoint.get(acc) or recorded.get(acc)
        for acc in all_accessions
        if acc in checkpoint or acc in recorded
    }
    completed = {}
    if candidates:
        current, _ = _s3_pdb_revisions(s3, cfg, up_id)
        completed = {
            acc: current[acc]
            for acc, etag in candidates.items()
            if acc in current and (not etag or etag == current[acc])
        }
    pending = [a for a in all_accessions if a not in completed]
    logger.info(
        "[%s] %d accessions (%d done, %d pending)",
        up_id,
        len(all_accessions),
        len(completed),
        len(pending),
    )

    proteome_s3_prefix = f"{cfg.structures_prefix}{up_id}/"
    sem = asyncio.Semaphore(cfg.concurrency)
    limits = httpx.Limits(
        max_connections=cfg.concurrency + 20, max_keepalive_connections=cfg.concurrency
    )
    timeout = httpx.Timeout(DOWNLOAD_TIMEOUT_S)
    loop = asyncio.get_running_loop()

    wall_start = time.monotonic()
    all_rows: list[dict] = []
    chunk_size = cfg.concurrency * 2

    if pending:
        with AppendOnlyCheckpoint(_checkpoint_path(cfg, up_id)) as checkpoint:
            async with httpx.AsyncClient(limits=limits, timeout=timeout, http2=True) as client:
                for chunk_start in range(0, len(pending), chunk_size):
                    chunk = pending[chunk_start : chunk_start + chunk_size]
                    tasks = [
                        asyncio.create_task(
                            fetch_and_upload_one(
                                client,
                                acc,
                                sem,
                                s3,
                                cfg.s3_bucket,
                                proteome_s3_prefix,
                                loop,
                                checkpoint,
                            )
                        )
                        for acc in chunk
                    ]
                    all_rows.extend(await asyncio.gather(*tasks))
                    done = chunk_start + len(chunk)
                    found_so_far = sum(1 for r in all_rows if r["found"])
                    logger.info(
                        "  [%s] %d/%d found=%d %.0fs",
                        up_id,
                        done,
                        len(pending),
                        found_so_far,
                        time.monotonic() - wall_start,
                    )

    for acc, etag in completed.items():
        all_rows.append(
            {
                "accession": acc,
                "status_code": 200,
                "meta_ms": 0.0,
                "dl_ms": 0.0,
                "ul_ms": 0.0,
                "size_bytes": math.nan,
                "total_ms": 0.0,
                "found": True,
                "skipped": True,
                "error": None,
                "etag": etag,
            }
        )

    df = pd.DataFrame(all_rows)
    df.attrs["up_id"] = up_id
    df.attrs["elapsed_s"] = time.monotonic() - wall_start
    return df


def _sequence_checkpoint_path(
    cfg: AcquireConfig, up_id: str, missing_accessions: list[str]
) -> Path:
    identity = [cfg.s3_bucket, cfg.sequences_prefix, sorted(set(missing_accessions))]
    digest = sha256(json.dumps(identity).encode()).hexdigest()
    return cfg.tmp_sequences_dir / f"{up_id}_{digest}.fasta"


async def fetch_sequences_to_s3(
    cfg: AcquireConfig, up_id: str, missing_accessions: list[str]
) -> Path | None:
    """Fetch UniProt FASTAs for the missing list, append to local + S3 with resume."""
    if not missing_accessions:
        return None
    out_path = _sequence_checkpoint_path(cfg, up_id, missing_accessions)
    cfg.tmp_sequences_dir.mkdir(parents=True, exist_ok=True)

    already_have: set[str] = set()
    if out_path.exists():
        for line in out_path.read_text().splitlines():
            acc = parse_fasta_accession(line)
            if acc:
                already_have.add(acc)
    pending = [a for a in missing_accessions if a not in already_have]
    logger.info(
        "  [%s] sequence fetch: %d total, %d cached, %d pending",
        up_id,
        len(missing_accessions),
        len(already_have),
        len(pending),
    )

    if pending:
        concurrency, timeout_s = 10, 30.0
        sem = asyncio.Semaphore(concurrency)
        limits = httpx.Limits(
            max_connections=concurrency + 5, max_keepalive_connections=concurrency
        )
        timeout = httpx.Timeout(timeout_s)

        async def fetch_one(client, acc):
            url = UNIPROT_FASTA.format(acc=acc)
            async with sem:

                async def _get():
                    resp = await client.get(url)
                    if resp.status_code == 404:
                        return resp
                    resp.raise_for_status()
                    return resp

                try:
                    r = await with_retries(_get)
                    if r.status_code == 200 and r.text:
                        return acc, r.text, None
                    return acc, "", f"HTTP {r.status_code}"
                except httpx.TimeoutException:
                    return acc, "", "timeout_after_retries"
                except Exception as e:
                    return acc, "", f"{type(e).__name__}: {e}"

        failures = []
        with out_path.open("a") as fasta_fp:
            async with httpx.AsyncClient(limits=limits, timeout=timeout, http2=True) as client:
                chunk_size = concurrency * 5
                for i in range(0, len(pending), chunk_size):
                    chunk = pending[i : i + chunk_size]
                    tasks = [asyncio.create_task(fetch_one(client, a)) for a in chunk]
                    for _acc, fa, err in await asyncio.gather(*tasks):
                        if fa and not err:
                            fasta_fp.write(fa)
                        elif err != "HTTP 404":
                            failures.append(f"{_acc}: {err}")
                    fasta_fp.flush()
        if failures:
            raise RuntimeError(f"[{up_id}] unresolved sequence transfers: {', '.join(failures)}")

    s3 = boto3.client("s3")
    s3_key = f"{cfg.sequences_prefix}{up_id}.fasta"
    s3.upload_file(str(out_path), cfg.s3_bucket, s3_key)
    logger.info("  [%s] uploaded sequences to s3://%s/%s", up_id, cfg.s3_bucket, s3_key)
    return out_path


async def process_proteome(
    cfg: AcquireConfig,
    up_id: str,
    *,
    force: bool = False,
    limit: int | None = None,
    cleanup: bool = True,
) -> dict:
    """Full per-proteome pipeline. Short-circuits if already complete (unless force)."""
    completed = None if force else _completed_inventory(cfg, up_id)
    if completed is None and not force and limit is None:
        completed = _adopt_legacy_inventory(cfg, up_id)
    if completed is not None:
        present_count, missing_count = completed
        logger.info(
            "[%s] already complete (%d present, %d missing) — skipping",
            up_id,
            present_count,
            missing_count,
        )
        return {"up_id": up_id, "present": present_count, "missing": missing_count, "skipped": True}

    if force and limit is None:
        # A failed forced refresh must not leave an old completion claim reusable.
        for path in reversed(_inventory_paths(cfg, up_id)):
            path.unlink(missing_ok=True)
    df = await download_proteome(cfg, up_id, limit=limit)
    cfg.present_genes_dir.mkdir(parents=True, exist_ok=True)
    log_path = cfg.present_genes_dir / f"{up_id}_download_log.csv"
    df.drop(columns="etag", errors="ignore").to_csv(
        log_path, mode="a", header=not log_path.exists(), index=False
    )
    unresolved = df[
        ~df["found"] & (df.get("error", pd.Series("", index=df.index)) != "not_in_afdb")
    ]
    if not unresolved.empty:
        raise RuntimeError(
            f"[{up_id}] unresolved structure transfers for {len(unresolved)} accession(s); "
            f"retry acquisition (successful checkpoints retained); see {log_path}"
        )
    present = df[df["found"]]["accession"].tolist()
    missing = df[~df["found"]]["accession"].tolist()

    logger.info("[%s] present: %d  missing: %d", up_id, len(present), len(missing))

    # A limited smoke run retains uploaded structures and their accession
    # checkpoints, but must not publish full-proteome sequences or completion
    # lists. The next unrestricted run resumes the remaining accessions.
    fasta_path = None
    if limit is None:
        fasta_path = await fetch_sequences_to_s3(cfg, up_id, missing)
        _write_inventory(
            cfg,
            up_id,
            present,
            missing,
            pdb_etags=dict(zip(present, df.loc[df["found"], "etag"], strict=True)),
            fasta_sha256=sha256(fasta_path.read_bytes()).hexdigest() if fasta_path else None,
        )

    if cleanup and fasta_path is not None:
        fasta_path.unlink(missing_ok=True)
    return {
        "up_id": up_id,
        "present": len(present),
        "missing": len(missing),
        "bytes": int(df["size_bytes"].dropna().sum()),
        "fasta_path": str(fasta_path) if fasta_path else None,
        "skipped": False,
    }


# ---------------------------------------------------------------------------
# Non-UniProt proteomes (Ensembl-Fungi peptide FASTA fallback)
# ---------------------------------------------------------------------------


def _download_text_or_gzip(url: str) -> str:
    r = requests.get(url, timeout=600)
    r.raise_for_status()
    raw = r.content
    if url.endswith(".gz") or raw[:2] == b"\x1f\x8b":
        return gzip.decompress(raw).decode("utf-8", errors="replace")
    return raw.decode("utf-8", errors="replace")


def process_non_uniprot_proteome(
    cfg: AcquireConfig, up_id: str, fasta_url: str, *, force: bool = False
) -> dict:
    """Download a non-UniProt peptide FASTA, parse accessions, push to S3, write gene lists."""
    if not force and (
        _completed_inventory(cfg, up_id) is not None
        or _adopt_legacy_inventory(cfg, up_id) is not None
    ):
        logger.info("[%s] already complete — skipping", up_id)
        return {"up_id": up_id, "skipped": True}
    if force:
        for path in reversed(_inventory_paths(cfg, up_id)):
            path.unlink(missing_ok=True)

    logger.info("[%s] fetching peptide FASTA from %s", up_id, fasta_url)
    fasta_text = _download_text_or_gzip(fasta_url)
    accessions = [parse_fasta_accession(ln) for ln in fasta_text.splitlines() if ln.startswith(">")]
    accessions = [a for a in accessions if a]
    if not accessions:
        raise RuntimeError(f"[{up_id}] parsed zero records — header format may have changed")

    s3 = boto3.client("s3")
    s3.put_object(
        Bucket=cfg.s3_bucket,
        Key=f"{cfg.sequences_prefix}{up_id}.fasta",
        Body=fasta_text.encode("utf-8"),
    )
    _write_inventory(
        cfg,
        up_id,
        [],
        list(set(accessions)),
        pdb_etags={},
        fasta_sha256=sha256(fasta_text.encode()).hexdigest(),
    )
    logger.info("[%s] wrote empty present + %d missing", up_id, len(set(accessions)))
    return {"up_id": up_id, "present": 0, "missing": len(set(accessions)), "skipped": False}


# ---------------------------------------------------------------------------
# Proteome resolution (samplesheet → UP IDs → per-proteome accession TSVs)
# ---------------------------------------------------------------------------


def resolve_up_ids(samplesheet: Path, overrides: dict[str, str]) -> list[str]:
    df = pd.read_csv(samplesheet)
    for species, up_id in overrides.items():
        mask = df["species"] == species
        if mask.any():
            df.loc[mask, "input_data"] = up_id
    return df["input_data"].str.strip().tolist()


def ensure_proteome_tables(cfg: AcquireConfig, up_ids: list[str]) -> None:
    """Fetch each proteome's UniProt TSV (accession list) into proteome_tables_dir (cached)."""
    cfg.proteome_tables_dir.mkdir(parents=True, exist_ok=True)
    for up in up_ids:
        out_tsv = cfg.proteome_tables_dir / f"{up}.tsv"
        if out_tsv.exists():
            continue
        try:
            r = _session.get(
                UNIPROT_STREAM,
                params={"query": f"proteome:{up}", "format": "tsv", "fields": PROTEOME_FIELDS},
                timeout=300,
            )
            r.raise_for_status()
            out_tsv.write_text(r.text)
            logger.info("[%s] fetched proteome table (%d rows)", up, max(0, r.text.count("\n") - 1))
        except Exception as e:
            logger.warning("[%s] proteome fetch failed: %s", up, e)
        time.sleep(0.2)


def _build_cfg(args, cfg) -> AcquireConfig:
    present_genes_dir = args.present_genes_dir or cfg.afdb_present_genes_dir
    work_dir = args.work_dir or (present_genes_dir.parent / "afdb_check_output")
    return AcquireConfig(
        s3_bucket=args.bucket or cfg.afdb_bucket,
        structures_prefix=_slash(args.structures_prefix or cfg.afdb_structures_prefix),
        sequences_prefix=_slash(args.sequences_prefix),
        present_genes_dir=Path(present_genes_dir),
        work_dir=Path(work_dir),
        concurrency=args.concurrency,
        overrides=DEFAULT_OVERRIDES,
        non_uniprot=DEFAULT_NON_UNIPROT_PROTEOMES,
    )


def _slash(prefix: str) -> str:
    return prefix if prefix.endswith("/") else prefix + "/"


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.acquire.acquire_structures",
        description="Download AFDB v6 structures for every NovelTree proteome to S3.",
    )
    p.add_argument(
        "--samplesheet",
        type=Path,
        required=True,
        help="NovelTree sample sheet CSV (columns: species, input_data).",
    )
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument(
        "--bucket", default=None, help="Override S3 output bucket (default afdb.bucket)."
    )
    p.add_argument(
        "--structures-prefix",
        default=None,
        help="Override S3 structures key prefix (default afdb.structures_prefix).",
    )
    p.add_argument(
        "--sequences-prefix",
        default="fold_api_sequences/",
        help="S3 key prefix for missing-accession FASTAs.",
    )
    p.add_argument(
        "--present-genes-dir",
        type=Path,
        default=None,
        help="Where to write *_present_genes.txt (default afdb_present_genes_dir).",
    )
    p.add_argument(
        "--work-dir",
        type=Path,
        default=None,
        help="Scratch dir for proteome tables / tmp sequences.",
    )
    p.add_argument("--concurrency", type=int, default=DEFAULT_CONCURRENCY)
    p.add_argument(
        "--force",
        action="store_true",
        help="Rebuild completed inventories, reusing successful uploads to this destination.",
    )
    p.add_argument(
        "--test",
        action="store_true",
        help="Smoke test: smallest proteome only, capped accessions. "
        "NOTE: still downloads up to 5 structures if the smallest "
        "proteome isn't already complete — use --dry-run for a "
        "guaranteed no-download idempotency check.",
    )
    p.add_argument(
        "--dry-run",
        action="store_true",
        help="Report the per-proteome skip/download plan and exit, making "
        "NO network calls (no UniProt, no AFDB). Use to verify "
        "idempotency without initiating any download.",
    )
    p.add_argument(
        "--qc",
        action="store_true",
        help="After the run, write proteome-size QC (per-proteome summary CSV + "
        "size histogram) to the work dir. (GBIF/pLDDT QC from the notebook "
        "are intentionally not ported.)",
    )
    p.add_argument(
        "--verify",
        action="store_true",
        help="Read-only S3 integrity audit (NOT offline — makes S3 list/get calls): "
        "per completed proteome, compare UniProt-TSV accessions vs S3 PDBs vs S3 "
        "FASTA and write verification_detail/ + v6_verification.csv. Exits "
        "non-zero on genuine problems (missing structures / dups / overlap).",
    )
    return p


def _write_qc_report(cfg: AcquireConfig, summary: list[dict]) -> None:
    """Post-run proteome-size QC: a per-proteome summary CSV + a size histogram.

    Ported from the notebook's proteome-size QC. (The notebook's GBIF taxonomy check
    and pLDDT QC are intentionally NOT ported.)
    """
    rows = [
        {
            "up_id": r.get("up_id"),
            "present": r.get("present", 0) or 0,
            "missing": r.get("missing", 0) or 0,
            "total": (r.get("present", 0) or 0) + (r.get("missing", 0) or 0),
        }
        for r in summary
        if not r.get("error")
    ]
    if not rows:
        logger.warning("--qc: no successful proteomes to summarize")
        return
    df = pd.DataFrame(rows).sort_values("total", ascending=False)
    cfg.work_dir.mkdir(parents=True, exist_ok=True)
    csv_path = cfg.work_dir / "proteome_size_summary.csv"
    df.to_csv(csv_path, index=False)
    logger.info("--qc: wrote %s (%d proteomes)", csv_path, len(df))
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7, 4))
        ax.hist(df["total"], bins=30, color="#4C72B0", edgecolor="white")
        ax.set_xlabel("proteome size (genes)")
        ax.set_ylabel("number of proteomes")
        ax.set_title("AFDB proteome sizes")
        fig.tight_layout()
        png_path = cfg.work_dir / "proteome_size_hist.png"
        fig.savefig(png_path)
        plt.close(fig)
        logger.info("--qc: wrote %s", png_path)
    except Exception as e:  # noqa: BLE001 - QC is best-effort; never fail the run on a plot
        logger.warning("--qc: histogram skipped (%s)", e)


# --------------------------------------------------------------------------- #
# --verify: read-only S3 integrity audit (afdb_download.ipynb §7).
# NOT offline: makes S3 LIST/GET calls. Compares three accession sources per
# proteome -- UniProt TSV vs S3 PDBs vs S3 FASTA -- and flags divergence.
# --------------------------------------------------------------------------- #
_PDB_NAME_RE = re.compile(r"([A-Z0-9]+)\.pdb$")


def _dups(seen: list[str]) -> list[str]:
    counts: dict[str, int] = {}
    for a in seen:
        counts[a] = counts.get(a, 0) + 1
    return sorted(a for a, c in counts.items() if c > 1)


def _s3_pdb_revisions(s3, cfg: AcquireConfig, up_id: str) -> tuple[dict[str, str], list[str]]:
    """ETags for exact PDB keys under the proteome's configured prefix."""
    paginator = s3.get_paginator("list_objects_v2")
    prefix = f"{cfg.structures_prefix}{up_id}/"
    revisions = {}
    duplicates = []
    for page in paginator.paginate(Bucket=cfg.s3_bucket, Prefix=prefix):
        for obj in page.get("Contents", []) or []:
            m = _PDB_NAME_RE.fullmatch(obj["Key"][len(prefix) :])
            if m:
                acc = m.group(1)
                if acc in revisions:
                    duplicates.append(acc)
                revisions[acc] = obj["ETag"]
    return revisions, sorted(set(duplicates))


def _s3_pdb_accessions(s3, cfg: AcquireConfig, up_id: str) -> tuple[set[str], list[str]]:
    revisions, duplicates = _s3_pdb_revisions(s3, cfg, up_id)
    return set(revisions), duplicates


def _s3_fasta(s3, cfg: AcquireConfig, up_id: str) -> bytes | None:
    from botocore.exceptions import ClientError

    key = f"{cfg.sequences_prefix}{up_id}.fasta"
    try:
        return s3.get_object(Bucket=cfg.s3_bucket, Key=key)["Body"].read()
    except ClientError as e:
        if e.response.get("Error", {}).get("Code") in ("NoSuchKey", "404", "NoSuchBucket"):
            return None
        raise


def _fasta_accessions(body: bytes | None) -> tuple[set[str], list[str]]:
    seen = [
        a for a in (parse_fasta_accession(ln) for ln in (body or b"").decode().splitlines()) if a
    ]
    return set(seen), _dups(seen)


def _s3_fasta_accessions(s3, cfg: AcquireConfig, up_id: str) -> tuple[set[str], list[str]]:
    return _fasta_accessions(_s3_fasta(s3, cfg, up_id))


def _tsv_accessions(cfg: AcquireConfig, up_id: str) -> set[str]:
    """UniProt `Entry` accessions from the cached proteome TSV (empty set if missing/empty)."""
    tsv = cfg.proteome_tables_dir / f"{up_id}.tsv"
    if not tsv.exists():
        return set()
    try:
        return set(pd.read_csv(tsv, sep="\t", usecols=["Entry"])["Entry"].dropna())
    except (ValueError, KeyError, pd.errors.EmptyDataError):
        return set()


def _write_verification_detail(
    path: Path,
    up: str,
    tsv_n: int,
    pdb_n: int,
    fasta_n: int,
    missing: set[str],
    extra: set[str],
    overlap: set[str],
    pdb_dups: list[str],
    fasta_dups: list[str],
) -> None:
    with path.open("w") as f:
        f.write(f"Proteome: {up}\n")
        f.write(f"TSV total:           {tsv_n:,}\n")
        f.write(f"S3 PDB unique:       {pdb_n:,}\n")
        f.write(f"S3 FASTA unique:     {fasta_n:,}\n\n")
        for label, items in (
            (f"{len(missing)} accession(s) MISSING (in TSV, not in S3)", sorted(missing)),
            (f"{len(extra)} accession(s) EXTRA (in S3, not in TSV)", sorted(extra)),
            (f"{len(overlap)} accession(s) IN BOTH PDB AND FASTA", sorted(overlap)),
            (f"{len(pdb_dups)} accession(s) DUPLICATED in PDB folder", pdb_dups),
            (f"{len(fasta_dups)} accession(s) DUPLICATED in FASTA file", fasta_dups),
        ):
            if items:
                f.write(f"--- {label} ---\n")
                f.write("\n".join(items) + "\n\n")


def _write_verification_report(cfg: AcquireConfig, up_ids: list[str]) -> int:
    """Audit every completed proteome; write detail files + v6_verification.csv.

    Returns the number of proteomes with *genuine* problems (missing structures,
    per-source duplicates, or PDB/FASTA overlap). `extra`-only rows -- expected for
    non-UniProt proteomes whose TSV is empty -- are reported but do NOT count.
    """
    s3 = boto3.client("s3")
    to_verify = [
        up
        for up in up_ids
        if (cfg.present_genes_dir / f"{up}_present_genes.txt").exists()
        and (cfg.present_genes_dir / f"{up}_missing_genes.txt").exists()
    ]
    if not to_verify:
        logger.warning(
            "--verify: no completed proteomes found (need both "
            "%s/<UP>_present_genes.txt and _missing_genes.txt)",
            cfg.present_genes_dir,
        )
        return 0

    detail_dir = cfg.work_dir / "verification_detail"
    detail_dir.mkdir(parents=True, exist_ok=True)
    logger.info(
        "--verify: auditing %d completed proteome(s) against S3 (read-only)...", len(to_verify)
    )

    rows = []
    n_problems = 0
    for i, up in enumerate(to_verify, 1):
        tsv_accs = _tsv_accessions(cfg, up)
        pdb_accs, pdb_dups = _s3_pdb_accessions(s3, cfg, up)
        fasta_accs, fasta_dups = _s3_fasta_accessions(s3, cfg, up)

        s3_accs = pdb_accs | fasta_accs
        missing = tsv_accs - s3_accs
        extra = s3_accs - tsv_accs
        overlap = pdb_accs & fasta_accs

        ok = not (missing or extra or overlap or pdb_dups or fasta_dups)
        # `extra` alone (e.g. non-UniProt proteomes with empty TSV) is informational,
        # not a download failure -- exclude it from the exit-gating problem count.
        genuine = bool(missing or overlap or pdb_dups or fasta_dups)
        note = ""
        if extra and not tsv_accs and up in cfg.non_uniprot:
            note = "non_uniprot(empty TSV; extra expected)"
        if genuine:
            n_problems += 1

        rows.append(
            {
                "up_id": up,
                "tsv_total": len(tsv_accs),
                "s3_pdb": len(pdb_accs),
                "s3_fasta": len(fasta_accs),
                "s3_total": len(s3_accs),
                "missing": len(missing),
                "extra": len(extra),
                "overlap_pdb_fasta": len(overlap),
                "pdb_duplicates": len(pdb_dups),
                "fasta_duplicates": len(fasta_dups),
                "match": ok,
                "genuine_problem": genuine,
                "note": note,
            }
        )

        # Machine-readable missing list (consumed by recovery); remove when empty.
        struct = detail_dir / f"{up}_missing.txt"
        if missing:
            struct.write_text("\n".join(sorted(missing)) + "\n")
        elif struct.exists():
            struct.unlink()

        if not ok:
            _write_verification_detail(
                detail_dir / f"{up}_verification.txt",
                up,
                len(tsv_accs),
                len(pdb_accs),
                len(fasta_accs),
                missing,
                extra,
                overlap,
                pdb_dups,
                fasta_dups,
            )

        flag = "OK    " if ok else ("EXTRA " if not genuine else "ISSUES")
        logger.info(
            "[verify] [%2d/%d] %-12s %s tsv=%6d pdb=%6d fasta=%5d "
            "missing=%3d extra=%3d overlap=%3d dups=%d/%d %s",
            i,
            len(to_verify),
            up,
            flag,
            len(tsv_accs),
            len(pdb_accs),
            len(fasta_accs),
            len(missing),
            len(extra),
            len(overlap),
            len(pdb_dups),
            len(fasta_dups),
            note,
        )

    df = pd.DataFrame(rows)
    out_csv = cfg.work_dir / "v6_verification.csv"
    df.to_csv(out_csv, index=False)
    n_clean = int(df["match"].sum())
    logger.info(
        "--verify: %d verified, %d clean, %d with genuine problems -> %s",
        len(df),
        n_clean,
        n_problems,
        out_csv,
    )
    if n_problems:
        logger.warning(
            "--verify: %d proteome(s) have missing structures / dups / overlap; "
            "see %s/*_verification.txt",
            n_problems,
            detail_dir,
        )
    return n_problems


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    cfg_pipeline = load_config(args.config)
    acfg = _build_cfg(args, cfg_pipeline)

    up_ids = resolve_up_ids(args.samplesheet, acfg.overrides)
    logger.info("resolved %d UP ID(s) from %s", len(up_ids), args.samplesheet)

    # Dry-run: report the skip/download plan WITHOUT any network call. Must run
    # before ensure_proteome_tables (which would fetch UniProt TSVs).
    if args.dry_run:
        n_skip = n_dl = 0
        for up in up_ids:
            if not args.force and _completed_inventory(acfg, up, verify_objects=False) is not None:
                logger.info("[dry-run] %s: local inventory recorded; verify destination on run", up)
                n_skip += 1
            else:
                why = "--force set" if args.force else "no completed inventory for this destination"
                logger.info("[dry-run] %s: %s -> WOULD DOWNLOAD", up, why)
                n_dl += 1
        logger.info(
            "[dry-run] %d/%d have local inventories to verify; %d need acquisition. "
            "No network calls made.",
            n_skip,
            len(up_ids),
            n_dl,
        )
        return 0 if n_dl == 0 else 2  # exit 2 signals "a real run would download"

    ensure_proteome_tables(acfg, up_ids)

    # Read-only integrity audit against S3 (standalone; runs after the TSVs exist,
    # before any download). Exit non-zero iff genuine problems were found.
    if args.verify:
        n_problems = _write_verification_report(acfg, up_ids)
        return 1 if n_problems else 0

    if args.test:
        # Smallest proteome (by TSV row count), capped to a handful of accessions.
        def _nrows(up):
            t = acfg.proteome_tables_dir / f"{up}.tsv"
            return sum(1 for _ in t.open()) - 1 if t.exists() else 0

        candidates = [u for u in up_ids if u not in acfg.non_uniprot and _nrows(u) > 0]
        if not candidates:
            logger.error("no proteome with accessions available for --test")
            return 1
        smallest = min(candidates, key=_nrows)
        logger.info(
            "[test] smallest proteome=%s (%d accessions); capping to 5", smallest, _nrows(smallest)
        )
        asyncio.run(process_proteome(acfg, smallest, force=args.force, limit=5))
        return 0

    summary = []
    for up in up_ids:
        if up in acfg.non_uniprot:
            summary.append(
                process_non_uniprot_proteome(acfg, up, acfg.non_uniprot[up], force=args.force)
            )
            continue
        try:
            summary.append(asyncio.run(process_proteome(acfg, up, force=args.force)))
        except Exception as e:
            logger.exception("[%s] FAILED", up)
            summary.append({"up_id": up, "error": str(e)})
    n_fail = sum(1 for r in summary if r.get("error"))
    logger.info("done: %d proteomes, %d failed", len(summary), n_fail)
    if args.qc:
        _write_qc_report(acfg, summary)
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
