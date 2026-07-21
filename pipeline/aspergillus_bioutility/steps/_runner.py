"""Shared per-OG step-CLI machinery.

Every standalone ``steps/*.py`` joblib CLI runs the same loop: fan a resolved OG
list across ``--parallel`` workers, wrap any per-OG failure into an error row so
one bad OG doesn't abort the whole batch, then write the concatenated
one-row-per-OG summary atomically. This module owns that loop so each per-step
CLI only declares its own flags and the one ``lib.process_orthogroup`` call —
removing the ~40 lines of identical fan-out/error-handling boilerplate that used
to live in every step module.
"""

from __future__ import annotations
import logging
from collections.abc import Callable
from pathlib import Path

import pandas as pd
from joblib import Parallel, delayed

from aspergillus_bioutility import io as bio_io

logger = logging.getLogger(__name__)


def error_row(og: str, exc: BaseException) -> dict:
    """The canonical per-OG failure row — one definition, shared by every step
    (was copy-pasted into each ``steps/*.py``). Kept schema-compatible with the
    success summaries' common envelope (``orthogroup``/``skipped``/``paths_written``)
    so a failed OG still concatenates cleanly into the summary CSV."""
    return {"orthogroup": og, "error": repr(exc), "skipped": False, "paths_written": []}


def _safe(fn: Callable[..., dict], og: str, kwargs: dict) -> dict:
    try:
        return fn(og, **kwargs)
    except Exception as exc:  # noqa: BLE001 — isolate one OG's failure from the batch
        logger.exception("%s: failed", og)
        return error_row(og, exc)


def fan_out(fn: Callable[..., dict], ogs: list[str], *, parallel: int = 1, **kwargs) -> list[dict]:
    """Run ``fn(og, **kwargs)`` for every OG (joblib fan-out at ``parallel``),
    isolating per-OG failures into error rows. Returns the result-dict list —
    for steps that post-process before writing (e.g. a corpus-relative composite)."""
    if parallel > 1:
        return list(
            Parallel(n_jobs=parallel, backend="loky")(delayed(_safe)(fn, og, kwargs) for og in ogs)
        )
    return [_safe(fn, og, kwargs) for og in ogs]


def write_summary(results: list[dict], summary_path: Path) -> int:
    """Write the concatenated one-row-per-OG summary atomically; return 0 if no
    OG errored, else 1. Atomic so a SIGKILL / concurrent aggregator never sees a
    half-written canonical summary."""
    bio_io.atomic_write_dataframe(pd.DataFrame(results), summary_path, index=False)
    n_fail = sum(1 for r in results if r.get("error"))
    logger.info("Done. ok=%d failed=%d  summary -> %s", len(results) - n_fail, n_fail, summary_path)
    return 0 if n_fail == 0 else 1


def run_per_og(
    fn: Callable[..., dict],
    ogs: list[str],
    summary_path: Path,
    *,
    parallel: int = 1,
    **kwargs,
) -> int:
    """Fan ``fn(og, **kwargs)`` across the OGs, then write the summary; return
    0 if all OGs succeeded, else 1. The common case — ``fan_out`` +
    ``write_summary`` for steps that need no post-processing."""
    return write_summary(fan_out(fn, ogs, parallel=parallel, **kwargs), summary_path)
