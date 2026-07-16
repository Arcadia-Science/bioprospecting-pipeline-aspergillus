"""Shared fragment helpers for the per-OG sentinel-cum-summary model.

Both orchestrators (the Snakefile and the Nextflow port) fan every step out
per-OG and persist each OG's `process_orthogroup` return dict as a single-row
CSV "fragment". An aggregate step then concatenates all fragments into the
canonical `paths.*_local()` summary CSV.

This module is the single source of truth for that serialization + concat
logic so the two orchestrators stay byte-for-byte in lockstep. It was lifted
verbatim out of the Snakefile (`_write_fragment` / `_concatenate_fragments`);
the Snakefile now imports these.
"""

from __future__ import annotations
from collections.abc import Collection, Iterable
from pathlib import Path

import pandas as pd

from aspergillus_bioutility import io as bio_io


def write_fragment(fragment_path: str | Path, result: dict) -> None:
    """Persist one OG's `process_orthogroup` result as a single-row CSV.

    Routes through `bio_io.atomic_write_dataframe` so the partial filename
    includes the writer's PID + uuid — concurrent executions never collide and
    a SIGKILL leaves an identifiable orphan that `make snakemake-clean` sweeps.

    Lists are serialised to `;`-joined strings so they round-trip cleanly
    through CSV.
    """
    row = {
        k: (";".join(map(str, v)) if isinstance(v, list) else v)
        for k, v in result.items()
    }
    bio_io.atomic_write_dataframe(pd.DataFrame([row]), Path(fragment_path), index=False)


def concatenate_fragments(
    step: str,
    fragment_paths: Iterable[str | Path],
    target_path: str | Path,
    expected_ogs: Collection[str],
) -> None:
    """Concatenate every per-OG fragment for a step into the canonical summary.

    Fails loudly if zero fragments exist but OGs were requested — silently
    writing an empty CSV would let downstream `make figures` quietly skip
    plots and hide the fact that no per-OG jobs ran.

    When some fragments exist but fewer than expected (typically because a
    keep-going run left some per-OG jobs failed), still writes the canonical
    summary so partial progress isn't lost — BUT also writes a sibling
    `.incomplete` sentinel listing the missing OGs. Downstream consumers
    (triage, figures) read the sentinel and flag the run as partial.

    `fragment_paths` is the explicit list of per-OG fragment CSVs (each named
    `<og>.csv`); the OG id is recovered from each file's stem. The caller
    supplies the list so this works identically whether fragments were
    discovered by a Snakemake glob or staged into a Nextflow task's CWD.
    """
    fragments = sorted(Path(p) for p in fragment_paths)
    target_path = Path(target_path)
    expected_ogs = set(expected_ogs)
    incomplete_sentinel = target_path.with_suffix(target_path.suffix + ".incomplete")
    # Drop any stale sentinel from a prior run; we'll re-write below if needed.
    incomplete_sentinel.unlink(missing_ok=True)
    if not fragments:
        if expected_ogs:
            raise RuntimeError(
                f"aggregate_{step}: no per-OG fragments found but "
                f"{len(expected_ogs)} OG(s) were requested. Re-run to populate "
                "the per-OG sentinels first."
            )
        # No OGs requested — fine to emit an empty (headerless) sentinel.
        bio_io.atomic_write_text(target_path, "")
        return
    if len(fragments) < len(expected_ogs):
        found_ogs = {f.stem for f in fragments}
        missing = sorted(expected_ogs - found_ogs)
        print(
            f"[aggregate] WARNING: aggregate_{step} has {len(fragments)}/"
            f"{len(expected_ogs)} fragments — {len(missing)} OG(s) failed or "
            f"were not run. Writing partial summary; downstream readers will "
            f"see {incomplete_sentinel.name} and flag the run as partial."
        )
        # Sentinel body: one missing OG per line. Cheap to inspect and lets
        # operators script `xargs` re-runs of the gaps if desired.
        bio_io.atomic_write_text(incomplete_sentinel, "\n".join(missing) + "\n")
    df = pd.concat([pd.read_csv(f) for f in fragments], ignore_index=True)
    # Atomic write: a SIGKILL between concat and write must not leave a
    # half-written canonical summary that the next run treats as the target.
    bio_io.atomic_write_dataframe(df, target_path, index=False)
