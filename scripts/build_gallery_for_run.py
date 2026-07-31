#!/usr/bin/env python3
"""Standalone helper — render a local gallery for a run whose figures live on S3.

`make figures` writes every PNG to `data/figures/` AND mirrors it to the run's
S3 figures prefix. This script rebuilds a browsable gallery for ANY run_id by
DOWNLOADING that run's figures from S3 into a local dir next to the output HTML,
then rendering the standard gallery over those local files — useful when a
different run_id is currently active in `data/` and you want to inspect an older
run without disturbing it.

(For a full re-render — re-run triage + re-execute the figures notebook — use
`build_figures_for_run.py` instead. This script does NOT regenerate figures.)

Writes the gallery to `--out` (default `/tmp/<run_id>_gallery.html`) with the
downloaded PNGs alongside it under `<out_dir>/<run_id>_figures/`. Read-only
against `data/`, so it is safe to run concurrently with an active pipeline.

Usage:
    python scripts/build_gallery_for_run.py 2026_06_test10
    python scripts/build_gallery_for_run.py 2026_06_test10 --out gallery.html
"""

from __future__ import annotations
import argparse
import sys
from dataclasses import replace
from pathlib import Path

import boto3  # noqa: F401  # imported for fsspec credential discovery

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "pipeline"))

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import figures as fig_lib


def _download(uri: str, dst: Path) -> str:
    """Download one S3 object to a local path (creating parents); return the path."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    with bio_io.open_for_read(uri, mode="rb") as fh:
        dst.write_bytes(fh.read())
    return str(dst)


def main(run_id: str, out_path: Path) -> int:
    cfg = load_config()
    # Override BOTH run_id AND the (pre-resolved) s3_prefix so paths.* + the
    # gallery's metadata strip reflect the target run, not the currently-pinned
    # one. `dataclasses.replace` is the safe way since Config is frozen.
    new_prefix = cfg.s3_prefix.replace(cfg.run_id, run_id)
    cfg = replace(cfg, run_id=run_id, s3_prefix=new_prefix)

    # Discover figures on S3 under this run prefix, download them next to the
    # output HTML so the gallery's relative `<img>` paths resolve locally.
    agg_prefix = f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/figures/aggregate/"
    per_og_root = f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/figures/per_og/"
    local_root = out_path.parent / f"{run_id}_figures"

    try:
        aggregate_names = [n for n in bio_io.listdir(agg_prefix) if n.endswith(".png")]
    except FileNotFoundError:
        aggregate_names = []
    aggregate_uris = [
        _download(agg_prefix + n, local_root / "aggregate" / n) for n in aggregate_names
    ]

    per_og_uris: dict[str, list[str]] = {}
    try:
        og_dirs = bio_io.listdir(per_og_root)
    except FileNotFoundError:
        og_dirs = []
    for og in og_dirs:
        og_prefix = per_og_root + og + "/"
        try:
            names = [n for n in bio_io.listdir(og_prefix) if n.endswith(".png")]
        except FileNotFoundError:
            continue
        images = [_download(og_prefix + n, local_root / "per_og" / og / n) for n in names]
        if images:
            per_og_uris[og] = images

    print(
        f"run_id={run_id}: downloaded {len(aggregate_uris)} aggregate + "
        f"{sum(len(v) for v in per_og_uris.values())} per-OG figure(s) "
        f"across {len(per_og_uris)} OG(s) to {local_root}"
    )

    if not aggregate_uris and not per_og_uris:
        print(f"  NO figures found at {agg_prefix} or {per_og_root}", file=sys.stderr)
        print("  Did `make figures` ever run for this run_id?", file=sys.stderr)
        return 1

    # Triage CSV is local-only; we don't have a copy for any non-current run,
    # so suppress the table block explicitly rather than relying on the
    # auto-default fallback (which would silently load the currently-active
    # run's CSV).
    fig_lib.generate_gallery(
        cfg=cfg,
        aggregate_uris=aggregate_uris,
        per_og_uris=per_og_uris,
        output_path=out_path,
        effective_mode="snapshot",
        extra_metadata={"snapshot_for": run_id, "source": "S3 download"},
        disable_triage_table=True,
        # human_orthologs_tsv left as None → auto-loads default if present
    )
    print(f"\n→ Open: file://{out_path}")
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("run_id", help="run_id to snapshot (e.g. 2026_06_test10)")
    parser.add_argument(
        "--out",
        type=Path,
        default=None,
        help="Output HTML path (default: /tmp/<run_id>_gallery.html)",
    )
    args = parser.parse_args()
    out = args.out if args.out is not None else Path(f"/tmp/{args.run_id}_gallery.html")
    sys.exit(main(args.run_id, out))
