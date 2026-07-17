#!/usr/bin/env python3
"""Standalone helper — read-only gallery from existing S3 figures.

(For a full re-render — re-run triage + re-execute the figures notebook — use
`build_figures_for_run.py` instead. This script does NOT regenerate figures.)

Render the interactive HTML gallery for ANY run_id, reading figures from S3
without touching the local `data/` state — useful when a different run_id is
currently active (e.g. you want to inspect an older run's results while a
new `2026_06_full473` snakemake is still grinding).

Writes the standalone gallery to `--out` (default `/tmp/<run_id>_gallery.html`).
No write operations against `data/` or `.snakemake/`, so this is safe to run
concurrently with an active snakemake / make-figures invocation.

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


def main(run_id: str, out_path: Path) -> int:
    cfg = load_config()
    # Override BOTH run_id AND the (pre-resolved) s3_prefix so paths.* + the
    # gallery's metadata strip reflect the target run, not the currently-pinned
    # one. `dataclasses.replace` is the safe way since Config is frozen.
    new_prefix = cfg.s3_prefix.replace(cfg.run_id, run_id)
    cfg = replace(cfg, run_id=run_id, s3_prefix=new_prefix)

    # Discover figures on S3 under this run prefix.
    agg_prefix = f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/figures/aggregate/"
    per_og_root = f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/figures/per_og/"

    try:
        aggregate_names = [n for n in bio_io.listdir(agg_prefix) if n.endswith(".png")]
    except FileNotFoundError:
        aggregate_names = []
    aggregate_uris = [agg_prefix + n for n in aggregate_names]

    per_og_uris: dict[str, list[str]] = {}
    try:
        og_dirs = bio_io.listdir(per_og_root)
    except FileNotFoundError:
        og_dirs = []
    for og in og_dirs:
        og_prefix = per_og_root + og + "/"
        try:
            images = [og_prefix + n for n in bio_io.listdir(og_prefix) if n.endswith(".png")]
        except FileNotFoundError:
            continue
        if images:
            per_og_uris[og] = images

    print(
        f"run_id={run_id}: found {len(aggregate_uris)} aggregate + "
        f"{sum(len(v) for v in per_og_uris.values())} per-OG figure(s) "
        f"across {len(per_og_uris)} OG(s)"
    )

    if not aggregate_uris and not per_og_uris:
        print(f"  NO figures found at {agg_prefix} or {per_og_root}", file=sys.stderr)
        print("  Did `make figures FIGURES_DEST=s3` ever run for this run_id?", file=sys.stderr)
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
        extra_metadata={"snapshot_for": run_id, "source": "S3 listing"},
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
