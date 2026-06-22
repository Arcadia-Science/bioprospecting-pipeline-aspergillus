#!/usr/bin/env python3
"""Build the triage table + interactive gallery for a SPECIFIC run_id without
touching any state the currently-active snakemake run cares about.

Sidesteps the normal triage flow by:
  1. Loading the standard cfg, then `dataclasses.replace`-ing it so
     `run_id`, `s3_prefix`, and `local_results_dir` ALL point at an isolated
     `/tmp/<run_id>_isolated/` directory instead of `data/`. The frozen Config
     dataclass + `replace` means we don't mutate any module-level state.
  2. Reading the OG list from a text file you provide (since the local
     summary CSVs that triage normally uses to discover candidate OGs were
     wiped before the active run started). Monkey-patches
     `_candidate_ogs_for_*` to return this list — the OG list is the only
     thing those functions provide that we can't reconstruct from S3.
  3. Letting `lib.triage()` do the real work — it reads the per-OG modality
     CSVs from S3 under the target run's prefix, builds the cross-modality
     table, annotates with UniProt gene names + species, writes the outputs
     to `/tmp/<run_id>_isolated/triage/`.
  4. Listing the figures on S3 for the run and rendering the full
     interactive gallery (table + sparklines + detail panel + ortholog
     annotations) to `/tmp/<run_id>_gallery.html`.

Safe to run concurrently with an active snakemake job:
  * No writes against `data/`, `.snakemake/`, or the active run's S3 prefix.
  * Only reads from `pipeline.yaml`, `pipeline.lock`, the target run's S3,
    and the human-ortholog TSV.
  * Writes go to `/tmp/<run_id>_isolated/...` and `/tmp/<run_id>_gallery.html`.

Usage:
    python scripts/build_gallery_with_isolated_triage.py <run_id> <ogs_file>

    python scripts/build_gallery_with_isolated_triage.py 2026_06_test10 ogs_test10.txt
"""

from __future__ import annotations
import contextlib
import logging
import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "pipeline_refactor"))

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import figures as fig_lib
from aspergillus_bioutility.lib import triage as triage_lib


@contextlib.contextmanager
def _override_candidate_ogs(ogs: list[str]):
    """Temporarily override triage's candidate-OG discovery. Restoring the
    originals on exit prevents permanent module pollution if this script is
    ever imported as a library."""
    orig_phys = triage_lib._candidate_ogs_for_physchem
    orig_tree = triage_lib._candidate_ogs_for_tree_modalities
    triage_lib._candidate_ogs_for_physchem = lambda _cfg: ogs
    triage_lib._candidate_ogs_for_tree_modalities = lambda _cfg: ogs
    try:
        yield
    finally:
        triage_lib._candidate_ogs_for_physchem = orig_phys
        triage_lib._candidate_ogs_for_tree_modalities = orig_tree


def _isolated_cfg(target_run_id: str):
    """Load the standard config, then override the three fields that decide
    `where things live`: run_id (metadata), s3_prefix (read target), and
    local_results_dir (write target). Returns the frozen replacement."""
    cfg = load_config()
    new_s3_prefix = cfg.s3_prefix.replace(cfg.run_id, target_run_id)
    isolated_local = Path(f"/tmp/{target_run_id}_isolated")
    isolated_local.mkdir(parents=True, exist_ok=True)
    return replace(
        cfg,
        run_id=target_run_id,
        s3_prefix=new_s3_prefix,
        local_results_dir=isolated_local,
    )


def _list_s3_figures(cfg) -> tuple[list[str], dict[str, list[str]]]:
    """Return (aggregate_uris, per_og_uris) for the run's figures on S3.
    Empty lists if no figures present at the expected prefix."""
    agg_prefix = f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/figures/aggregate/"
    per_og_root = f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/figures/per_og/"
    try:
        aggregate = [
            agg_prefix + n
            for n in bio_io.listdir(agg_prefix)
            if n.endswith(".png")
        ]
    except FileNotFoundError:
        aggregate = []
    per_og: dict[str, list[str]] = {}
    try:
        og_dirs = bio_io.listdir(per_og_root)
    except FileNotFoundError:
        og_dirs = []
    for og in og_dirs:
        og_prefix = per_og_root + og + "/"
        try:
            images = [
                og_prefix + n
                for n in bio_io.listdir(og_prefix)
                if n.endswith(".png")
            ]
        except FileNotFoundError:
            continue
        if images:
            per_og[og] = images
    return aggregate, per_og


def main(target_run_id: str, og_list_path: Path) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    log = logging.getLogger("build_gallery_isolated")

    if not og_list_path.exists():
        log.error("OG list file not found: %s", og_list_path)
        return 1

    ogs = [line.strip() for line in og_list_path.read_text().splitlines() if line.strip()]
    log.info("%d OG(s) read from %s", len(ogs), og_list_path)

    cfg = _isolated_cfg(target_run_id)
    log.info("isolated cfg: run_id=%s, local_results_dir=%s",
             cfg.run_id, cfg.local_results_dir)

    # Triage normally enumerates candidate OGs by reading the local
    # `domain_consensus_outliers.csv` / `domain_index.csv` summaries — which
    # we don't have in the isolated dir. Substitute the user-supplied OG list,
    # scoped to this call so triage_lib isn't permanently mutated.
    log.info("running triage for %d OG(s)...", len(ogs))
    with _override_candidate_ogs(ogs):
        out_paths = triage_lib.triage(cfg)
    cross_modality_csv = out_paths["cross_modality"]
    log.info("triage CSVs:")
    for k, v in out_paths.items():
        log.info("  %s: %s", k, v)

    log.info("listing S3 figures under %s...", cfg.s3_prefix)
    aggregate_uris, per_og_uris = _list_s3_figures(cfg)
    log.info(
        "found %d aggregate + %d per-OG figure(s) across %d OG(s)",
        len(aggregate_uris),
        sum(len(v) for v in per_og_uris.values()),
        len(per_og_uris),
    )

    if not aggregate_uris and not per_og_uris:
        log.warning("no figures on S3 for this run — gallery will have no images. "
                    "Re-run `make figures FIGURES_DEST=s3` for this run_id to populate.")

    gallery_path = Path(f"/tmp/{target_run_id}_gallery.html")
    fig_lib.generate_gallery(
        cfg=cfg,
        aggregate_uris=aggregate_uris,
        per_og_uris=per_og_uris,
        output_path=gallery_path,
        effective_mode="snapshot",
        extra_metadata={
            "snapshot_for": target_run_id,
            "ogs": str(len(ogs)),
            "source": "S3 listing + isolated triage",
        },
        triage_csv_path=cross_modality_csv,
        # human_orthologs_tsv left as None → auto-loads default if present
    )
    log.info("→ Open: file://%s", gallery_path)
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(f"usage: {sys.argv[0]} <run_id> <ogs_file>", file=sys.stderr)
        sys.exit(2)
    sys.exit(main(sys.argv[1], Path(sys.argv[2])))
