#!/usr/bin/env python3
"""Re-render the figures notebook + interactive gallery for any run_id,
fully isolated from `data/` — safe to run concurrently with an active
pipeline run.

Re-runs triage (isolated) AND re-executes the figures notebook against the
isolated cfg, so the output figures reflect the LATEST notebook code (tree-ring
scheme, TM-vs-seq modality coloring, architecture o-o-o suffix, etc.) — not the
PNGs that happen to already be on S3 from a prior run. For a read-only gallery
from existing S3 figures (no re-execution), see `build_gallery_for_run.py`.

How it works:
  1. Ensure isolated triage outputs exist at /tmp/<run_id>_isolated/triage/.
     Re-runs triage if cross_modality.csv is missing.
  2. Reconstruct the minimum local summaries the figures notebook needs
     (just `domain_index.csv` — extracted from cross_modality.csv since the
     real summary files were wiped before the active run started).
  3. Execute the figures notebook via nbconvert with env vars that override
     cfg.run_id + cfg.local_results_dir inside the notebook.
  4. The notebook writes PNGs + the gallery HTML to the isolated dir,
     never touching the active `data/`.

Usage:
    python scripts/build_figures_for_run.py <run_id> <ogs_file> [--skip-triage]
"""

from __future__ import annotations
import argparse
import contextlib
import logging
import os
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "pipeline"))

import pandas as pd
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import triage as triage_lib


@contextlib.contextmanager
def _override_candidate_ogs(ogs: list[str]):
    """Temporarily override triage's candidate-OG discovery to a fixed list.

    The default discovery reads local `domain_consensus_outliers.csv` /
    `domain_index.csv` — which the isolated cfg doesn't have. Restoring the
    originals on exit prevents permanent module pollution if this script is
    ever imported as a library.
    """
    orig_phys = triage_lib._candidate_ogs_for_physchem
    orig_tree = triage_lib._candidate_ogs_for_tree_modalities
    triage_lib._candidate_ogs_for_physchem = lambda _cfg: ogs
    triage_lib._candidate_ogs_for_tree_modalities = lambda _cfg: ogs
    try:
        yield
    finally:
        triage_lib._candidate_ogs_for_physchem = orig_phys
        triage_lib._candidate_ogs_for_tree_modalities = orig_tree


REPO_ROOT = Path(__file__).resolve().parent.parent
NOTEBOOK = REPO_ROOT / "pipeline" / "notebooks" / "make_figures.ipynb"
CONDA_ENV = os.environ.get("CONDA_ENV", "aspergillus-bioutility-env")


def _isolated_cfg(target_run_id: str):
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


def _ensure_triage_outputs(cfg, ogs: list[str]) -> Path:
    """Re-run triage if cross_modality.csv isn't already in the isolated dir."""
    log = logging.getLogger("build_figures_isolated")
    cross_path = paths.triage_cross_modality_local(cfg=cfg)
    if cross_path.exists() and cross_path.stat().st_size > 0:
        log.info("re-using existing triage outputs at %s", cross_path)
        return cross_path
    log.info("triage outputs missing — running triage for %d OG(s)...", len(ogs))
    with _override_candidate_ogs(ogs):
        out_paths = triage_lib.triage(cfg)
    return out_paths["cross_modality"]


def _reconstruct_domain_index(cross_modality_path: Path, target_path: Path) -> None:
    """Generate the minimal `domain_index.csv` the figures notebook needs.

    The real `domain_index.csv` is produced by `aggregate_domain_splitting`
    and lists per-OG (orthogroup, n_clusters, n_members, ...). For an
    isolated render we don't have splitting's local fragments — but the
    cross_modality table covers every (OG, domain, accession) and that's
    enough to reconstruct (orthogroup, n_clusters = max(domain index)).

    Fails loudly on a missing/mis-shaped cross_modality CSV — the previous
    behaviour was a warning + silent skip, which let the notebook proceed
    against no `domain_index.csv` and render an empty per-OG section.
    """
    log = logging.getLogger("build_figures_isolated")
    df = pd.read_csv(cross_modality_path)
    if df.empty:
        raise RuntimeError(
            f"cross_modality.csv at {cross_modality_path} is empty — cannot "
            "reconstruct domain_index.csv. Re-run triage with --skip-triage "
            "removed, or supply a populated cross_modality.csv."
        )
    missing_cols = [c for c in ("orthogroup", "domain") if c not in df.columns]
    if missing_cols:
        raise RuntimeError(
            f"cross_modality.csv at {cross_modality_path} is missing required "
            f"column(s) {missing_cols}; cannot reconstruct domain_index.csv. "
            "Schema may have drifted — check triage output."
        )
    # `domain` is "domain1" / "domain2" / etc. Extract the integer suffix.
    dom_nums = df["domain"].astype(str).str.extract(r"domain(\d+)").iloc[:, 0]
    dom_nums = pd.to_numeric(dom_nums, errors="coerce")
    df = df.assign(_dom_num=dom_nums).dropna(subset=["_dom_num"])
    n_clusters = df.groupby("orthogroup")["_dom_num"].max().astype(int)
    n_members = df.groupby("orthogroup")["accession"].nunique()
    out = pd.DataFrame(
        {
            "orthogroup": n_clusters.index,
            "n_clusters": n_clusters.values,
            "n_members": n_members.reindex(n_clusters.index).fillna(0).astype(int).values,
        }
    )
    target_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(target_path, index=False)
    log.info("reconstructed domain_index.csv (%d OG(s)) -> %s", len(out), target_path)


def _execute_notebook(cfg, *, figures_dest: str, style: str = "default") -> int:
    """Run `jupyter nbconvert --to notebook --execute --inplace` with the
    cfg-override env vars pointed at the isolated dir.

    Returns the exit code. The notebook executes in-place (overwrites itself)
    which is the same behavior as `make figures` — but with isolated outputs
    via the env-var override added to the cfg-loading cell.
    """
    env = {
        **os.environ,
        "ASPERGILLUS_OVERRIDE_RUN_ID": cfg.run_id,
        "ASPERGILLUS_OVERRIDE_LOCAL_DIR": str(cfg.local_results_dir),
        "FIGURES_DEST": figures_dest,
        "FIGURE_STYLE": style,
    }
    cmd = [
        "conda",
        "run",
        "-n",
        CONDA_ENV,
        "jupyter",
        "nbconvert",
        "--to",
        "notebook",
        "--execute",
        "--inplace",
        str(NOTEBOOK),
    ]
    return subprocess.run(cmd, env=env).returncode


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("run_id")
    p.add_argument("ogs_file", type=Path)
    p.add_argument(
        "--figures-dest",
        default="local",
        choices=("local", "s3"),
        help="Where to write PNGs. `local` = under the isolated dir "
        "(default; no S3 mutations); `s3` = stream to S3 under the "
        "run's prefix and use presigned URLs in the gallery.",
    )
    p.add_argument(
        "--style",
        default="arcadia",
        choices=("default", "arcadia", "arcadia_accessible"),
        help="Figure styling: `arcadia` (Arcadia Science style guide via "
        "arcadia_pycolor, the default) or `default` (legacy colours/fonts). "
        "Falls back to default with a warning if arcadia_pycolor/fonts are "
        "unavailable.",
    )
    p.add_argument(
        "--skip-triage",
        action="store_true",
        help="Don't re-run triage even if cross_modality.csv is missing. "
        "Use when you only want to re-render figures from existing "
        "triage outputs and the cross_modality.csv is already there.",
    )
    args = p.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    log = logging.getLogger("build_figures_isolated")

    if not args.ogs_file.exists():
        log.error("OG list file not found: %s", args.ogs_file)
        return 1
    ogs = [line.strip() for line in args.ogs_file.read_text().splitlines() if line.strip()]
    log.info("%d OG(s) read from %s", len(ogs), args.ogs_file)

    cfg = _isolated_cfg(args.run_id)
    log.info("isolated cfg: run_id=%s, local_results_dir=%s", cfg.run_id, cfg.local_results_dir)

    # Step 1: ensure triage outputs exist. `_ensure_triage_outputs` scopes the
    # candidate-OG override via the context manager, so triage_lib is no longer
    # mutated past this call.
    if not args.skip_triage:
        cross_path = _ensure_triage_outputs(cfg, ogs)
    else:
        cross_path = paths.triage_cross_modality_local(cfg=cfg)
        if not cross_path.exists():
            log.error("--skip-triage passed but %s doesn't exist", cross_path)
            return 1

    # Step 2: reconstruct local summaries the notebook needs (just
    # domain_index.csv for per-OG plot discovery)
    _reconstruct_domain_index(cross_path, paths.domain_index_local(cfg=cfg))

    # Step 3: execute the notebook with the override env vars
    log.info("executing figures notebook (figures_dest=%s)...", args.figures_dest)
    rc = _execute_notebook(cfg, figures_dest=args.figures_dest, style=args.style)
    if rc != 0:
        log.error("notebook execution failed (rc=%d)", rc)
        return rc

    gallery_path = paths.figure_gallery_local(cfg=cfg)
    log.info("→ Open: file://%s", gallery_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
