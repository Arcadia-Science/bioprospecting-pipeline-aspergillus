"""Figures CLI — a flag-driven front-end to the figures notebook.

The figures step renders the aggregate + per-OG plots and writes the browsable
gallery (`data/figures/index.html`). It also re-emits `data/figures/outlier_summary.csv`
+ `.meta.json` (the handoff artifact the outlier-scope MCP server and
`build_candidate_brief.py` consume), but that CSV is now produced primarily by the
**triage step** (`lib.figures.export_outlier_summary`) so the MCP's data no longer
depends on running figures — skip per-OG plots for most OGs and the MCP still has
every domain. The re-emit here (identical, idempotent) just keeps a standalone
`make figures` self-sufficient.

Why this wraps the notebook rather than re-implementing it: the plotting logic
lives *in the notebook cells* (cells 19-35 are thousands of lines of inline
matplotlib), not in `lib/figures.py`. Re-implementing it would risk silently
changing every figure. Instead this CLI translates its flags into the override
env vars the notebook already reads and executes the notebook via nbconvert —
the same mechanism `make figures` and `scripts/build_figures_for_run.py` use —
so figure output is identical and the notebook stays usable interactively.

For Nextflow this is the single FIGURES (reduce) process command::

    python -m aspergillus_bioutility.steps.make_figures \\
        --run-id 2026_07_abc1234 --figures-dest s3 --style default

The notebook always loads the repo's default `pipeline.yaml`; only `run_id` (and
optionally the local results dir) is overridden, via the env vars the notebook
already reads. It assumes the canonical summary CSVs (and triage's `cross_modality.csv`)
already exist locally — they are the process inputs, staged by the aggregate
and triage steps upstream. Per-OG figure fan-out is a possible future
optimization; today the notebook loops over all OGs in one task, matching
current behavior exactly.
"""

from __future__ import annotations
import argparse
import logging
import os
import shutil
import subprocess
import sys
from pathlib import Path

logger = logging.getLogger(__name__)

#: notebooks/make_figures.ipynb relative to this package.
#: __file__ = .../pipeline/aspergillus_bioutility/steps/make_figures.py
NOTEBOOK = Path(__file__).resolve().parents[2] / "notebooks" / "make_figures.ipynb"


def _nbconvert_cmd(notebook: Path) -> list[str]:
    """Command to execute a notebook in-place.

    Prefers `jupyter` on PATH (present in the active env / container / under
    `conda run -n env`); falls back to `python -m jupyter` via the current
    interpreter so a direct call still works.

    Forces the `python3` kernel (provided by `ipykernel`, pinned in envs/dev.yml)
    rather than the kernel name stored in the notebook — so a fresh env needs no
    per-machine `ipykernel install`; the notebook runs on whatever env is active.
    """
    if shutil.which("jupyter"):
        base = ["jupyter", "nbconvert"]
    else:
        base = [sys.executable, "-m", "jupyter", "nbconvert"]
    return [
        *base,
        "--to",
        "notebook",
        "--execute",
        "--inplace",
        "--ExecutePreprocessor.kernel_name=python3",
        str(notebook),
    ]


def execute_figures_notebook(
    *,
    run_id: str | None,
    figures_dest: str,
    style: str,
    max_per_og: int | None,
    local_dir: Path | None = None,
    project_root: Path | None = None,
) -> int:
    """Execute the figures notebook with the given parameters as override env vars.

    The notebook reads `ASPERGILLUS_OVERRIDE_RUN_ID` / `ASPERGILLUS_OVERRIDE_LOCAL_DIR`
    (cfg override), `FIGURES_DEST`, `FIGURE_STYLE`, and `MAX_PER_OG`. We set only
    the ones the caller specified so an unset flag keeps the notebook's own default.

    `project_root` runs nbconvert with that CWD so the notebook's repo-relative `data/`
    paths resolve as under the orchestrator — REQUIRED when the caller's CWD isn't the repo
    (e.g. a Nextflow task whose work dir is elsewhere). Without it the notebook's
    upward-walk chdir heuristic silently fails and every summary reads as "missing",
    producing an empty gallery + no `outlier_summary.csv`.

    Returns the nbconvert exit code.
    """
    env = {**os.environ, "FIGURES_DEST": figures_dest, "FIGURE_STYLE": style}
    if run_id:
        env["ASPERGILLUS_OVERRIDE_RUN_ID"] = run_id
    if local_dir is not None:
        env["ASPERGILLUS_OVERRIDE_LOCAL_DIR"] = str(local_dir)
    if max_per_og is not None:
        env["MAX_PER_OG"] = str(max_per_og)

    cmd = _nbconvert_cmd(NOTEBOOK)
    logger.info(
        "executing figures notebook: run_id=%s dest=%s style=%s max_per_og=%s cwd=%s",
        run_id,
        figures_dest,
        style,
        max_per_og,
        project_root or "(caller cwd)",
    )
    return subprocess.run(cmd, env=env, cwd=str(project_root) if project_root else None).returncode


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.make_figures",
        description="Render pipeline figures + gallery + outlier_summary.csv "
        "by executing the figures notebook with the given parameters.",
    )
    p.add_argument(
        "--run-id",
        default=None,
        help="Explicit run_id override (REQUIRED on ephemeral/Batch tasks).",
    )
    p.add_argument(
        "--local-dir",
        type=Path,
        default=None,
        help="Override local_results_dir (isolated renders); "
        "defaults to the config's results_dir.",
    )
    p.add_argument(
        "--figures-dest",
        default="s3",
        choices=["s3", "local"],
        help="Where to write PNGs (default s3, matching `make figures`).",
    )
    p.add_argument(
        "--style",
        default="arcadia",
        choices=["default", "arcadia", "arcadia_accessible"],
        help="Figure styling (default: arcadia).",
    )
    p.add_argument(
        "--max-per-og",
        type=int,
        default=None,
        help="Cap per-OG plots for a quick spot-check (default: all OGs).",
    )
    p.add_argument(
        "--project-root",
        type=Path,
        default=None,
        help="Run the notebook with this CWD so its repo-relative data/ paths "
        "resolve as under the orchestrator. Required when the caller's CWD isn't the "
        "repo (e.g. a Nextflow task with a non-nested/S3 work dir).",
    )
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)
    rc = execute_figures_notebook(
        run_id=args.run_id,
        figures_dest=args.figures_dest,
        style=args.style,
        max_per_og=args.max_per_og,
        local_dir=args.local_dir,
        project_root=args.project_root,
    )
    if rc != 0:
        logger.error("figures notebook execution failed (rc=%d)", rc)
    return rc


if __name__ == "__main__":
    sys.exit(main())
