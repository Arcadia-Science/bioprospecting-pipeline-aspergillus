"""Figure-parity harness for the notebook->library extraction.

The safety net for moving ~1,900 lines of plotting out of
``notebooks/make_figures.ipynb`` into ``lib/figures``: render the figures both
before and after the move and prove no PNG changed.

Not a ``test_*`` module (pytest does not auto-collect it): rendering needs S3
credentials + the real run's artifacts and takes minutes, so it is driven
explicitly, e.g.::

    import sys; sys.path.insert(0, "pipeline/tests")
    import figure_parity as fp
    g = fp.render_notebook("golden",    run_id="2026_07_trial01", max_per_og=3)
    c = fp.render_notebook("candidate", run_id="2026_07_trial01", max_per_og=3)
    print(fp.format_report(fp.compare_figure_dirs(g, c)))

`render_notebook` renders a COPY of the tracked notebook (never touches it) into
an isolated local dir with ``ASP_NO_S3_MIRROR=1`` so a render can never
overwrite the run's real S3 figures. `compare_figure_dirs` compares decoded
pixels (not raw bytes, which can differ in PNG metadata) within tolerance.
"""

from __future__ import annotations
import os
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
NOTEBOOK = REPO_ROOT / "pipeline" / "notebooks" / "make_figures.ipynb"
DEFAULT_OUT_ROOT = Path("/tmp/figparity")


def render_notebook(
    tag: str,
    run_id: str,
    max_per_og: int = 3,
    style: str = "default",
    out_root: Path = DEFAULT_OUT_ROOT,
    cell_timeout: int = 600,
) -> Path:
    """Render a COPY of the figures notebook into an isolated dir; return its
    ``figures/`` directory.

    Reads the run's real per-OG artifacts from S3 (so pass the run_id whose data
    is on disk / S3), but writes only locally: ``ASP_NO_S3_MIRROR=1`` disables
    every figure S3 mirror, and ``ASPERGILLUS_OVERRIDE_LOCAL_DIR`` redirects the
    local output away from the repo's ``data/`` tree. ``max_per_og`` caps the
    per-OG fan-out so a parity render is fast.
    """
    work = out_root / tag
    out_dir = work / "out"
    shutil.rmtree(work, ignore_errors=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    # Stage the local inputs the notebook reads (the aggregated summaries + the
    # triage cross_modality table) into the isolated dir. Per-OG artifacts still
    # stream from S3 under `run_id`; only these local driver tables live under
    # local_results_dir, so without them every summary reads as "missing" and
    # nothing renders.
    src_data = REPO_ROOT / "data"
    for sub in ("summaries", "triage"):
        s = src_data / sub
        if s.exists():
            shutil.copytree(s, out_dir / sub, dirs_exist_ok=True)
    # The copy must live INSIDE the repo tree: nbconvert runs the kernel in the
    # notebook file's directory, and the notebook's cell 1 finds the repo root by
    # walking UP from there for pipeline/pipeline.yaml. A /tmp copy breaks that
    # walk (cwd stays outside the repo -> config's relative paths + the git-sha
    # run_id fallback resolve against a non-repo dir). Keep it next to the
    # original and delete it after.
    nb_copy = NOTEBOOK.parent / f".parity_{tag}_make_figures.ipynb"
    shutil.copy2(NOTEBOOK, nb_copy)

    env = {
        **os.environ,
        "ASPERGILLUS_OVERRIDE_RUN_ID": run_id,
        "ASPERGILLUS_OVERRIDE_LOCAL_DIR": str(out_dir),
        "MAX_PER_OG": str(max_per_og),
        "FIGURE_STYLE": style,
        "ASP_NO_S3_MIRROR": "1",
    }
    cmd = [
        "jupyter",
        "nbconvert",
        "--to",
        "notebook",
        "--execute",
        "--inplace",
        "--ExecutePreprocessor.kernel_name=python3",
        f"--ExecutePreprocessor.timeout={cell_timeout}",
        str(nb_copy),
    ]
    log = work / "nbconvert.log"
    try:
        with open(log, "wb") as fh:
            proc = subprocess.run(
                cmd, cwd=str(REPO_ROOT), env=env, stdout=fh, stderr=subprocess.STDOUT
            )
    finally:
        nb_copy.unlink(missing_ok=True)
    if proc.returncode != 0:
        raise RuntimeError(f"nbconvert failed (rc={proc.returncode}); see {log}")
    figures = out_dir / "figures"
    if not figures.exists():
        raise RuntimeError(f"render produced no figures/ dir at {figures}; see {log}")
    return figures


def render_via_steps(
    tag: str,
    run_id: str,
    *,
    driver_source: str = "s3",
    style: str = "default",
    out_root: Path = DEFAULT_OUT_ROOT,
) -> Path:
    """Render per-OG + aggregate figures via the STEP modules (``figure_og`` +
    ``figures_aggregate``) — the exact code path AWS Batch runs — into an isolated
    local dir; return its ``figures/`` dir.

    ``driver_source='s3'`` reads every driver table + per-OG artifact from the
    run's S3 mirror (so no local ``data/`` tree is needed), matching Batch.
    ``ASP_NO_S3_MIRROR`` guards every figure mirror so a local render can't
    overwrite the run's real S3 figures. The gate-passed OG set is derived from
    the run's ``domain_index`` (the same set Batch's FIGURE_OG fans over).

    NOTE: this renders EVERY OG + the aggregate in ONE process. That's fine for
    the ``default`` style, but styles that mutate global matplotlib rcParams (i.e.
    ``arcadia``) can leak state across OGs, so a single-process render is NOT a
    faithful mirror of the Batch fan-out (one cold process per OG). For an
    arcadia local↔Batch comparison use :func:`render_via_cli`, which isolates each
    OG in its own subprocess exactly like Batch."""
    import io as _io
    from dataclasses import replace

    import pandas as pd

    os.environ["ASP_NO_S3_MIRROR"] = "1"
    from aspergillus_bioutility import io as bio_io
    from aspergillus_bioutility import paths
    from aspergillus_bioutility.config import load_config
    from aspergillus_bioutility.steps import figure_og, figures_aggregate

    work = out_root / tag
    out_dir = work / "out"
    shutil.rmtree(work, ignore_errors=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    cfg = replace(load_config(run_id_override=run_id), local_results_dir=out_dir)

    with bio_io.open_for_read(
        paths.result_s3("summaries", "domain_index.csv", cfg=cfg), mode="rb"
    ) as fh:
        idx = pd.read_csv(_io.BytesIO(fh.read()))
    gate = idx["gate_open"].astype(str).str.lower() == "true"
    ogs = idx.loc[gate, "orthogroup"].dropna().astype(str).unique().tolist()

    for og in ogs:
        figure_og.render_og_figures(cfg, og, style=style, driver_source=driver_source)
    figures_aggregate.render_aggregate_and_gallery(cfg, style=style, driver_source=driver_source)
    return out_dir / "figures"


def render_via_cli(
    tag: str,
    run_id: str,
    *,
    style: str | None = None,
    driver_source: str = "s3",
    out_root: Path = DEFAULT_OUT_ROOT,
) -> Path:
    """Render figures by invoking the step CLIs as SEPARATE subprocesses — one per
    OG plus the aggregate — exactly as the AWS Batch fan-out does. Each ``figure_og``
    task renders one OG in a cold process, so a style that mutates global matplotlib
    rcParams (``arcadia``) can't leak across OGs. This is the faithful local mirror
    of Batch for a cross-platform parity comparison; ``style=None`` lets the CLI take
    the style from the config (``analysis.presentation.figure_style``), just like Batch.

    The per-OG PNGs are rendered LOCALLY into the returned tree; the aggregate is
    rendered in a separate scratch dir (its gallery pulls the run's per-OG PNGs from
    S3, which would otherwise clobber the local per-OG renders) and only its
    ``aggregate/`` PNGs are copied back. Returns the assembled ``figures/`` dir."""
    import io as _io

    import pandas as pd
    from aspergillus_bioutility import io as bio_io
    from aspergillus_bioutility import paths
    from aspergillus_bioutility.config import load_config

    work = out_root / tag
    out_dir = work / "out"
    agg_dir = work / "agg"
    shutil.rmtree(work, ignore_errors=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    cfg = load_config(run_id_override=run_id)
    with bio_io.open_for_read(
        paths.result_s3("summaries", "domain_index.csv", cfg=cfg), mode="rb"
    ) as fh:
        idx = pd.read_csv(_io.BytesIO(fh.read()))
    gate = idx["gate_open"].astype(str).str.lower() == "true"
    ogs = idx.loc[gate, "orthogroup"].dropna().astype(str).unique().tolist()

    config = str(REPO_ROOT / "pipeline" / "pipeline.yaml")
    env = {**os.environ, "ASP_NO_S3_MIRROR": "1"}
    style_args = ["--style", style] if style else []
    for og in ogs:
        subprocess.run(
            [
                sys.executable,
                "-m",
                "aspergillus_bioutility.steps.figure_og",
                "--og",
                og,
                "--run-id",
                run_id,
                "--config",
                config,
                "--driver-source",
                driver_source,
                "--local-dir",
                str(out_dir),
                *style_args,
            ],
            check=True,
            env=env,
            cwd=str(REPO_ROOT),
        )
    subprocess.run(
        [
            sys.executable,
            "-m",
            "aspergillus_bioutility.steps.figures_aggregate",
            "--run-id",
            run_id,
            "--config",
            config,
            "--driver-source",
            driver_source,
            "--local-dir",
            str(agg_dir),
            *style_args,
        ],
        check=True,
        env=env,
        cwd=str(REPO_ROOT),
    )
    src_agg = agg_dir / "figures" / "aggregate"
    if src_agg.exists():
        shutil.copytree(src_agg, out_dir / "figures" / "aggregate", dirs_exist_ok=True)
    return out_dir / "figures"


def fetch_s3_figures(tag: str, run_id: str, out_root: Path = DEFAULT_OUT_ROOT) -> Path:
    """Download a run's S3 figures (aggregate + per-OG PNGs) into an isolated dir,
    preserving the ``aggregate/`` + ``per_og/<og>/`` layout so the relative paths
    line up with a :func:`render_via_steps` render for :func:`compare_figure_dirs`.
    Returns the local ``figures/`` dir."""
    from aspergillus_bioutility import io as bio_io
    from aspergillus_bioutility.config import load_config

    cfg = load_config(run_id_override=run_id)
    base = f"s3://{cfg.s3_bucket}/{cfg.s3_prefix}/figures/"
    dest = out_root / tag / "figures"
    shutil.rmtree(out_root / tag, ignore_errors=True)

    def _pull(prefix: str, into: Path) -> None:
        for name in bio_io.listdir(prefix):
            if not name.endswith(".png"):
                continue
            into.mkdir(parents=True, exist_ok=True)
            with bio_io.open_for_read(prefix + name, mode="rb") as fh:
                (into / name).write_bytes(fh.read())

    _pull(base + "aggregate/", dest / "aggregate")
    per_og = base + "per_og/"
    for og in bio_io.listdir(per_og):
        _pull(f"{per_og}{og}/", dest / "per_og" / og)
    return dest


def compare_figure_dirs(
    golden: Path,
    candidate: Path,
    max_abs_tol: int = 0,
    mean_abs_tol: float = 0.0,
) -> dict:
    """Compare two figure dirs by decoded-pixel difference.

    Returns a report dict: files missing/extra in the candidate, count compared,
    and per-file mismatches (shape difference, or max/mean absolute pixel diff
    over tolerance). Pixels are compared in RGBA int space so PNG-metadata-only
    differences are ignored.
    """
    import numpy as np
    from PIL import Image

    golden = Path(golden)
    candidate = Path(candidate)
    g = {p.relative_to(golden): p for p in golden.rglob("*.png")}
    c = {p.relative_to(candidate): p for p in candidate.rglob("*.png")}
    report: dict = {
        "golden_count": len(g),
        "candidate_count": len(c),
        "missing_in_candidate": sorted(str(k) for k in g.keys() - c.keys()),
        "extra_in_candidate": sorted(str(k) for k in c.keys() - g.keys()),
        "compared": 0,
        "mismatches": [],
        "max_abs_seen": 0,
        "max_mean_seen": 0.0,
    }
    for rel in sorted(g.keys() & c.keys(), key=str):
        ga = np.asarray(Image.open(g[rel]).convert("RGBA"), dtype=np.int16)
        ca = np.asarray(Image.open(c[rel]).convert("RGBA"), dtype=np.int16)
        report["compared"] += 1
        if ga.shape != ca.shape:
            report["mismatches"].append(
                {"file": str(rel), "reason": "shape", "golden": ga.shape, "candidate": ca.shape}
            )
            continue
        diff = np.abs(ga - ca)
        mx = int(diff.max())
        mn = float(diff.mean())
        report["max_abs_seen"] = max(report["max_abs_seen"], mx)
        report["max_mean_seen"] = max(report["max_mean_seen"], mn)
        if mx > max_abs_tol or mn > mean_abs_tol:
            report["mismatches"].append({"file": str(rel), "max_abs": mx, "mean_abs": round(mn, 5)})
    return report


def format_report(report: dict) -> str:
    lines = [
        f"golden PNGs: {report['golden_count']}  candidate PNGs: {report['candidate_count']}  "
        f"compared: {report['compared']}",
        f"worst max-abs pixel diff: {report['max_abs_seen']}  "
        f"worst mean-abs diff: {report['max_mean_seen']:.5f}",
    ]
    if report["missing_in_candidate"]:
        lines.append(f"MISSING in candidate ({len(report['missing_in_candidate'])}):")
        lines += [f"  - {p}" for p in report["missing_in_candidate"]]
    if report["extra_in_candidate"]:
        lines.append(f"EXTRA in candidate ({len(report['extra_in_candidate'])}):")
        lines += [f"  + {p}" for p in report["extra_in_candidate"]]
    if report["mismatches"]:
        lines.append(f"MISMATCHES ({len(report['mismatches'])}):")
        lines += [f"  ! {m}" for m in report["mismatches"]]
    ok = not (
        report["missing_in_candidate"] or report["extra_in_candidate"] or report["mismatches"]
    )
    lines.append("PARITY OK" if ok else "PARITY FAILED")
    return "\n".join(lines)
