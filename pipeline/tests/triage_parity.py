"""Numeric-parity harness for the triage gather/reduce split.

The analog of ``figure_parity`` for triage: run ``lib.triage.triage`` into an
isolated local dir (real per-OG S3 artifacts, staged local summaries) and
compare two runs' output CSVs for EXACT equality (``DataFrame.equals``). Triage
output is tabular, so the gate is exact-value parity, not pixels.

Driven explicitly (needs S3 creds + the run's artifacts); not a ``test_*`` module::

    import sys; sys.path.insert(0, "pipeline/tests")
    import triage_parity as tp
    g = tp.render_triage("golden",    run_id="2026_07_trial01")
    c = tp.render_triage("candidate", run_id="2026_07_trial01")
    print(tp.format_report(tp.compare_triage_dirs(g, c)))

Runs with ``skip_uniprot=True`` so the network UniProt call (flaky) is out of
the loop while the MSA-derived species column + everything else still exercises
the gather path deterministically.
"""

from __future__ import annotations
import shutil
from dataclasses import replace
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_OUT_ROOT = Path("/tmp/triageparity")


def _isolated_cfg(run_id: str, out_dir: Path):
    from aspergillus_bioutility.config import load_config

    cfg = load_config()
    new_prefix = cfg.s3_prefix.replace(cfg.run_id, run_id)
    return replace(cfg, run_id=run_id, s3_prefix=new_prefix, local_results_dir=out_dir)


def _stage_summaries_from_s3(cfg, dest: Path) -> None:
    """Download every summary CSV from the run's S3 mirror into ``dest``. Used to
    give the ``driver_source='local'`` run the SAME driver tables the
    ``driver_source='s3'`` run reads from S3, so any output diff isolates the
    driver-source plumbing (not a stale local tree)."""
    from aspergillus_bioutility import io as bio_io
    from aspergillus_bioutility import paths

    dest.mkdir(parents=True, exist_ok=True)
    root = paths.result_s3("summaries", "", cfg=cfg).rstrip("/") + "/"
    for name in bio_io.listdir(root):
        if not name.endswith(".csv"):
            continue
        with bio_io.open_for_read(root + name, mode="rb") as fh:
            (dest / name).write_bytes(fh.read())


def render_triage(
    tag: str,
    run_id: str,
    *,
    driver_source: str = "local",
    stage_summaries_from: str = "repo",
    out_root: Path = DEFAULT_OUT_ROOT,
) -> Path:
    """Run triage into an isolated dir; return its ``triage/`` output dir.

    ``driver_source='local'`` reads the summary driver tables from the isolated
    local tree; ``'s3'`` reads them from the run's S3 mirror (the Batch path).
    For the local case, ``stage_summaries_from`` picks what to stage into the
    isolated dir: ``'repo'`` (the head node's ``data/summaries``) or ``'s3'``
    (a download of the run's S3 mirror — use this to compare local-vs-s3 on
    identical bytes). Per-OG peripherality/rf/presence + MSAs always stream from
    S3 under ``run_id``. Calls the library ``triage()`` directly (no S3 mirror)."""
    from aspergillus_bioutility.lib import triage as T

    work = out_root / tag
    out_dir = work / "out"
    shutil.rmtree(work, ignore_errors=True)
    out_dir.mkdir(parents=True, exist_ok=True)
    cfg = _isolated_cfg(run_id, out_dir)

    if driver_source == "local":
        if stage_summaries_from == "s3":
            _stage_summaries_from_s3(cfg, out_dir / "summaries")
        else:
            shutil.copytree(
                REPO_ROOT / "data" / "summaries", out_dir / "summaries", dirs_exist_ok=True
            )

    T.triage(cfg, skip_uniprot=True, driver_source=driver_source)
    return out_dir / "triage"


def compare_triage_dirs(golden: Path, candidate: Path) -> dict:
    """Compare two triage output dirs. CSVs by exact DataFrame equality; the
    text summary byte-for-byte. Returns a report dict."""
    import pandas as pd

    golden = Path(golden)
    candidate = Path(candidate)
    report: dict = {"compared": [], "mismatches": [], "missing_in_candidate": []}
    for f in sorted(golden.glob("*.csv")):
        cand = candidate / f.name
        if not cand.exists():
            report["missing_in_candidate"].append(f.name)
            continue
        g = pd.read_csv(f)
        c = pd.read_csv(cand)
        report["compared"].append(f.name)
        if g.shape != c.shape:
            report["mismatches"].append(
                {"file": f.name, "reason": "shape", "golden": g.shape, "candidate": c.shape}
            )
        elif list(g.columns) != list(c.columns):
            report["mismatches"].append(
                {"file": f.name, "reason": "columns", "delta": set(g.columns) ^ set(c.columns)}
            )
        elif not g.equals(c):
            # find first differing column for a useful message
            diffs = [col for col in g.columns if not g[col].equals(c[col])]
            report["mismatches"].append({"file": f.name, "reason": "values", "cols": diffs})
    if (golden / "summary.txt").exists() and (candidate / "summary.txt").exists():
        # Drop the two inherently run-specific lines (wall-clock timestamp +
        # the output-dir path) so the gate still checks the counts/thresholds.
        def _norm(text: str) -> list[str]:
            return [
                ln
                for ln in text.splitlines()
                if not ln.startswith("Triage run summary") and not ln.startswith("Outputs at ")
            ]

        if _norm((golden / "summary.txt").read_text()) != _norm(
            (candidate / "summary.txt").read_text()
        ):
            report["mismatches"].append(
                {"file": "summary.txt", "reason": "counts/thresholds differ"}
            )
        report["compared"].append("summary.txt")
    return report


def format_report(report: dict) -> str:
    lines = [f"compared: {report['compared']}"]
    if report["missing_in_candidate"]:
        lines.append(f"MISSING in candidate: {report['missing_in_candidate']}")
    if report["mismatches"]:
        lines.append(f"MISMATCHES ({len(report['mismatches'])}):")
        lines += [f"  ! {m}" for m in report["mismatches"]]
    lines.append(
        "PARITY OK"
        if not report["mismatches"] and not report["missing_in_candidate"]
        else "PARITY FAILED"
    )
    return "\n".join(lines)
