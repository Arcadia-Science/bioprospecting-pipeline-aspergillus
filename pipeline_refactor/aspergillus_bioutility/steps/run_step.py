"""Single-OG fragment dispatcher — one step, one orthogroup, one fragment CSV.

This is the per-task entry point for the Nextflow port. Each Nextflow process
runs::

    python -m aspergillus_bioutility.steps.run_step \\
        --step domain_rf --og OG0004809 \\
        --config pipeline_refactor/pipeline.yaml --run-id 2026_07_abc1234 \\
        --out OG0004809.csv --threads 4

and the emitted ``OG0004809.csv`` is the tracked process output (a single-row
summary of that OG's ``process_orthogroup`` return dict, serialised by
``lib.aggregate.write_fragment`` — identical to a Snakefile fragment).

It deliberately mirrors the per-rule ``run:`` blocks in ``pipeline_refactor/Snakefile``
one-for-one: the same lib function, the same ``threads`` threading (only the
steps whose rules pass ``threads=threads`` receive it), and the same
``domain_splitting`` method/subclustering/supersplit branching. Keeping the
dispatch here means the two orchestrators never drift.

Unlike the ``steps/*.py --parallel`` CLIs (which swallow per-OG errors to keep a
joblib batch going), this raises on failure so Nextflow sees a non-zero exit and
can retry the single task — matching how a Snakemake ``run:`` block fails its job.
"""

from __future__ import annotations
import argparse
import logging
import os
import sys
from pathlib import Path

from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import aggregate as agg_lib

logger = logging.getLogger(__name__)

#: Truthy idioms accepted for boolean --config-style flags (matches the
#: Snakefile's ``str(...).strip().lower() in {...}`` parsing).
_TRUTHY = {"1", "true", "yes", "y", "on"}

#: Steps that only run in ``mode == full`` (their Snakefile rules are defined
#: inside ``if MODE == "full":``). Invoking one in domain_only mode is an error,
#: mirroring Snakemake's "no rule" failure.
FULL_ONLY_STEPS = {"tm_scores", "patristic_distances", "properties_outliers"}


def _parse_bool(value: str) -> bool:
    return str(value).strip().lower() in _TRUTHY


# ---------------------------------------------------------------------------
# Per-step handlers — one per Snakefile rule. Each returns the summary dict.
# The lib import lives inside the handler (as in the Snakefile run: blocks) so a
# single-step task only imports what it needs.
# ---------------------------------------------------------------------------

def _run_domain_splitting(og, *, cfg, threads, args):
    # Mirrors Snakefile rule domain_splitting (lines 192-211).
    if args.domain_method == "foldseek_cath":
        from aspergillus_bioutility.lib import cath_domain_splitting as cath
        return cath.process_orthogroup_cath(og, cfg=cfg, supersplit=args.supersplit)
    from aspergillus_bioutility.lib import domain_splitting as ds
    return ds.process_orthogroup(og, cfg=cfg, enable_subclustering=args.enable_subclustering)


def _run_domain_properties(og, *, cfg, threads, args):
    from aspergillus_bioutility.lib import domain_properties as dp
    return dp.process_orthogroup(og, cfg=cfg)


def _run_domain_rf(og, *, cfg, threads, args):
    from aspergillus_bioutility.lib import domain_rf as drf
    return drf.process_orthogroup(og, cfg=cfg, threads=threads)


def _run_domain_scoping(og, *, cfg, threads, args):
    from aspergillus_bioutility.lib import domain_scoping as dsc
    return dsc.process_orthogroup(og, cfg=cfg, threads=threads)


def _run_tm_scores(og, *, cfg, threads, args):
    from aspergillus_bioutility.lib import tm_scores as tm
    return tm.process_orthogroup(og, cfg=cfg, threads=threads)


def _run_patristic_distances(og, *, cfg, threads, args):
    from aspergillus_bioutility.lib import patristic_distances as pd_lib
    return pd_lib.process_orthogroup(og, cfg=cfg)


def _run_properties_outliers(og, *, cfg, threads, args):
    from aspergillus_bioutility.lib import properties_outliers as po
    return po.process_orthogroup(og, cfg=cfg)


def _run_patristic_peripherality(og, *, cfg, threads, args):
    from aspergillus_bioutility.lib import patristic_peripherality as pp
    return pp.process_orthogroup(og, cfg=cfg)


def _run_msa_complexity(og, *, cfg, threads, args):
    from aspergillus_bioutility.lib import msa_complexity as mc
    return mc.process_orthogroup(og, cfg=cfg)


def _run_structural_peripherality(og, *, cfg, threads, args):
    from aspergillus_bioutility.lib import structural_peripherality as sp
    return sp.process_orthogroup(og, cfg=cfg, threads=threads)


def _run_og_structural_alignment(og, *, cfg, threads, args):
    # Snakefile rule og_structural_alignment does NOT pass threads (line 372),
    # so neither do we — keep the internal single-threaded default for parity.
    from aspergillus_bioutility.lib import og_structural_alignment as oga
    return oga.process_orthogroup(og, cfg=cfg)


#: step name -> handler. Keys are exactly the Snakefile rule / fragment names.
STEP_HANDLERS = {
    "domain_splitting": _run_domain_splitting,
    "domain_properties": _run_domain_properties,
    "domain_rf": _run_domain_rf,
    "domain_scoping": _run_domain_scoping,
    "tm_scores": _run_tm_scores,
    "patristic_distances": _run_patristic_distances,
    "properties_outliers": _run_properties_outliers,
    "patristic_peripherality": _run_patristic_peripherality,
    "msa_complexity": _run_msa_complexity,
    "structural_peripherality": _run_structural_peripherality,
    "og_structural_alignment": _run_og_structural_alignment,
}


def _build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="python -m aspergillus_bioutility.steps.run_step",
        description="Run one pipeline step for one orthogroup; write its fragment CSV.",
    )
    p.add_argument("--step", required=True, choices=sorted(STEP_HANDLERS),
                   help="Which per-OG step to run.")
    p.add_argument("--og", required=True, help="Orthogroup ID, e.g. OG0004809.")
    p.add_argument("--out", required=True, type=Path,
                   help="Path to write the single-row fragment CSV (the tracked output).")
    p.add_argument("--config", type=Path, default=None, help="Path to pipeline.yaml.")
    p.add_argument("--run-id", default=None,
                   help="Explicit run_id override (REQUIRED on ephemeral/Batch tasks — "
                        "the sticky pipeline.lock does not persist across containers).")
    p.add_argument("--project-root", type=Path, default=None,
                   help="chdir here before running so the config's repo-relative "
                        "reference paths (TED pickle, Pfam) resolve exactly as they "
                        "do under Snakemake. Used by the Nextflow local profile, "
                        "where each task's CWD is an isolated work dir. Pass --out as "
                        "an ABSOLUTE path (the work dir) so the tracked fragment still "
                        "lands where the orchestrator expects it.")
    p.add_argument("--threads", type=int, default=1,
                   help="Threads for the steps whose Snakefile rule passes threads "
                        "(domain_rf, domain_scoping, tm_scores, structural_peripherality).")
    p.add_argument("--mode", default=None, choices=["full", "domain_only"],
                   help="Run mode. Defaults to the config's mode; used to reject "
                        "full-only steps in domain_only mode.")
    # domain_splitting knobs (mirror the Snakefile --config toggles + defaults).
    p.add_argument("--domain-method", default="foldseek_cath",
                   choices=["per_protein", "foldseek_cath"],
                   help="Domain-definition method (domain_splitting only; default foldseek_cath).")
    p.add_argument("--enable-subclustering", type=_parse_bool, default=True,
                   help="KDE subclustering in the per_protein method (default true).")
    p.add_argument("--supersplit", type=_parse_bool, default=True,
                   help="foldseek_cath only: split within-protein-recurrent subtypes "
                        "into separate domains (default true).")
    return p


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s")
    args = _build_parser().parse_args(argv)

    # Resolve --out to absolute BEFORE any chdir so the tracked fragment lands
    # in the caller's work dir, not under --project-root.
    out_path = args.out.resolve()
    if args.project_root is not None:
        os.chdir(args.project_root)
        logger.info("run_step: chdir -> %s", args.project_root)

    cfg = load_config(args.config, run_id_override=args.run_id)
    mode = args.mode or cfg.mode
    if args.step in FULL_ONLY_STEPS and mode != "full":
        raise SystemExit(
            f"step {args.step!r} only runs in mode=full (got mode={mode!r}); "
            "it is gated out of the domain_only DAG."
        )

    logger.info(
        "run_step: step=%s og=%s run_id=%s mode=%s threads=%d method=%s",
        args.step, args.og, cfg.run_id, mode, args.threads, args.domain_method,
    )
    handler = STEP_HANDLERS[args.step]
    result = handler(args.og, cfg=cfg, threads=args.threads, args=args)
    agg_lib.write_fragment(out_path, result)
    logger.info("run_step: wrote fragment -> %s", out_path)
    return 0


if __name__ == "__main__":
    sys.exit(main())
