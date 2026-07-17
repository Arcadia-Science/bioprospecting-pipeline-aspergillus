"""Single source of truth for per-OG step dispatch.

Both orchestrators call :func:`process_step`:

  * the Snakefile ``run:`` blocks (local), and
  * ``steps/run_step.py`` (the Nextflow per-task entry point).

Keeping the ``step -> lib.<step>.process_orthogroup`` mapping — its per-step
``threads`` wiring and the ``domain_splitting`` method branch — in ONE place
removes the hand-sync drift surface between the two orchestrators (the
Snakemake<->Nextflow byte-parity contract). Previously this logic was duplicated
in the Snakefile rules AND in ``run_step``'s handler table, kept aligned by hand.

The standalone joblib ``steps/*.py`` CLIs are intentionally **not** routed
through here: they expose a richer per-step knob surface (extra
``domain_splitting`` flags, foldseek-thread capping, …) for interactive /
no-orchestrator use, and are not part of the parity contract.

Imports are done lazily inside each branch (as the Snakefile ``run:`` blocks and
the old ``run_step`` handlers did) so a single-step task only imports what it needs.
"""

from __future__ import annotations

from aspergillus_bioutility.config import Config

#: Canonical per-OG step names — the argparse ``--step`` choices and the
#: Snakefile rule / fragment names. Order is display-only.
STEP_NAMES: tuple[str, ...] = (
    "domain_splitting",
    "domain_properties",
    "domain_rf",
    "domain_scoping",
    "patristic_peripherality",
    "msa_complexity",
    "structural_peripherality",
    "og_structural_alignment",
    "tm_scores",
    "patristic_distances",
    "properties_outliers",
)

#: Steps whose Snakefile rule passes ``threads:`` (and whose lib
#: ``process_orthogroup`` therefore takes a ``threads=`` kwarg). Every other
#: step is single-threaded internally and must NOT be handed ``threads``.
THREADED_STEPS: frozenset[str] = frozenset(
    {"domain_rf", "domain_scoping", "tm_scores", "structural_peripherality"}
)


def process_step(
    step: str,
    og: str,
    *,
    cfg: Config,
    threads: int = 1,
    domain_method: str = "foldseek_cath",
    supersplit: bool = True,
    enable_subclustering: bool = True,
) -> dict:
    """Run one per-OG ``step`` for orthogroup ``og``; return its result dict.

    ``threads`` is forwarded only to :data:`THREADED_STEPS`. The
    ``domain_method`` / ``supersplit`` / ``enable_subclustering`` knobs apply only
    to ``domain_splitting`` (ignored otherwise). Mode gating (rejecting a
    full-only step in ``domain_only``) is the orchestrator's job, not this
    function's.
    """
    if step == "domain_splitting":
        if domain_method == "foldseek_cath":
            from aspergillus_bioutility.lib import cath_domain_splitting as cath

            return cath.process_orthogroup_cath(og, cfg=cfg, supersplit=supersplit)
        from aspergillus_bioutility.lib import domain_splitting as ds

        return ds.process_orthogroup(og, cfg=cfg, enable_subclustering=enable_subclustering)

    if step == "domain_properties":
        from aspergillus_bioutility.lib import domain_properties as dp

        return dp.process_orthogroup(og, cfg=cfg)

    if step == "domain_rf":
        from aspergillus_bioutility.lib import domain_rf as drf

        return drf.process_orthogroup(og, cfg=cfg, threads=threads)

    if step == "domain_scoping":
        from aspergillus_bioutility.lib import domain_scoping as dsc

        return dsc.process_orthogroup(og, cfg=cfg, threads=threads)

    if step == "patristic_peripherality":
        from aspergillus_bioutility.lib import patristic_peripherality as pp

        return pp.process_orthogroup(og, cfg=cfg)

    if step == "msa_complexity":
        from aspergillus_bioutility.lib import msa_complexity as mc

        return mc.process_orthogroup(og, cfg=cfg)

    if step == "structural_peripherality":
        from aspergillus_bioutility.lib import structural_peripherality as sp

        return sp.process_orthogroup(og, cfg=cfg, threads=threads)

    if step == "og_structural_alignment":
        # No threads: the Snakefile rule does not pass threads (keeps the
        # internal single-threaded default for parity).
        from aspergillus_bioutility.lib import og_structural_alignment as oga

        return oga.process_orthogroup(og, cfg=cfg)

    if step == "tm_scores":
        from aspergillus_bioutility.lib import tm_scores as tm

        return tm.process_orthogroup(og, cfg=cfg, threads=threads)

    if step == "patristic_distances":
        from aspergillus_bioutility.lib import patristic_distances as pd_lib

        return pd_lib.process_orthogroup(og, cfg=cfg)

    if step == "properties_outliers":
        from aspergillus_bioutility.lib import properties_outliers as po

        return po.process_orthogroup(og, cfg=cfg)

    raise ValueError(f"unknown step: {step!r} (expected one of {', '.join(STEP_NAMES)})")


__all__ = ["STEP_NAMES", "THREADED_STEPS", "process_step"]
