"""Locks the per-OG dispatch mapping (`lib/dispatch.py`).

`process_step` is the single source of truth both orchestrators call, so a wrong
step->lib wiring (or a `threads` mis-forward) would silently diverge Snakemake
from Nextflow. This test mocks every `lib.process_orthogroup` (no S3 / tools) and
asserts each step routes to the correct function with the correct args:
`threads` only for `THREADED_STEPS`, and the `domain_method` branch for
`domain_splitting`.
"""

from __future__ import annotations
import importlib

import pytest
from aspergillus_bioutility.lib import dispatch

# step -> (lib module basename, function name, is_threaded)
_MAP = {
    "domain_properties": ("domain_properties", "process_orthogroup", False),
    "domain_rf": ("domain_rf", "process_orthogroup", True),
    "domain_scoping": ("domain_scoping", "process_orthogroup", True),
    "patristic_peripherality": ("patristic_peripherality", "process_orthogroup", False),
    "msa_complexity": ("msa_complexity", "process_orthogroup", False),
    "structural_peripherality": ("structural_peripherality", "process_orthogroup", True),
    "og_structural_alignment": ("og_structural_alignment", "process_orthogroup", False),
    "tm_scores": ("tm_scores", "process_orthogroup", True),
    "patristic_distances": ("patristic_distances", "process_orthogroup", False),
    "properties_outliers": ("properties_outliers", "process_orthogroup", False),
}


def test_threaded_set_matches_map():
    """The THREADED_STEPS constant must equal the steps flagged threaded here."""
    assert dispatch.THREADED_STEPS == {s for s, (_, _, t) in _MAP.items() if t}


def test_every_step_name_is_covered():
    """Every STEP_NAMES entry is exercised (domain_splitting has its own tests)."""
    assert set(dispatch.STEP_NAMES) == set(_MAP) | {"domain_splitting"}


@pytest.mark.parametrize(
    "step,modname,fname,threaded",
    [(s, *v) for s, v in _MAP.items()],
    ids=list(_MAP),
)
def test_dispatch_routes_step(step, modname, fname, threaded, monkeypatch):
    mod = importlib.import_module(f"aspergillus_bioutility.lib.{modname}")
    seen: dict = {}

    def fake(og, **kw):
        seen["og"] = og
        seen["kw"] = kw
        return {"orthogroup": og}

    monkeypatch.setattr(mod, fname, fake)
    cfg = object()
    out = dispatch.process_step(step, "OG0000001", cfg=cfg, threads=7)
    assert out == {"orthogroup": "OG0000001"}
    assert seen["og"] == "OG0000001"
    assert seen["kw"]["cfg"] is cfg
    if threaded:
        assert seen["kw"]["threads"] == 7, f"{step} should receive threads"
    else:
        assert "threads" not in seen["kw"], f"{step} must NOT receive threads"


def test_domain_splitting_foldseek_cath_branch(monkeypatch):
    from aspergillus_bioutility.lib import cath_domain_splitting as cath
    seen: dict = {}
    monkeypatch.setattr(cath, "process_orthogroup_cath",
                        lambda og, **kw: (seen.update(kw), {"orthogroup": og})[1])
    dispatch.process_step("domain_splitting", "OG1", cfg=object(),
                          domain_method="foldseek_cath", supersplit=False)
    assert seen["supersplit"] is False
    assert "threads" not in seen  # cath call is not thread-parameterised in dispatch


def test_domain_splitting_per_protein_branch(monkeypatch):
    from aspergillus_bioutility.lib import domain_splitting as ds
    seen: dict = {}
    monkeypatch.setattr(ds, "process_orthogroup",
                        lambda og, **kw: (seen.update(kw), {"orthogroup": og})[1])
    dispatch.process_step("domain_splitting", "OG1", cfg=object(),
                          domain_method="per_protein", enable_subclustering=False)
    assert seen["enable_subclustering"] is False


def test_unknown_step_raises():
    with pytest.raises(ValueError):
        dispatch.process_step("nonsense", "OG1", cfg=object())
