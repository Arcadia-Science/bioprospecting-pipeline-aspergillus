"""Fingerprints for analysis code used by both publication build paths."""

from __future__ import annotations
import ast
import inspect
import textwrap
from hashlib import sha256


def analysis_fingerprints(stage):
    # These report modules also contain editable presentation code. Pin only
    # the functions that derive or validate scientific data.
    if stage == "noveltree":
        from .noveltree_report import build_overview, quartet_support, reroot_for_display

        functions = (build_overview, quartet_support, reroot_for_display)
    elif stage == "outliers":
        from .outlier_report import analyze

        functions = (analyze,)
    else:
        return {}
    return {
        function.__name__: sha256(
            ast.dump(ast.parse(textwrap.dedent(inspect.getsource(function)))).encode()
        ).hexdigest()
        for function in functions
    }


def shared_analysis_path(name):
    """Resolve the module names recorded by existing figure manifests."""
    name = {
        "cohort": "asp_core.cohort",
        "tm_scores": "aspergillus_bioutility.lib.tm_scores",
    }.get(name, name)
    package, _, module = name.partition(".")
    folder = {
        "asp_core": "asp-core/asp_core",
        "aspergillus_bioutility": "pipeline/aspergillus_bioutility",
        "validation_og_explorer": "scripts/validation_og_explorer",
    }.get(package)
    if folder is None or any(not part.isidentifier() for part in module.split(".")):
        raise ValueError(f"Unrecognized shared publication analysis module: {name}")
    return f"{folder}/{module.replace('.', '/')}.py"
