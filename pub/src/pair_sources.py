"""Separate immutable sequence/model snapshot for broad-screen example pairs."""

from __future__ import annotations
import json
from datetime import UTC, datetime

import pandas as pd
import yaml
from asp_core.artifacts import sha256

from .case_sources import CaseBundle, CaseSources
from .cohort_sources import read_lock
from .coverage_sources import read_lock as coverage_lock
from .sources import offline_inputs, offline_noveltree


def selection_manifest(root):
    """Keep the historical selection identity separate from refreshed plot exports.

    The archived manifest is byte-identical to the one pinned by existing source
    locks. A style-only rebuild may change figures/code, but never its scientific
    statistics or candidate exports. Source-lock validation below still checks
    the archived file's complete hash against the original lock.
    """
    current = root / "manifests/cohort_figures.json"
    frozen = root / "manifests/cohort_selection.json"
    if not frozen.exists():
        return current
    old, new = (json.loads(p.read_text()) for p in (frozen, current))
    for key in ("stats_sha256", "exports", "inputs"):
        if key not in old or key not in new or old[key] != new[key]:
            raise ValueError("Cohort selection inputs changed during figure rebuild")
    return frozen


def identities(root, stage="pair"):
    if stage not in {"pair", "context"}:
        raise ValueError("Unknown pair snapshot stage")
    return dict(
        config_sha256=sha256(
            root / "config" / ("pairs.json" if stage == "pair" else "context.json")
        ),
        source_locks={
            n: sha256(
                selection_manifest(root) if n == "cohort_figures.json" else root / "manifests" / n
            )
            for n in (
                "sources.json",
                "noveltree_sources.json",
                "coverage_sources.json",
                "cohort_sources.json",
                "cohort_figures.json",
                "case_sources.json",
                *(("pair_sources.json",) if stage == "context" else ()),
            )
        },
    )


class PairSources(CaseSources):
    """Reuse verified retrieval and canonical FASTA/model lookup with a separate lock."""

    def __init__(self, root, client=None, *, stage="pair"):
        self.root, self.client = root, client
        self.lock_path = root / "manifests" / f"{stage}_sources.json"
        self.progress = root / "cache" / f"{stage}-fetch.json"
        self.frozen = self.lock_path.exists()
        path = self.lock_path if self.frozen else self.progress
        ids = identities(root, stage)
        if path.exists():
            self.data = json.loads(path.read_text())
            if self.data["schema_version"] != 1 or any(self.data[k] != v for k, v in ids.items()):
                raise ValueError("Pair snapshot differs from configuration or upstream locks")
        else:
            if client is None:
                raise FileNotFoundError(self.lock_path)
            self.data = dict(
                schema_version=1,
                **ids,
                captured_utc=datetime.now(UTC).isoformat(),
                objects={},
                missing={},
            )
        self.base_config, self.base_lock, self.base = offline_inputs(root)
        self.config = yaml.safe_load(self.base["pipeline_config"].read_text())
        self.coverage = {(r["kind"], r["og"]): r for r in coverage_lock(root)[1]}
        self.novel = offline_noveltree(root)[2]
        self.samples = pd.read_csv(self.base["samples"]).set_index("species").input_data.to_dict()
        self.known = {r["uri"]: r for r in read_lock(root)[1]}
        self.known_missing = set()
        if stage == "context":
            prior = json.loads((root / "manifests/pair_sources.json").read_text())
            if any(prior[k] != v for k, v in identities(root).items()):
                raise ValueError("Parent pair snapshot differs from its current inputs")
            self.known.update({r["uri"]: r for r in prior["objects"].values()})
            self.known_missing = set(prior["missing"].values())

    def get(self, key, uri, optional=False):
        # Property tables are already frozen in the broad-screen snapshot.
        if uri in self.known_missing:
            if not optional:
                raise ValueError("Required source was absent in the parent snapshot")
            return None
        if uri in self.known:
            return self.existing(self.known[uri])
        return super().get(key, uri, optional)


class PairBundle(CaseBundle):
    def __init__(self, sources, og, domain, accessions):
        self.selected_accessions = set(accessions)
        super().__init__(sources, og, domain, structures=True)

    def model_paths(self, accession):
        return super().model_paths(accession) if accession in self.selected_accessions else []
