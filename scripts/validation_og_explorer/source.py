"""Selective live-run reader implementing the explorer's existing bundle interface."""

from __future__ import annotations
import hashlib
from pathlib import Path

import yaml
from asp_core import layout
from asp_core.context import RunContext
from asp_core.inputs import model_uris
from download_og_bundle import fasta_members

from .data import OG_PATTERN, Bundle, table


class RunSource(Bundle):
    def __init__(self, store, run, og, *, structures=True):
        if not OG_PATTERN.fullmatch(og):
            raise ValueError("Use an OG followed by seven digits")
        self.store, self.og = store, og
        self.run = RunContext.from_value(run).run_root
        self.structures = structures
        self.used, self.entries, self.resolved = {}, {}, {}
        self.config = yaml.safe_load(self.file("shared/run/provenance/pipeline.yaml").read_text())
        self.assignments = table(
            self.file(f"{og}/run/{layout.domain_manifest_key(og)}", optional=True), "\t"
        )
        self.scores = table(
            self.file(
                f"{og}/run/{layout.physchem_peripherality_key(og, by_domain=True)}", optional=True
            )
        )
        for uri in store.matching(f"{self.run}/domain_properties/{og}_"):
            self.entries[f"{og}/run/{uri.removeprefix(self.run + '/')}"] = {}
        for prefix in self.config["noveltree"]["og_fasta_prefixes"]:
            value = self._get(f"{og}/inputs/full_proteins.fa", f"{prefix.rstrip('/')}/{og}.fa")
            if value is not None:
                self.members = {m["accession"]: m for m in fasta_members(value)}
                break
        else:
            raise FileNotFoundError(f"No full-length FASTA found for {og}")

    def _get(self, relative, uri):
        if relative not in self.resolved:
            value = self.store.get(uri, optional=True)
            if value is None:
                return None
            path, record = value
            self.resolved[relative] = path
            self.used[relative] = {"path": relative, **record}
        return self.resolved[relative]

    def file(self, relative, optional=False):
        if relative in self.resolved:
            return self.resolved[relative]
        if relative == "shared/run/provenance/pipeline.yaml":
            uri = f"{self.run}/provenance/pipeline.yaml"
        elif relative.startswith(f"{self.og}/run/") and ".." not in relative.split("/"):
            uri = f"{self.run}/{relative.removeprefix(self.og + '/run/')}"
        else:
            raise ValueError(f"Unsupported live-run input: {relative}")
        path = self._get(relative, uri)
        if path is not None:
            return path
        if not optional:
            raise FileNotFoundError(uri)
        # The table reader treats a nonexistent path as an absent optional table.
        return self.store.cache / "missing" / hashlib.sha256(uri.encode()).hexdigest()

    def model_paths(self, accession):
        if not self.structures:
            return []
        result = []
        for uri in model_uris(self.store, self.config, accession):
            prefix = self.config["afdb"]["structures_prefix"].strip("/")
            relative = uri.removeprefix(f"s3://{self.config['afdb']['bucket']}/{prefix}/")
            path = self._get(f"shared/structures/{relative}", uri)
            if path is None:
                # An object disappearing after inventory is a retrieval failure,
                # not evidence that the protein has no model.
                raise FileNotFoundError(uri)
            result.append(Path(path))
        return result
