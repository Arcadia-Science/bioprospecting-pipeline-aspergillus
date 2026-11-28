"""Pin only the sequences, domain evidence and models needed for worked examples."""

from __future__ import annotations
import hashlib
import importlib
import json
import sys
from datetime import UTC, datetime
from functools import cache
from pathlib import Path

import numpy as np
import pandas as pd
import yaml
from asp_core import layout
from asp_core.artifacts import fetch, head, sha256
from Bio import SeqIO
from Bio.PDB import PDBParser

from .coverage import members_by_species
from .coverage_sources import read_lock as coverage_lock
from .outlier_sources import read_lock as outlier_lock
from .sources import cache_path, offline_inputs, offline_noveltree, verify, write_json


@cache
def explorer_module():
    """Load the existing script package through its supported scripts import root."""
    scripts = str(Path(__file__).resolve().parents[2] / "scripts")
    sys.path.insert(0, scripts)
    try:
        return importlib.import_module("validation_og_explorer.data")
    finally:
        sys.path.remove(scripts)


def identities(root):
    return {
        "config_sha256": sha256(root / "config/cases.json"),
        "source_locks": {
            name: sha256(root / "manifests" / name)
            for name in (
                "sources.json",
                "noveltree_sources.json",
                "coverage_sources.json",
                "outlier_sources.json",
            )
        },
    }


class CaseSources:
    def __init__(self, root: Path, client=None):
        self.root, self.client = root, client
        self.lock_path = root / "manifests/case_sources.json"
        self.progress = root / "cache/case-fetch.json"
        path = self.lock_path if self.lock_path.exists() else self.progress
        self.frozen = self.lock_path.exists()
        ids = identities(root)
        if path.exists():
            self.data = json.loads(path.read_text())
            if self.data["schema_version"] != 1 or any(self.data[k] != v for k, v in ids.items()):
                raise ValueError("Case source snapshot differs from configuration or prior locks")
        else:
            if client is None:
                raise FileNotFoundError(self.lock_path)
            self.data = {
                "schema_version": 1,
                **ids,
                "captured_utc": datetime.now(UTC).isoformat(),
                "objects": {},
                "missing": {},
            }
        self.base_config, self.base_lock, self.base = offline_inputs(root)
        self.config = yaml.safe_load(self.base["pipeline_config"].read_text())
        self.coverage = {(r["kind"], r["og"]): r for r in coverage_lock(root)[1]}
        self.outliers = {r["key"]: r for r in outlier_lock(root)[1]}
        self.novel = offline_noveltree(root)[2]
        self.samples = pd.read_csv(self.base["samples"]).set_index("species").input_data.to_dict()

    def save(self):
        if not self.frozen:
            write_json(self.progress, self.data)

    def get(self, key, uri, optional=False):
        records = self.data["objects"]
        if key in records:
            record = records[key]
            if record["uri"] != uri:
                raise ValueError("Case source URI changed for a frozen identity")
            path = cache_path(self.root, record)
            if not path.exists() and self.client is not None:
                fetch(self.client, uri, path, expected=record)
            verify(path, record)
            return path
        if key in self.data["missing"]:
            if self.data["missing"][key] != uri or not optional:
                raise ValueError("Inconsistent missing source request")
            return None
        if self.frozen or self.client is None:
            raise ValueError(f"Unpinned case source requested: {key}")
        meta = head(self.client, uri)
        if meta is None:
            if not optional:
                raise FileNotFoundError(uri)
            self.data["missing"][key] = uri
            self.save()
            return None
        temporary = self.root / "cache" / (hashlib.sha256(uri.encode()).hexdigest() + ".download")
        record = fetch(self.client, uri, temporary, metadata=meta)
        target = cache_path(self.root, record)
        target.parent.mkdir(parents=True, exist_ok=True)
        temporary.replace(target)
        records[key] = record
        self.save()
        return target

    def existing(self, record):
        path = cache_path(self.root, record)
        verify(path, record)
        return path

    def run_file(self, key, relative, optional=False):
        return self.get(
            key, layout.join(self.base_config["bioprospecting_root"], relative), optional
        )

    def fasta(self, og):
        for i, prefix in enumerate(self.config["noveltree"]["og_fasta_prefixes"]):
            path = self.get(f"fasta:{og}:{i}", f"{prefix.rstrip('/')}/{og}.fa", optional=True)
            if path is not None:
                return path
        raise FileNotFoundError(f"No full-sequence FASTA for {og}")

    def model(self, og, accession, species):
        proteome = self.samples[species]
        if not str(proteome).startswith("UP"):
            return None
        afdb = self.config["afdb"]
        uri = f"s3://{afdb['bucket']}/{afdb['structures_prefix'].strip('/')}/{proteome}/{accession}.pdb"
        return self.get(f"model:{og}:{accession}", uri, optional=True)

    def freeze(self, selection):
        if self.frozen:
            if self.data["selection"] != selection:
                raise ValueError("Replayed case selection differs from frozen snapshot")
            return
        self.data["selection"] = selection
        write_json(self.lock_path, self.data)
        self.frozen = True


class CaseBundle:
    """The shared explorer's reader interface, backed by verified publication sources."""

    def __init__(self, sources, og, domain, *, structures=False):
        shared = explorer_module()
        self.sources, self.og, self.domain, self.structures = sources, og, domain, structures
        self.config = sources.config
        self.run = sources.base_config["bioprospecting_root"]
        self.used = {}
        self.paths = {}
        self.species = members_by_species(sources.novel["memberships"], {og})[og]
        self.assignments = shared.table(sources.existing(sources.coverage["manifest", og]), "\t")
        self.scores = shared.table(sources.existing(sources.coverage["physchem", og]))
        fasta = sources.fasta(og)
        self.members = {}
        for record in SeqIO.parse(fasta, "fasta"):
            acc = record.id.split("|")[1] if "|" in record.id else record.id
            if acc in self.members or acc not in self.species:
                raise ValueError("Duplicate or unmapped FASTA accession")
            self.members[acc] = {"accession": acc, "fasta_header": record.description}
        if set(self.members) != set(self.species):
            raise ValueError("Full FASTA membership differs from original NovelTree table")
        self.paths[f"{og}/inputs/full_proteins.fa"] = fasta
        self.paths[f"{og}/run/{layout.domain_manifest_key(og)}"] = sources.existing(
            sources.coverage["manifest", og]
        )
        self.paths[f"{og}/run/{layout.physchem_peripherality_key(og, by_domain=True)}"] = (
            sources.existing(sources.coverage["physchem", og])
        )
        self.paths["shared/run/provenance/pipeline.yaml"] = sources.base["pipeline_config"]
        # Include cohort-defining files even though prepare reads these parsed attributes.
        for key in list(self.paths):
            self.file(key)

    def catalog(self):
        return {"domains": [{"id": self.domain}]}

    def file(self, relative, optional=False):
        if relative not in self.paths:
            prefix = f"{self.og}/run/"
            if not relative.startswith(prefix):
                raise ValueError(f"Unexpected explorer source: {relative}")
            key = relative.removeprefix(prefix)
            path = self.sources.run_file("property:" + key, key, optional)
            if path is None:
                return (
                    self.sources.root
                    / "cache/missing"
                    / hashlib.sha256(relative.encode()).hexdigest()
                )
            self.paths[relative] = path
        path = self.paths[relative]
        self.used[relative] = {"sha256": sha256(path), "bytes": path.stat().st_size}
        return path

    def model_paths(self, accession):
        if not self.structures:
            return []
        path = self.sources.model(self.og, accession, self.species[accession])
        return [path] if path else []


def model_confidence(path, sequence, start, end):
    if path is None:
        return {
            "domain_mean_plddt": None,
            "full_mean_plddt": None,
            "domain_confident_fraction": None,
        }
    from aspergillus_bioutility.lib.structure_properties import _THREE_TO_ONE

    structure = PDBParser(QUIET=True).get_structure("model", str(path))
    chains = list(next(structure.get_models()).get_chains())
    if len(chains) != 1 or not 1 <= start <= end <= len(sequence):
        raise ValueError("Invalid model chains or domain span")
    residues = [r for r in chains[0] if r.resname in _THREE_TO_ONE]
    if (
        len(chains) != 1
        or "".join(_THREE_TO_ONE[r.resname] for r in residues) != sequence
        or [r.id[1] for r in residues] != list(range(1, len(sequence) + 1))
        or any("CA" not in r or r.id[2] != " " for r in residues)
    ):
        raise ValueError("Full-model sequence or numbering differs from original FASTA")
    values = np.array([r["CA"].bfactor for r in residues])
    if not np.isfinite(values).all() or (values < 0).any() or (values > 100).any():
        raise ValueError("Invalid AlphaFold confidence values")
    return {
        "domain_mean_plddt": float(values[start - 1 : end].mean()),
        "full_mean_plddt": float(values.mean()),
        "domain_confident_fraction": float((values[start - 1 : end] >= 70).mean()),
    }
