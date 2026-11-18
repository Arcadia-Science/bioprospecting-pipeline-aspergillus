"""Read saved domain cohorts; calculate paired properties without rescoring a run."""

from __future__ import annotations
import csv
import hashlib
import json
import math
import re
import uuid
from datetime import UTC, datetime
from importlib.metadata import version
from pathlib import Path

import numpy as np
import yaml
from asp_core import properties as property_definitions
from asp_core.context import DomainId, RunContext
from asp_core.properties import PROPERTY_SCHEMA_VERSION
from aspergillus_bioutility.lib import domain_properties as dp
from aspergillus_bioutility.lib import structure_properties as sp
from Bio import SeqIO
from download_og_bundle import load_manifest, local_path
from scipy.stats import rankdata

from .features import KEYS

OG_PATTERN = re.compile(r"OG\d{7}\Z")
DOMAIN_PATTERN = re.compile(r"domain\d+(?:_copy\d+)?\Z")
SURFACE_KEYS = ("surface_gravy", "surface_charge_at_pH7", "frac_charged_surface")
STRUCTURE_KEYS = (*SURFACE_KEYS, "n_salt_bridges_per100")


def digest(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def number(value):
    try:
        n = float(value)
        return n if math.isfinite(n) else None
    except (TypeError, ValueError):
        return None


def table(path, sep=","):
    if not path.exists():
        return []
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter=sep))


def identity(score):
    parts = score["protein_id"].split("|")
    if len(parts) != 4 or not DOMAIN_PATTERN.fullmatch(parts[1]):
        raise ValueError(f"Unsupported scored domain identifier: {score['protein_id']}")
    DomainId.parse(parts[1])
    start, end = map(int, parts[3].split("-"))
    if start < 1 or end < start:
        raise ValueError("Invalid domain residue span")
    if score["parent_protein"] != parts[0]:
        raise ValueError("Score accession and protein identifier disagree")
    return parts[0], parts[1], start, end


class Bundle:
    def __init__(self, root, og):
        if not OG_PATTERN.fullmatch(og):
            raise ValueError("Use an OG followed by seven digits, e.g. OG0001443")
        self.root, self.og = Path(root), og
        self.manifest = load_manifest(self.root / "manifest.json")
        if og not in self.manifest["orthogroups"]:
            raise ValueError(f"{og} is not in this bundle")
        self.entries = {e["path"]: e for e in self.manifest["files"]}
        self.used = {}
        self.config = yaml.safe_load(self.file("shared/run/provenance/pipeline.yaml").read_text())
        self.run = self.manifest["run_root"]
        self.assignments = table(
            self.file(f"{og}/run/domain_splitting/manifests/{og}_domains.tsv", optional=True), "\t"
        )
        self.scores = table(
            self.file(
                f"{og}/run/domain_properties/{og}_physchem_peripherality_by_domain.csv",
                optional=True,
            )
        )
        self.members = {r["accession"]: r for r in table(self.file(f"{og}/members.csv"))}

    def file(self, relative, optional=False):
        path = local_path(self.root, relative)
        if relative not in self.entries:
            if optional and not path.exists():
                return path
            raise ValueError(f"Input is not recorded in the bundle manifest: {relative}")
        if not path.is_file() or digest(path) != self.entries[relative]["sha256"]:
            raise ValueError(f"Bundle checksum mismatch: {relative}")
        self.used[relative] = self.entries[relative]
        return path

    def model_paths(self, accession):
        paths = self.members.get(accession, {}).get("full_structure_paths", "").split(";")
        return [self.file(path) for path in paths if path]

    def catalog(self):
        labels = {r["domain_label"] for r in self.assignments}
        labels.update(identity(r)[1] for r in self.scores)
        for name in self.entries:
            match = re.fullmatch(
                rf"{self.og}/run/domain_properties/{self.og}_(domain\d+(?:_copy\d+)?)_properties.tsv",
                name,
            )
            if match:
                labels.add(match[1])
        return {
            "run": self.run,
            "og": self.og,
            "domains": [
                {
                    "id": d,
                    "eligible": sum(
                        identity(r)[1] == d
                        and number(r.get("physchem_peripherality_z")) is not None
                        for r in self.scores
                    ),
                }
                for d in sorted(labels)
            ],
            "n_members": len(self.members),
            "message": "" if labels else "No saved domain assignments or properties for this OG.",
        }


def surface(sequence, residues):
    if not residues:
        return dict.fromkeys(SURFACE_KEYS)
    aa = [sequence[i] for i in residues]
    return dict(
        surface_gravy=float(np.mean([sp._KD[a] for a in aa])),
        surface_charge_at_pH7=sum(sp._CHARGE_PH7.get(a, 0) for a in aa),
        frac_charged_surface=sum(a in sp._CHARGED for a in aa) / len(aa),
    )


def model_context(path, sequence, cutoff):
    structure, residues = sp._first_chain_residues(str(path))
    if not residues:
        raise ValueError("Model parsing or surface calculation failed")
    if len(list(next(structure.get_models()).get_chains())) != 1:
        raise ValueError("Model has multiple chains")
    if (
        "".join(sp._THREE_TO_ONE[r.resname] for r in residues) != sequence
        or [r.id[1] for r in residues] != list(range(1, len(sequence) + 1))
        or any(r.id[2] != " " for r in residues)
    ):
        raise ValueError("Model sequence or residue numbering differs from full-length FASTA")
    return dict(
        relative_sasa=[float(r.sasa / sp._MAX_SASA[sequence[i]]) for i, r in enumerate(residues)],
        confident=[i for i, r in enumerate(residues) if "CA" in r and r["CA"].bfactor >= 70],
        salt_pairs=sp._salt_bridge_pairs(residues, cutoff),
    )


def cached_result(cache, category, inputs, calculate):
    key = hashlib.sha256(json.dumps(inputs, sort_keys=True).encode()).hexdigest()
    path = Path(cache) / f"{category}-{key}.json"
    if path.exists():
        return json.loads(path.read_text())
    result = calculate()
    atomic_json(path, result)
    return result


def structure_values(
    path, sequence, start, end, threshold, cutoff, *, cache=None, context_key=None
):
    def calculate():
        return model_context(path, sequence, cutoff)

    if cache and context_key is None:
        context_key = [
            digest(path),
            sequence,
            cutoff,
            digest(sp.__file__),
            digest(__file__),
            version("biopython"),
        ]
    context = (
        cached_result(cache, "model-context", context_key, calculate) if cache else calculate()
    )
    exposed = [i for i, sasa in enumerate(context["relative_sasa"]) if sasa >= threshold]
    confident = set(context["confident"])
    confident = [i for i in exposed if i in confident]
    result = {}
    for scale, lo, hi in (("domain", start - 1, end), ("full", 0, len(sequence))):
        indexes = [i for i in exposed if lo <= i < hi]
        good = [i for i in confident if lo <= i < hi]
        values = surface(sequence, indexes)
        values.update({"confident_" + k: v for k, v in surface(sequence, good).items()})
        values["n_salt_bridges_per100"] = (
            100 * sum(lo <= i < hi or lo <= j < hi for i, j in context["salt_pairs"]) / (hi - lo)
        )
        result[scale] = values
    return result


def statistics(records, filters):
    summaries = {"domain": {}, "full": {}}
    for scale in summaries:
        for key in KEYS:
            rs = [r for r in records if number(r["values"][scale].get(key)) is not None]
            a = np.array([r["values"][scale][key] for r in rs], dtype=float)
            s = dict(n=len(a), mean=None, sd=None, min=None, max=None, median=None)
            if len(a):
                s.update(
                    mean=float(a.mean()),
                    sd=float(a.std()),
                    min=float(a.min()),
                    max=float(a.max()),
                    median=float(np.median(a)),
                )
            summaries[scale][key] = s
            for r, rank in zip(rs, rankdata(a, method="average"), strict=True):
                z = (r["values"][scale][key] - s["mean"]) / s["sd"] if s["sd"] > 1e-12 else None
                r["stats"][scale][key] = dict(
                    z=z,
                    percentile=float(100 * (rank - 1) / (len(a) - 1)) if len(a) > 1 else 50.0,
                    unusual=z is not None and abs(z) >= 2,
                )
    lengths = np.array([len(r["sequence"]) for r in records], dtype=float)
    n_sd, pad = float(filters["length_sd"]), float(filters["length_pad_aa"])
    bounds = dict(lower=None, upper=None, n_sd=n_sd, pad_aa=pad, n=len(lengths))
    if len(lengths):
        mean, sd = float(lengths.mean()), float(lengths.std(ddof=1)) if len(lengths) > 1 else 0.0
        bounds.update(
            lower=round(mean - n_sd * sd - pad, 1), upper=round(mean + n_sd * sd + pad, 1)
        )
        for r in records:
            r["full_length_outlier"] = not bounds["lower"] <= len(r["sequence"]) <= bounds["upper"]
    return summaries, bounds


def prepare(bundle, domain, cache, models_dir=None, progress=lambda message: None):
    """Saved finite-score cohort only; exact domain/copy IDs, no score reassignment."""
    if not DOMAIN_PATTERN.fullmatch(domain):
        raise ValueError("Invalid domain identifier")
    b, og = bundle, bundle.og
    if domain not in {d["id"] for d in b.catalog()["domains"]}:
        raise ValueError(f"No saved {domain} in {og}")
    code = {
        Path(p).name: digest(p)
        for p in (
            __file__,
            Path(__file__).with_name("features.py"),
            property_definitions.__file__,
            dp.__file__,
            sp.__file__,
        )
    }
    software = {p: version(p) for p in ("biopython", "numpy", "scipy")}
    cache = Path(cache)
    cache.mkdir(parents=True, exist_ok=True)

    def sequence_values(sequence):
        return cached_result(
            cache,
            "sequence",
            [sequence, code[Path(dp.__file__).name], software],
            lambda: dp.compute_properties("", sequence),
        )

    thresholds = b.config["analysis"]["thresholds"]
    cutoff, threshold = (
        float(thresholds["salt_bridge_cutoff"]),
        float(thresholds["surface_rel_sasa"]),
    )
    pipeline_threshold = float(thresholds["peripherality_z"])
    fasta = b.file(f"{og}/inputs/full_proteins.fa")
    sequences = {}
    for r in SeqIO.parse(fasta, "fasta"):
        acc = r.id.split("|")[1] if "|" in r.id else r.id
        if acc in sequences:
            raise ValueError(f"Duplicate FASTA accession: {acc}")
        sequences[acc] = str(r.seq)
    scores = [
        s
        for s in b.scores
        if identity(s)[1] == domain and number(s.get("physchem_peripherality_z")) is not None
    ]
    properties = {}
    # Copies may be in a base-domain table: use only exact protein_id matches.
    for label in {domain, *(s["domain"] for s in scores)}:
        if not DOMAIN_PATTERN.fullmatch(label):
            raise ValueError("Invalid saved score domain")
        for r in table(
            b.file(f"{og}/run/domain_properties/{og}_{label}_properties.tsv", optional=True), "\t"
        ):
            pid = r["protein_id"]
            if pid in properties and properties[pid] != r:
                raise ValueError(f"Conflicting property rows: {pid}")
            properties[pid] = r
    assignments = {}
    for a in b.assignments:
        key = a["accession"], a["domain_label"]
        if key in assignments:
            raise ValueError(f"Ambiguous duplicate domain assignment: {key}")
        assignments[key] = a
    records, models = [], {}
    for score in scores:
        acc, label, start, end = identity(score)
        if any(r["accession"] == acc for r in records):
            raise ValueError(f"Duplicate scored member in {label}: {acc}")
        a = assignments.get((acc, label))
        if not a or (int(a["start"]), int(a["end"])) != (start, end):
            raise ValueError(f"Score coordinates disagree with domain assignment: {acc} {label}")
        if acc not in sequences or score["protein_id"] not in properties:
            raise ValueError(f"Scored member lacks sequence or saved properties: {acc}")
        seq = sequences[acc]
        if not 1 <= start <= end <= len(seq):
            raise ValueError(f"Domain coordinates outside full sequence: {acc}")
        saved = properties[score["protein_id"]]
        ds = seq[start - 1 : end]
        if set(seq) - dp.STANDARD_AA or len(ds) < dp.MIN_LENGTH:
            raise ValueError(
                f"{acc}: nonstandard residues or short domain; "
                "cannot pair unmodified sequence properties safely"
            )
        calculated = sequence_values(ds)
        for key, value in calculated.items():
            if (
                key != "protein_id"
                and number(saved.get(key)) is not None
                and not math.isclose(float(value), float(saved[key]), rel_tol=1e-10, abs_tol=1e-9)
            ):
                raise ValueError(f"Saved domain {key} does not match the FASTA: {acc}")
        whole = sequence_values(seq)
        r = dict(
            accession=acc,
            protein_id=score["protein_id"],
            domain=label,
            start=start,
            end=end,
            sequence=seq,
            organism=organism(b.members.get(acc, {}).get("fasta_header", "")),
            physchem_z=number(score["physchem_peripherality_z"]),
            pipeline_outlier=number(score["physchem_peripherality_z"]) > pipeline_threshold,
            values={
                "domain": {k: number(saved.get(k)) for k in KEYS},
                "full": {k: number(whole.get(k)) for k in KEYS},
            },
            stats={"domain": {}, "full": {}},
            structure_status="Full model unavailable; saved domain measurements retained",
            full_length_outlier=False,
        )
        records.append(r)
        available = b.model_paths(acc)
        if not available and models_dir:
            candidate = Path(models_dir) / f"{acc}.pdb"
            if candidate.is_file():
                available = [candidate]
        if len(available) > 1:
            r["structure_status"] = "Multiple full models; no model chosen automatically"
        elif available:
            path = available[0]
            models[acc] = dict(path=str(path), sha256=digest(path))
    fingerprint = hashlib.sha256(
        json.dumps([b.run, og, domain, b.used, models, code, software], sort_keys=True).encode()
    ).hexdigest()
    target = cache / f"{fingerprint}.json"
    if target.exists():
        progress("Loading cached properties")
        return json.loads(target.read_text())
    for i, r in enumerate(records, 1):
        progress(f"Preparing {domain}: protein {i}/{len(records)}")
        model = models.get(r["accession"])
        if not model:
            continue
        model_key = hashlib.sha256(
            json.dumps(
                [
                    model["sha256"],
                    r["sequence"],
                    r["start"],
                    r["end"],
                    threshold,
                    cutoff,
                    code,
                    software,
                ],
                sort_keys=True,
            ).encode()
        ).hexdigest()
        model_cache = cache / f"structure-{model_key}.json"
        try:
            if model_cache.exists():
                values = json.loads(model_cache.read_text())
            else:
                values = structure_values(
                    model["path"],
                    r["sequence"],
                    r["start"],
                    r["end"],
                    threshold,
                    cutoff,
                    cache=cache,
                    context_key=[model["sha256"], r["sequence"], cutoff, code, software],
                )
                atomic_json(model_cache, values)
            for key in STRUCTURE_KEYS:
                saved, new = r["values"]["domain"][key], values["domain"][key]
                # Pipeline records zero for an empty exposed set; the explorer's new
                # confidence-restricted summaries use null for an undefined mean.
                comparable = 0.0 if new is None else new
                if saved is not None and not math.isclose(
                    saved, comparable, rel_tol=1e-10, abs_tol=1e-9
                ):
                    raise ValueError(f"Model does not reproduce saved domain {key}")
            r["values"]["full"].update(values["full"])
            r["values"]["domain"].update(
                {k: v for k, v in values["domain"].items() if k.startswith("confident_")}
            )
            r["structure_status"] = (
                "Matched sequence; available saved domain structure measurements reproduced"
            )
        except ValueError as exc:
            r["structure_status"] = str(exc) + "; new structure-derived values unavailable"
    summaries, bounds = statistics(records, b.config["analysis"]["filters"])
    eligible = {r["accession"] for r in records}
    audit = [
        dict(
            accession=acc,
            included=acc in eligible,
            reason="Finite saved score for selected domain"
            if acc in eligible
            else "No finite saved score for selected domain; no exclusion reason inferred",
        )
        for acc in sorted(sequences)
    ]
    result = dict(
        run=b.run,
        og=og,
        domain=domain,
        records=records,
        features=property_definitions.feature_definitions(
            surface_rel_sasa=threshold, salt_bridge_cutoff=cutoff
        ),
        summaries=summaries,
        length_bounds=bounds,
        membership_audit=audit,
        provenance=dict(
            created_utc=datetime.now(UTC).isoformat(),
            fingerprint=fingerprint,
            pipeline_threshold=pipeline_threshold,
            score_basis="z",
            score_field="physchem_peripherality_z",
            property_schema_version=PROPERTY_SCHEMA_VERSION,
            run_context=RunContext.from_value(b.run).to_dict(),
            surface_rel_sasa=threshold,
            salt_bridge_cutoff=cutoff,
            sources=dict(b.used),
            models=models,
            code=code,
            software=software,
            note=(
                "Saved domain values and scores are preserved. New full-protein and "
                "confidence-restricted values are explorer calculations. Upstream files are "
                "pinned at retrieval; model parity checks are not proof of "
                "historical byte identity."
            ),
        ),
    )
    atomic_json(target, result)
    return result


def organism(header):
    match = re.search(r"OS=(.*?)(?: OX=| GN=| PE=| SV=|$)", header)
    if match:
        return match[1]
    return header.split("_", 1)[0].replace("-", " ") if "|" in header else ""


def atomic_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(path.name + f".{uuid.uuid4().hex}.tmp")
    try:
        temp.write_text(json.dumps(data, allow_nan=False))
        temp.replace(path)
    finally:
        temp.unlink(missing_ok=True)
