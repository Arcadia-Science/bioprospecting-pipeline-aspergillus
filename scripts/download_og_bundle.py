#!/usr/bin/env python3
"""Archive selected orthogroups without rerunning or filtering their analyses.

Requires boto3 and PyYAML; see docs/og-bundles.md for scope and reproducibility.
"""

from __future__ import annotations
import argparse
import csv
import hashlib
import io
import json
import logging
import math
import re
import subprocess
from datetime import UTC, datetime
from pathlib import Path, PurePosixPath
from urllib.parse import urlsplit

import boto3
import yaml
from botocore.exceptions import ClientError

LOG = logging.getLogger(__name__)
OG_ID = re.compile(r"OG\d{7}")
OG_TOKEN = re.compile(r"(?<![A-Za-z0-9])OG\d{7}(?![A-Za-z0-9])")
DEFAULT_ROOT = "s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline"


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def s3_location(uri: str) -> tuple[str, str]:
    parsed = urlsplit(uri)
    if parsed.scheme != "s3" or not parsed.netloc or parsed.query or parsed.fragment:
        raise ValueError(f"Expected an S3 URI, got {uri!r}")
    return parsed.netloc, parsed.path.lstrip("/")


def local_path(root: Path, relative: str) -> Path:
    parts = PurePosixPath(relative)
    if not relative or parts.is_absolute() or ".." in parts.parts or "\\" in relative:
        raise ValueError(f"Unsafe bundle path: {relative!r}")
    dest = root / relative
    if not dest.resolve().is_relative_to(root.resolve()) or dest.is_symlink():
        raise ValueError(f"Bundle path escapes its directory: {relative!r}")
    return dest


def read_ogs(text: str) -> list[str]:
    ids = [line.split("#", 1)[0].strip() for line in text.splitlines()]
    ids = sorted(set(filter(None, ids)))
    if not ids or any(not OG_ID.fullmatch(og) for og in ids):
        raise ValueError("Supply one OG followed by seven digits per line, e.g. OG0001458")
    return ids


def is_structure_file(path: str) -> bool:
    return path.startswith(("domain_splitting/domain_pdbs/", "structural_alignment/bundles/")) or (
        path.lower().endswith((".pdb", ".pdb.gz", ".cif", ".cif.gz", ".mmcif", ".mmcif.gz"))
    )


def inventory(client, uri: str) -> list[str]:
    bucket, prefix = s3_location(uri.rstrip("/") + "/")
    return sorted(
        obj["Key"][len(prefix) :]
        for page in client.get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=prefix)
        for obj in page.get("Contents", [])
        if not obj["Key"].endswith("/")
    )


def head(client, uri: str) -> dict | None:
    bucket, key = s3_location(uri)
    try:
        return client.head_object(Bucket=bucket, Key=key)
    except ClientError as exc:
        if exc.response["Error"]["Code"] in {"404", "NoSuchKey", "NotFound"}:
            return None
        raise  # Access denied, throttling and transport errors are not missing data.


def fetch(client, uri: str, dest: Path, expected: dict | None = None) -> dict:
    """Stream an object atomically, pinning a version or an ETag precondition."""
    bucket, key = s3_location(uri)
    meta = expected if expected is not None else head(client, uri)
    if meta is None:
        raise FileNotFoundError(uri)
    request = {"Bucket": bucket, "Key": key}
    version = meta.get("version_id", meta.get("VersionId"))
    etag = meta.get("etag", meta.get("ETag"))
    if version and version != "null":
        request["VersionId"] = version
    elif etag:
        request["IfMatch"] = etag
    else:
        raise ValueError(f"No version or ETag recorded for {uri}")
    response = client.get_object(**request)
    dest.parent.mkdir(parents=True, exist_ok=True)
    partial = dest.with_name(dest.name + ".part")
    try:
        digest = hashlib.sha256()
        size = 0
        with response["Body"] as stream, partial.open("xb") as out:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(chunk)
                size += len(chunk)
                out.write(chunk)
        if size != response["ContentLength"]:
            raise ValueError(f"Truncated download: {uri}")
        checksum = digest.hexdigest()
        if expected and (checksum != expected["sha256"] or size != expected["bytes"]):
            raise ValueError(f"Source differs from recorded content: {uri}")
        partial.replace(dest)
    finally:
        partial.unlink(missing_ok=True)
    return {
        "uri": uri,
        "version_id": response.get("VersionId"),
        "etag": response["ETag"],
        "last_modified": response["LastModified"].isoformat(),
        "bytes": size,
        "sha256": checksum,
    }


class Bundle:
    def __init__(self, out: Path, client, metadata: dict):
        # A fresh directory prevents stale files being mistaken for this snapshot.
        out.mkdir(parents=True, exist_ok=False)
        self.out, self.client = out, client
        self.manifest = {
            "schema_version": 1,
            "complete": False,
            **metadata,
            "files": [],
            "missing": [],
        }
        self.save()

    def save(self):
        dest = self.out / "manifest.json"
        temp = self.out / "manifest.json.part"
        temp.write_text(json.dumps(self.manifest, indent=2) + "\n")
        temp.replace(dest)

    def download(self, uri: str, relative: str, *, role: str, og: str | None = None):
        LOG.info("%s", relative)
        record = fetch(self.client, uri, local_path(self.out, relative))
        self.manifest["files"].append({"path": relative, "role": role, "og": og, **record})

    def generated(self, relative: str, content: str):
        dest = local_path(self.out, relative)
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(content.encode("utf-8"))
        # Store small derived indexes verbatim so replay does not depend on future code.
        self.manifest["files"].append(
            {
                "path": relative,
                "role": "generated_index",
                "text": content,
                "sha256": sha256(dest),
                "bytes": dest.stat().st_size,
            }
        )

    def missing(self, og: str, item: str, reason: str):
        self.manifest["missing"].append({"og": og, "item": item, "reason": reason})


def fasta_members(path: Path) -> list[dict]:
    members = []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            header = line[1:].strip()
            identifier = header.split()[0]
            accession = identifier.split("|")[1] if "|" in identifier else identifier
            members.append({"accession": accession, "fasta_header": header, "length": 0})
        elif line.strip():
            if not members:
                raise ValueError(f"Sequence before FASTA header in {path}")
            members[-1]["length"] += len(line.strip().replace("-", "").replace(".", ""))
    if not members or len({m["accession"] for m in members}) != len(members):
        raise ValueError(f"Empty FASTA or duplicate accessions in {path}")
    return members


def table_text(rows: list[dict], columns: list[str]) -> str:
    text = io.StringIO(newline="")
    writer = csv.DictWriter(text, fieldnames=columns, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return text.getvalue()


def read_table(path: Path, delimiter=",") -> list[dict]:
    if not path.exists():
        return []
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def finite(value) -> bool:
    try:
        return math.isfinite(float(value))
    except (ValueError, TypeError):
        return False


def scoring_index(bundle: Bundle, og: str, members: list[dict], domains: dict, cfg: dict):
    """Use saved scores/flags; never turn an absent score into a negative outlier call."""
    root = bundle.out / og / "run"
    sources = {
        "physchem": f"domain_properties/{og}_physchem_peripherality_by_domain.csv",
        "patristic": f"patristic_peripherality/{og}_patristic_peripherality.csv",
        "structural": f"structural_peripherality/{og}_structural_peripherality.csv",
    }
    tables = {}
    keys = {(acc, d["domain_label"]) for acc, assignments in domains.items() for d in assignments}
    for modality, path in sources.items():
        table = {}
        if not (root / path).exists():
            bundle.missing(og, path, "No saved modality score table")
        for row in read_table(root / path):
            acc = row.get("parent_protein", row.get("leaf", row.get("accession")))
            # Physchem pools copies for fitting but records each exact segment in protein_id.
            pid = row.get("protein_id", "").split("|")
            domain = pid[1] if len(pid) > 1 else row["domain"]
            key = (acc, domain)
            if key in table:
                raise ValueError(f"Duplicate scoring row for {og}/{key} in {path}")
            table[key] = row
        tables[modality] = table
        keys.update(table)
    fasta_accessions = {m["accession"] for m in members}
    for acc in sorted({acc for acc, _ in keys} - fasta_accessions):
        bundle.missing(og, acc, "Saved result/assignment absent from retrieved full-length FASTA")
    for member in members:
        if not any(acc == member["accession"] for acc, _ in keys):
            keys.add((member["accession"], ""))
    gate_path = root / f"domain_splitting/gate/{og}_gate.json"
    gate = json.loads(gate_path.read_text()) if gate_path.exists() else {}
    minimums = cfg.get("analysis", {}).get("filters", {}).get("min_members", {})
    results = []
    outlier_status = {}
    properties = {}
    for path in sorted((root / "domain_properties").glob(f"{og}_domain*_outliers.tsv")):
        for row in read_table(path, "\t"):
            outlier_status[tuple(row["protein_id"].split("|")[:2])] = (
                row.get("score_status"),
                str(path.relative_to(root)),
            )
    for path in sorted((root / "domain_properties").glob(f"{og}_domain*_properties.tsv")):
        domain = path.name[len(og) + 1 : -len("_properties.tsv")]
        properties[domain] = (read_table(path, "\t"), str(path.relative_to(root)))
    for acc, domain in sorted(keys):
        assignment = next((r for r in domains.get(acc, []) if r["domain_label"] == domain), {})
        for modality, table in tables.items():
            row = table.get((acc, domain), {})
            original = f"{modality}_peripherality_z"
            for scale in ("original", "rescaled"):
                # Physchem has one scale; triage explicitly copies it to the rescaled column.
                column = original + (
                    "_rescaled" if scale == "rescaled" and modality != "physchem" else ""
                )
                value = row.get(column, "")
                evidence = f"{og}/run/{sources[modality]}"
                reason = ""
                if finite(value):
                    status = "scored"
                else:
                    status = "unscored"
                    if assignment.get("ambiguous", "").lower() == "true":
                        reason = "Ambiguous domain assignment excluded from scoring"
                        evidence = f"{og}/run/domain_splitting/manifests/{og}_domains.tsv"
                    elif gate.get("gate_open") is False:
                        reason = "Saved domain-membership gate is closed"
                        evidence = f"{og}/run/domain_splitting/gate/{og}_gate.json"
                    elif row.get("length_filtered", "").lower() == "true":
                        reason = "Domain length excluded by the structural length filter"
                    else:
                        counts = (
                            ("n_leaves",)
                            if modality == "patristic"
                            else ("n_members", "n_valid_members")
                            if modality == "structural"
                            else ()
                        )
                        for count in counts:
                            n, required = row.get(count), minimums.get(modality)
                            if finite(n) and required is not None and float(n) < float(required):
                                reason = (
                                    f"{count}={n}; saved configuration requires at least {required}"
                                )
                                evidence += ";shared/run/provenance/pipeline.yaml"
                                break
                    if not reason and modality == "physchem":
                        recorded, source = outlier_status.get((acc, domain), (None, None))
                        if recorded == "no_feature_variation":
                            reason = "No varying features remained for outlier detection"
                            evidence = f"{og}/run/{source}"
                        else:
                            base = domain.split("_copy", 1)[0]
                            props, source = properties.get(base, ([], None))
                            required = minimums.get(modality)
                            present = any(
                                r["protein_id"].split("|")[:2] == [acc, domain] for r in props
                            )
                            if present and required is not None and len(props) < float(required):
                                reason = (
                                    f"Only {len(props)} property rows; saved configuration "
                                    f"requires at least {required}"
                                )
                                evidence = f"{og}/run/{source};shared/run/provenance/pipeline.yaml"
                    if not reason:
                        if (
                            modality == "structural"
                            and "mean_tm" in row
                            and not finite(row["mean_tm"])
                        ):
                            reason = "No finite mean structural similarity recorded for this member"
                        elif not assignment and not row:
                            reason = (
                                "No saved domain assignment or scoring row; reason not recorded"
                            )
                        elif not row:
                            reason = "No saved scoring row; reason not recorded"
                        elif column not in row:
                            reason = "Score column not saved in this run"
                        else:
                            reason = "Saved score is missing/non-finite; reason not recorded"
                results.append(
                    {
                        "accession": acc,
                        "in_full_fasta": acc in fasta_accessions,
                        "domain": domain,
                        "modality": modality,
                        "scale": scale,
                        "z": value,
                        "status": status,
                        "reason": reason,
                        "evidence": evidence,
                    }
                )
    bundle.generated(f"{og}/scoring_status.csv", table_text(results, list(results[0])))
    for member in members:
        rows = [r for r in results if r["accession"] == member["accession"]]
        scored = sum(r["status"] == "scored" for r in rows)
        member["scoring_status"] = (
            "fully_unscored"
            if not scored
            else "fully_scored"
            if scored == len(rows)
            else "partially_scored"
        )
        member["unscored_reasons"] = "; ".join(sorted({r["reason"] for r in rows if r["reason"]}))
        member["scoring_details"] = f"{og}/scoring_status.csv"


def member_index(bundle: Bundle, og: str, members: list[dict], structures: dict, cfg: dict):
    manifest = bundle.out / og / "run/domain_splitting/manifests" / f"{og}_domains.tsv"
    domains: dict[str, list[dict]] = {}
    if manifest.exists():
        with manifest.open() as stream:
            for row in csv.DictReader(stream, delimiter="\t"):
                domains.setdefault(row["accession"], []).append(row)
    for member in members:
        accession = member["accession"]
        assignments = domains.get(accession, [])
        member.update(
            {
                "domain_assignments": len(assignments),
                "domain_labels": ";".join(row["domain_label"] for row in assignments),
                "ambiguous_assignments": sum(
                    row.get("ambiguous", "").lower() == "true" for row in assignments
                ),
                "full_structure_paths": ";".join(structures.get(accession, [])),
            }
        )
        if not assignments:
            bundle.missing(og, accession, "No saved domain assignment; see gate and CATH hits")
    scoring_index(bundle, og, members, domains, cfg)
    bundle.generated(f"{og}/members.csv", table_text(members, list(members[0])))


def og_readme(bundle: Bundle, og: str, members: list[dict]):
    """Describe this OG's actual downloaded contents and shared-file dependencies."""
    groups: dict[str, int] = {}
    for entry in bundle.manifest["files"]:
        path = PurePosixPath(entry["path"])
        if path.parts[0] == og and len(path.parts) > 2:
            folder = "/".join(path.parts[1:3])
            groups[folder] = groups.get(folder, 0) + 1
    contents = "\n".join(f"| `{folder}/` | {count} |" for folder, count in sorted(groups.items()))
    missing = sum(item["og"] == og for item in bundle.manifest["missing"])
    unscored = sum(m["scoring_status"] == "fully_unscored" for m in members)
    partial = sum(m["scoring_status"] == "partially_scored" for m in members)
    structure_note = (
        "Structure files were requested and included where available."
        if bundle.manifest["options"]["include_structures"]
        else "Structure files were omitted (the default). Use --include-structures to request them."
    )
    bundle.generated(
        f"{og}/README.md",
        f"""# {og}: downloaded orthogroup bundle

Source run: `{bundle.manifest['run_root']}`

This folder includes {len(members)} members from the retrieved full-length FASTA:
{unscored} fully unscored, {partial} partially scored and
{len(members) - unscored - partial} fully scored in the saved per-OG modality tables.
Proteins are included regardless of outlier status or domain assignment.

{structure_note} Saved structural scores, properties and figures are included
where available regardless of this option.

## Start here

- [members.csv](members.csv): protein IDs, original FASTA headers, full lengths,
  domain labels, structure paths, scoring status and unscored reasons.
- [scoring_status.csv](scoring_status.csv): original and rescaled z-scores and
  scored/unscored status for each recorded domain label and modality, with reasons
  and evidence paths. Domain copies remain separate. Physicochemical scores use
  the same value in both scale views.
- [inputs/full_proteins.fa](inputs/full_proteins.fa): full-length sequences with
  their original headers.

An unscored protein is not necessarily typical. "Reason not recorded" means the
saved files cannot establish why its score is missing. Scoring status describes
available scores, not whether domains cover the entire protein. Result rows
absent from the retrieved FASTA remain in `scoring_status.csv` with
`in_full_fasta=False`.

## Downloaded data folders

These folders are present in this download; counts refer to files, not proteins.

| Folder | Files |
|---|---:|
{contents}

`inputs/` contains retrieved upstream sequences, alignments, trees and properties
where available. `run/` preserves the saved analysis paths: domain assignments,
CATH hits, gates, domain sequences/structures, properties and feature attributions,
scores, trees, comparison matrices and figures, where available. Missing stages
are not recomputed. Outlier calls remain in the original result tables.

## Shared files and missing data

- [../shared/](../shared/) holds shared run tables/provenance and any downloaded
  full protein structures. Filter shared tables by `og` or `orthogroup` for `{og}`.
- [../missing.csv](../missing.csv) records {missing} missing/omitted items or
  membership discrepancies for this OG; filter its `og` column for `{og}`.
- [../manifest.json](../manifest.json) records sources, available S3 versions,
  checksums, downloader identity and options. It includes this README for replay.

Paths inside the CSV files are relative to the **bundle root**, one directory
above this folder. Keep this folder together with `shared/`, `missing.csv` and
`manifest.json` when sharing the bundle.

This is a download snapshot. Upstream inputs are retrieved at download time and
are not guaranteed to be unchanged since the analysis ran. Replay requires the
recorded source objects/versions to remain available; retain the downloaded files.
""",
    )


def code_identity() -> dict:
    repo = Path(__file__).resolve().parents[1]
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=repo, text=True, stderr=subprocess.DEVNULL
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = None
    return {"git_commit": commit, "script_sha256": sha256(Path(__file__))}


def create_bundle(client, run_root: str, og_text: str, out: Path, *, include_structures=False):
    ogs = read_ogs(og_text)
    run_root = run_root.rstrip("/")
    s3_location(run_root)
    run_files = inventory(client, run_root)
    if "provenance/pipeline.yaml" not in run_files:
        raise ValueError("Run has no saved provenance/pipeline.yaml; cannot resolve its inputs")
    bundle = Bundle(
        out,
        client,
        {
            "run_root": run_root,
            "orthogroups": ogs,
            "created_utc": datetime.now(UTC).isoformat(),
            "downloader": code_identity(),
            "options": {"include_structures": include_structures},
            "scope": (
                "Saved OG outputs and shared tables; upstream inputs as retrieved at bundle time. "
                "This is not proof that upstream bytes are identical to those used during the run."
            ),
        },
    )
    try:
        bundle.generated("requested_ogs.txt", og_text)
        bundle.generated("ogs.txt", "\n".join(ogs) + "\n")
        wanted = set(ogs)
        for relative in run_files:
            matches = set(OG_TOKEN.findall(relative)) & wanted
            if matches:
                for og in sorted(matches):
                    if not include_structures and is_structure_file(relative):
                        bundle.missing(og, relative, "Structure file omitted by option")
                        continue
                    bundle.download(
                        f"{run_root}/{relative}", f"{og}/run/{relative}", role="run_output", og=og
                    )
            elif relative.startswith(("provenance/", "summaries/", "triage/")) or relative in {
                "figures/outlier_summary.csv",
                "figures/outlier_summary.meta.json",
                "cache/uniprot_genes.json",
                "patristic/pair_discordance.csv.gz",
            }:
                bundle.download(f"{run_root}/{relative}", f"shared/run/{relative}", role="shared")
        cfg = yaml.safe_load((out / "shared/run/provenance/pipeline.yaml").read_text())
        novel = cfg["noveltree"]
        for name in ("figures/outlier_summary.csv", "triage/cross_modality.csv"):
            if name not in run_files:
                for og in ogs:
                    bundle.missing(og, name, "No saved shared result")
        # Select every named upstream alignment/tree/property file, preserving subdirectories.
        for field in ("msa_prefix", "tree_prefix", "properties_prefix"):
            uri = novel.get(field)
            found = set()
            if uri:
                for relative in inventory(client, uri):
                    for og in sorted(set(OG_TOKEN.findall(relative)) & wanted):
                        found.add(og)
                        bundle.download(
                            f"{uri.rstrip('/')}/{relative}",
                            f"{og}/inputs/{field}/{relative}",
                            role="upstream",
                            og=og,
                        )
            for og in wanted - found:
                bundle.missing(og, field, "No matching upstream file")
        if novel.get("species_tree_uri"):
            uri = novel["species_tree_uri"]
            bundle.download(uri, "shared/inputs/species_tree.newick", role="upstream")
        members_by_og = {}
        for og in ogs:
            for prefix in novel["og_fasta_prefixes"]:
                uri = f"{prefix.rstrip('/')}/{og}.fa"
                if head(client, uri) is not None:
                    relative = f"{og}/inputs/full_proteins.fa"
                    bundle.download(uri, relative, role="upstream", og=og)
                    members_by_og[og] = fasta_members(out / relative)
                    break  # Same source precedence as the analysis pipeline.
            else:
                raise FileNotFoundError(f"No full-length FASTA for {og}; membership is unknown")
            for kind, suffix in (
                ("manifests", "domains.tsv"),
                ("hits", "cath50_hits.tsv.gz"),
                ("gate", "gate.json"),
            ):
                key = f"domain_splitting/{kind}/{og}_{suffix}"
                if key not in run_files:
                    bundle.missing(
                        og, key, "No saved output (not an inferred biological exclusion)"
                    )
            if not any(og in OG_TOKEN.findall(key) for key in run_files):
                bundle.missing(og, "run_outputs", "No OG-specific outputs in this run")
        structures: dict[str, list[str]] = {}
        if include_structures:
            afdb = cfg["afdb"]
            uri = f"s3://{afdb['bucket']}/{afdb['structures_prefix'].strip('/')}"
            accessions = {m["accession"] for group in members_by_og.values() for m in group}
            LOG.info("Listing structure inventory under %s", uri)
            # Discover exact accessions directly in S3: no dependency on a local, mutable map.
            for relative in inventory(client, uri):
                path = PurePosixPath(relative)
                if path.suffix == ".pdb" and path.stem in accessions:
                    local = f"shared/structures/{relative}"
                    bundle.download(f"{uri}/{relative}", local, role="upstream_structure")
                    structures.setdefault(path.stem, []).append(local)
        for og, members in members_by_og.items():
            for member in members:
                acc = member["accession"]
                if not structures.get(acc):
                    reason = (
                        "No PDB in upstream inventory"
                        if include_structures
                        else "Omitted by option"
                    )
                    bundle.missing(og, f"full_structure:{acc}", reason)
            member_index(bundle, og, members, structures, cfg)
            og_readme(bundle, og, members)
        bundle.generated(
            "missing.csv", table_text(bundle.manifest["missing"], ["og", "item", "reason"])
        )
        bundle.manifest["complete"] = True
    finally:
        bundle.save()  # Failed attempts remain explicitly incomplete.
    return bundle.manifest


def load_manifest(path: Path) -> dict:
    manifest = json.loads(path.read_text())
    if manifest.get("schema_version") != 1 or not manifest.get("complete"):
        raise ValueError("Unsupported or incomplete bundle manifest")
    paths = [entry["path"] for entry in manifest["files"]]
    if len(paths) != len(set(paths)) or "manifest.json" in paths:
        raise ValueError("Duplicate or reserved path in bundle manifest")
    for relative in paths:
        local_path(path.parent, relative)
    return manifest


def verify(path: Path) -> dict:
    manifest = load_manifest(path / "manifest.json")
    for entry in manifest["files"]:
        file = local_path(path, entry["path"])
        if not file.is_file() or file.stat().st_size != entry["bytes"]:
            raise ValueError(f"Missing file or size mismatch: {entry['path']}")
        if sha256(file) != entry["sha256"]:
            raise ValueError(f"Checksum mismatch: {entry['path']}")
    return manifest


def replay(client, manifest_path: Path, out: Path):
    manifest = load_manifest(manifest_path)
    out.mkdir(parents=True, exist_ok=False)
    for entry in manifest["files"]:
        dest = local_path(out, entry["path"])
        if "uri" in entry:
            fetch(client, entry["uri"], dest, expected=entry)
        else:
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(entry["text"].encode("utf-8"))
            if sha256(dest) != entry["sha256"]:
                raise ValueError(f"Corrupt generated content: {entry['path']}")
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    verify(out)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    download = sub.add_parser("download", help="Create a bundle from a named run and an OG list")
    source = download.add_mutually_exclusive_group(required=True)
    source.add_argument("--run-id", help="Explicit run ID in the default pipeline bucket")
    source.add_argument("--run-root", help="Explicit s3://bucket/path/to/run")
    download.add_argument("--ogs", type=Path, required=True, help="One OG ID per line")
    download.add_argument("--out", type=Path, required=True, help="New output directory")
    download.add_argument(
        "--include-structures",
        action="store_true",
        help="Include full protein/domain coordinates and structure bundles (omitted by default)",
    )
    restore = sub.add_parser("replay", help="Restore the exact files recorded in a manifest")
    restore.add_argument("--manifest", type=Path, required=True)
    restore.add_argument("--out", type=Path, required=True)
    check = sub.add_parser("verify", help="Verify local files against checksums, without AWS")
    check.add_argument("bundle", type=Path)
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    if args.command == "verify":
        manifest = verify(args.bundle)
    elif args.command == "replay":
        replay(boto3.client("s3"), args.manifest, args.out)
        manifest = load_manifest(args.out / "manifest.json")
    else:
        if args.run_id and (
            not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.run_id)
            or args.run_id in {"auto", "latest"}
        ):
            parser.error("Use an explicit run ID, not auto/latest or a path")
        root = args.run_root or f"{DEFAULT_ROOT}/{args.run_id}"
        manifest = create_bundle(
            boto3.client("s3"),
            root,
            args.ogs.read_text(),
            args.out,
            include_structures=args.include_structures,
        )
    LOG.info(
        "Verified/recorded %d files; %d missing/omitted items (see missing.csv).",
        len(manifest["files"]),
        len(manifest["missing"]),
    )


if __name__ == "__main__":
    main()
