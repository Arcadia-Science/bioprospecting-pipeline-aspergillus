"""Quality-audit deterministic example pairs from the broad saved-table screen."""

from __future__ import annotations
import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from asp_core import layout
from asp_core.artifacts import sha256
from aspergillus_bioutility.lib.tm_scores import pairwise_similarity
from Bio import SeqIO
from Bio.PDB import PDBParser

from .case_sources import explorer_module, model_confidence
from .cohort import compare, members, validate_pairs
from .cohort import configuration as cohort_configuration
from .pair_selection import EFFECTS, candidate_pools, quality_reasons
from .pair_sources import PairBundle, PairSources
from .sources import write_json


def configuration(root):
    cfg = json.loads((root / "config/pairs.json").read_text())
    if (
        cfg["schema_version"] != 1
        or not cfg["roles"]
        or len({r["id"] for r in cfg["roles"]}) != len(cfg["roles"])
    ):
        raise ValueError("Invalid pair-example configuration")
    if any(
        r["pattern"] not in ("contrast", "retention")
        or r["rank_key"] not in (*EFFECTS, "shorter_identity")
        for r in cfg["roles"]
    ):
        raise ValueError("Invalid pair-example ranking")
    for k in (
        "retention_effect_quantile",
        "minimum_domain_confident_fraction",
        "minimum_aligned_fraction_of_longer",
    ):
        if not 0 <= cfg[k] <= 1:
            raise ValueError("Invalid fractional quality threshold")
    for k in ("minimum_domain_mean_plddt", "minimum_full_mean_plddt"):
        if not 0 <= cfg[k] <= 100:
            raise ValueError("Invalid confidence threshold")
    for k in ("minimum_domain_length", "maximum_attempts_per_role"):
        if isinstance(cfg[k], bool) or not isinstance(cfg[k], int) or cfg[k] < 1:
            raise ValueError("Invalid integer quality threshold")
    return cfg


def group_tables(sources, og, domain):
    """Replay member eligibility and pair integrity before applying any pair rule."""
    frames = {
        k: pd.read_csv(
            sources.existing(sources.coverage[k, og]),
            sep="\t" if k == "manifest" else ",",
            float_precision="round_trip",
        )
        for k in ("manifest", "physchem", "structural")
    }
    cfg = cohort_configuration(sources.root)
    raw = pd.read_csv(
        sources.run_file("unused", layout.domain_property_table_key(og, domain)),
        sep="\t",
        float_precision="round_trip",
    )
    eligible, counts = members(raw, **frames, og=og, domain=domain, cfg=cfg)
    pairs = pd.read_csv(
        sources.run_file("unused", layout.domain_tm_pairs_key(og, domain)),
        float_precision="round_trip",
    )
    valid = validate_pairs(
        pairs,
        og,
        domain,
        set(frames["manifest"].loc[frames["manifest"].domain_label.eq(domain), "accession"]),
    )
    return counts, eligible, pairs, valid


def group_comparisons(sources, og, domain):
    counts, eligible, pairs, valid = group_tables(sources, og, domain)
    sub = pairs.loc[valid & pairs.acc_a.isin(eligible.index) & pairs.acc_b.isin(eligible.index)]
    summary, pairs = compare(sub, eligible, cohort_configuration(sources.root))
    return counts, summary, pairs


def replay_group(sources, row):
    counts, summary, pairs = group_comparisons(sources, row["og"], row["domain"])
    selected = pairs.loc[
        ((pairs.acc_a == row["acc_a"]) & (pairs.acc_b == row["acc_b"]))
        | ((pairs.acc_a == row["acc_b"]) & (pairs.acc_b == row["acc_a"]))
    ]
    if len(selected) != 1:
        raise ValueError("Pair absent or duplicated in raw replay")
    if row["pattern"] == "context_contrast":
        cfg = cohort_configuration(sources.root)
        valid = (
            selected.iloc[0].shorter_identity >= cfg["similar_sequence_min"]
            and selected.iloc[0].tm_avg >= cfg["similar_structure_min"]
            and all(
                selected.iloc[0][m + "_distance"] <= summary[m]["close_cutoff"] for m in summary
            )
        )
    else:
        valid = all(bool(selected.iloc[0][m + "_" + row["pattern"]]) for m in summary)
    if not valid:
        raise ValueError("Pair no longer passes both replayed metrics")
    saved = selected.iloc[0]
    for k in ("shorter_identity", "tm_avg", *EFFECTS):
        if not np.isclose(saved[k], row[k], rtol=1e-10, atol=1e-12):
            raise ValueError("Representative pair differs from raw replay")
    return dict(
        eligible_members=counts["eligible_members"],
        eligible_pairs=len(pairs),
        metrics={
            m: dict(
                distance=float(saved[m + "_distance"]),
                far_cutoff=summary[m]["far_cutoff"],
                close_cutoff=summary[m]["close_cutoff"],
            )
            for m in summary
        },
    )


def check_pair(sources, row, cfg):
    og, domain = row["og"], row["domain"]
    replay = replay_group(sources, row)
    path = sources.run_file(f"alignment:{og}:{domain}", layout.domain_alignment_key(og, domain))
    alignment = {}
    for r in SeqIO.parse(path, "fasta"):
        if r.id in alignment:
            raise ValueError("Duplicate alignment identifier")
        alignment[r.id] = str(r.seq)
    a, b = row["acc_a"], row["acc_b"]
    if a not in alignment or b not in alignment or len({len(s) for s in alignment.values()}) != 1:
        raise ValueError("Alignment lacks pair or has inconsistent widths")
    similarity = pairwise_similarity(alignment[a], alignment[b])
    if not np.isclose(
        similarity["shorter_identity"], row["shorter_identity"], rtol=1e-10, atol=1e-12
    ):
        raise ValueError("Alignment identity does not reproduce saved pair")
    longest = max(len(alignment[x].replace("-", "").replace(".", "")) for x in (a, b))
    evidence = dict(
        **similarity,
        aligned_fraction_of_longer=similarity["both_residue_cols"] / longest,
        tm_avg=float(row["tm_avg"]),
        **replay,
    )
    bundle = PairBundle(sources, og, domain, (a, b))
    data = explorer_module().prepare(bundle, domain, sources.root / "cache/pair-properties")
    records = [next(r for r in data["records"] if r["accession"] == x) for x in (a, b)]
    for r in records:
        paths = bundle.model_paths(r["accession"])
        try:
            r["confidence"] = model_confidence(
                paths[0] if paths else None, r["sequence"], r["start"], r["end"]
            )
            if paths:
                from aspergillus_bioutility.lib.structure_properties import _THREE_TO_ONE

                model = PDBParser(QUIET=True).get_structure("model", str(paths[0]))
                values = [
                    res["CA"].bfactor
                    for res in model.get_residues()
                    if res.resname in _THREE_TO_ONE
                ]
                r["full_plddt"] = values
                r["domain_plddt"] = values[r["start"] - 1 : r["end"]]
                r["confidence"]["domain_start_10_mean_plddt"] = float(
                    np.mean(r["domain_plddt"][:10])
                )
                r["confidence"]["domain_end_10_mean_plddt"] = float(
                    np.mean(r["domain_plddt"][-10:])
                )
        except ValueError as exc:
            r["confidence"] = {}
            r["structure_status"] = str(exc)
        r["architecture"] = [x for x in bundle.assignments if x["accession"] == r["accession"]]
    reasons = quality_reasons(records, alignment, evidence, cfg)
    return dict(
        og=og,
        domain=domain,
        evidence=evidence,
        records=records,
        full_length_bounds=data["length_bounds"],
        reasons=reasons,
        alignment={x: alignment[x] for x in (a, b)},
        absolute_differences={
            scale: {
                k: abs(records[0]["values"][scale][k] - records[1]["values"][scale][k])
                for k in records[0]["values"][scale]
                if all(r["values"][scale].get(k) is not None for r in records)
            }
            for scale in ("domain", "full")
        },
    )


def candidate_export(root, sources):
    manifest = json.loads((root / "manifests/cohort_figures.json").read_text())
    example_path = root / "exports/cohort-examples.csv.gz"
    if not example_path.exists():
        # Fresh checkouts have no ignored exports. Reconstruct the exact pinned
        # candidate artifact before fetching models, without a partial HTML build.
        from .audit import audit
        from .cohort import analyze
        from .report import ledger_bytes

        _, ledger = audit(sources.base_config, sources.base)
        example_path.parent.mkdir(parents=True, exist_ok=True)
        (root / "exports/og-ledger.csv.gz").write_bytes(ledger_bytes(ledger))
        analyze(root)
    if sha256(example_path) != manifest["exports"][example_path.name]:
        raise ValueError("Candidate export differs from generating cohort manifest")
    return example_path, pd.read_csv(example_path, float_precision="round_trip")


def analyze_pairs(root: Path, client=None):
    cfg = configuration(root)
    sources = PairSources(root, client)
    example_path, examples = candidate_export(root, sources)
    prior = json.loads((root / "manifests/case_sources.json").read_text())
    pools, audit = candidate_pools(examples, {r["og"] for r in prior["selection"]}, cfg)
    selected, attempts, used = [], [], set()
    for role in cfg["roles"]:
        pool = pools[role["id"]]
        for i, row in pool.iloc[: cfg["maximum_attempts_per_role"]].iterrows():
            row = row.to_dict()
            attempt = dict(
                role=role["id"],
                rank=int(i + 1),
                **{k: row[k] for k in ("og", "domain", "acc_a", "acc_b")},
            )
            if row["og"] in used:
                attempt["reasons"] = ["OG already selected"]
                attempts.append(attempt)
                continue
            result = check_pair(sources, row, cfg)
            attempt["reasons"] = result["reasons"]
            attempts.append(attempt)
            print(
                f"{role['id']} #{i+1}: {row['og']}/{row['domain']}: "
                f"{result['reasons'] or 'Selected'}",
                flush=True,
            )
            if result["reasons"]:
                continue
            result.update(role=role["id"], pattern=role["pattern"], selection_rank=int(i + 1))
            selected.append(result)
            used.add(row["og"])
            break
        else:
            raise ValueError(
                f"No pair passed declared checks within the attempt limit: {role['id']}"
            )
    audit["attempts"] = attempts
    audit["attempt_count"] = len(attempts)
    audit["rejected_count"] = sum(bool(a["reasons"]) for a in attempts)
    selection = [
        {k: r[k] for k in ("role", "og", "domain", "acc_a", "acc_b", "rank")}
        for r in attempts
        if not r["reasons"]
    ]
    sources.freeze(selection)
    full = dict(schema_version=1, rules=cfg, selection=audit, examples=selected)
    write_json(root / "exports/pair-checked-examples.json", full)
    # Small public results omit sequences and alignment strings.
    compact = json.loads(json.dumps(full))
    for result in compact["examples"]:
        del result["alignment"]
        for r in result["records"]:
            import hashlib

            r["full_length"] = len(r["sequence"])
            r["sequence_sha256"] = hashlib.sha256(r.pop("sequence").encode()).hexdigest()
            r.pop("stats", None)
    compact["inputs"] = dict(
        source_lock=sha256(root / "manifests/pair_sources.json"),
        candidate_export=sha256(example_path),
    )
    write_json(root / "stats/pairs.json", compact)
    rows, fasta, domains = [], [], []
    for result in selected:
        for r in result["records"]:
            header = f"{result['role']}|{result['og']}|{result['domain']}|{r['accession']}"
            fasta.append(f">{header}\n{r['sequence']}\n")
            domains.append(
                f">{header}|{r['start']}-{r['end']}\n{r['sequence'][r['start']-1:r['end']]}\n"
            )
            rows.append(
                dict(
                    role=result["role"],
                    og=result["og"],
                    **{k: r[k] for k in ("accession", "organism", "start", "end")},
                    **r["confidence"],
                    **{
                        f"{scale}_{k}": v
                        for scale, values in r["values"].items()
                        for k, v in values.items()
                    },
                )
            )
    exports = {
        "pair-checked-properties.csv.gz": gzip.compress(
            pd.DataFrame(rows).to_csv(index=False, lineterminator="\n").encode(), mtime=0
        ),
        "pair-checked-full.fasta": "".join(fasta).encode(),
        "pair-checked-domains.fasta": "".join(domains).encode(),
    }
    for name, payload in exports.items():
        (root / "exports" / name).write_bytes(payload)
    return compact, selected, ["pair-checked-examples.json", *exports]
