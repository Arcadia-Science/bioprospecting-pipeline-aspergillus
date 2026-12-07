#!/usr/bin/env python3
"""Replay the scored cohort before and after removing p/q-based selection.

From the repo root, with the pipeline environment installed:
    python scripts/verify_triage_scoring.py --fetch --cache-dir /tmp/triage-inputs \
        --output-dir /tmp/triage-comparison

--fetch reads existing S3 artifacts using ambient AWS credentials; it never
writes S3 or reruns alignments/trees. Subsequent runs omit --fetch. The cache
contains domain_index.csv and {physchem,patristic,structural}.csv.gz with columns
orthogroup/domain/member/raw/z (plus length_filtered for structural). Existing
testbed/data caches are supported after adding this run's domain_index.csv.

The baseline is loaded from a pinned local Git commit; fetch it first if it is
absent from local history. Annotation and structure-availability lookups are
skipped equally on both sides. Copy behavior is covered by unit regressions:
this historical cohort has no copy rows.
"""

from __future__ import annotations
import argparse
import hashlib
import json
import logging
import re
import subprocess
import sys
import types
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pandas as pd
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import load_config
from aspergillus_bioutility.lib import triage
from aspergillus_bioutility.lib.peripherality_common import _mad_z

RUN_ID = "2026_08_human473"
# SHA-256 of the archived input IDs, sorted with one newline-terminated ID per line.
ARCHIVED_COHORT_SHA256 = "7516785202469745f7b8a74c4a85181215a5f5be2992b0469af9c64aa48acabf"
BASELINE = "7bf2e099096c2374f1b4dd819a2f056121af810d"
REPO = Path(__file__).resolve().parents[1]
MODALITIES = ("physchem", "patristic", "structural")
KEY = ["orthogroup", "domain", "accession"]


def fetch_inputs(cache: Path) -> None:
    """Recreate the small raw-measurement cache from archived per-member tables."""
    cfg = load_config(run_id_override=RUN_ID)
    index = triage._read_csv_uri(paths.result_s3("summaries", "domain_index.csv", cfg=cfg))
    ogs = index.loc[index.gate_open, "orthogroup"].tolist()

    def fetch_og(og):
        frames = {}
        for m in MODALITIES:
            uri = (
                paths.physchem_peripherality(og, by_domain=True, cfg=cfg)
                if m == "physchem"
                else getattr(paths, f"{m}_peripherality")(og, cfg=cfg)
            )
            df = triage._read_csv_uri(uri)
            if df.empty:
                frames[m] = df
                continue
            if m == "physchem" and "iso_score" not in df:
                # The old peripherality CSV discarded iso_score, but the
                # original per-domain outlier TSV retains it for every member.
                df["iso_score"] = np.nan
                for domain, group in df.groupby("domain"):
                    domain_num = int(domain.removeprefix("domain"))
                    scores = triage._read_csv_uri(
                        paths.domain_outlier_table(og, domain_num, cfg=cfg), sep="\t"
                    ).set_index("protein_id")["iso_score"]
                    df.loc[group.index, "iso_score"] = group.protein_id.map(scores)
                if df.iso_score.isna().any():
                    raise ValueError(f"{og}: incomplete archived physchem raw scores")
            accession = {
                "physchem": "parent_protein",
                "patristic": "leaf",
                "structural": "accession",
            }[m]
            df = df.rename(
                columns={
                    accession: "member",
                    triage._RAW_STATISTIC[m][0]: "raw",
                    f"{m}_peripherality_z": "z",
                }
            )
            keep = ["orthogroup", "domain", "member", "raw", "z"]
            if m == "structural":
                keep.append("length_filtered")
            frames[m] = df[keep]
        return frames

    collected = {m: [] for m in MODALITIES}
    with ThreadPoolExecutor(max_workers=8) as pool:
        for i, frames in enumerate(pool.map(fetch_og, ogs), 1):
            for m, df in frames.items():
                if not df.empty:
                    collected[m].append(df)
            if i % 25 == 0 or i == len(ogs):
                print(f"Fetched {i}/{len(ogs)} OGs", flush=True)
    cache.mkdir(parents=True, exist_ok=True)
    for m, frames in collected.items():
        pd.concat(frames, ignore_index=True).to_csv(cache / f"{m}.csv.gz", index=False)
    index.to_csv(cache / "domain_index.csv", index=False)


def load_baseline():
    source = subprocess.run(
        ["git", "show", f"{BASELINE}:pipeline/aspergillus_bioutility/lib/triage.py"],
        cwd=REPO,
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    module = types.ModuleType("triage_before_review")
    sys.modules[module.__name__] = module
    exec(compile(source, f"{BASELINE}:triage.py", "exec"), module.__dict__)
    return module


def compare(cache: Path, output: Path) -> dict:
    index = pd.read_csv(cache / "domain_index.csv")
    recorded_ids = "".join(f"{og}\n" for og in sorted(index.orthogroup))
    if hashlib.sha256(recorded_ids.encode("ascii")).hexdigest() != ARCHIVED_COHORT_SHA256:
        raise ValueError("Domain index does not match the archived scoring-review cohort")
    old = load_baseline()
    passed = set(index.loc[index.gate_open, "orthogroup"])
    report = {
        "run_id": RUN_ID,
        "baseline_commit": BASELINE,
        "input_ogs": len(index),
        "gate_passed_ogs": len(passed),
        "gate_closed_ogs": len(index) - len(passed),
        "input_sha256": {},
        "modalities": {},
        "orderings": {},
    }
    sources = {}
    for name in ("domain_index.csv", *(f"{m}.csv.gz" for m in MODALITIES)):
        report["input_sha256"][name] = hashlib.sha256((cache / name).read_bytes()).hexdigest()
    for m in MODALITIES:
        df = pd.read_csv(cache / f"{m}.csv.gz")
        assert set(df.orthogroup) <= passed
        if m != "physchem":
            assert set(df.orthogroup) == passed, f"{m}: cache omits gate-passing OGs"
        assert not df.domain.str.contains("_copy").any(), "use unit fixtures for copy regressions"
        frame = df.rename(columns={"member": "accession", "raw": f"{m}_raw", "z": f"{m}_z"})
        keep = KEY + [f"{m}_raw", f"{m}_z"]
        if m == "structural":
            keep.append("length_filtered")
        frame = frame[keep].copy()
        rescaled = df.z.copy()
        if m != "physchem":
            transform = triage._Z_BASIS[m]
            for _, group in df.loc[np.isfinite(df.z)].groupby(["orthogroup", "domain"], sort=False):
                rescaled.loc[group.index] = _mad_z(transform(group.raw).to_numpy())
        frame[f"{m}_z_rescaled"] = rescaled
        frame[f"is_{m}_outlier"] = df.z >= 3.5
        frame[f"is_{m}_outlier_rescaled"] = rescaled >= 3.5
        before = old._add_effect_and_scale_flags(frame, [m])
        after = triage._prepare_modality(frame, m)
        effect, z = f"{m}_effect", f"{m}_z"
        assert not (after[z].isna() & after[effect].notna()).any()
        if m != "structural":
            pd.testing.assert_series_equal(before[effect], after[effect], check_exact=True)
        report["modalities"][m] = {"ogs": df.orthogroup.nunique(), "rows": len(df)}
        for name, table in (("before", before), ("after", after)):
            report["modalities"][m].update(
                {
                    f"unscored_with_effect_{name}": int(
                        (table[z].isna() & table[effect].notna()).sum()
                    ),
                    f"unscored_top50_{name}": int(table.nlargest(50, effect)[z].isna().sum()),
                }
            )
        accession = {"physchem": "parent_protein", "patristic": "leaf", "structural": "accession"}[
            m
        ]
        source = frame.rename(
            columns={
                "accession": accession,
                f"{m}_raw": triage._RAW_STATISTIC[m][0],
                z: f"{m}_peripherality_z",
                f"{m}_z_rescaled": f"{m}_peripherality_z_rescaled",
            }
        )
        sources[m] = dict(tuple(source.groupby("orthogroup", sort=False)))

    def read_source(uri):
        uri = str(uri)
        if uri.endswith("/domain_index.csv"):
            return index.copy()
        for m in sources:
            if f"_{m}_peripherality" in uri:
                og = re.search(r"OG\d+", uri).group()
                return sources[m].get(og, pd.DataFrame()).copy()
        return pd.DataFrame()

    for ordering in triage.SORT_KEYS:
        results = {}
        for name, module in (("before", old), ("after", triage)):
            cfg = replace(
                load_config(run_id_override=RUN_ID),
                local_results_dir=output / name / ordering,
                local_cache_dir=output / "cache",
            )
            with (
                patch.object(module, "_read_csv_uri", read_source),
                patch.object(module, "pdb_s3_key", return_value=None),
                patch.object(module, "_load_domain_presence_inventory", return_value={}),
            ):
                result = module.reduce(
                    cfg,
                    module.gather(cfg),
                    n_top=500,
                    physchem_z_threshold=3.5,
                    patristic_z_threshold=3.5,
                    structural_z_threshold=3.5,
                    rf_threshold=0.5,
                    **({"fdr_alpha": 0.05} if name == "before" else {}),
                    skip_gene_lookup=True,
                    sort_by=ordering,
                )
            results[name] = pd.read_csv(result["cross_modality"], low_memory=False)
        before, after = results["before"], results["after"]
        assert not after.duplicated(KEY).any()
        assert not any(c.endswith(("_x", "_y")) for c in after)
        unchanged = [
            f"{m}_{s}"
            for m in MODALITIES
            for s in ("z", "z_rescaled", "raw", "effect", "effect_pct", "degenerate_scale")
        ]
        unchanged += [f"is_{m}_outlier{s}" for m in MODALITIES for s in ("", "_rescaled")]
        unchanged += [
            "n_modalities_flagging",
            "n_modalities_flagging_rescaled",
        ]
        pd.testing.assert_frame_equal(
            before.set_index(KEY).sort_index()[unchanged],
            after.set_index(KEY).sort_index()[unchanged],
            check_exact=True,
        )
        a, b = (list(map(tuple, table[KEY].values)) for table in (before, after))
        report["orderings"][ordering] = {
            "rows": len(after),
            "scores_effects_and_score_flags_identical": True,
            "identical_row_order": a == b,
            "top50_overlap": len(set(a[:50]) & set(b[:50])),
            "top500_overlap": len(set(a[:500]) & set(b[:500])),
        }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--fetch", action="store_true", help="Rebuild the input cache from S3 (read only)."
    )
    args = parser.parse_args()
    logging.basicConfig(level=logging.ERROR)
    if args.fetch:
        fetch_inputs(args.cache_dir)
    report = compare(args.cache_dir, args.output_dir)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    (args.output_dir / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
