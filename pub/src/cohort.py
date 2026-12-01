"""Exploratory comparisons of saved exact-domain properties across the run.

These tables do not carry the model-confidence checks used for worked cases.
No functional annotation, inferred activity, imputation or significance test enters.
"""

from __future__ import annotations
import gzip
import json
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from asp_core.artifacts import sha256
from scipy.stats import rankdata

from . import cohort_sources, coverage_sources
from .outliers import booleans, quantiles
from .sources import cache_path, verify, write_json

PATTERNS = ("contrast", "retention")
METRICS = ("six_properties", "sequence_only")
GRID_BINS = 20


def configuration(root):
    cfg = json.loads((root / "config/cohort.json").read_text())
    keys, sequence = cfg["property_keys"], cfg["sequence_property_keys"]
    if (
        cfg["schema_version"] != 1
        or not sequence
        or len(set(keys)) != len(keys)
        or len(set(sequence)) != len(sequence)
        or not set(sequence) < set(keys)
        or (not isinstance(cfg["minimum_members"], int) or isinstance(cfg["minimum_members"], bool))
        or cfg["minimum_members"] < 2
        or cfg["maximum_examples_per_pattern"] != 1
    ):
        raise ValueError("Invalid cohort configuration")
    for key in (
        "similar_sequence_min",
        "divergent_sequence_max",
        "similar_structure_min",
        "property_far_quantile",
        "property_close_quantile",
    ):
        if not np.isfinite(cfg[key]) or not 0 <= cfg[key] <= 1:
            raise ValueError("Cohort thresholds must be between zero and one")
    if (
        cfg["divergent_sequence_max"] >= cfg["similar_sequence_min"]
        or cfg["property_close_quantile"] >= cfg["property_far_quantile"]
    ):
        raise ValueError("Overlapping cohort thresholds")
    return cfg


def members(raw, manifest, physchem, structural, og, domain, cfg):
    """Join exact copies and spans; return eligible rows and exclusive exclusion counts."""
    m = manifest.loc[manifest.domain_label.eq(domain)].copy()
    if m.accession.duplicated().any():
        raise ValueError("Duplicate exact-domain manifest member")
    p = raw.copy()
    parsed = p.protein_id.str.extract(r"^([^|]+)\|([^|]+)\|([^|]+)\|(\d+)-(\d+)$")
    if parsed.isna().any().any() or not parsed[1].eq(domain).all():
        raise ValueError("Raw property identity differs from exact domain")
    if (parsed[3].astype(int) < 1).any() or (parsed[4].astype(int) < parsed[3].astype(int)).any():
        raise ValueError("Invalid property coordinates")
    p["accession"] = parsed[0]
    if p.accession.duplicated().any() or not p.accession.isin(m.accession).all():
        raise ValueError("Duplicate or unassigned property member")
    m = m.set_index("accession").reindex(p.accession)
    for col, values in (
        ("start", parsed[3].astype(int)),
        ("end", parsed[4].astype(int)),
        ("length", p.length),
    ):
        if not np.array_equal(m[col].to_numpy(), values.to_numpy()):
            raise ValueError("Property and manifest coordinates/length differ")
    if not np.array_equal(
        p.length.to_numpy(), (parsed[4].astype(int) - parsed[3].astype(int) + 1).to_numpy()
    ):
        raise ValueError("Invalid property span length")
    if not np.array_equal(m.source.to_numpy(), parsed[2].to_numpy()):
        raise ValueError("Property source differs from manifest")
    p = p.set_index("accession")
    score_masks = []
    for frame, key, score in (
        (physchem, "parent_protein", "physchem_peripherality_z"),
        (structural, "accession", "structural_peripherality_z_rescaled"),
    ):
        if not frame.orthogroup.eq(og).all():
            raise ValueError("Score table has wrong OG")
        f = frame.loc[frame.domain.eq(domain)].copy()
        if f[key].duplicated().any():
            raise ValueError("Duplicate exact-domain score member")
        if not f[key].isin(manifest.loc[manifest.domain_label.eq(domain), "accession"]).all():
            raise ValueError("Score member outside exact-domain manifest")
        if key == "parent_protein":
            common = f[f[key].isin(p.index)]
            if not np.array_equal(
                common.protein_id.to_numpy(), p.loc[common[key], "protein_id"].to_numpy()
            ):
                raise ValueError("Physicochemical score identity differs from raw property")
        f = f.set_index(key)
        good = pd.Series(np.isfinite(f[score]), index=f.index)
        if key == "accession":
            good &= ~booleans(f.length_filtered)
        score_masks.append(good.reindex(p.index, fill_value=False).to_numpy())
    checks = {
        "ambiguous_or_no_structure": (
            ~booleans(m.ambiguous) & booleans(m.has_structure)
        ).to_numpy(),
        "no_finite_physchem_score": score_masks[0],
        "no_finite_structural_score_or_length_filtered": score_masks[1],
        "missing_raw_property": np.isfinite(p[cfg["property_keys"]].to_numpy(float)).all(axis=1),
    }
    keep = np.ones(len(p), dtype=bool)
    counts = dict(
        raw_members=len(p), manifest_members=len(manifest.loc[manifest.domain_label.eq(domain)])
    )
    for reason, valid in checks.items():
        counts[reason] = int((keep & ~valid).sum())
        keep &= valid
    counts["eligible_members"] = int(keep.sum())
    return p.loc[keep].sort_index(), counts


def validate_pairs(pairs, og, domain, manifest_ids):
    if not pairs.orthogroup.eq(og).all() or not pairs.domain_label.eq(domain).all():
        raise ValueError("Pair table has wrong exact-domain context")
    if "domain" in pairs and not pairs.domain.eq(domain).all():
        raise ValueError("Pair domain columns disagree")
    ids = [tuple(sorted((a, b))) for a, b in zip(pairs.acc_a, pairs.acc_b, strict=True)]
    if len(set(ids)) != len(ids) or pairs.acc_a.eq(pairs.acc_b).any():
        raise ValueError("Duplicate or self pair")
    if not pairs.acc_a.isin(manifest_ids).all() or not pairs.acc_b.isin(manifest_ids).all():
        raise ValueError("Pair member outside exact-domain manifest")
    cols = ["tm_norm_chain1", "tm_norm_chain2", "tm_avg", "shorter_identity"]
    for col in cols:
        values = pairs[col].dropna()
        if not np.isfinite(values).all() or not values.between(0, 1).all():
            raise ValueError("Invalid pair similarity")
    valid_tm = pairs[cols[:3]].notna().all(axis=1)
    expected = (pairs.loc[valid_tm, cols[0]] + pairs.loc[valid_tm, cols[1]]) / 2
    if not np.allclose(expected, pairs.loc[valid_tm, "tm_avg"], rtol=1e-8, atol=1e-10):
        raise ValueError("TM average disagrees with chain normalizations")
    return pairs[cols].notna().all(axis=1)


def compare(pairs, eligible, cfg):
    """Same pair cohort for both metrics; within-group empirical quantiles include ties."""
    pairs = pairs.copy().reset_index(drop=True)
    indices = {a: i for i, a in enumerate(eligible.index)}
    a = np.array([indices[x] for x in pairs.acc_a], dtype=int)
    b = np.array([indices[x] for x in pairs.acc_b], dtype=int)
    for k in cfg["property_keys"]:
        values = eligible[k].to_numpy(float)
        pairs[k + "_abs_difference"] = np.abs(values[a] - values[b])
    close_sequence = pairs.shorter_identity.ge(cfg["similar_sequence_min"])
    far_sequence = pairs.shorter_identity.le(cfg["divergent_sequence_max"])
    summary = {}
    for metric, keys in zip(
        METRICS, (cfg["property_keys"], cfg["sequence_property_keys"]), strict=True
    ):
        values = eligible[keys].to_numpy(float)
        ranks = (rankdata(values, axis=0, method="average") - 1) / (len(eligible) - 1)
        distance = np.abs(ranks[a] - ranks[b]).mean(axis=1)
        varying = int((np.ptp(values, axis=0) > 0).sum())
        far = float(np.quantile(distance, cfg["property_far_quantile"]))
        close = float(np.quantile(distance, cfg["property_close_quantile"]))
        pairs[metric + "_distance"] = distance
        row = dict(variable_properties=varying, far_cutoff=far, close_cutoff=close)
        for tm in (0.7, cfg["similar_structure_min"], 0.9):
            tm_key = f"tm_{tm:g}"
            structure = pairs.tm_avg.ge(tm)
            flags = {
                "contrast": close_sequence & structure & (distance >= far) & (distance > 0),
                "retention": far_sequence & structure & (distance <= close) & (varying > 0),
            }
            row[tm_key] = {k: int(v.sum()) for k, v in flags.items()}
            if tm == cfg["similar_structure_min"]:
                for pattern, flag in flags.items():
                    pairs[metric + "_" + pattern] = flag
                    chosen = pairs.loc[flag]
                    # Matched background: every pair passing the same sequence and
                    # structure criteria, before the property-distance rule.
                    matched = pairs.loc[
                        (close_sequence if pattern == "contrast" else far_sequence) & structure
                    ]
                    row[pattern] = dict(
                        pairs=len(chosen),
                        sequence_structure_pairs=len(matched),
                        member_domains=len(set(chosen.acc_a) | set(chosen.acc_b)),
                        median_abs_differences={
                            k: float(chosen[k + "_abs_difference"].median())
                            if len(chosen)
                            else None
                            for k in keys
                        },
                        background_median_abs_differences={
                            k: float(matched[k + "_abs_difference"].median())
                            if len(matched)
                            else None
                            for k in keys
                        },
                    )
        summary[metric] = row
    return summary, pairs


def baseline_shift(pairs_bg, key):
    """Within-group rule-selected median minus matched-background median, group-weighted."""
    shifts = np.array([chosen[key] - bg[key] for chosen, bg in pairs_bg], dtype=float)
    if not np.isfinite(shifts).all():
        raise ValueError("Qualifying group lacks a finite matched background")
    return dict(
        quantiles(shifts.tolist()),
        groups_above=int((shifts > 0).sum()),
        groups_equal=int((shifts == 0).sum()),
        groups_below=int((shifts < 0).sum()),
    )


def analyze(root):
    cfg = configuration(root)
    lock, records = cohort_sources.read_lock(root)
    _, coverage_records = coverage_sources.read_lock(root)
    coverage = {(r["kind"], r["og"]): r for r in coverage_records}
    contexts = defaultdict(dict)
    for r in records:
        verify(cache_path(root, r), r)
        contexts[(r["og"], r["domain"])][r["kind"]] = r
    gate = pd.read_csv(root / "exports/og-ledger.csv.gz")
    passed = set(gate.loc[gate.cohort.eq("gate_passed"), "orthogroup"])
    if not {og for og, _ in contexts} <= passed:
        raise ValueError("Cohort input outside passed domain gate")
    groups, examples = [], []
    backgrounds = {}
    # Run-wide identity x TM grid over every analyzed eligible pair (equal-width bins).
    edges = np.linspace(0, 1, GRID_BINS + 1)
    grid_count = np.zeros((GRID_BINS, GRID_BINS))
    grid_distance = np.zeros((GRID_BINS, GRID_BINS))
    current_og, frames = None, {}
    for index, ((og, domain), sources) in enumerate(sorted(contexts.items())):
        row = dict(
            og=og,
            domain=domain,
            has_properties="properties" in sources,
            has_pairs="pairs" in sources,
        )
        if "properties" not in sources:
            row["status"] = "no_properties"
        elif "pairs" not in sources:
            row["status"] = "no_pair_table"
        else:
            if og != current_og:
                frames = {}
                for kind in ("manifest", "physchem", "structural"):
                    r = coverage.get((kind, og))
                    if r:
                        path = cache_path(root, r)
                        verify(path, r)
                        frames[kind] = pd.read_csv(
                            path,
                            sep="\t" if kind == "manifest" else ",",
                            float_precision="round_trip",
                        )
                current_og = og
            if len(frames) != 3:
                row["status"] = "missing_eligibility_table"
            else:
                raw = pd.read_csv(
                    cache_path(root, sources["properties"]), sep="\t", float_precision="round_trip"
                )
                eligible, counts = members(raw, **frames, og=og, domain=domain, cfg=cfg)
                row.update(counts)
                pairs = pd.read_csv(
                    cache_path(root, sources["pairs"]), float_precision="round_trip"
                )
                valid = validate_pairs(
                    pairs,
                    og,
                    domain,
                    set(
                        frames["manifest"].loc[
                            frames["manifest"].domain_label.eq(domain), "accession"
                        ]
                    ),
                )
                endpoints = pairs.acc_a.isin(eligible.index) & pairs.acc_b.isin(eligible.index)
                row.update(
                    saved_pairs=len(pairs),
                    expected_eligible_pairs=len(eligible) * (len(eligible) - 1) // 2,
                    missing_similarity_pairs=int((endpoints & ~valid).sum()),
                    excluded_endpoint_pairs=int((~endpoints).sum()),
                    eligible_pairs=int((endpoints & valid).sum()),
                    absent_eligible_pairs=len(eligible) * (len(eligible) - 1) // 2
                    - int(endpoints.sum()),
                )
                if len(eligible) < cfg["minimum_members"]:
                    row["status"] = "too_few_eligible_members"
                elif not row["eligible_pairs"]:
                    row["status"] = "no_eligible_pairs"
                else:
                    row["status"] = "analyzed"
                    summary, result = compare(pairs.loc[endpoints & valid], eligible, cfg)
                    counts_2d, _, _ = np.histogram2d(
                        result.shorter_identity, result.tm_avg, bins=(edges, edges)
                    )
                    sums_2d, _, _ = np.histogram2d(
                        result.shorter_identity,
                        result.tm_avg,
                        bins=(edges, edges),
                        weights=result.six_properties_distance,
                    )
                    grid_count += counts_2d
                    grid_distance += sums_2d
                    # Matched backgrounds go to a separate statistics file so the
                    # historical cohort statistics and group export stay byte-identical.
                    backgrounds[(og, domain)] = {
                        m: {
                            p: summary[m][p].pop("background_median_abs_differences")
                            for p in PATTERNS
                        }
                        for m in METRICS
                    }
                    row.update(summary)
                    row["overlap"] = {
                        p: int((result["six_properties_" + p] & result["sequence_only_" + p]).sum())
                        for p in PATTERNS
                    }
                    for metric in METRICS:
                        for pattern in PATTERNS:
                            subset = result.loc[result[metric + "_" + pattern]].copy()
                            if subset.empty:
                                continue
                            # Canonical pair orientation gives stable tie-breaking.
                            subset[["acc_a", "acc_b"]] = np.sort(
                                subset[["acc_a", "acc_b"]].to_numpy(), axis=1
                            )
                            best = subset.sort_values(
                                [metric + "_distance", "acc_a", "acc_b"],
                                ascending=[pattern == "retention", True, True],
                            ).iloc[0]
                            examples.append(
                                dict(
                                    og=og,
                                    domain=domain,
                                    metric=metric,
                                    pattern=pattern,
                                    **{
                                        k: best[k]
                                        for k in (
                                            "acc_a",
                                            "acc_b",
                                            "shorter_identity",
                                            "tm_avg",
                                            metric + "_distance",
                                            *[k + "_abs_difference" for k in cfg["property_keys"]],
                                        )
                                    },
                                )
                            )
        groups.append(row)
        if (index + 1) % 2000 == 0:
            print(f"Compared {index + 1:,}/{len(contexts):,} exact-domain contexts", flush=True)
    analyzed = [r for r in groups if r["status"] == "analyzed"]
    stats = dict(
        schema_version=1,
        rules=cfg,
        inputs=dict(
            cohort_sources=sha256(root / "manifests/cohort_sources.json"),
            coverage_sources=sha256(root / "manifests/coverage_sources.json"),
            og_ledger=sha256(root / "exports/og-ledger.csv.gz"),
        ),
        inventory=dict(
            contexts=len(groups),
            ogs=len({og for og, _ in contexts}),
            gate_passed_ogs=len(passed),
            gate_passed_without_tables=len(passed - {og for og, _ in contexts}),
            source_files=lock["object_count"],
            source_bytes=lock["total_source_bytes"],
        ),
        statuses=dict(Counter(r["status"] for r in groups)),
        analyzed=dict(
            groups=len(analyzed),
            ogs=len({r["og"] for r in analyzed}),
            **{
                k: sum(r[k] for r in analyzed)
                for k in (
                    "eligible_members",
                    "eligible_pairs",
                    "expected_eligible_pairs",
                    "missing_similarity_pairs",
                    "absent_eligible_pairs",
                )
            },
        ),
        patterns={},
        overlap={},
    )
    for metric in METRICS:
        stats["patterns"][metric] = {}
        for pattern in PATTERNS:
            selected = [r for r in analyzed if r[metric][pattern]["pairs"]]
            stats["patterns"][metric][pattern] = dict(
                groups=len(selected),
                ogs=len({r["og"] for r in selected}),
                **{
                    k: sum(r[metric][pattern][k] for r in analyzed)
                    for k in ("pairs", "sequence_structure_pairs", "member_domains")
                },
                group_median_abs_differences={
                    k: quantiles(
                        [r[metric][pattern]["median_abs_differences"][k] for r in selected]
                    )
                    for k in cfg["sequence_property_keys"]
                },
                tm_sensitivity={
                    f"{tm:g}": dict(
                        pairs=sum(r[metric][f"tm_{tm:g}"][pattern] for r in analyzed),
                        groups=sum(r[metric][f"tm_{tm:g}"][pattern] > 0 for r in analyzed),
                    )
                    for tm in (0.7, cfg["similar_structure_min"], 0.9)
                },
            )
    for pattern in PATTERNS:
        joint = [r for r in analyzed if r["overlap"][pattern]]
        stats["overlap"][pattern] = dict(
            pairs=sum(r["overlap"][pattern] for r in joint),
            groups=len(joint),
            ogs=len({r["og"] for r in joint}),
        )
    if grid_count.sum() != stats["analyzed"]["eligible_pairs"]:
        raise ValueError("Similarity grid does not account for every eligible pair")
    baseline = dict(
        schema_version=1,
        inputs=dict(cohort_config=sha256(root / "config/cohort.json")),
        patterns={},
    )
    for metric in METRICS:
        baseline["patterns"][metric] = {}
        for pattern in PATTERNS:
            selected = [r for r in analyzed if r[metric][pattern]["pairs"]]
            pairs_bg = [
                (
                    r[metric][pattern]["median_abs_differences"],
                    backgrounds[(r["og"], r["domain"])][metric][pattern],
                )
                for r in selected
            ]
            baseline["patterns"][metric][pattern] = dict(
                groups=len(selected),
                # Same qualifying groups; background is never empty when a pair qualifies.
                group_background_median_abs_differences={
                    k: quantiles([bg[k] for _, bg in pairs_bg])
                    for k in cfg["sequence_property_keys"]
                },
                group_median_minus_background={
                    k: baseline_shift(pairs_bg, k) for k in cfg["sequence_property_keys"]
                },
            )
    baseline["similarity_grid"] = dict(
        edges=edges.tolist(),
        axis_0="shorter_identity",
        axis_1="tm_avg",
        pairs=grid_count.astype(int).tolist(),
        mean_six_property_distance=[
            [float(d / c) if c else None for d, c in zip(dr, cr, strict=True)]
            for dr, cr in zip(grid_distance, grid_count, strict=True)
        ],
    )
    # Identity profile: pair-weighted mean distance per identity cell within TM-score bands.
    bands = [("below_0.5", 0.0, 0.5), ("0.5_to_0.8", 0.5, 0.8), ("at_least_0.8", 0.8, 1.01)]
    lower = edges[:-1]
    profile = {}
    for name, lo, hi in bands:
        cols = (lower >= lo - 1e-9) & (lower < hi - 1e-9)
        n = grid_count[:, cols].sum(axis=1)
        total = grid_distance[:, cols].sum(axis=1)
        profile[name] = [
            dict(
                identity_low=float(edges[i]),
                identity_high=float(edges[i + 1]),
                pairs=int(n[i]),
                mean_distance=float(total[i] / n[i]) if n[i] else None,
            )
            for i in range(len(lower))
        ]
    similar = [
        c for c in profile["at_least_0.8"] if c["pairs"] >= 100 and c["identity_high"] <= 0.8 + 1e-9
    ]
    top = [c for c in profile["at_least_0.8"] if c["identity_low"] >= 0.9 - 1e-9 and c["pairs"]]
    # Summaries are None when no cell has enough pairs (for example, small test cohorts).
    baseline["identity_profile"] = dict(
        minimum_pairs=100,
        bands=profile,
        similar_structure_below_80_min=min((c["mean_distance"] for c in similar), default=None),
        similar_structure_below_80_max=max((c["mean_distance"] for c in similar), default=None),
        similar_structure_90_plus=(
            sum(c["mean_distance"] * c["pairs"] for c in top) / sum(c["pairs"] for c in top)
            if top
            else None
        ),
    )
    exports = ["cohort-groups.jsonl.gz", "cohort-examples.csv.gz"]
    (root / "exports" / exports[0]).write_bytes(
        gzip.compress(
            "".join(json.dumps(r, sort_keys=True, allow_nan=False) + "\n" for r in groups).encode(),
            mtime=0,
        )
    )
    # Column union is deterministic; unselected metric distances are legitimately absent.
    example_frame = pd.DataFrame(examples)
    (root / "exports" / exports[1]).write_bytes(
        gzip.compress(example_frame.to_csv(index=False, lineterminator="\n").encode(), mtime=0)
    )
    write_json(root / "stats/cohort.json", stats)
    baseline["inputs"]["cohort_stats"] = sha256(root / "stats/cohort.json")
    write_json(root / "stats/cohortbaseline.json", baseline)
    return stats, groups, exports
