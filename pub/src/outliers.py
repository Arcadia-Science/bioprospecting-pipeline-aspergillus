"""Descriptive outlier landscape with explicit eligibility and copy provenance."""

from __future__ import annotations
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from asp_core.features import PHYS_FEATURE_KEYS
from asp_core.thresholds import DRIVER_ATTR_SHARE_THRESHOLD, DRIVER_Z_THRESHOLD
from aspergillus_bioutility.lib.triage import _prepare_modality, _threshold_modality

MODALITIES = ("physchem", "patristic", "structural")
KEY = ["orthogroup", "domain", "accession"]
GROUP = ["orthogroup", "domain"]
QUANTILES = [0, 0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99, 1]


def booleans(series: pd.Series) -> pd.Series:
    text = series.astype("string").str.lower()
    if not text.isin(["true", "false"]).all():
        raise ValueError(f"Missing or invalid boolean in {series.name}")
    return text.eq("true").astype(bool)


def quantiles(values) -> dict:
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    return {str(q): float(np.quantile(values, q)) if len(values) else None for q in QUANTILES}


def assert_equal(actual: pd.Series, expected: pd.Series, label: str) -> None:
    if pd.api.types.is_numeric_dtype(expected) and not pd.api.types.is_bool_dtype(expected):
        equal = np.isclose(
            actual.to_numpy(float), expected.to_numpy(float), rtol=1e-8, atol=1e-10, equal_nan=True
        )
    else:
        equal = (
            actual.fillna("<missing>")
            .astype(str)
            .eq(expected.fillna("<missing>").astype(str))
            .to_numpy()
        )
    if not equal.all():
        raise ValueError(f"Saved triage differs from source: {label} ({int((~equal).sum())} rows)")


def reproduce_sampled_scores(frame: pd.DataFrame, modality: str) -> int:
    """Independent formula check on deterministic groups, before copy collapse."""
    checked = 0
    for _, group in frame.groupby(GROUP, sort=True):
        scored = group[np.isfinite(group[f"{modality}_z"])]
        if scored.empty:
            continue
        raw = scored[f"{modality}_raw"].to_numpy(float)
        for suffix in ("", "_rescaled"):
            x = raw.copy()
            if modality == "structural":
                x = -x if not suffix else np.log(1 - np.clip(x, 1e-6, 1 - 1e-6))
            elif modality == "patristic" and suffix:
                x = np.sqrt(x)
            med = np.median(x)
            mad = np.median(np.abs(x - med))
            sd = np.std(x)
            expected = (
                0.6745 * (x - med) / mad
                if mad > 0
                else (x - med) / sd
                if sd > 0
                else np.zeros(len(x))
            )
            if not np.allclose(expected, scored[f"{modality}_z{suffix}"], rtol=1e-5, atol=1e-7):
                raise ValueError(
                    f"Independent MAD-z check failed: {modality} {scored.iloc[0]['orthogroup']}"
                )
        checked += 1
        if checked == 50:
            break
    return checked


def validate_sources(cross: pd.DataFrame, paths: dict, threshold: float) -> dict:
    """Replay source-to-triage reduction; all scores, effects and winners must match."""
    observed = cross.set_index(KEY)
    union = set()
    checks = {}
    for modality in MODALITIES:
        frames = []
        for og, path in sorted(paths[modality].items()):
            frame = pd.read_csv(path)
            if not frame.empty and not frame.orthogroup.eq(og).all():
                raise ValueError("Source OG differs from inventory")
            frames.append(frame)
        frame = pd.concat(frames, ignore_index=True)
        accession = {"physchem": "parent_protein", "patristic": "leaf", "structural": "accession"}[
            modality
        ]
        raw = {"physchem": "iso_score", "patristic": "mean_dist", "structural": "mean_tm"}[modality]
        frame = frame.rename(
            columns={
                accession: "accession",
                raw: f"{modality}_raw",
                f"{modality}_peripherality_z": f"{modality}_z",
                f"{modality}_peripherality_z_rescaled": f"{modality}_z_rescaled",
                "protein_id": "physchem_source_protein_id",
            }
        )
        frame = _threshold_modality(frame, modality, threshold)
        checks[modality] = {"sampled_groups_reproduced": reproduce_sampled_scores(frame, modality)}
        prepared = _prepare_modality(frame, modality).set_index(KEY)
        union.update(prepared.index)
        if not prepared.index.isin(observed.index).all():
            raise ValueError(f"Triage omits {modality} source memberships")
        comparable = [
            c for c in prepared if c.startswith(modality + "_") or c.startswith("is_" + modality)
        ]
        if modality == "structural":
            comparable.append("length_filtered")
        for col in comparable:
            assert_equal(observed.loc[prepared.index, col], prepared[col], col)
        outside = observed.index.difference(prepared.index)
        if np.isfinite(observed.loc[outside, f"{modality}_z"]).any():
            raise ValueError("Triage reports a score absent from modality source")
        checks[modality]["source_rows"] = len(frame)
        checks[modality]["collapsed_rows"] = len(prepared)
    if union != set(observed.index):
        raise ValueError("Full triage is not the exact outer union of modality sources")
    return checks


def reach(frame: pd.DataFrame) -> dict:
    return {
        "memberships": len(frame),
        "families": int(frame.orthogroup.nunique()),
        "domain_groups": len(frame[GROUP].drop_duplicates()),
        "parent_memberships": len(frame[["orthogroup", "accession"]].drop_duplicates()),
    }


def pattern_counts(mask: pd.DataFrame) -> dict:
    codes = mask.to_numpy(dtype=np.int8) @ np.array([4, 2, 1])
    return {f"{i:03b}": int((codes == i).sum()) for i in range(8)}


def summarize(cross: pd.DataFrame, config: dict) -> tuple[dict, pd.DataFrame]:
    if cross[KEY].isna().any().any() or cross.duplicated(KEY).any():
        raise ValueError("Missing or duplicate triage identity")
    threshold = config["primary_threshold"]
    available, flags = {}, {}
    stats = {
        "threshold": threshold,
        "threshold_sensitivity": config["thresholds"],
        "unit": "OG / base-domain / accession membership; not independent replicates",
        "pattern_order": list(MODALITIES),
        "modalities": {},
    }
    ledger = cross[KEY].copy()
    for modality in MODALITIES:
        z = cross[f"{modality}_z_rescaled"]
        available[modality] = np.isfinite(z)
        flags[modality] = available[modality] & z.ge(threshold)
        original = cross[f"{modality}_z"]
        old_avail = np.isfinite(original)
        old_flag = old_avail & original.ge(threshold)
        for suffix, expected in [("", old_flag), ("_rescaled", flags[modality])]:
            if not booleans(cross[f"is_{modality}_outlier{suffix}"]).equals(expected):
                raise ValueError(f"Saved flag does not match threshold: {modality}{suffix}")
        a, f = available[modality], flags[modality]
        both = a & old_avail
        degenerate = booleans(cross[f"{modality}_degenerate_scale"])
        source = cross[f"{modality}_rescaled_source_domain"]
        if source[a].isna().any():
            raise ValueError("Scored member lacks copy provenance")
        same_source = source.eq(cross[f"{modality}_source_domain"])
        effect_eligible = a & same_source & np.isfinite(cross[f"{modality}_effect"])
        groups = pd.DataFrame(
            {
                "orthogroup": cross.orthogroup,
                "domain": cross.domain,
                "scored": a.astype(int),
                "flagged": f.astype(int),
            }
        )
        groups = groups.groupby(GROUP)[["scored", "flagged"]].sum()
        bins = []
        for lo, hi in [(1, 10), (10, 20), (20, 50), (50, 100), (100, 200), (200, None)]:
            g = groups[(groups.scored >= lo) & (groups.scored < (hi or np.inf))]
            bins.append(
                {
                    "label": f"{lo}–{hi-1}" if hi else f"≥{lo}",
                    "groups": len(g),
                    "scored": int(g.scored.sum()),
                    "flagged": int(g.flagged.sum()),
                    "groups_with_flag": int(g.flagged.gt(0).sum()),
                }
            )
        stats["modalities"][modality] = {
            "scored": reach(cross[a]),
            "flagged": reach(cross[f]),
            "z_quantiles": quantiles(z[a]),
            "flagged_effect_quantiles": quantiles(
                cross.loc[f & effect_eligible, f"{modality}_effect"]
            ),
            "effect_available_same_copy": int(effect_eligible.sum()),
            "flagged_effect_available_same_copy": int((f & effect_eligible).sum()),
            "original_rescaled_copy_changes": int((both & ~same_source).sum()),
            "scale_comparison": {
                "both_scored": int(both.sum()),
                "only_original_scored": int((old_avail & ~a).sum()),
                "only_rescaled_scored": int((a & ~old_avail).sum()),
                "neither_flag": int((both & ~old_flag & ~f).sum()),
                "original_only": int((both & old_flag & ~f).sum()),
                "rescaled_only": int((both & ~old_flag & f).sum()),
                "both_flag": int((both & old_flag & f).sum()),
            },
            "low_dispersion": {
                "scored": int((a & degenerate).sum()),
                "flagged": int((f & degenerate).sum()),
            },
            "sensitivity": {
                str(t): {
                    "flagged": int((a & z.ge(t)).sum()),
                    "flagged_without_low_dispersion": int((a & ~degenerate & z.ge(t)).sum()),
                    "scored_without_low_dispersion": int((a & ~degenerate).sum()),
                }
                for t in config["thresholds"]
            },
            "group_size_bins": [
                # Flag rate per bin, so report text can cite it rather than restate counts.
                {**b, "rate": b["flagged"] / b["scored"] if b["scored"] else None}
                for b in bins
            ],
        }
        ledger[f"{modality}_scored"] = a
        ledger[f"{modality}_flagged"] = f
    a, f = pd.DataFrame(available), pd.DataFrame(flags)
    complete = a.all(axis=1)
    any_score = a.any(axis=1)
    nflags = f.sum(axis=1)
    joint_flagged = int((complete & nflags.gt(0)).sum())
    joint_single = int((complete & nflags.eq(1)).sum())
    # Agreement is copy-coincident only if all FLAGGING modalities name the same copy.
    sources = pd.DataFrame(
        {m: cross[f"{m}_rescaled_source_domain"].where(f[m]) for m in MODALITIES}
    )
    same = sources.nunique(axis=1).eq(1)
    stats.update(
        {
            "triage_rows": len(cross),
            "availability_patterns": pattern_counts(a),
            "jointly_scored": reach(cross[complete]),
            "partially_scored": reach(cross[any_score & ~complete]),
            "any_scored": reach(cross[any_score]),
            "any_flagged": reach(cross[nflags.gt(0)]),
            "complete_case_flags": pattern_counts(f[complete]),
            "screen_overlap": {
                "jointly_scored_flagged": joint_flagged,
                "jointly_scored_single_flag": joint_single,
                "single_flag_percent": 100 * joint_single / joint_flagged
                if joint_flagged
                else None,
            },
            "partial_case_flags": pattern_counts(f[any_score & ~complete]),
            "multi_flag": {
                "collapsed_memberships": int(nflags.ge(2).sum()),
                "same_copy": int((nflags.ge(2) & same).sum()),
                "different_copies": int((nflags.ge(2) & ~same).sum()),
            },
        }
    )
    ledger["jointly_scored"] = complete
    ledger["n_flags"] = nflags
    ledger["multi_flag_same_copy"] = nflags.ge(2) & same
    return stats, ledger


def property_counts(table: pd.DataFrame, flagged: pd.Series) -> dict:
    """Untruncated standardized model inputs; missing features/attributions stay missing."""
    result = {}
    features = [k for k in PHYS_FEATURE_KEYS if k + "_z" in table]
    unknown = {c[:-2] for c in table if c.endswith("_z")} - set(features)
    if unknown:
        raise ValueError(f"Unregistered model features: {sorted(unknown)}")
    attrs = table.reindex(columns=[k + "_attr" for k in features])
    # Only complete attribution vectors with positive mass have interpretable shares.
    pos = attrs.clip(lower=0)
    total = pos.sum(axis=1)
    attr_ok = np.isfinite(attrs).all(axis=1) & total.gt(0)
    for feature in PHYS_FEATURE_KEYS:
        z = table.get(feature + "_z", pd.Series(np.nan, index=table.index))
        valid = np.isfinite(z)
        attr_valid = attr_ok & (feature in features)
        share = (
            pos[feature + "_attr"] / total
            if feature in features
            else pd.Series(np.nan, index=table.index)
        )
        result[feature] = {
            **{
                prefix + name: int(mask.sum())
                for prefix, cohort in [
                    ("all_", pd.Series(True, index=table.index)),
                    ("flagged_", flagged),
                ]
                for name, mask in [
                    ("available", cohort & valid),
                    ("high", cohort & valid & z.ge(DRIVER_Z_THRESHOLD)),
                    ("low", cohort & valid & z.le(-DRIVER_Z_THRESHOLD)),
                    ("attr_available", cohort & attr_valid),
                    ("attr_driver", cohort & attr_valid & share.ge(DRIVER_ATTR_SHARE_THRESHOLD)),
                ]
            }
        }
    return result


def summarize_drivers(paths: dict[str, Path], cross: pd.DataFrame, threshold: float) -> dict:
    expected = cross[np.isfinite(cross.physchem_z)].set_index(
        ["orthogroup", "domain", "physchem_source_protein_id"]
    )
    if expected.index.has_duplicates:
        raise ValueError("Duplicate physicochemical source identity")
    seen = set()
    totals = {k: Counter() for k in PHYS_FEATURE_KEYS}
    rows = 0
    for key, path in sorted(paths.items()):
        if not key.startswith("OG"):
            continue
        og, domain = key.split("_", 1)
        table = pd.read_csv(path, sep="\t")
        if table.protein_id.duplicated().any():
            raise ValueError("Duplicate driver-table slice")
        table = table[np.isfinite(table.iso_score)].copy()
        index = pd.MultiIndex.from_arrays(
            [[og] * len(table), [domain] * len(table), table.protein_id]
        )
        # This run has no explicit copy collapse; refuse to silently drop other copies.
        if not index.isin(expected.index).all() or seen.intersection(index):
            raise ValueError("Driver table does not match scored slice identities")
        scored = expected.loc[index]
        if not np.allclose(scored.physchem_raw, table.iso_score, rtol=1e-10, atol=1e-12):
            raise ValueError("Driver anomaly score differs from triage")
        flagged = pd.Series(scored.physchem_z.to_numpy() >= threshold, index=table.index)
        if not booleans(table.flagged).equals(flagged):
            raise ValueError("Driver flag differs from peripherality flag")
        seen.update(index)
        rows += len(table)
        for feature, counts in property_counts(table, flagged).items():
            totals[feature].update(counts)
    if seen != set(expected.index):
        raise ValueError("Driver inventory omits scored physicochemical slices")
    return {
        "scored_slices": rows,
        "standardized_threshold": DRIVER_Z_THRESHOLD,
        "positive_attribution_share_threshold": DRIVER_ATTR_SHARE_THRESHOLD,
        "features": {k: dict(v) for k, v in totals.items()},
    }
