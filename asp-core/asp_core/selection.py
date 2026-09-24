"""Shared score-based selection for reports and queries; no probability layer."""

import math

from .modality import MODALITY_ORDER, classify_signature


def is_probability_field(name: str) -> bool:
    return name in {"min_q", "n_mod_fdr", "n_modalities_flagging_fdr"} or any(
        name == f"{m}_{suffix}" or name == f"is_{m}_outlier_fdr"
        for m in MODALITY_ORDER
        for suffix in ("p", "q", "p_censored")
    )


def score_suffix(row) -> str:
    basis = row.get("score_basis") or "z"
    if basis not in ("z", "z_rescaled"):
        raise ValueError(f"Unknown score_basis: {basis!r}")
    return "_rescaled" if basis == "z_rescaled" else ""


def selected_score(row, modality: str) -> float | None:
    value = row.get(f"{modality}_z{score_suffix(row)}")
    try:
        value = float(value)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def selected_flag(row, modality: str) -> bool:
    flag = row.get(f"is_{modality}_outlier{score_suffix(row)}", False)
    return selected_score(row, modality) is not None and str(flag).lower() in {"true", "1", "1.0"}


def selection_fields(row) -> dict:
    """Recompute selected presentation fields, ignoring stale saved counts/signatures."""
    flags = [selected_flag(row, m) for m in MODALITY_ORDER]
    scores = [selected_score(row, m) for m in MODALITY_ORDER]
    return {
        "score_basis": "z_rescaled" if score_suffix(row) else "z",
        "signature": classify_signature(*flags),
        "n_mod": sum(flags),
        "max_selected_z": max((z for z in scores if z is not None), default=None),
        **{f"selected_{m}_z": z for m, z in zip(MODALITY_ORDER, scores, strict=True)},
        **{f"selected_{m}_outlier": flag for m, flag in zip(MODALITY_ORDER, flags, strict=True)},
    }


def ranking_key(row) -> tuple:
    selected = selection_fields(row)
    score = selected["max_selected_z"]
    score = score if score is not None else -math.inf
    if row.get("sort_by") == "effect":
        try:
            effect = float(row.get("max_effect_pct"))
        except (TypeError, ValueError):
            effect = -math.inf
        return (effect if math.isfinite(effect) else -math.inf,)
    return selected["n_mod"], score


def evidence_fields(row) -> dict:
    """Both scales and original-copy effects, suitable for flat exports."""
    return {
        key: row.get(key)
        for m in MODALITY_ORDER
        for key in (
            f"{m}_z",
            f"{m}_z_rescaled",
            f"is_{m}_outlier",
            f"is_{m}_outlier_rescaled",
            f"{m}_effect",
            f"{m}_effect_pct",
            f"{m}_degenerate_scale",
        )
    }
