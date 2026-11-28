"""Descriptive comparisons; tied ranks are not independent significance tests."""

from __future__ import annotations
import math

import numpy as np
from scipy.stats import rankdata


def compare_ranks(pairs, tail=10):
    """Match the validation explorer's tail-weighted, tie-aware concordance exactly."""
    rows = [
        dict(p)
        for p in pairs
        if all(p.get(k) is not None and math.isfinite(p[k]) for k in ("domain", "full"))
    ]
    n = len(rows)
    ranks = {
        k: 100 * (rankdata([r[k] for r in rows], method="average") - 1) / (n - 1)
        if n > 1
        else np.full(n, 50.0)
        for k in ("domain", "full")
    }

    def region(p):
        return "low" if p <= tail else "high" if p >= 100 - tail else "middle"

    for i, r in enumerate(rows):
        x, y = float(ranks["domain"][i]), float(ranks["full"][i])
        a, b = region(x), region(y)
        r.update(
            domainPercentile=x,
            fullPercentile=y,
            shift=y - x,
            domainTail=a,
            fullTail=b,
            inTail=a != "middle" or b != "middle",
            flip=a != "middle" and b != "middle" and a != b,
        )
    c = d = tx = ty = 0
    for i, a in enumerate(rows):
        for b in rows[i + 1 :]:
            x, y = np.sign(a["domain"] - b["domain"]), np.sign(a["full"] - b["full"])
            w = (5 if a["inTail"] else 1) + (5 if b["inTail"] else 1)
            if not x and not y:
                continue
            if not x:
                tx += w
            elif not y:
                ty += w
            elif x == y:
                c += w
            else:
                d += w
    denominator = math.sqrt((c + d + tx) * (c + d + ty))

    def retention(side):
        return dict(
            total=sum(r["domainTail"] == side for r in rows),
            kept=sum(r["domainTail"] == side and r["fullTail"] == side for r in rows),
        )

    return dict(
        entries=rows,
        low=retention("low"),
        high=retention("high"),
        flips=sum(r["flip"] for r in rows),
        tau=(c - d) / denominator if denominator else None,
    )


def choose_comparators(records, focal, threshold=3.5):
    """Unflagged, quality-checked controls: central in three raw screens, then GRAVY contrast."""
    eligible = [
        r
        for r in records
        if r["quality_pass"]
        and all(v is not None and v < threshold for v in r["screen_z"].values())
        and r["accession"] != focal["accession"]
    ]
    if len(eligible) < 2:
        raise ValueError("Fewer than two quality-checked, jointly unflagged comparators")
    # Rank within the complete eligible domain cohort, not just unflagged controls.
    distances = {r["accession"]: 0.0 for r in eligible}
    for m in ("physchem", "patristic", "structural"):
        finite = [r for r in records if r["raw"][m] is not None]
        ranks = rankdata([r["raw"][m] for r in finite], method="average")
        for r, rank in zip(finite, ranks, strict=True):
            if r["accession"] in distances:
                distances[r["accession"]] += (
                    abs((rank - 1) / (len(finite) - 1) - 0.5) if len(finite) > 1 else 0
                )
    central = min(eligible, key=lambda r: (distances[r["accession"]], r["accession"]))
    key = "gravy_kyte_doolittle"
    contrast = min(
        (r for r in eligible if r is not central),
        key=lambda r: (
            -abs(r["values"]["domain"][key] - focal["values"]["domain"][key]),
            r["accession"],
        ),
    )
    return {
        "focal": focal["accession"],
        "central": central["accession"],
        "hydrophobicity_contrast": contrast["accession"],
    }
