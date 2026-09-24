"""Query bounds for persisted domain-scoping tables, including empty results."""

import math


def require_scoping_bound(
    metadata: list[dict] | None, field: str, requested: float | None
) -> float:
    """Return the generation floor, rejecting unknown or more inclusive queries."""
    try:
        record = metadata[0]
        floor = float(record[field])
        available = str(record.get("available", "true")).lower() == "true"
        valid = available and math.isfinite(floor)
    except (IndexError, KeyError, TypeError, ValueError):
        valid = False
    if not valid:
        raise ValueError("Missing/invalid scoping generation bounds; re-run domain_scoping.")
    if requested is not None and (not math.isfinite(requested) or requested < floor - 1e-9):
        raise ValueError(
            f"Requested {field}={requested} is below the precomputed floor ({floor}) "
            "or is non-finite; re-run domain_scoping with the required bounds."
        )
    return floor
