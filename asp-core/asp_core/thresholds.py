"""Driver-detection thresholds and visual-scaling constants, defined once.

These were previously copied across `domain_properties`, `figures` (Python +
embedded JS), the MCP server, and the brief renderer. They are contract-level
numbers: change one and every reader must agree, so they live here.
"""

from __future__ import annotations

DRIVER_TOP_N: int = 3

DRIVER_Z_THRESHOLD: float = 2.0
"""Two-sided per-feature |z| cutoff for calling a physchem property a driver.

Distinct from the one-sided per-protein peripherality threshold (3.5); do not
unify them — a protein flagged at composite z=4 often has several features near
z=2, and 3.5 here would empty most drivers lists.
"""

DRIVER_ATTR_SHARE_THRESHOLD: float = 0.15
"""Minimum share of a member's positive IsolationForest attribution mass for a
feature to be called an iForest driver (~1/7 of the default 7-feature panel)."""

Z_VMAX: float = 5.0
"""|z| at which the z-fill colour saturates (visual scaling only)."""

ATTR_SHARE_VMAX: float = 0.6
"""Attribution share at which the greyscale fill saturates (visual only)."""
