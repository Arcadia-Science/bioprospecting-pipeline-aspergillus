"""Shared plumbing for the scorer comparison: load real families, score them.

This is the "harness" of `SCORING_OPTIONS.md` §6 — the bit every option shares, so
that differences between options come from the method and nothing else. A scorer is
a function `D -> per-member score`, higher = more peripheral.

Distance matrices are fetched from the run's per-OG TM pair artifacts and cached as
`.npz` under `testbed/data/matrices/`, because pulling ~50 families from S3 takes
minutes and every scorer wants the same ones.

    from families import sample_families, load_matrix, current_z
"""

from __future__ import annotations
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
DATA = REPO / "testbed" / "data"
RESULTS = REPO / "testbed" / "results"
CACHE = DATA / "matrices"
sys.path.insert(0, str(REPO / "pipeline"))

import asp_core.layout as layout  # noqa: E402
from aspergillus_bioutility.lib.peripherality_common import _mad_z  # noqa: E402
from aspergillus_bioutility.lib.structural_peripherality import (  # noqa: E402
    _structural_z_input,
)

RUN_ID = "2026_08_human473"
Z_THRESHOLD = 3.5
#: Below this, a family is too small to drop 10% of and still say anything.
MIN_MEMBERS = 25


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------


def _load_pairs(og: str, domain: str) -> pd.DataFrame | None:
    dom_n = int(domain.replace("domain", ""))
    uri = f"{layout.run_root(RUN_ID)}/{layout.domain_tm_pairs_key(og, dom_n)}"
    try:
        return pd.read_csv(uri, usecols=["acc_a", "acc_b", "tm_avg"])
    except Exception:  # noqa: BLE001 — a missing per-OG artifact is not fatal to a sweep
        return None


def _to_matrix(pairs: pd.DataFrame, members: list[str]) -> np.ndarray | None:
    """Square distance matrix (1 − TM) over `members`, or None if pairs are incomplete."""
    idx = {m: i for i, m in enumerate(members)}
    n = len(members)
    D = np.full((n, n), np.nan)
    np.fill_diagonal(D, 0.0)
    p = pairs[pairs.acc_a.isin(idx) & pairs.acc_b.isin(idx)]
    ia = p.acc_a.map(idx).to_numpy()
    ib = p.acc_b.map(idx).to_numpy()
    d = 1.0 - p.tm_avg.to_numpy(float)
    D[ia, ib] = d
    D[ib, ia] = d
    if np.isnan(D).any():
        return None
    return D


def load_matrix(og: str, domain: str, members: list[str]) -> np.ndarray | None:
    """Cached `1 − TM` distance matrix over `members` (which fixes the row order)."""
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / f"{og}_{domain}.npz"
    if path.exists():
        try:
            z = np.load(path, allow_pickle=False)
            # Guard against a cache built from a different member set / order.
            if list(z["members"]) == list(members):
                return z["D"]
        except ValueError:
            pass  # stale/unreadable cache entry — just refetch and overwrite
    pairs = _load_pairs(og, domain)
    if pairs is None:
        return None
    D = _to_matrix(pairs, members)
    if D is None:
        return None
    # dtype="U" (not object) so the cache loads under allow_pickle=False.
    np.savez_compressed(path, D=D, members=np.array(members, dtype="U"))
    return D


def family_table(modality: str = "structural") -> pd.DataFrame:
    """The cached per-member table, scored rows only."""
    return pd.read_csv(DATA / f"{modality}.csv.gz", low_memory=False).dropna(subset=["z"])


def sample_families(
    per_stratum: int = 12, seed: int = 0, min_members: int = MIN_MEMBERS
) -> list[tuple[str, str, str, int]]:
    """`(stratum, orthogroup, domain, n)`, sampled across the flag-rate range.

    Stratifying by how heavily the CURRENT method flags each family keeps the
    never-flagged and the pathologically-flagged families both represented; a
    uniform sample would be dominated by the quiet middle.
    """
    df = family_table()
    g = df.groupby(["orthogroup", "domain"])
    pct = (100 * g.z.apply(lambda s: (s >= Z_THRESHOLD).mean())).rename("pct")
    fam = pd.concat([pct, g.size().rename("n")], axis=1).reset_index()
    fam = fam[fam.n >= min_members]

    strata = {
        "none (0%)": fam[fam.pct == 0],
        "light (0-5%)": fam[(fam.pct > 0) & (fam.pct < 5)],
        "mid (5-20%)": fam[(fam.pct >= 5) & (fam.pct < 20)],
        "heavy (>20%)": fam[fam.pct >= 20],
    }
    rng = np.random.default_rng(seed)
    picked = []
    for name, sub in strata.items():
        if not len(sub):
            continue
        take = sub.iloc[rng.choice(len(sub), min(per_stratum, len(sub)), replace=False)]
        picked += [(name, r.orthogroup, r.domain, int(r.n)) for _, r in take.iterrows()]
    return picked


def members_of(og: str, domain: str, df: pd.DataFrame | None = None) -> list[str]:
    df = family_table() if df is None else df
    return sorted(df[(df.orthogroup == og) & (df.domain == domain)].member.unique())


def load_sample(
    per_stratum: int = 12, seed: int = 0, verbose: bool = True
) -> list[dict]:
    """Sample families and load each one's distance matrix. Skips are reported, not silent."""
    df = family_table()
    picked = sample_families(per_stratum=per_stratum, seed=seed)
    out, skipped = [], 0
    for i, (stratum, og, dom, _n) in enumerate(picked, 1):
        members = members_of(og, dom, df)
        D = load_matrix(og, dom, members)
        if D is None:
            skipped += 1
            if verbose:
                print(f"  [{i}/{len(picked)}] {og} {dom}: no/incomplete pairs, skipped")
            continue
        out.append(dict(stratum=stratum, orthogroup=og, domain=dom, members=members, D=D))
    if verbose:
        print(f"loaded {len(out)} families ({skipped} skipped) from {len(picked)} sampled\n")
    return out


# ---------------------------------------------------------------------------
# The current scorer, as shipped
# ---------------------------------------------------------------------------


def current_z(D: np.ndarray, scale: str = "log1m") -> np.ndarray:
    """MAD-z of the pipeline's structural statistic, recomputed from the matrix.

    Recomputing from `D` rather than reusing the stored z is what makes resampling
    meaningful: dropping a member changes both the group's median/MAD AND every
    survivor's mean-TM, and only a from-the-matrix recompute captures the second.

    `scale="neg_tm"` is the pre-2026-08 production behaviour, kept so results can be
    compared against the numbers recorded before the log1m rescale was adopted.
    """
    n = len(D)
    if n < 2:
        return np.full(n, np.nan)
    mean_tm = (1.0 - D).sum(1) / (n - 1)  # excludes the zero diagonal
    return _mad_z(_structural_z_input(mean_tm, scale))


def flags(z: np.ndarray, threshold: float = Z_THRESHOLD) -> np.ndarray:
    return np.asarray(z) >= threshold
