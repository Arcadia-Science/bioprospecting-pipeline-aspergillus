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


def load_sample(per_stratum: int = 12, seed: int = 0, verbose: bool = True) -> list[dict]:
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


# ---------------------------------------------------------------------------
# The two candidate rankings
# ---------------------------------------------------------------------------
#
# Both obey the same `D -> per-member score, higher = more peripheral` contract as
# `current_z`, so `ranking_compare.py` can put all three through one code path and
# any difference comes from the method rather than the plumbing.


def effect(D: np.ndarray) -> np.ndarray:
    """Distance from the family's median, in the raw statistic's own units.

    For structural that is a TM gap: 0.3 means "this fold sits 0.3 of TM away from
    what this family typically looks like". Oriented so peripheral is positive —
    LOW mean TM means divergent, so the gap is `median - value`.

    **No divisor.** That is the entire point: `current_z` divides by the family's own
    spread, and because that spread varies enormously between families it ends up
    driving the ordering more than the difference does. A TM gap of 0.3 is a TM gap
    of 0.3 in every family, so this is comparable by construction and immune to the
    tight-family artefact.

    Its mirror-image weakness, which is why `calibrated` exists alongside it: it
    ignores whether a family is normally tight or sprawling, so a 0.05 gap in a
    family whose members all sit within 0.005 of each other scores the same as a
    0.05 gap in a family spread over 0.3.
    """
    n = len(D)
    if n < 2:
        return np.full(n, np.nan)
    mean_tm = (1.0 - D).sum(1) / (n - 1)  # excludes the zero diagonal
    return float(np.median(mean_tm)) - mean_tm


def _null_table() -> pd.DataFrame:
    """The simulated null lookup table, loaded once. Built by `n_dependence.py`."""
    global _NULL_TABLE
    if _NULL_TABLE is None:
        path = RESULTS / "null_quantiles.csv"
        if not path.exists():
            raise SystemExit(
                f"missing {path} — build it with:\n"
                "  python testbed/diagnostics/n_dependence.py "
                "--draws-per-size 5000000 --emit-table"
            )
        _NULL_TABLE = pd.read_csv(path)
    return _NULL_TABLE


_NULL_TABLE: pd.DataFrame | None = None


def calibrate(
    z: np.ndarray, n: int, table: pd.DataFrame | None = None, shape: str = "normal"
) -> np.ndarray:
    """Observed z -> `-log10(tail)`: how far into the null for a family of size `n`.

    A COMPARABILITY yardstick, not a significance claim. It answers "where does this
    sit among what an ordinary family of this size produces", which puts families of
    different tightness AND different size on one scale — the two things raw z fails
    at. It is deliberately not called a p-value: `PLAN_EMPIRICAL_NULL.md`'s abandoned
    direction established that this project does not need one, and reading this as
    evidence-of-significance would reintroduce the overclaiming the audit found.

    Interpolates linearly in (z, log10 tail) between the ladder rungs recorded for the
    two bracketing sizes. **Saturates at a ceiling shared by every size.** That shared
    ceiling matters: each size is simulated with the same number of member draws, but
    resolution still varies a little, and letting each size saturate at its own limit
    would rank a maxed-out member of one family above a maxed-out member of another on
    nothing but how many draws we happened to make — a ranking artefact of exactly the
    kind this score exists to remove.
    """
    t = table if table is not None else _null_table()
    t = t[t["shape"] == shape]
    if t.empty:
        raise ValueError(f"null table has no shape {shape!r}")
    ceiling = -np.log10(t.groupby("n")["tail"].min().max())
    sizes = np.sort(t["n"].unique())
    lo, hi = sizes[sizes <= n], sizes[sizes >= n]
    picks = [lo[-1] if len(lo) else sizes[0], hi[0] if len(hi) else sizes[-1]]

    curves = []
    for s in dict.fromkeys(picks):  # dedupe, preserve order
        g = t[t["n"] == s].sort_values("z")
        # np.interp needs increasing x; z increases as the tail shrinks. Clip to the
        # shared ceiling BEFORE blending so a saturated member stays saturated at
        # every size rather than the blend reintroducing a size dependence.
        curves.append(
            np.minimum(np.interp(z, g["z"].to_numpy(), -np.log10(g["tail"].to_numpy())), ceiling)
        )
    if len(curves) == 1:
        return curves[0]
    n_lo, n_hi = picks[0], picks[1]
    w = 0.0 if n_hi == n_lo else (n - n_lo) / (n_hi - n_lo)
    return curves[0] * (1 - w) + curves[1] * w


def calibrated(D: np.ndarray, scale: str = "log1m") -> np.ndarray:
    """`current_z` re-expressed on the simulated null for this family's size."""
    return calibrate(current_z(D, scale), len(D))
