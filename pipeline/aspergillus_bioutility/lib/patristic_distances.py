"""Per-OG pairwise patristic distance computation + cross-tree-set discordance.

Ported from `notebooks/full_sequence/patristic_distances.ipynb`. Two phases:

  1. **Per-OG fan-out** (`process_orthogroup`): for each of the NovelTree tree
     sets (`original`, `time_calibrated`), pull the OG's newick from S3,
     compute every pairwise patristic distance via `ete3.Tree.get_distance`,
     and write a long-format CSV to `paths.patristic_csv(og, tree_set)`.

  2. **Aggregate discordance** (`aggregate_discordance`): once every per-OG
     CSV exists, join `original` and `time_calibrated` distances on (OG, pair),
     fit a per-OG regression forced through the origin
     (`original = β · time`), compute the residual SD and r², write a per-OG
     summary CSV locally and a per-pair discordance CSV to S3 with each pair's
     residual and within-OG z-score.
"""

from __future__ import annotations
import io as _stdlib_io
import logging
import re
from collections.abc import Iterable
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from ete3 import Tree

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config

logger = logging.getLogger(__name__)

TREE_SETS: tuple[str, ...] = ("original", "time_calibrated")
_OG_RE = re.compile(r"^(OG\d+)")


# ---------------------------------------------------------------------------
# Per-OG distance computation
# ---------------------------------------------------------------------------


def _parse_newick(newick: str) -> Tree:
    """Parse newick — try format=1 (named internals) first, fall back to default."""
    try:
        return Tree(newick, format=1)
    except Exception:
        return Tree(newick)


def pairwise_patristic_matrix(tree: Tree) -> tuple[list, np.ndarray]:
    """All-pairs patristic distances via a single tree traversal + LCA lookup.

    `tree.get_distance(a, b)` walks both leaves to their LCA on every call → the
    naive double loop is O(N²·h) with the constant of ete3's Python-level
    traversal. This builds a per-leaf ancestor chain once and finds each pair's
    LCA via O(1) dict lookup, then sums two precomputed leaf→ancestor distances.

    Returns `(leaves, dist_matrix)` where `leaves` is in `tree.iter_leaves()`
    order and `dist_matrix[i, j]` is the patristic distance between leaves i, j.
    """
    leaves = list(tree.iter_leaves())
    n = len(leaves)
    # chains[i] = list of (node, cum_dist_from_leaf_i_to_node), leaf-up to root.
    chains: list[list[tuple]] = []
    for leaf in leaves:
        path = [(leaf, 0.0)]
        node = leaf
        d = 0.0
        while node.up is not None:
            d += node.dist
            node = node.up
            path.append((node, d))
        chains.append(path)
    matrix = np.zeros((n, n))
    for i in range(n):
        node_to_dist = {id(node): d for node, d in chains[i]}
        for j in range(i + 1, n):
            for node_j, d_j in chains[j]:
                d_i = node_to_dist.get(id(node_j))
                if d_i is not None:
                    matrix[i, j] = matrix[j, i] = d_i + d_j
                    break
    return leaves, matrix


def patristic_distances(newick_str: str, og: str) -> pd.DataFrame:
    """All pairwise patristic distances between leaves of one tree.

    Returns a DataFrame with columns `[orthogroup, gene_a, gene_b, patristic_distance]`,
    one row per unordered leaf-pair with `gene_a < gene_b`.
    """
    tree = _parse_newick(newick_str)
    if len(tree.get_leaves()) < 2:
        return pd.DataFrame(columns=["orthogroup", "gene_a", "gene_b", "patristic_distance"])
    leaves, matrix = pairwise_patristic_matrix(tree)
    leaf_names = [leaf.name for leaf in leaves]
    name_to_idx = {name: i for i, name in enumerate(leaf_names)}
    rows = []
    for a, b in combinations(sorted(leaf_names), 2):
        rows.append((og, a, b, float(matrix[name_to_idx[a], name_to_idx[b]])))
    return pd.DataFrame(rows, columns=["orthogroup", "gene_a", "gene_b", "patristic_distance"])


def _tree_set_prefix(cfg: Config, tree_set: str) -> str:
    if tree_set not in TREE_SETS:
        raise ValueError(f"tree_set must be one of {TREE_SETS}, got {tree_set!r}")
    return cfg.noveltree_tree_prefix.rstrip("/") + f"/{tree_set}/"


def _find_tree_uri(
    og: str, tree_set: str, *, cfg: Config, prefer_method: str | None = "_iqt"
) -> str | None:
    """Locate an OG's newick under a tree-set prefix. Prefer files containing
    `prefer_method` (e.g. `_iqt` over `_ft`) when multiple are present."""
    prefix = _tree_set_prefix(cfg, tree_set)
    # Same prefix every OG (per tree_set) → cache. See `io.listdir_cached`.
    matches: list[str] = []
    for name in bio_io.listdir_cached(prefix):
        m = _OG_RE.match(name)
        if m and m.group(1) == og:
            matches.append(name)
    if not matches:
        return None
    if prefer_method:
        preferred = [n for n in matches if prefer_method in n]
        matches = preferred or matches
    return prefix + sorted(matches)[0]


def process_one_tree_set(og: str, tree_set: str, *, cfg: Config) -> pd.DataFrame:
    """Pull this OG's newick for one tree set, return the long-form distances."""
    uri = _find_tree_uri(og, tree_set, cfg=cfg)
    if uri is None:
        logger.info("%s %s: no newick found, returning empty", og, tree_set)
        return pd.DataFrame(columns=["orthogroup", "gene_a", "gene_b", "patristic_distance"])
    with bio_io.open_for_read(uri, mode="r") as fh:
        nwk = fh.read()
    if isinstance(nwk, bytes):
        nwk = nwk.decode("utf-8")
    return patristic_distances(nwk, og)


def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    force: bool = False,
    tree_sets: Iterable[str] = TREE_SETS,
) -> dict:
    """Compute and persist per-OG patristic-distance CSVs for every tree set."""
    cfg = cfg if cfg is not None else load_config()
    paths_written: list[str] = []
    n_pairs_by_set: dict[str, int] = {}

    for tree_set in tree_sets:
        out_uri = paths.patristic_csv(og, tree_set, cfg=cfg)
        if not force and bio_io.exists(out_uri):
            logger.info("%s %s: already exists; skipping", og, tree_set)
            continue
        df = process_one_tree_set(og, tree_set, cfg=cfg)
        n_pairs_by_set[tree_set] = int(len(df))
        # pd.to_csv with compression="gzip" needs a binary handle on S3 — buffer first
        buf = _stdlib_io.BytesIO()
        df.to_csv(buf, index=False, compression="gzip")
        buf.seek(0)
        with bio_io.open_for_write(out_uri, mode="wb") as fh:
            fh.write(buf.read())
        paths_written.append(out_uri)

    return {
        "orthogroup": og,
        "n_pairs_by_set": n_pairs_by_set,
        "skipped": not paths_written,
        "status": "ok",
        "paths_written": paths_written,
    }


# ---------------------------------------------------------------------------
# Cross-tree-set aggregation (run once, after the per-OG fan-out)
# ---------------------------------------------------------------------------


def _read_per_og_csv(og: str, tree_set: str, *, cfg: Config) -> pd.DataFrame:
    uri = paths.patristic_csv(og, tree_set, cfg=cfg)
    if not bio_io.exists(uri):
        return pd.DataFrame(columns=["orthogroup", "gene_a", "gene_b", "patristic_distance"])
    with bio_io.open_for_read(uri, mode="rb") as fh:
        body = fh.read()
    return pd.read_csv(_stdlib_io.BytesIO(body), compression="gzip")


def _write_pair_discordance(pairs: pd.DataFrame, uri: str) -> None:
    buf = _stdlib_io.BytesIO()
    pairs.to_csv(buf, index=False, compression="gzip")
    with bio_io.open_for_write(uri, mode="wb") as fh:
        fh.write(buf.getvalue())


def aggregate_discordance(
    ogs: list[str],
    *,
    cfg: Config | None = None,
    output_path: Path | None = None,
) -> dict:
    """Read every per-OG CSV for both tree sets, join, fit per-OG regressions
    forced through the origin (`original = β · time`), write the summary."""
    cfg = cfg if cfg is not None else load_config()
    min_pairs = cfg.analysis.filters.min_pairs_regression
    pair_uri = paths.pair_discordance(cfg=cfg)
    summary_uri = paths.result_s3("summaries", "og_discordance_summary.csv", cfg=cfg)
    summary_path = (
        output_path if output_path is not None else paths.og_discordance_summary_local(cfg=cfg)
    )

    all_rows: list[pd.DataFrame] = []
    for og in ogs:
        orig = _read_per_og_csv(og, "original", cfg=cfg)
        timec = _read_per_og_csv(og, "time_calibrated", cfg=cfg)
        if orig.empty or timec.empty:
            continue
        merged = orig.rename(columns={"patristic_distance": "original_dist"}).merge(
            timec.rename(columns={"patristic_distance": "time_dist"}),
            on=["orthogroup", "gene_a", "gene_b"],
            how="inner",
        )
        if merged.empty:
            continue
        all_rows.append(merged)

    if not all_rows:
        logger.warning("aggregate_discordance: no overlapping pairs found")
        _write_pair_discordance(
            pd.DataFrame(
                columns=[
                    "orthogroup",
                    "gene_a",
                    "gene_b",
                    "original_dist",
                    "time_dist",
                    "predicted",
                    "residual",
                    "z_within_og",
                    "abs_z",
                ]
            ),
            pair_uri,
        )
        empty = pd.DataFrame(
            columns=[
                "orthogroup",
                "n_pairs",
                "sum_t2",
                "sum_to",
                "sum_o2",
                "slope",
                "residual_ss",
                "residual_sd",
                "r_squared",
                "cv_residual",
            ]
        )
        bio_io.atomic_write_dataframe(empty, summary_path, index=False)
        bio_io.mirror_file(summary_path, summary_uri)
        return {
            "n_pairs": 0,
            "n_ogs_scored": 0,
            "paths_written": [pair_uri, str(summary_path), summary_uri],
        }

    paired = pd.concat(all_rows, ignore_index=True)
    # Vectorised per-OG sufficient statistics for a no-intercept regression.
    tmp = paired.assign(
        t2=paired["time_dist"] ** 2,
        to=paired["time_dist"] * paired["original_dist"],
        o2=paired["original_dist"] ** 2,
    )
    stats = tmp.groupby("orthogroup", sort=False).agg(
        n_pairs=("time_dist", "size"),
        sum_t2=("t2", "sum"),
        sum_to=("to", "sum"),
        sum_o2=("o2", "sum"),
    )
    # Per-OG regression `original = β · time` forced through the origin.
    # With < min_pairs pairs the slope / SD / r² are numerically
    # defined but statistically meaningless — degenerate fits would otherwise
    # leak into the discordance summary as wild z-scores. Mark them NaN so
    # downstream code can filter cleanly.
    enough_pairs = stats["n_pairs"] >= min_pairs
    stats["slope"] = np.where(
        enough_pairs & (stats["sum_t2"] > 0),
        stats["sum_to"] / stats["sum_t2"],
        np.nan,
    )
    ss_res = (stats["sum_o2"] - stats["slope"] * stats["sum_to"]).clip(lower=0)
    stats["residual_ss"] = ss_res
    # dof = n - 1 for a no-intercept regression with one free parameter.
    dof = (stats["n_pairs"] - 1).clip(lower=1)
    stats["residual_sd"] = np.where(enough_pairs, np.sqrt(ss_res / dof), np.nan)
    stats["r_squared"] = np.where(
        enough_pairs & (stats["sum_o2"] > 0), 1 - ss_res / stats["sum_o2"], np.nan
    )
    stats["cv_residual"] = stats["residual_sd"] / stats["slope"].abs().replace(0, np.nan)
    n_too_few = int((~enough_pairs).sum())
    if n_too_few:
        logger.info(
            "aggregate_discordance: %d/%d OG(s) had fewer than %d pairs; "
            "their slope/residual_sd/r_squared are NaN.",
            n_too_few,
            len(stats),
            min_pairs,
        )
    stats_df = stats.reset_index().sort_values("r_squared", na_position="last")

    # Pair-level residuals + within-OG z-scores
    slope_map = stats_df.set_index("orthogroup")["slope"]
    sd_map = stats_df.set_index("orthogroup")["residual_sd"]
    paired["predicted"] = paired["orthogroup"].map(slope_map) * paired["time_dist"]
    paired["residual"] = paired["original_dist"] - paired["predicted"]
    paired["z_within_og"] = paired["residual"] / paired["orthogroup"].map(sd_map).replace(0, np.nan)
    paired["abs_z"] = paired["z_within_og"].abs()
    paired_sorted = paired.sort_values("abs_z", ascending=False, na_position="last")

    paths_written: list[str] = []

    # Write the S3 per-pair discordance FIRST and the local summary LAST. The
    # orchestrator tracks only the local summary; if the S3 write fails partway,
    # the local summary will not exist and the orchestrator retries the step. The
    # earlier order (local first, S3 second) silently succeeded the step even
    # when the S3 upload failed.
    _write_pair_discordance(paired_sorted, pair_uri)
    paths_written.append(pair_uri)

    bio_io.atomic_write_dataframe(stats_df, summary_path, index=False)
    paths_written.append(str(summary_path))
    # Durable copy under the run's S3 prefix (the local one lives on the
    # ephemeral head node); the per-pair table above already went to S3.
    bio_io.mirror_file(summary_path, summary_uri)
    paths_written.append(summary_uri)

    logger.info(
        "aggregate_discordance: %d pairs across %d OGs -> %s + %s",
        len(paired_sorted),
        len(stats_df),
        summary_path,
        pair_uri,
    )
    return {
        "n_pairs": int(len(paired_sorted)),
        "n_ogs_scored": int(len(stats_df)),
        "paths_written": paths_written,
    }
