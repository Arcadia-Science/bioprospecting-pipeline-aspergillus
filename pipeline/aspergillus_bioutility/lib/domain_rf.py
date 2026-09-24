"""Per-orthogroup domain tree analysis (MAFFT → IQ-TREE → patristic → RF).

Ported from `notebooks/domain/domain_tree_rf_discordance.ipynb`. For each domain of
an orthogroup we:

  1. Pull the domain FASTA (from S3 or a local override).
  2. Relabel headers down to bare gene IDs (so domain-tree leaves match OG-tree leaves).
  3. Align with MAFFT.
  4. Build an ML tree with IQ-TREE.
  5. Compute every pairwise patristic distance (symmetric matrix + long format).
  6. Compute Robinson-Foulds vs the parent OG's full-protein reference tree.

Per-OG decision (Option A from the plan): one pipeline job per OG processes
*all* its domains and writes one `domain_rf_summary.csv`. The per-domain artifacts
(alignment, tree, distance matrix, long-form patristic) still live as separate
S3 keys via `paths.*` so downstream code can reach a single domain directly.
"""

from __future__ import annotations
import hashlib
import io as _stdlib_io
import logging
import re
import shutil
import subprocess
import tempfile
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from ete3 import Tree

from aspergillus_bioutility import io as bio_io
from aspergillus_bioutility import paths
from aspergillus_bioutility.config import Config, load_config
from aspergillus_bioutility.lib.patristic_distances import pairwise_patristic_matrix

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Tool defaults (mirror the notebook). Override per-call where it matters.
# ---------------------------------------------------------------------------

THREADS_DEFAULT = 4
MAFFT_ARGS_DEFAULT: tuple[str, ...] = ("--auto",)
IQTREE_MODEL_DEFAULT = "LG"
IQTREE_EXTRA_DEFAULT: tuple[str, ...] = ("-fast",)
PREFER_REF_METHOD = "_iqt"

_DOMAIN_FASTA_RE = re.compile(r"^(OG\d{7})_domain(\d+)\.(fasta|fa|faa)$")
_OG_REF_RE = re.compile(r"^(OG\d+)")


def _resolve_bin(*candidates: str) -> str:
    for c in candidates:
        p = shutil.which(c)
        if p:
            return p
    raise FileNotFoundError(
        f"None of {candidates!r} found on PATH; install via "
        "`mamba install -c bioconda mafft iqtree`"
    )


# ---------------------------------------------------------------------------
# Tiny pure helpers (unit-testable in isolation)
# ---------------------------------------------------------------------------


def header_to_gene(header: str) -> str:
    """'A0A1L9R541|domain4|TED_high|541-640' → 'A0A1L9R541'."""
    return header.lstrip(">").split("|")[0].strip()


def leaf_to_gene(leaf_name: str) -> str:
    """'Aspergillus-aculeatinus_tr|A0ACD1H1R3|A0ACD1H1R3-9EURO' → 'A0ACD1H1R3'."""
    parts = leaf_name.split("|")
    return parts[1] if len(parts) > 1 else leaf_name


def parse_fasta_name(name: str) -> tuple[str, int]:
    """'OG0000742_domain4.fasta' → ('OG0000742', 4)."""
    m = _DOMAIN_FASTA_RE.match(name)
    if not m:
        raise ValueError(f"Could not parse OG / domain from {name!r}")
    return m.group(1), int(m.group(2))


def _read_fasta(path: Path) -> list[tuple[str, str]]:
    """Minimal FASTA reader → list of (header, sequence). No BioPython dependency."""
    records: list[tuple[str, str]] = []
    name: str | None = None
    seq: list[str] = []
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq)))
                name, seq = line[1:], []
            elif line:
                seq.append(line)
    if name is not None:
        records.append((name, "".join(seq)))
    return records


def relabel_fasta(src: Path, dst: Path) -> int:
    """Write a copy of `src` with headers reduced to their gene ID, deduping repeats.
    Returns the number of unique sequences written."""
    seen: set[str] = set()
    kept = 0
    with open(dst, "w") as out:
        for header, seq in _read_fasta(src):
            gene = header_to_gene(header)
            if gene in seen:
                continue
            seen.add(gene)
            out.write(f">{gene}\n{seq}\n")
            kept += 1
    return kept


# ---------------------------------------------------------------------------
# External-tool wrappers (subprocess)
# ---------------------------------------------------------------------------


def _run_tool(cmd: list[str], *, stdout=None, tool_name: str) -> None:
    """Run an external bioinformatics tool, capture stderr, and surface it on failure.

    Previously stderr was sent to DEVNULL — failures then raised a bare
    CalledProcessError with no diagnostic, which made cluster debugging painful.
    """
    res = subprocess.run(
        cmd, stdout=stdout or subprocess.DEVNULL, stderr=subprocess.PIPE, check=False
    )
    if res.returncode != 0:
        stderr_text = res.stderr.decode("utf-8", errors="replace").strip()
        raise subprocess.CalledProcessError(
            res.returncode,
            cmd,
            output=res.stdout,
            stderr=(stderr_text or f"{tool_name} exited {res.returncode} with no stderr"),
        )


def run_mafft(
    in_fasta: Path,
    out_aln: Path,
    *,
    threads: int = THREADS_DEFAULT,
    args: tuple[str, ...] = MAFFT_ARGS_DEFAULT,
    binary: str | None = None,
) -> None:
    """Run MAFFT, writing the alignment to `out_aln`. Raises on non-zero exit."""
    mafft = binary or _resolve_bin("mafft")
    with open(out_aln, "w") as out:
        _run_tool(
            [mafft, *args, "--thread", str(threads), str(in_fasta)],
            stdout=out,
            tool_name="mafft",
        )


def run_iqtree(
    aln: Path,
    out_tree: Path,
    *,
    model: str = IQTREE_MODEL_DEFAULT,
    extra: tuple[str, ...] = IQTREE_EXTRA_DEFAULT,
    threads: int = THREADS_DEFAULT,
    binary: str | None = None,
    seed: int | None = None,
) -> None:
    """Run IQ-TREE in a tempdir (it spews side files), copy out the .treefile.

    `seed` pins IQ-TREE's stochastic ML tree search so the topology + branch
    lengths (hence patristic distances → patristic_z/q) are reproducible across
    runs. Without it IQ-TREE picks a time-based seed and results drift run to run.
    """
    iqtree = binary or _resolve_bin("iqtree2", "iqtree")
    with tempfile.TemporaryDirectory() as td:
        prefix = Path(td) / "domtree"
        cmd = [
            iqtree,
            "-s",
            str(aln),
            "-m",
            model,
            "-nt",
            str(threads),
            "-pre",
            str(prefix),
            "-redo",
            "-quiet",
            *(["-seed", str(seed)] if seed is not None else []),
            *extra,
        ]
        _run_tool(cmd, tool_name="iqtree")
        tf = prefix.with_suffix(".treefile")
        if not tf.exists():
            raise FileNotFoundError(f"IQ-TREE produced no treefile for {aln.name}")
        shutil.copy(tf, out_tree)


# ---------------------------------------------------------------------------
# Tree-level analysis
# ---------------------------------------------------------------------------


def patristic_from_tree(tree: Tree, og: str, domain: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compute every pairwise patristic distance. Returns (long_df, matrix_df).

    Uses the shared LCA-based matrix builder (~5-10x faster than per-pair
    `ete3.get_distance` on trees with hundreds of leaves).
    """
    raw_leaves, raw_matrix = pairwise_patristic_matrix(tree)
    # Sort by leaf name so output ordering matches the legacy implementation.
    order = sorted(range(len(raw_leaves)), key=lambda i: raw_leaves[i].name)
    leaves = [raw_leaves[i] for i in order]
    names = [leaf.name for leaf in leaves]
    M = raw_matrix[np.ix_(order, order)]
    rows = [
        (og, domain, names[i], names[j], float(M[i, j]))
        for i, j in combinations(range(len(names)), 2)
    ]
    long_df = pd.DataFrame(
        rows, columns=["orthogroup", "domain", "gene_a", "gene_b", "patristic_distance"]
    )
    matrix_df = pd.DataFrame(M, index=names, columns=names)
    return long_df, matrix_df


def rf_vs_og(domain_tree: Tree, og_tree: Tree, min_shared: int) -> dict:
    """Robinson-Foulds on shared leaves. Returns a result dict with `status`.

    `min_shared` is the minimum number of shared leaves for the comparison to be
    meaningful; the caller reads it from config.
    """
    og = og_tree.copy()
    for leaf in og.get_leaves():
        leaf.name = leaf_to_gene(leaf.name)
    rf, max_rf, common, *_ = domain_tree.robinson_foulds(og, unrooted_trees=True)
    n_shared = len(common)
    if n_shared < min_shared:
        return {
            "n_shared": n_shared,
            "rf": np.nan,
            "max_rf": np.nan,
            "norm_rf": np.nan,
            "status": f"skip(<{min_shared} shared)",
        }
    return {
        "n_shared": n_shared,
        "rf": int(rf),
        "max_rf": int(max_rf),
        "norm_rf": (rf / max_rf) if max_rf else np.nan,
        "status": "ok",
    }


# ---------------------------------------------------------------------------
# Reference OG tree lookup
# ---------------------------------------------------------------------------

# Cache keyed by the noveltree tree prefix. Two configs that point at different
# upstream trees (e.g. tests vs production) must not share the lookup, so we
# key on the prefix itself rather than seeding a process-global singleton from
# whichever cfg called first.
_ref_lookup_by_prefix: dict[str, dict[str, str]] = {}


def _build_ref_lookup(cfg: Config) -> dict[str, str]:
    """List the `original/` tree prefix and return {OG: full URI of preferred newick}."""
    prefix = cfg.noveltree_tree_prefix.rstrip("/") + "/original/"
    entries = bio_io.listdir(prefix)
    by_og: dict[str, list[str]] = {}
    for name in entries:
        if not name.endswith((".newick", ".nwk", ".treefile", ".tree")):
            continue
        m = _OG_REF_RE.match(name)
        if not m:
            continue
        og = m.group(1)
        by_og.setdefault(og, []).append(name)
    chosen: dict[str, str] = {}
    for og, names in by_og.items():
        preferred = [n for n in names if PREFER_REF_METHOD in n]
        pick = sorted(preferred or names)[0]
        chosen[og] = prefix + pick
    logger.info("Reference OG trees: %d under %s", len(chosen), prefix)
    return chosen


def get_og_tree(og: str, *, cfg: Config | None = None) -> Tree | None:
    """Return the parsed full-protein reference tree for an OG, or None."""
    cfg = cfg if cfg is not None else load_config()
    prefix = cfg.noveltree_tree_prefix.rstrip("/") + "/original/"
    lookup = _ref_lookup_by_prefix.get(prefix)
    if lookup is None:
        lookup = _build_ref_lookup(cfg)
        _ref_lookup_by_prefix[prefix] = lookup
    uri = lookup.get(og)
    if uri is None:
        return None
    with bio_io.open_for_read(uri, mode="r") as fh:
        nwk = fh.read()
    if isinstance(nwk, bytes):
        nwk = nwk.decode("utf-8")
    try:
        return Tree(nwk, format=1)
    except Exception:
        return Tree(nwk)


def _clear_ref_cache_for_tests() -> None:
    """Test helper: drop every cached reference lookup."""
    _ref_lookup_by_prefix.clear()


# ---------------------------------------------------------------------------
# Domain FASTA discovery
# ---------------------------------------------------------------------------


def find_domain_fastas(
    og: str,
    *,
    cfg: Config | None = None,
    fasta_dir: str | Path | None = None,
) -> list[tuple[int, str]]:
    """Return [(domain_number, fasta_uri), ...] sorted. Mirrors the lib in domain_properties."""
    if fasta_dir is None:
        cfg = cfg if cfg is not None else load_config()
        prefix = paths.domain_fasta_dir(cfg=cfg)
    else:
        prefix = str(fasta_dir)
    matches: list[tuple[int, str]] = []
    # NOTE: uncached on purpose — this prefix is `domain_splitting`'s OUTPUT
    # directory, mutating during the pipeline run. Cached listing would miss
    # FASTAs written by parallel splitting jobs. See `domain_properties.py`
    # for the same comment.
    for name in bio_io.listdir(prefix):
        m = _DOMAIN_FASTA_RE.match(name)
        if m and m.group(1) == og:
            uri = prefix.rstrip("/") + "/" + name
            matches.append((int(m.group(2)), uri))
    matches.sort(key=lambda t: t[0])
    return matches


# ---------------------------------------------------------------------------
# Per-(OG, domain) and per-OG orchestration
# ---------------------------------------------------------------------------


def _stage_domain_fasta_locally(uri: str, dst: Path) -> None:
    """Copy a (possibly S3) domain FASTA to a local path so MAFFT can read it."""
    with bio_io.open_for_read(uri, mode="r") as fh:
        text = fh.read()
    if isinstance(text, bytes):
        text = text.decode("utf-8")
    dst.write_text(text)


def _upload_local_file(local: Path, uri: str, *, mode: str = "rb") -> None:
    with open(local, mode) as src:
        with bio_io.open_for_write(uri, mode="wb" if "b" in mode else "w") as dst:
            shutil.copyfileobj(src, dst)


def process_one_domain(
    og: str,
    domain: int,
    fasta_uri: str,
    *,
    cfg: Config | None = None,
    threads: int = THREADS_DEFAULT,
) -> dict:
    """Full per-(OG, domain) pipeline. Returns a single summary-row dict.

    Writes the alignment, treefile, distance matrix, and long-form patristic
    distances to their canonical S3 URIs via `paths.*` and `io.open_for_write`.
    """
    cfg = cfg if cfg is not None else load_config()
    mafft_args = cfg.analysis.models.mafft_args
    iqtree_model = cfg.analysis.models.iqtree_model
    iqtree_extra = cfg.analysis.models.iqtree_extra
    min_seqs = cfg.analysis.filters.min_members.rf
    min_shared = cfg.analysis.filters.min_members.rf_shared
    base = {"orthogroup": og, "domain": f"domain{domain}"}
    aln_uri = paths.domain_alignment(og, domain, cfg=cfg)
    tree_uri = paths.domain_tree(og, domain, cfg=cfg)
    matrix_uri = paths.domain_patristic_matrix(og, domain, cfg=cfg)
    pair_uri = paths.domain_patristic_long(og, domain, cfg=cfg)

    with tempfile.TemporaryDirectory(prefix="ab_rf_") as td:
        td_path = Path(td)
        raw_fasta = td_path / f"{og}_domain{domain}.fasta"
        relabeled = td_path / "relabeled.fasta"
        local_aln = td_path / "aln.fasta"
        local_tree = td_path / "tree.nwk"

        _stage_domain_fasta_locally(fasta_uri, raw_fasta)
        n_seq = relabel_fasta(raw_fasta, relabeled)
        if n_seq < min_seqs:
            return {
                **base,
                "n_domain_leaves": n_seq,
                "n_shared": 0,
                "rf": np.nan,
                "max_rf": np.nan,
                "norm_rf": np.nan,
                "status": f"skip(<{min_seqs} seqs)",
            }

        run_mafft(relabeled, local_aln, threads=threads, args=mafft_args)
        # Deterministic per-(OG, domain) seed (sha1, the house style used in
        # domain_splitting) so IQ-TREE's tree search is reproducible run to run.
        iqtree_seed = int(hashlib.sha1(f"{og}_domain{domain}".encode()).hexdigest()[:8], 16)
        run_iqtree(
            local_aln,
            local_tree,
            threads=threads,
            model=iqtree_model,
            extra=iqtree_extra,
            seed=iqtree_seed,
        )
        _upload_local_file(local_aln, aln_uri, mode="rb")
        _upload_local_file(local_tree, tree_uri, mode="rb")

        domain_tree = Tree(str(local_tree), format=1)

    n_domain_leaves = len(domain_tree.get_leaves())
    long_df, matrix_df = patristic_from_tree(domain_tree, og, f"domain{domain}")

    with bio_io.open_for_write(matrix_uri, mode="w") as fh:
        matrix_df.to_csv(fh)
    # pandas to_csv with gzip compression needs a binary handle when writing
    # to an S3-backed fsspec stream. Use a BytesIO buffer first, then upload.
    buf = _stdlib_io.BytesIO()
    long_df.to_csv(buf, index=False, compression="gzip")
    buf.seek(0)
    with bio_io.open_for_write(pair_uri, mode="wb") as fh:
        shutil.copyfileobj(buf, fh)

    og_tree = get_og_tree(og, cfg=cfg)
    if og_tree is None:
        return {
            **base,
            "n_domain_leaves": n_domain_leaves,
            "n_shared": 0,
            "rf": np.nan,
            "max_rf": np.nan,
            "norm_rf": np.nan,
            "status": "no_og_tree",
        }
    rf = rf_vs_og(domain_tree, og_tree, min_shared)
    return {**base, "n_domain_leaves": n_domain_leaves, **rf}


def process_orthogroup(
    og: str,
    *,
    cfg: Config | None = None,
    fasta_dir: str | Path | None = None,
    force: bool = False,
    threads: int = THREADS_DEFAULT,
) -> dict:
    """Run domain-RF analysis for every domain of one OG.

    Writes one CSV per OG (`paths.domain_rf_summary`) summarising every domain's
    RF distance to the parent OG tree. Returns a small summary dict.
    """
    cfg = cfg if cfg is not None else load_config()
    logger.info("Processing %s", og)
    summary_uri = paths.domain_rf_summary(og, cfg=cfg)
    if not force and bio_io.exists(summary_uri):
        with bio_io.open_for_read(summary_uri) as fh:
            prior = pd.read_csv(fh)
        # Older runs persisted execution failures as ordinary summary rows.
        # Their existence does not prove completion: retry these OGs so a
        # transient MAFFT/IQ-TREE failure cannot permanently remove a modality.
        failed = prior["status"].fillna("").astype(str).str.startswith("error:")
        if not failed.any():
            logger.info("%s: summary already exists; skipping", og)
            return {"orthogroup": og, "skipped": True, "paths_written": []}
        logger.warning("%s: retrying summary containing failed domains", og)

    domain_files = find_domain_fastas(og, cfg=cfg, fasta_dir=fasta_dir)
    if not domain_files:
        # Splitting legitimately produced no FASTAs for this OG. Skip cleanly
        # instead of raising — see the same pattern in `domain_properties`.
        logger.info("%s: no domain FASTAs (splitting found no clusters); skipping", og)
        return {
            "orthogroup": og,
            "n_domains": 0,
            "n_domains_ok": 0,
            "skipped": True,
            "status": "no_domains_from_splitting",
            "paths_written": [],
        }

    rows: list[dict] = []
    for domain_num, fasta_uri in domain_files:
        try:
            rows.append(
                process_one_domain(
                    og,
                    domain_num,
                    fasta_uri,
                    cfg=cfg,
                    threads=threads,
                )
            )
        except Exception:
            logger.exception("%s domain%d: failed", og, domain_num)
            raise

    summary_df = pd.DataFrame(rows)
    with bio_io.open_for_write(summary_uri, mode="w") as fh:
        summary_df.to_csv(fh, index=False)

    n_ok = int((summary_df["status"] == "ok").sum()) if "status" in summary_df else 0
    return {
        "orthogroup": og,
        "n_domains": len(domain_files),
        "n_domains_ok": n_ok,
        "skipped": False,
        "paths_written": [summary_uri]
        + [paths.domain_alignment(og, d, cfg=cfg) for d, _ in domain_files]
        + [paths.domain_tree(og, d, cfg=cfg) for d, _ in domain_files],
    }
