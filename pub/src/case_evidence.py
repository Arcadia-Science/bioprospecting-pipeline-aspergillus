"""Validate saved alignments, trees and structural pairs before illustrating them."""

from __future__ import annotations

import numpy as np
import pandas as pd
from Bio import Phylo, SeqIO


def validate_evidence(paths, records, og, domain):
    alignment = {}
    for r in SeqIO.parse(paths["alignment"], "fasta"):
        if r.id in alignment:
            raise ValueError("Duplicate saved alignment identifier")
        alignment[r.id] = str(r.seq).replace("-", "").replace(".", "")
    for r in records:
        if alignment.get(r["accession"]) != r["sequence"][r["start"] - 1 : r["end"]]:
            raise ValueError("Saved domain alignment differs from exact FASTA slice")
    tree = Phylo.read(paths["tree"], "newick")
    distances = pd.read_csv(paths["distances"], index_col=0, float_precision="round_trip")
    leaves = [n.name for n in tree.get_terminals()]
    if (
        len(set(leaves)) != len(leaves)
        or not distances.index.is_unique
        or set(leaves) != set(distances.index)
        or list(distances.index) != list(distances.columns)
        or not set(leaves).issubset(alignment)
    ):
        raise ValueError("Tree, saved matrix or alignment labels disagree")
    calculated = np.array(
        [[tree.distance(a, b) for b in distances.columns] for a in distances.index]
    )
    if not np.isfinite(calculated).all() or not np.allclose(
        calculated, distances.to_numpy(), rtol=1e-7, atol=1e-8
    ):
        raise ValueError("Tree distances do not reproduce saved matrix")
    pairs = pd.read_csv(paths["tm_pairs"], float_precision="round_trip")
    if not pairs.domain_label.eq(domain).all() or not pairs.orthogroup.eq(og).all():
        raise ValueError("Structural pair table has wrong context")
    pair_ids = [tuple(sorted((a, b))) for a, b in zip(pairs.acc_a, pairs.acc_b, strict=True)]
    labels = set(pairs.acc_a) | set(pairs.acc_b)
    values = pairs[["tm_avg", "tm_norm_chain1", "tm_norm_chain2"]]
    if (
        not np.isfinite(values).all().all()
        or not ((values >= 0) & (values <= 1)).all().all()
        or not np.allclose(
            pairs.tm_avg, (pairs.tm_norm_chain1 + pairs.tm_norm_chain2) / 2, atol=1e-7
        )
        or len(set(pair_ids)) != len(pair_ids)
        or pairs.acc_a.eq(pairs.acc_b).any()
        or not labels.issubset(alignment)
    ):
        raise ValueError("Invalid structural pair table")
    # Ungapped domain lengths for every aligned member, scored or not.
    domain_lengths = {name: len(sequence) for name, sequence in alignment.items()}
    return dict(tree=tree, distances=distances, pairs=pairs, domain_lengths=domain_lengths), dict(
        alignment_n=len(alignment), tree_n=len(leaves), tm_pairs_n=len(pairs)
    )
