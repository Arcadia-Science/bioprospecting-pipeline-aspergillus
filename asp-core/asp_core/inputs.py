"""Locate upstream inputs from a run's saved configuration using shared inventories."""

from __future__ import annotations


def model_uris(store, config, accession):
    afdb = config["afdb"]
    root = f"s3://{afdb['bucket']}/{afdb['structures_prefix'].strip('/')}"
    return [
        f"{root}/{relative}" for relative in store.files_by_stem(root, ".pdb").get(accession, ())
    ]


def full_model(store, config, accession):
    """A verified model path; ambiguous nonidentical models require explicit resolution."""
    models = [store.get(uri) for uri in model_uris(store, config, accession)]
    if not models:
        return None
    if len({record["sha256"] for _, record in models}) > 1:
        raise ValueError(f"Multiple different full-length models for {accession}")
    return models[0][0]
