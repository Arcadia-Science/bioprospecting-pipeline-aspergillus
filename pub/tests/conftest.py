from __future__ import annotations
import csv
import json

import pytest
import yaml
from asp_core.artifacts import sha256


@pytest.fixture
def cohort(tmp_path):
    paths = {}

    def text(name, value):
        paths[name] = tmp_path / name
        paths[name].write_text(value)

    def rows(name, values, delimiter=","):
        paths[name] = tmp_path / name
        with paths[name].open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(values[0]), delimiter=delimiter)
            writer.writeheader()
            writer.writerows(values)

    families = [{"orthogroup": f"OG{i}", "num_spp": "2", "total_copy_num": "4"} for i in range(5)]
    rows("families", families)
    rows("gene_core", families[:2])
    rows("species_core", families[1:4])  # overlap must not be counted twice
    rows("samples", [{"species": x} for x in ["a", "b"]])
    rows("excluded", [{"orthogroup": "OG0", "members": "8"}], "\t")
    text("submitted", "OG1\nOG2\nOG3\n")
    rows(
        "domains",
        [
            {"orthogroup": "OG1", "gate_open": "True", "max_domain_members": "3", "status": "ok"},
            {"orthogroup": "OG2", "gate_open": "False", "max_domain_members": "2", "status": "ok"},
            {
                "orthogroup": "OG3",
                "gate_open": "False",
                "max_domain_members": "0",
                "status": "skip(too_few_structures)",
            },
        ],
    )
    rows("stage", [{"orthogroup": "OG1", "status": "ok", "skipped": "False"}])
    saved = {
        "run": {"gating": {"min_domain_members": 3, "max_og_members": 7}},
        "noveltree": {
            k: "s3://nt/run/input"
            for k in ["msa_prefix", "tree_prefix", "properties_prefix", "species_tree_uri"]
        },
    }
    saved["noveltree"]["og_fasta_prefixes"] = ["s3://nt/run/fasta"]
    text("pipeline_config", yaml.safe_dump(saved))
    text("pipeline_commit", "abc\n")
    text("exit_code", "0\n")
    text("supervisor", json.dumps({"stage": "run", "status": "completed"}))
    text(
        "run_validation",
        json.dumps(
            {
                "run_id": "run",
                "verified": True,
                "requested": 3,
                "gate_passed": 1,
                "gate_excluded": 2,
            }
        ),
    )
    text(
        "run_manifest",
        json.dumps(
            {
                "run_id": "run",
                "og_count": 3,
                "commit": "abc",
                "code_changes": False,
                "sha256": {
                    filename: sha256(paths[name])
                    for name, filename in {
                        "submitted": "ogs.txt",
                        "excluded": "excluded_ogs.tsv",
                        "pipeline_config": "pipeline.yaml",
                        "pipeline_commit": "git-commit.txt",
                    }.items()
                },
            }
        ),
    )
    config = {
        "noveltree_root": "s3://nt/run",
        "bioprospecting_root": "s3://bp/run",
        "expected_pipeline_commit": "abc",
        "summary_tables": {"stage": "stage.csv"},
    }
    return config, paths
