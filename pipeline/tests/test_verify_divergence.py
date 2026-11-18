"""The independent verifier must start offline and retain exact domain-copy paths."""

from __future__ import annotations
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
import verify_divergence as verifier  # noqa: E402


def test_verifier_cli_help_and_offline_copy(tmp_path):
    command = [sys.executable, str(ROOT / "scripts/verify_divergence.py")]
    help_result = subprocess.run([*command, "--help"], capture_output=True, text=True, check=True)
    assert "--aln" in help_result.stdout
    fasta = tmp_path / "sequences.fa"
    fasta.write_text(">P1\nACD\n>P2\nAAA\n>P3\nAAA\n")
    out = tmp_path / "result.json"
    subprocess.run(
        [
            *command,
            "--og",
            "OG0000001",
            "--domain",
            "domain1_copy2",
            "--accession",
            "P1",
            "--run-id",
            "test",
            "--aln",
            str(fasta),
            "--chains",
            str(fasta),
            "--span",
            "1",
            "3",
            "--emit-json",
            str(out),
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    assert json.loads(out.read_text())["domain"] == "domain1_copy2"


def test_alignment_uri_preserves_exact_copy_and_custom_templates(monkeypatch):
    monkeypatch.setattr(verifier, "DOMAIN_ALN_TEMPLATE", None)
    assert verifier.alignment_uri("runA", "OG0000001", "domain1_copy2").endswith(
        "/OG0000001_domain1_copy2.aln"
    )
    monkeypatch.setattr(verifier, "DOMAIN_ALN_TEMPLATE", "s3://custom/{run_id}/{og}_domain{n}.aln")
    assert (
        verifier.alignment_uri("runA", "OG0000001", "domain1")
        == "s3://custom/runA/OG0000001_domain1.aln"
    )
    with pytest.raises(ValueError, match="include "):
        verifier.alignment_uri("runA", "OG0000001", "domain1_copy2")
    monkeypatch.setattr(verifier, "DOMAIN_ALN_TEMPLATE", "s3://custom/{run_id}/{og}_{label}.aln")
    assert (
        verifier.alignment_uri("runA", "OG0000001", "domain1_copy2")
        == "s3://custom/runA/OG0000001_domain1_copy2.aln"
    )
