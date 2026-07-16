"""Acquisition/reference-prep CLIs (Phase 0 bootstrap).

One-per-NovelTree-species-set steps that build the reference/structure data the
analysis pipeline consumes: AFDB structures + present-genes lists, the TED domain
lookup pickle, the Pfam-A HMM database, and the CATH50 foldseek DB. Each is
idempotent/resumable so a re-run verifies wiring without re-downloading.
"""
