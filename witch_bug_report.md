# WITCH-trimming bug report

**Date**: 2026-06-22
**Severity**: High (silent data corruption affecting ≥2 of 5 per-OG domain analyses for some proteins)
**Status**: **Fixed 2026-06-22.** The domain-FASTA slicer no longer sources sequences from the WITCH MSA — it now reads each OG's untrimmed OrthoFinder per-OG FASTA (configured under `noveltree.og_fasta_prefixes` in `pipeline.yaml`). See `CHANGELOG.md` (2026-06-22 entry) for the implementation, and `lib/domain_splitting.process_orthogroup` for the new sequence source. This document is retained as a retrospective.

---

## TL;DR

`lib/domain_splitting.write_domain_fastas` (and twin `project_missing_members` write site) slices per-domain FASTAs with this pattern:

```python
seqs = degap_msa_to_fasta(msa_uri, ungapped)    # ungapped WITCH-aligned sequence
...
seq = seqs.get(acc)
start, end = int(row["env_from"]), int(row["env_to"])    # TED full-chain coords
sub = seq[start - 1 : end]                                # ← MISMATCH
```

The two coordinate systems are not compatible:

- `seq` is the **WITCH-aligned ungapped sequence** — only residues that aligned to the orthogroup-backbone HMM, with insertions removed.
- `start`, `end` are **TED coordinates in the full AlphaFold chain** — the whole UniProt protein.

For any protein where WITCH trimmed material (~1.8% of test10's 1,986 proteins overall, **25% of OG0000220 alone**), this slicing produces:

| TED range vs. WITCH length | Result | Symptom |
|---|---|---|
| `env_from > len(seq)` | empty string | protein **silently dropped** from the domain FASTA |
| `env_to > len(seq) ≥ env_from` | truncated tail of trimmed seq | FASTA contains **wrong residues with wrong length** |
| `env_to ≤ len(seq)` (no WITCH trimming, or domain is in N-terminal region) | correct slice | ✓ |

There is no warning logged in any case.

## Reproduction

Empirical confirmation on OG0000220, run_id `2026_06_test10`:

```
A0A5N7AUM7 (chain_length=818, WITCH-trimmed=391):
  domain3 (env_from=443, env_to=779, expected length 337)
    → seq[442:779] of a 391-aa string = "" (empty)
    → protein MISSING from data/.../domain_splitting/domain_fastas/OG0000220_domain3.fa  ✗

  domain2 (env_from=114, env_to=432, expected length 319)
    → seq[113:432] of a 391-aa string = 278 residues
    → header says "114-432" (319 chars expected) but FASTA contains 278 chars
    → those 278 chars are WITCH positions 114-391, which correspond to scattered,
      non-consecutive original chain positions  ✗
```

Three other heavily-trimmed proteins in the same OG (`A0A318ZFR0`, `A0A395HD72`, `A0A395I8I5`) are likewise missing from `OG0000220_domain3.fa`.

## Root cause: what WITCH does

NovelTree's `alignments/original/*_witch.fa` is the output of [WITCH](https://github.com/c5shen/WITCH), which:

1. Builds an HMM over a "backbone" subset of high-quality, full-coverage sequences.
2. For each remaining sequence, `hmmsearch`-es the protein against the backbone HMM and aligns ONLY the matching region.
3. Discards any residue that doesn't HMM-align to a backbone column ("insertion").

So WITCH's ungapped output for a protein is **the conserved core only**, not the full chain. For `A0A5N7AUM7`, WITCH kept 391 of 818 residues; the other 427 (mostly the N-terminal region — the ungapped sequence starts with `HPVRI...`, not with the expected `M...`) are insertions silently discarded by WITCH.

This is **correct behaviour for WITCH and for tree-building**; the bug is that downstream code that needs full-chain coordinates assumes the MSA ungapped sequence IS the full chain.

## Downstream impact

For each protein, two coordinate systems exist:

1. **WITCH-aligned ungapped sequence** (what `degap_msa_to_fasta` returns)
2. **Full chain** = AlphaFold structure = TED coords = manifest `start`/`end`

The pipeline mixes the two. The chart below traces every per-OG step:

| Step | Sequence source | Coord system used | Affected? | Why |
|---|---|---|---|---|
| `domain_splitting`: write `domain_fastas/OG_domainN.fa` | WITCH MSA | TED full-chain | **❌ yes** | Slicing mismatch — silently empty or wrong residues for trimmed proteins (this is the bug) |
| `domain_splitting`: write sliced PDBs (`domain_pdbs/`) | Full AlphaFold PDB | TED full-chain | ✅ no | PDB slicing reads the full structure directly; coords match |
| `domain_splitting`: fold-redundancy TM-align | Sliced PDBs | n/a (structural) | ✅ no | Uses PDB slices |
| `domain_splitting`: HMM projection (`project_missing_members`) | WITCH MSA | WITCH-relative coords for projected hits, **TED coords for surviving labels** | **❌ partly** | Projected `findomN` hits use coords in the WITCH-trimmed sequence; if those are then written to the domain FASTA via the same `seq[start-1:end]` pattern (line 1132 of `lib/domain_splitting.py`), they're at least self-consistent. But they live in the same manifest as TED rows that use chain coords. **Cross-row coordinate mixing** is possible. Needs audit. |
| `domain_properties`: per-domain physchem | reads `domain_fastas/*.fa` | n/a (operates on residues) | **❌ yes** | Reads the buggy FASTA — physchem properties computed on wrong (or missing) residues |
| `domain_rf`: MAFFT alignment + IQ-TREE tree | reads `domain_fastas/*.fa` | n/a | **❌ yes** | Alignment built from wrong residues → wrong tree |
| `patristic_peripherality` | reads domain tree from `domain_rf` | n/a | **❌ yes** | Inherits the wrong tree → MAD-z scored from wrong patristic distances |
| `structural_peripherality` | sliced PDBs (full chain) | n/a | ✅ no | Uses PDBs, not FASTAs |
| `tm_scores` (full-protein) | Full AlphaFold PDBs | n/a | ✅ no | Uses full structure |
| `patristic_distances` (whole-protein, NovelTree trees) | NovelTree-built trees | NovelTree-internal | ✅ no | Tree is built from the same WITCH MSA throughout — internally consistent |
| `properties_outliers` (whole-protein) | NovelTree's pre-computed `aa-physical-properties/*.tsv` | NovelTree-internal | ✅ no\* | NovelTree's physchem was computed on the WITCH-aligned sequence; since every protein in the OG is similarly trimmed, the OG-level outlier comparison is apples-to-apples. **Caveat**: if a protein has a huge insertion that WITCH discards, its "whole-protein" physchem omits that region's contribution — comparable across the OG but not a true full-chain representation. |
| `triage`: cross-modality join | reads peripherality CSVs | n/a | **❌ partly** | The physchem and patristic columns are biased by the upstream bug for affected proteins; structural column is clean. The `n_modalities_flagging` count can be over- or under-reported per row depending on whether the bug pushed a borderline z above or below 3.5. |
| `figures`: per-OG architecture plot | reads `manifest` only | TED full-chain | (already fixed) | Symptom-only — text labels floated past `xlim` because `_protein_lengths` returned WITCH ungapped length. Cosmetic fix applied 2026-06-22 (max of MSA, max_end). Real fix in pending follow-up: use TED `chain_length`. |

\* Assuming NovelTree's per-protein physchem was indeed computed on the WITCH-trimmed sequence. Worth confirming with the NovelTree authors / by inspecting the column definitions in `aa-summary-stats/`.

## Quantification

In the test10 corpus (10 OGs, 1,986 proteins total):

- **35 of 1,986 (1.8%)** proteins are WITCH-trimmed (`MSA_ungapped_length < chain_length`).
- Of those, every protein with any domain spanning a chain region past its WITCH-trimmed length will be silently dropped or truncated.
- The hit rate varies wildly by OG: **OG0000220 alone has 31 of 293 manifest rows (10.6%) where `end > WITCH-trimmed length`** — these are the cases where the bug bites. The other 9 OGs in test10 may have lower rates because their proteins are more uniformly aligned.

Extrapolating to the full 473-OG run is risky without re-counting, but if OG0000220's rate is typical for multi-domain orthogroups, **expect tens to a few hundred affected proteins** at full scale. **None will be reported as errors**; they will be missing or quietly wrong in:

- `data/.../domain_splitting/domain_fastas/*.fa` (input to RF + physchem)
- `data/.../domain_properties/*_outliers.tsv`
- `data/.../domain_tree_analysis/domain_alignments/*.aln`
- `data/.../domain_tree_analysis/domain_trees/*.nwk`
- `data/.../patristic_peripherality/*.csv`
- And anything that joins these downstream (cross-modality triage).

## What is NOT affected

- **Structural peripherality** and **fold-redundancy detection** — both read sliced PDBs, which are sliced directly from the full AlphaFold structure using chain coords. The PDB slicer is correct.
- **Whole-protein TM-align** (`tm_scores`) — uses full AlphaFold PDBs.
- **Whole-protein patristic distances** (`patristic_distances`) — uses NovelTree's WITCH-aligned trees, internally consistent.
- **Outlier-flag thresholds, FDR control, triage join logic** — these are downstream of the corrupted CSVs but the *logic itself* is fine. The bug enters via wrong z-scores in the upstream tables.

## How it was fixed

The slicer no longer reads from the WITCH MSA at all. The canonical sequence source is the OrthoFinder per-OG FASTA (untrimmed full chains), configured via `noveltree.og_fasta_prefixes` in `pipeline.yaml`:

```yaml
og_fasta_prefixes:
  - s3://.../orthofinder/mcl/species_tree_og_fas/
  - s3://.../orthofinder/mcl/gene_tree_og_fas/
```

`lib/domain_splitting.process_orthogroup` now loads the per-OG FASTA once, builds `full_seqs[acc]` from the untrimmed chain, and slices with TED's full-chain `env_from`/`env_to` against that — no more coordinate-system mismatch. See `CHANGELOG.md` (2026-06-22) for the rollout notes and `lib/domain_splitting.py` for the current implementation.

---

**Diagnosed by**: 2026-06-22 audit triggered by floating-text bug in the architecture plot for OG0000220, which surfaced the upstream coordinate-mismatch.
**Files involved**: `pipeline_refactor/aspergillus_bioutility/lib/domain_splitting.py` (lines 598-614 and ~1132), `pipeline_refactor/aspergillus_bioutility/lib/domain_rf.py` (consumer), `pipeline_refactor/notebooks/make_figures.ipynb` cell 24 (architecture plot symptom — cosmetically fixed).
