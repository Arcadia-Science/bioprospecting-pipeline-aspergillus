# 2026-aspergillus-bioutility — Notebook Reference

This document describes each Jupyter notebook in the repository and the order in which they should be run to reproduce the analysis pipeline. Notebooks are organised into three groups:

1. **Prep / background** — data acquisition and indexing.
2. **Full-sequence / full-structure / full-tree analyses** — analyses that act on whole proteins, whole MSAs, whole structures, or whole orthogroup trees.
3. **Domain-level analyses** — analyses that act on the per-domain FASTAs, PDBs, and trees produced by the domain-splitting pipeline.

---

## Group 1 — Prep / background

### 1a. `notebooks/prep/afdb_download.ipynb`

**Purpose.** Downloads AlphaFold structures and sequences for the 90 Aspergillus proteomes from UniProt / Ensembl, verifies PDB integrity, computes per-protein and per-orthogroup pLDDT confidence metrics, and identifies Aspergillus orthologs of human query proteins via orthogroup bridging.

- **Inputs:** proteome samplesheet (TSV), UniProt UP-ID mappings, external AFDB / Zenodo resources for domain annotations.
- **Outputs:** PDB files pushed to `s3://alphafold-v6-aspergillus-structures/`, per-proteome `*_present_genes.txt` lists, pLDDT cache tables, human-ortholog bridge tables.
- **Depends on:** nothing in this repo (entry point for structural data).

---

### 1b. `notebooks/prep/recover_msa_and_pdbs.ipynb`

**Purpose.** Convenience utility that pulls the MSA (FASTA) and matching AlphaFold PDB structures for a specified orthogroup from S3, parses MSA headers to extract UniProt accessions, resolves them to UPIDs, and downloads PDBs in parallel.

- **Inputs:** S3 MSA at `s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/alignments/original/<OG>.fa`; PDBs at `s3://alphafold-v6-aspergillus-structures/alphafoldv6_structures/<UPID>/<ACC>.pdb`.
- **Outputs:** `data/orthogroup_recovery/<OG>/msa/<OG>.fa`, `data/orthogroup_recovery/<OG>/pdbs/<ACC>.pdb`, a per-OG manifest CSV, and a cached accession→UPID index.
- **Depends on:** `afdb_download.ipynb` (PDBs in S3 must exist).

---

## Group 2 — Full-sequence / structure / tree analyses

### 2a. `notebooks/full_sequence/msa_complexity.ipynb`

**Purpose.** Scores the complexity / difficulty of each NovelTree MSA by computing per-column metrics (Shannon entropy, gap fraction, ambiguity, residue richness) and aggregating them into a composite difficulty score, with optional Pythia validation.

- **Inputs:** S3 MSA directory `s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/alignments/original/`.
- **Outputs:** `msa_complexity.csv` (per-OG metrics and composite z-score), optional Pythia cache, in-notebook plots.
- **Depends on:** S3 MSAs only.

---

### 2b. `notebooks/full_sequence/patristic_distances.ipynb`

**Purpose.** Computes pairwise patristic distances between every gene pair across two NovelTree tree sets (`original` sequence-divergence trees and `time_calibrated` reconciled trees), then jointly analyses discordance by fitting per-OG regressions (original ~ time, forced through origin) to flag families and pairs with rate departures.

- **Inputs:** S3 newick sets `s3://arcadia-noveltree/.../gene_family_trees/original/` and `.../time_calibrated/` (16,524 trees each).
- **Outputs:** Per-OG patristic CSVs (`patristic_distances/*.csv.gz`, `patristic_distances_time_calibrated/*.csv.gz`), combined long tables `patristic_distances_all.csv.gz` and `patristic_distances_time_calibrated_all.csv.gz`, discordance tables (`pair_discordance.csv.gz`, `og_discordance_summary.csv`), diagnostic plots.
- **Depends on:** NovelTree gene-family trees in S3.

---

### 2c. `notebooks/full_sequence/tmscore_vs_seqid.ipynb`

**Purpose.** For each orthogroup, downloads the AlphaFold PDBs for its members, runs all-vs-all TM-align, extracts three sequence-similarity metrics from the MSA, and saves per-orthogroup CSVs and regression plots correlating structural similarity (TM-score) against sequence identity.

- **Inputs:** S3 MSAs (`.../alignments/original/`), AlphaFold PDBs (`s3://alphafold-v6-aspergillus-structures/`), and the `pdb_accessions/*_present_genes.txt` files produced by `afdb_download.ipynb`.
- **Outputs:** Per-OG `{OG}_pairs.csv` and PNG regression plots, plus a run summary CSV under `data/tm_scores/results/` and `plots/`.
- **Depends on:** `afdb_download.ipynb`.

---

### 2d. `notebooks/full_sequence/properties_outliers.ipynb`

**Purpose.** Detects physicochemical outliers among full-length proteins within each orthogroup using two methods in parallel — Mahalanobis distance in PC space and Isolation Forest with MAD thresholding — and reports their consensus. The analysis is run twice per OG (all proteins vs. domain-complete members only) to separate annotation artifacts from genuine chemical divergence.

- **Inputs:** Per-OG physicochemical property tables from `s3://arcadia-noveltree/.../protein_properties/aa-summary-stats/per-family-summaries/aa-physical-properties/`, plus complete-members lists at `data/domain_splitting/complete_members/<OG>_complete_members.tsv` (produced by the domain pipeline).
- **Outputs:** Interactive PCA scatters, Isolation Forest score histograms with MAD thresholds, per-OG consensus outlier tables, console summaries.
- **Depends on:** the upstream NovelTree physicochemical property computation, and the complete-members files from `domain_splitting.ipynb` (Group 3).

---

## Group 3 — Domain-level analyses

### 3a. `notebooks/domain/domain_splitting.ipynb`

**Purpose.** The full domain-annotation pipeline; gates everything else in this group. Annotates orthogroup proteins with domain boundaries (TED or Pfam), clusters putative domains by fold, filters redundant structures, and emits domain-split FASTA and PDB files plus complete-members lists under a consistent putdom → findom → user-facing labeling scheme.

- **Inputs:** S3 MSAs (`.../alignments/original/<OG>.fa`), S3 PDBs (`s3://alphafold-v6-aspergillus-structures/...`), TED bulk TSV or Pfam-A database (downloaded / cached locally), and `data/protein_structures/alphafold/pdb_accessions/*_present_genes.txt`.
- **Outputs:** Domain FASTAs `data/domain_splitting/domain_fastas/<OG>_domain<N>.fa`, domain PDBs `data/domain_splitting/domain_pdbs/<OG>_domain<N>.pdb`, manifest TSVs `<OG>_domains.tsv`, complete-members lists, diagnostic first-pass TSVs.
- **Depends on:** `afdb_download.ipynb` (Group 1).

---

### 3b. `notebooks/domain/domain_properties.ipynb`

**Purpose.** Batch-mode physicochemical analysis of every orthogroup's domain sequences. Computes properties (molecular weight, aromaticity, GRAVY, isoelectric point, etc.), applies per-domain length filters (mean ± 2·SD + 5 aa), runs Isolation Forest + PCA outlier detection, and reports which properties drive outlier status.

- **Inputs:** Domain FASTAs in `data/domain_splitting/domain_fastas/`.
- **Outputs:** Per-domain property TSVs, a domain-presence CSV, a combined all-domains TSV, per-domain outlier TSVs, cross-domain / multi-domain outlier tables under `data/domain_properties/`.
- **Depends on:** `domain_splitting.ipynb`.

---

### 3c. `notebooks/domain/domain_tree_rf_discordance.ipynb`

**Purpose.** Compares domain-specific phylogenetic trees against full-protein orthogroup trees to quantify topological discordance via Robinson–Foulds distance. For each (OG, domain) pair, the notebook aligns the domain sequences with MAFFT, builds a tree with IQ-TREE, computes patristic distances, and measures how the domain topology diverges from the parent OG tree.

- **Inputs:** Domain FASTAs in `data/domain_splitting/domain_fastas/`, reference full-protein OG trees from S3 (`original` set, topology only), and the per-OG physicochemical summaries written by `domain_properties.ipynb`.
- **Outputs:** Per-domain patristic distance matrices (`domain_matrices/`), long-form patristic distances (`domain_patristic/`), per-OG RF summary CSVs (`domain_vs_og_rf/`), intermediate MAFFT alignments / IQ-TREE trees.
- **Depends on:** `domain_splitting.ipynb` and `domain_properties.ipynb`, plus the NovelTree `original` trees.

---

## Order of execution

Within each numbered block below, notebooks can be run in any order (or in parallel).

1. **Prep / background — Group 1.**
   1. `afdb_download.ipynb` *(required by everything that touches structures or domains)*.
   2. `recover_msa_and_pdbs.ipynb` *(optional convenience step; not required by downstream notebooks)*.

2. **Full-sequence / structure / tree analyses — Group 2 (most of it).** These only need the NovelTree S3 outputs (plus, for 2c, the present-genes lists from 1a).
   - `msa_complexity.ipynb`
   - `patristic_distances.ipynb`
   - `tmscore_vs_seqid.ipynb` *(needs `afdb_download.ipynb`)*

3. **Domain splitting — Group 3, prerequisite for everything below.**
   - `domain_splitting.ipynb`

4. **Remaining full-sequence physicochemical analyses — Group 2 (2d).** Reads the complete-members lists written in step 3, so it runs after the domain pipeline despite acting on full proteins.
   - `properties_outliers.ipynb`

5. **Per-domain physicochemistry — Group 3.**
   - `domain_properties.ipynb`

6. **Per-domain phylogenetics — Group 3.**
   - `domain_tree_rf_discordance.ipynb` *(needs both `domain_splitting.ipynb` and `domain_properties.ipynb`)*.
