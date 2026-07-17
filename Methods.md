# Methods

## Input data

We started from the 16,500 *Aspergillus* orthogroups produced by NovelTree (Arcadia Science) over the curated proteome catalogue at `s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/` (snapshot 2026-04-20). For each orthogroup we used: (i) the **OrthoFinder per-OG FASTA** (`orthofinder/mcl/species_tree_og_fas/{OG}.fa` or `gene_tree_og_fas/{OG}.fa` — full, unaligned, untrimmed UniProt chains) as the canonical sequence source for domain slicing and HMM operations; (ii) the WITCH-aligned MSA (`alignments/original/{OG}_witch.fa`) as input to NovelTree's tree builders and to our whole-protein peripherality analyses; and (iii) the two gene-family trees (sequence-divergence and time-calibrated). The full chains are used for slicing because TED's `env_from`/`env_to` coordinates are in full-chain space; WITCH-aligned sequences are not (WITCH discards insertion-only columns per-protein), and slicing those with TED coordinates produces silently-wrong residues. Per-protein structural models were obtained from AlphaFoldDB (`alphafold-v6-aspergillus-structures` S3 bucket; AlphaFold2 models, Jumper et al. 2021) indexed by UniProt accession. Domain-level annotations were drawn from TED v1 (the 214-million chain-segmentation release; `ted_214m_per_chain_segmentation.tsv.gz`, 697,667 *Aspergillus* accessions in the lookup pickle). Pfam-A 38.0 (27,481 families) served as a fallback for orthogroups TED did not cover.

*Justification*: NovelTree provides paralog-aware orthogroup definitions and pre-aligned per-family MSAs, removing two sources of upstream noise. TED's structure-derived domain boundaries preserve fold integrity that Pfam alone often fragments; combining both gives near-complete coverage of the fungal corpus.

## Domain identification (`domain_splitting`)

For each orthogroup we:

1. **Collected TED hits** at consensus levels `high` and `med` only (other levels were discarded). Multi-segment domains were collapsed into a single (start, end) span. Within-protein overlapping hits were resolved by `keep_larger` with a **reciprocal-overlap threshold of 0.5** for cross-family overlaps and a **containment threshold of 0.7** for nested hits in the same family.
2. **Clustered domain boundaries across the orthogroup** by Gaussian kernel-density estimation in fractional sequence coordinates with **bandwidth 0.04** and a peak-prominence threshold of **0.10**. Clusters were retained when they contained at least `max(0.10 · n_members, 3)` members, where `n_members` is the number of orthogroup members and the absolute floor is 3 members. Surviving clusters received provisional `putdomN` labels assigned in order of mean N-terminal position.
3. **Recovered un-annotated members by per-domain HMM projection**: `hmmbuild` produced a domain-specific HMM from the labelled sequences, and `hmmsearch` projected it back onto the orthogroup members that TED missed. Projected hits inherit the cluster label. Because projection is sequence-only, it is applied to members **with or without an AlphaFold model** (`PROJECT_TO_STRUCTURELESS`, default on; `--no-structureless-projection` restores a structure-only gate): a taxon lacking a UniProt reference proteome (hence no AFDB model — e.g. `Aspergillus-spHF37`) is otherwise dropped at this step and absent from *every* modality. Structureless members placed by projection flow into the sequence modalities (physicochemical, patristic); they carry no PDB, so PDB slicing skips them, the structural modality excludes them, and the manifest marks them `has_structure=False`.
3a. **Reconciled the consensus architecture across the orthogroup.** A secondary domain cluster was collapsed into the domain that contains it when it was simultaneously (a) a **minority** — present in `< 0.5` of the OG's members; (b) **envelope-nested** — in `≥ 0.8` of the members carrying it, its envelope was `≥ 0.8` contained within a larger domain of the same member (a sub-region, not a side-by-side domain); and (c) **low-confidence** — `≥ 0.5` of its hits were called at TED's `med` (not `high`) consensus. On collapse, a member that also carried the containing domain had the nested hit dropped; a member carrying only the nested cluster (mis-clustered) had it relabelled to the containing domain. This enforces that structurally identical members of an orthogroup receive the same domain count.
4. **Detected fold-redundant copies** among the labelled clusters by sampling up to **10 PDBs per cluster** (random sample, seed derived from `sha1(og + "0")` for per-OG reproducibility), running TM-align (`tmtools` 0.3.0) all-vs-all *between* samples, and merging two clusters into one fold group when the **median TM-score across cross-cluster pairs ≥ 0.9**. Slices shorter than **20 residues** were dropped from the comparison. Surviving copies within the merged group were labelled `domainN_copyK`.
4a. **(Optional, `--enable-subclustering`)** Detected within-cluster structural heterogeneity *before* fold-redundancy: for each cluster, we fit a Gaussian KDE (`scipy.stats.gaussian_kde`, bandwidth 0.08) to the upper-triangular within-cluster TM-score sample (10 × 9 / 2 = 45 entries) and applied `scipy.signal.find_peaks`. A cluster was declared multimodal when ≥ 2 peaks each cleared 30 % of the global KDE maximum, the peaks were ≥ 0.20 TM-score apart, and the valley between them dipped below 50 % of the lower peak's density. Multimodal clusters were split by average-linkage hierarchical clustering (`scipy.cluster.hierarchy.linkage`) on the (1 − TM) distance matrix, cut at `1 − valley_tm`. A representative per sub-cluster (highest mean within-sub-TM) was used to propagate the assignment to non-sampled members via pairwise TM-align. Sub-clusters then re-entered the fold-redundancy step described above, so any sub-cluster structurally identical to another cluster in the same orthogroup was merged into it — implicit reassignment of structurally-misclassified members without a special-case rule.
5. **Length-filtered the manifest** with a per-domain inclusion window of `mean ± (2.0·SD + 5 aa)` (when N ≥ 10) or `median ± (2.0·MAD·1.4826 + 5 aa)` (when N < 10); members outside the window for any canonical domain were excluded from the "complete members" set used by downstream whole-protein outlier analysis.

Orthogroups with fewer than **3 members backed by an AlphaFold PDB** were skipped. For the small fraction of orthogroups where TED produced zero clusters (typically because no member is in the TED catalogue), the entire orthogroup was routed through a Pfam-A `hmmscan` with gathering thresholds (`--cut_ga`); resulting hits passed through the same overlap-resolution → clustering → projection pipeline. This Pfam fallback is OG-wide, never invoked when TED produced any clusters, and never runs per-member inside an otherwise-clean orthogroup.

*Justification*: TED is the highest-quality structural-domain catalogue for AlphaFold sequences, so it is the primary path. The 0.5 / 0.7 overlap-vs-containment split prevents over-merging unrelated domains while collapsing genuine nested hits. The consensus-architecture reconciliation (step 3a) addresses a different failure mode: TED parses each AlphaFold model independently and sometimes over-splits one (bilobed / discontiguous) domain into two interleaved domains in a low-confidence minority of an orthogroup's members, while the high-confidence majority keeps it as a single domain — yielding inconsistent domain counts across structurally identical members. (Empirically on OG0004809: 11 of 77 members carried a nested second domain whose segments interleave with the first's and fill its gaps; the affected members are structurally indistinguishable from the single-domain members at ≈0.99 TM, and the split correlates with TED `med` rather than `high` confidence.) Because an over-split and a genuine inserted domain are *geometrically* indistinguishable (both nested), the reconciliation is gated on all three of minority + nested + low-confidence: a real multi-domain family is not a minority, real adjacent domains are not nested, and a real inserted domain TED is confident about is not low-confidence — so each guard protects a genuine architecture while the conjunction catches the artifact. KDE clustering aligns boundary calls across paralogs that would otherwise fragment into per-member ranges. HMM projection propagates the high-confidence TED-derived labels onto members TED missed individually, rather than mixing in lower-quality Pfam hits inside an otherwise-clean orthogroup. The fold-redundancy step is **sampled, not exhaustive**: at N up to ~1000 members per cluster, all-vs-all TM-align here would dominate the per-OG runtime without adding information; 10 samples per cluster gives 100 cross-cluster comparisons (45 within-cluster) whose median is robust to a single failed alignment, and is enough to detect within-cluster bimodality via KDE, and the 0.9 TM-score threshold is the published cutoff above which two domains are considered the same fold (Xu and Zhang 2010).

### Default: fold-CATH structural domain identification (`domain_method=foldseek_cath`)

The **default** domain-definition method (the TED path above is now the opt-in alternative,
`--domain-method per_protein` / `--config domain_method=per_protein`). It defines domains **purely
by structural search against CATH**, on structured members only, and emits the **same manifest
/ per-domain FASTA / sliced-PDB artifacts** as the TED path, so all downstream modalities are
unchanged. Ported from a standalone proof-of-principle (`2026-aspergillus-domain-splitting`).

For each orthogroup we:

1. **Searched every member's AlphaFold structure against CATH50** with `foldseek easy-search`
   (3Di structural alignment; CATH domains clustered at 50 % sequence identity, ~195k targets).
   Each hit resolves to a CATH `C.A.T.H` superfamily code (`af_*` targets carry it in the
   header; classic CATH domain ids map via `cath-domain-list.txt`).
2. **Tiled hits into non-overlapping segments per protein** by greedy trim-or-reject: drop hits
   `< 40 aa`; rank by `bits`; enforce a **target-coverage gate** (a segment must cover
   `≥ 0.75` of its reference CATH domain, checked pre- and post-trim); on collision, **reject**
   an overlap `> 30 aa` against any painted segment, otherwise **trim** the ends. (`min_hit_length`
   `> max_overlap` guarantees trimming never has to split a hit.) Mean pLDDT `< 60` flags a
   protein `low_confidence`.
3. **Subtyped within each CATH-H** superfamily, because a broad superfamily can contain
   structurally distinct domains: excise each segment to a mini-PDB, run `foldseek` all-vs-all,
   build a distance matrix from `1 − max(TMᵢⱼ, TMⱼᵢ)` (foldseek `alntmscore`, **clamped to
   `[0, 1]`** — it overshoots 1.0 by a few thousandths on near-identical hits, which would
   otherwise inject negative distances), and cluster by **average-linkage** hierarchical
   clustering cut at **TM ≥ 0.5**. Subtypes are labelled `H.1, H.2, …` by size.
4. **Mapped subtypes to the pipeline's domain labels.** Each distinct `struct_subtype` becomes
   an ordinal `domainN` ranked by total span across the orthogroup (largest = `domain1`); a
   protein with two segments of the same subtype (tandem) gets `domainN_copyK`. The CATH `cath`
   (H) and `struct_subtype` codes are retained as provenance columns in the manifest, with
   `source = foldseek_cath`.

**`--supersplit` (ON by default).** CATH's homologous superfamily is *fold-level*, and the structural
subtyping can chain two genuinely-distinct-but-homologous domains into one `struct_subtype`
(e.g. a DEAD-box helicase's two RecA-like lobes). The tell is a subtype whose segments **recur
within a single protein**. With `--supersplit`, such a subtype is split into `k` (= max
segments per protein) positional/structural **slots**, each becoming its own `domainN` (so the
two lobes become `domain1`/`domain2`, not `domainN_copyK` pooled as one). Slots are seeded from
the proteins that carry all `k` segments (ordered N→C), and **every** segment — including
proteins with only some of the `k` — is assigned to a slot by TM-score to the slot's structural
references (optimal one-per-protein matching), so a lone domain is placed by **structure, not
chain position**. A segment that fails to *prefer* one slot — the gap between its best and
second-best slot TM is below `ambig_margin` (default 0.10) — is flagged **`ambiguous`** (a
genuine near-tie; the absolute similarity to the second slot is deliberately not used, since
folds within a superfamily are broadly similar). Ambiguous segments are recorded in the manifest
for visibility but **excluded from all scored artifacts** (per-domain FASTAs, sliced PDBs,
complete-members) so they never enter any outlier baseline (median / MAD / PCA / IsolationForest).
Over-*long* segments are handled separately by the per-domain length window (above), not this flag.
Supersplit resolves lobe-pooling; it does *not* fix an orthogroup that lumps two families under
one broad CATH superfamily, nor inconsistent tiling extents.

**Structured-only.** Members without an AlphaFold model are *not* projected in this mode (unlike
the TED path's `PROJECT_TO_STRUCTURELESS`); they are counted and logged, but excluded from all
modalities. Orthogroups with `< 3` structured members are skipped.

*Justification*: where the TED path decides boundaries bottom-up per protein and then
reconciles, fold-CATH assigns a **fold-classified identity** to each domain, so the cross-member
"same domain" grouping is structural (a CATH superfamily + structural subtype) rather than
positional. The target-coverage and overlap gates keep segments to genuine, near-complete CATH
domains; average-linkage resists both the chaining (single-linkage) and shattering
(complete-linkage) failure modes on the structural continuum within a large superfamily. This
is a proof-of-principle at the scale of hundreds of OGs — it runs one foldseek search per OG;
a corpus-scale design would search all structures against CATH50 once and partition hits by OG.

## Per-domain outlier modalities

For each `(orthogroup, domain)` we computed three independent modalities at per-`(orthogroup, domain, accession)` granularity. All three return a MAD-based z-score with the matrix diagonal excluded from row-wise means and medians, and treat peripherality as **directional** — only the upper tail (high z) is tested.

### 1. Physicochemical peripherality (`domain_properties`)

Each domain is described by physicochemical features drawn from **two data sources**, both strictly at the **domain** level (the whole-protein structure is *not* used here — that is the separate `full`-mode whole-protein modality, below):

- **Domain sequence** — the length-filtered per-domain amino-acid sequence (the sliced-domain region as sequence). BioPython `Bio.SeqUtils.ProtParam.ProteinAnalysis` descriptors plus three added composition features.
- **Domain structure** — the member's **whole-protein AlphaFold model**, with solvent accessibility (`Bio.PDB.SASA.ShrakeRupley`) computed **in full-protein context** and then **restricted to the domain's residue range** (from the splitting manifest, full-chain numbering). This is deliberate: running SASA on a domain sliced out in isolation would treat its inter-domain interface — buried in the intact protein — as solvent-exposed and would miss cross-domain salt bridges. Computing exposure on the full model and subsetting to the domain fixes that at the source (a residue buried by neighbouring domains correctly reads ~0 exposure; salt bridges count any ion pair with ≥1 partner in the domain). A residue is "surface" when its full-context relative SASA (residue SASA ÷ Tien et al. 2013 maximum for that residue type) ≥ 0.25. These features are computed only when the model is available; on a run built without structures they are absent and the detector falls back to the sequence features.

The complete feature inventory and the data source for each:

| Feature | Source | In detector | Notes |
|---|---|---|---|
| `aromaticity` | domain sequence | ✅ | |
| `charge_at_pH_7` | domain sequence | ✅ | net charge at neutral pH |
| `isoelectric_point` | domain sequence | ✅ (down-weighted) | collinear with charge |
| `gravy_kyte_doolittle` | domain sequence | ✅ | mean hydropathy |
| `instability_index` | domain sequence | ✅ (down-weighted) | weak Guruprasad heuristic |
| `flexibility_mean` | domain sequence | ✅ (down-weighted) | weak Vihinen heuristic |
| `molar_ext_coeff_reduced` | domain sequence | ✅ (down-weighted) | collinear with aromaticity |
| `acid_charge_shift` | domain sequence | ✅ | charge(pH 3) − charge(pH 7): acid-range titration |
| `cys_fraction` | domain sequence | ✅ | cysteine content (disulfide proxy) |
| `glyc_sequon_density` | domain sequence | ✅ | N-glycosylation sequons N-X-[S/T] (X≠P) per 100 aa |
| `surface_charge_at_pH7` | domain structure | ✅ (if PDB) | net charge over SASA-exposed residues |
| `surface_gravy` | domain structure | ✅ (if PDB) | mean hydropathy over exposed residues |
| `frac_charged_surface` | domain structure | ✅ (if PDB) | charged fraction of exposed residues |
| `n_salt_bridges_per100` | domain structure | ✅ (if PDB) | Asp/Glu↔Lys/Arg/His ion pairs ≤ 4 Å, per 100 residues |
| `molecular_weight` | domain sequence | ✖ persisted only | dominated by length (already filtered) |
| `helix_fraction`, `sheet_fraction` | domain sequence | ✖ persisted only | ProtParam predictions, not measurements |

Sequences shorter than **10 amino acids** were dropped (`ProtParam` is unreliable below this); cleaned sequences had non-standard residues (X, B, Z, U, O, J) and gap characters removed.

**Outlier detection** uses every feature marked ✅ above — the original 7 plus the three added sequence features (10 in total), plus the four structure features when the sliced PDB was available (up to 14). Features were standardised (`StandardScaler`). To de-bias the composite — the original set effectively collapses to ~3–4 independent axes (`isoelectric_point`≈`charge_at_pH_7`; `molar_ext_coeff_reduced`≈`aromaticity`) and two weak heuristics — per-feature weights (`FEATURE_WEIGHTS`, 0.5 for the four annotated features above, 1.0 otherwise) scale each column's variance (as √weight on the standardised matrix) **for the PCA + IsolationForest detection only**; the reported per-feature z drivers stay unweighted. Structure-feature columns that are entirely NaN (a no-PDB run) are dropped, and partial NaNs (a member whose sliced PDB was missing) are median-imputed so that member is still scored on the remaining features. The weighted, standardised matrix was passed through PCA, retaining the leading components needed to reach **90% cumulative variance** (clamped to `[1, min(10, N−1, P)]`). IsolationForest with `n_estimators=200`, `contamination="auto"`, `random_state=0` produced a per-protein anomaly score; the **outlier flag was `score > median + 3.5 · 1.4826 · MAD`**, i.e. a MAD-z threshold of 3.5. A Mahalanobis distance in PC space was reported alongside as an informational reference (χ² quantile, α = 0.01) but **not used for flagging**. Per-protein peripherality z-scores (`physchem_peripherality_z`) were computed by aggregating across a protein's domains with `max`.

**Per-feature explainers** ("drivers" in the output schema) were called out separately when their standardised value exceeded **|z| ≥ 2.0** (two-sided; `DRIVER_Z_THRESHOLD`). This is a different concept from the outlier flag itself: an outlier at composite z = 4 may have three or four individual features at z = 2 each, all contributing.

Orthogroups with fewer than **10 length-filtered members** (`MIN_N_FOR_OUTLIER = 10`) were skipped — below this floor PCA collapses to ≤2 PCs and IsolationForest builds trees with depth ≤2, so the scores become noise.

### 2. Patristic peripherality (`patristic_peripherality`)

A per-domain alignment was built with MAFFT 7.525 (`--auto`) and a maximum-likelihood tree with IQ-TREE 3.1.2 under the **LG substitution model** with the `-fast` option (no bootstrap; full invocation `iqtree -s ALN -m LG -nt T -pre PREFIX -redo -quiet -fast`). We computed each leaf's mean and median patristic distance to every other leaf (off-diagonal only) and MAD-z-scored both within the domain. Domains with **fewer than 4 leaves** (`MIN_LEAVES_FOR_PERIPHERALITY = 4`) were not scored (z = NaN). High z indicates a leaf on a long, lonely branch.

### 3. Structural peripherality (`structural_peripherality`)

**All-vs-all (no sampling)** TM-align (`tmtools` 0.3.0) over the sliced domain PDBs produced a symmetric TM-score matrix; the **per-row mean off-diagonal TM-score (computed over length-matched neighbours only) was MAD-z-scored** across the length-matched subset of the domain. We used the symmetric `0.5 · (tm_norm_chain1 + tm_norm_chain2)` definition. Domains with **fewer than 4 length-matched members** (`MIN_MEMBERS = 4`) were not scored. **Length-outlier exclusion**: sequences whose ungapped domain length sits outside `mean ± (2·SD + 5 aa)` are dropped from both the MAD-z baseline AND from receiving a z-score (mirrors the hard length filter in `domain_properties`). TM-align is strongly length-sensitive, so without this step a size outlier would (a) score low against the bulk regardless of fold similarity and (b) drag the bulk's baseline mean down. Excluded rows carry `length_filtered=True` in the per-OG CSV and are silently excluded from `is_structural_outlier`. The all-vs-all pair CSV is unchanged — per-pair analyses still see every pair (with `outlier_a` / `outlier_b` flags on length-outlier pairs).

*Justification*: the three signals are deliberately independent — physicochemistry is sequence-content-only, patristic peripherality is phylogenetic-tree-only, structural peripherality is 3D-fold-only. Agreement across modalities is more informative than any single modality because each can be misled by orthogonal artefacts (low-complexity regions inflate physchem peripherality but not structural; alignment errors inflate patristic but not physchem). Structural peripherality is **exhaustive** (no sampling, unlike fold-redundancy detection above) because the z-score is the per-row mean of the OFF-diagonal — sampling here would directly degrade the statistic.

### Domain-vs-protein tree discordance (`domain_rf`)

For each `(orthogroup, domain)` we also computed the **normalised Robinson–Foulds distance** between the domain tree (from § 2 above) and the parent orthogroup's full-protein NovelTree tree (preferring the `_iqt`-built reference where multiple methods existed). RF was computed on the common leaf set with `unrooted_trees=True`; `norm_rf = rf / max_rf` where `max_rf` is the maximum possible RF for that common set. RF discordance is reported as a side table (`rf_top.csv`, flagged at **`norm_rf ≥ 0.5`** by `DEFAULT_RF_THRESHOLD`) rather than joined into the per-protein cross-modality view because it is a per-domain (not per-protein) signal.

## MSA complexity / alignment difficulty (`msa_complexity`)

For each orthogroup we scored the **whole-OG NovelTree MSA** (the same alignment the tree builders consume, MIN_SEQS = 4 sequences required) into a one-row summary of alignment-difficulty metrics: per-column **Shannon entropy** over the 20 standard residues **normalised by `ln 20`** (mean/median/std, plus conserved- and hypervariable-column fractions at normalised-entropy 0.2 / 0.8), per-column and overall **gap fraction**, the **coefficient of variation of ungapped sequence length** (`length_cv`), and **sampled pairwise percent identity** (all-vs-all when the pair count is ≤ 200, otherwise a random sample **capped at 200 pairs, seed 0**; identity computed over columns where both sequences carry a standard residue).

Four of these raw components — mean normalised entropy, overall gap fraction, `length_cv`, and `1 − mean pairwise identity` — are rolled into a single **`composite_difficulty`** score (higher = harder). The composite is **corpus-relative**: `length_cv` is **min-max scaled** and the composite is a **weight-normalised mean** of the four components, then **z-scored (`composite_zscore`) across the whole run**. Because both the min-max scaling and the z-score depend on the full set of OGs, the composite is computed **at aggregate time, not per-OG** — the per-OG step emits only the raw components.

This step is a **covariate, not a modality**: an outlier that sits in a hypervariable / gappy alignment is more likely an alignment artifact, so `triage_outliers` joins the per-OG `composite_zscore` onto the cross-modality table and flags **`in_high_difficulty_alignment`** (`composite_zscore ≥ 1.0` by default) to contextualise calls **without** counting it toward `n_modalities_flagging`. The source notebook's optional **Pythia phylogenetic-difficulty** component (needs `pypythia` + `raxml-ng`) was evaluated and intentionally **not** included — out of scope for the shipped step.

## Per-OG structural alignment and the 3D domain viewer (`og_structural_alignment`)

To *visualise* the cross-member domain structure — the 3D counterpart to the "same domain across proteins" grouping established at splitting — every structured member of an orthogroup is superposed into a common frame with TM-align (`tmtools`). This runs in **both** modes (it needs only structures, not the whole-protein tier) and writes two artifacts: a transforms JSON (per-member 4×4 matrices, TM-to-reference, mean pLDDT, domain spans) that drives the interactive 3D viewer, and a tar.gz of the pre-superposed PDBs plus a `view.pml` for PyMOL.

Two superpositions are computed:

1. **Whole-protein** — each member's full chain is fit onto the **OG medoid** (highest mean whole-protein TM from the `tm_scores` table when present; otherwise the median-length member). This is a global optimum over the entire chain, so when members differ in domain content (a single-domain protein vs a two-domain one) the fit is a rigid-body **compromise** — the domain of interest can drift and accessory domains scatter.

2. **Focal-domain-centred** (fixes the scatter) — for every base domain carried by **> 3 members**, each carrier's focal-domain Cα is fit onto a **domain-specific reference** (the median-length carrier of that domain), and the resulting transform is applied to the member's **whole chain**. Because only the focal domain's coordinates drive the fit, every member's copy of that domain co-aligns regardless of what else is in the chain; the accessory domains then fan out honestly around a crisply-aligned focal domain (a member with a tandem copy contributes its longest segment). These per-domain transforms and the reference/abundance per domain are stored alongside the whole-protein transform.

The candidate brief's embedded 3D viewer consumes the **focal-domain** transform for the domain being scoped whenever it is available (falling back to the whole-protein frame otherwise), with a "domain only" toggle that collapses each chain to just the focal domain for a clean overlay. This is the direct visual readout of the equivalence the fold-CATH subtyping establishes: the same domain, from many proteins, laid on top of itself.

## Cross-modality integration and FDR control (`triage_outliers`)

We outer-joined the three per-`(OG, domain, accession)` modality tables (collapsing structural `domainN_copyK` rows to their base `domainN` label by `max`-aggregating z and OR-ing the flags) and computed two complementary flagging schemes:

### Significance is determined two ways

| Scheme | Per-modality rule | Per-row summary | Threshold |
|---|---|---|---|
| **Z-threshold** | `z ≥ 3.5` (one-sided upper tail) | `n_modalities_flagging ∈ {0,1,2,3}` | `DEFAULT_PHYSCHEM_Z_THRESHOLD = DEFAULT_PATRISTIC_Z_THRESHOLD = DEFAULT_STRUCTURAL_Z_THRESHOLD = 3.5` |
| **FDR-controlled (BH)** | `q ≤ 0.05` after Benjamini–Hochberg within the modality | `n_modalities_flagging_fdr ∈ {0,1,2,3}`; `min_q` is the per-row minimum across modalities | `DEFAULT_FDR_ALPHA = 0.05` (overridable via `--fdr-alpha`) |
| **Domain–protein tree discordance** (side table) | `norm_rf ≥ 0.5` | not joined into the cross-modality count | `DEFAULT_RF_THRESHOLD = 0.5` |

**P-values for the FDR step** were derived from z under the standard-normal null via `p = ½ · erfc(z/√2)` using `scipy.special.erfc` (vectorised in C). The test is **one-sided** (upper tail) because peripherality is directional. P-values were then **BH-adjusted within each modality independently** across all `(OG, domain, accession)` rows that had a finite z; NaN p-values (modalities where the domain did not meet the minimum sample size) passed through as NaN and are not counted toward `n_modalities_flagging_fdr`.

Separately, the per-OG **MSA-difficulty covariate** from `msa_complexity` is joined on (`composite_difficulty`, `composite_zscore`, and the boolean `in_high_difficulty_alignment` at `composite_zscore ≥ 1.0`). It is **contextual, not counted** toward `n_modalities_flagging` or the FDR count — it flags outliers that sit in hypervariable / gappy alignments (more likely alignment artifacts) rather than adding a modality.

A **gold-tier** candidate satisfies both schemes simultaneously (`n_modalities_flagging ≥ 2` AND `n_modalities_flagging_fdr ≥ 2`). Under approximately Gaussian per-domain noise at N ≈ 30 leaves, the z = 3.5 threshold corresponds to the top ≈ 0.05% per modality; coincident two-of-three flagging under the null is therefore improbable, and three-of-three is extremely improbable.

**Display vs statistics.** Per-modality top-500 shortlists (`DEFAULT_TOP_N = 500`, ranked by z) are written for human inspection. **All counts in the run summary use the untruncated `*_full` frames**, not the top-500 tables, so the z-threshold and FDR counts share the same denominator.

UniProt annotations (gene primary, gene synonyms, protein name, organism) were joined in via batched queries to `https://rest.uniprot.org/uniprotkb/search` (batch size 75 accessions, ≤ ~3 KB URL length) and cached at `~/.cache/aspergillus-bioutility/uniprot_genes.json` for reproducibility.

*Justification*: a fixed z-threshold is interpretable but does not account for corpus size; BH-FDR controls the family-wise discovery rate but is sensitive to the null assumption. Reporting both makes the trade-off explicit, lets reviewers refilter without re-running the pipeline, and keeps the eventual shortlist robust to either concern.

## Whole-protein modalities (`full` mode)

For each orthogroup we additionally computed:

- **All-vs-all TM-align** (no sampling) over full-length AlphaFold structures using the same symmetric TM-score definition as structural peripherality, paired with three sequence-similarity metrics extracted from the MSA columns: **column identity** (matches / columns where at least one side is a residue), **shorter-sequence identity** (matches normalised by `min(len_a, len_b)`), and **BLOSUM62-normalised** (sum of BLOSUM62 over both-residue columns, divided by the matching maximum-self score).
- **Pairwise patristic distances** against both NovelTree tree sets (original sequence-divergence and time-calibrated) and a **per-orthogroup linear regression of original on time-calibrated distance forced through the origin**. The regression requires at least **5 pairs** (`MIN_PAIRS_FOR_REGRESSION = 5`); below this the OG's slope, residual SD, and r² are reported as NaN. Within an OG, per-pair residual z-scores flag rate departures.
- **Whole-protein PCA + IsolationForest + Mahalanobis** using identical hyperparameters as the per-domain physchem step (`n_estimators=200`, `random_state=0`, MAD-z flag at 3.5, 90% PCA variance retention), restricted to the "complete members" subset defined by `domain_splitting`'s length-window filter. The feature set is held in **parity with the per-domain stage** (`_enrich_with_new_features`): NovelTree's per-orthogroup whole-protein property table (the classic ProtParam descriptors) is augmented with the same three added sequence features (`SEQUENCE_EXTRA_PROPERTIES`, computed from each full-protein sequence) and the four structure features (`STRUCTURE_PROPERTIES`) — here computed over the **whole-protein AlphaFold model** (the third data source: *full-protein structure*, as opposed to the sliced-domain PDB used per domain), again via SASA. Structure features are best-effort (NaN, then dropped/imputed, when a model is unavailable; `--no-structure` skips the fetch). The same `FEATURE_WEIGHTS` decorrelation applies, since the scoring core is shared with the domain stage; note this means the weights also down-weight the matching NovelTree columns (`isoelectric_point`, `molar_ext_coeff_reduced`, `instability_index`, `flexibility_mean`) in the whole-protein composite.

These signals act as a whole-protein sanity check for the per-domain candidates, now measuring the same chemistry (surface electrostatics, salt bridges, acid-pH titration, Cys, glycosylation) at whole-protein scale.

## Orchestration and reproducibility

The pipeline was implemented as a Snakemake 9.23.0 DAG with one rule per step and per-orthogroup fan-out. Heavy per-orthogroup artefacts (alignments, PDBs, trees, per-pair matrices) were written to `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/{run_id}/`; one-row-per-orthogroup summaries were aggregated locally and form the `rule all` targets that Snakemake tracks. Every write is atomic — content is staged to a PID + uuid-suffixed `.partial`, then `os.replace`-d into place — so a crashed worker leaves either nothing or the canonical file, never a corrupt partial. Each run is identified by a `run_id` recorded in `data/summaries/pipeline.lock`; a deterministic 12-character hash of the run-affecting fields (`config.fingerprint()`) detects configuration drift across re-runs. The same DAG also runs under a coexisting **Nextflow** orchestrator (for AWS-scale per-OG parallelization); both call the identical `lib.*.process_orthogroup` layer and produce **byte-identical** scientific output (verified by an independent from-scratch recompute — see `CHANGELOG.md`).

**Determinism.** IsolationForest uses `random_state=0`; fold-redundancy TM-align sampling uses a seed derived from `sha1(og + "0")`. IQ-TREE's `-fast` mode is non-deterministic at the per-bipartition level, which we accept (RF distances against reference trees agreed to within ~1 % across independent re-runs of validation orthogroup OG0002186). Code, configuration, and the exact `run_id` for every figure in this paper are available at <https://github.com/Arcadia-Science/2026-aspergillus-bioutility>.

## Summary: thresholds, cutoffs, and minimum sample sizes

| Parameter | Value | Where used |
|---|---|---|
| **Significance — outlier flags** | | |
| Per-modality z threshold (one-sided) | **3.5** | physchem, patristic, structural peripherality |
| Per-modality FDR target (BH q) | **0.05** | cross-modality FDR flagging |
| Domain–protein RF discordance | **`norm_rf ≥ 0.5`** | RF side table |
| MSA-difficulty covariate (`in_high_difficulty_alignment`) | **`composite_zscore ≥ 1.0`** | triage covariate (contextual, not a modality) |
| Per-feature explainer ("driver") z | `|z| ≥ 2.0` (two-sided) | physchem driver column (not flag) |
| Mahalanobis χ² quantile (informational) | **α = 0.01** | physchem reference column (not flag) |
| **Per-domain physchem internal** | | |
| PCA cumulative-variance retention | **90 %** (K_PCS clamped `[2, min(10, N−1, P)]`) | PCA dimensionality |
| IsolationForest `n_estimators` | **200** | per-protein anomaly score |
| MAD-z multiplier for flag | **3.5** (× 1.4826) | physchem outlier flag |
| **Domain identification** | | |
| TED consensus levels accepted | `high`, `med` | TED filtering |
| TED multi-segment policy | `collapse` | TED hit normalisation |
| Cross-family overlap threshold | **0.5** (reciprocal) | overlap resolution |
| Same-family containment threshold | **0.7** | nested-hit resolution |
| Consensus-reconcile minority fraction | **0.5** | collapse only a minority secondary cluster |
| Consensus-reconcile nesting threshold | **0.8** envelope, in **0.8** of members | identify an over-split (nested) secondary cluster |
| Consensus-reconcile low-confidence fraction | **0.5** TED `med` | restrict collapse to low-confidence splits |
| KDE bandwidth (fractional coords) | **0.04** | boundary clustering |
| KDE peak prominence | **0.10** | boundary clustering |
| Cluster retention | **`max(0.10·n_members, 3)`** members | cluster filter |
| Fold-redundancy TM-score | **median ≥ 0.9** | cluster merge |
| Fold-redundancy sample size | **10 PDBs / cluster** (seed `sha1(og + "0")`) | sampled, not exhaustive |
| **Within-cluster subclustering (opt-in)** | | |
| KDE bandwidth (within-cluster TM) | **0.08** | gaussian_kde `bw_method` |
| Peak height (min, fraction of max KDE density) | **0.30** | reject KDE noise |
| Peak-pair separation (TM units) | **0.20** | adjacent peaks must be well-resolved |
| Valley drop (min, relative to lower peak) | **0.50** | modes must be separated, not a wobble |
| Min samples for KDE | **6** within-cluster TM pairs | below this we don't attempt detection |
| Hierarchical-clustering cut height | **1 − valley_tm** | scipy.cluster.hierarchy.fcluster, average linkage |
| TM-align minimum slice length | **20 residues** | fold-redundancy pair filter |
| Length-window inclusion | `mean ± (2·SD + 5 aa)` (N ≥ 10) or `median ± (2·MAD·1.4826 + 5 aa)` (N < 10) | physchem / structural |
| Pfam-A search | `hmmscan --cut_ga` | TED-blind OG fallback only |
| **Domain identification — fold-CATH** (`domain_method=foldseek_cath`) | | |
| Structural search | `foldseek easy-search` vs CATH50 | hit generation |
| Minimum painted segment | **≥ 40 aa** (`min_hit_length`) | greedy tiling |
| Trim-vs-reject overlap | **≤ 30 aa trim, > 30 aa reject** (`max_overlap`) | greedy tiling |
| Target-coverage gate | **≥ 0.75** of the reference CATH domain (`min_target_coverage`) | greedy tiling |
| Low-confidence protein flag | mean pLDDT **< 60** (`min_plddt`) | per-protein flag |
| `alntmscore` clamp | **`[0, 1]`** | subtyping distance |
| Structural-subtype cut | **TM ≥ 0.5**, average-linkage (`tm_threshold`) | subtyping within a CATH-H |
| Supersplit ambiguity margin | best − 2nd slot TM **< 0.10** (`ambig_margin`) → `ambiguous`, excluded | `--supersplit` |
| **Per-OG structural alignment** (`og_structural_alignment`) | | |
| Whole-protein reference | OG medoid (max mean TM from `tm_scores`; else median-length member) | superposition frame |
| Focal-domain abundance gate | **> 3 carriers** (`MIN_DOMAIN_ABUNDANCE = 4`) | per-domain fit |
| Focal-domain reference | median-length carrier of that domain | per-domain fit frame |
| Focal-domain minimum slice | **≥ 20 residues** (`MIN_DOMAIN_RESIDUES`) | per-domain fit |
| **Minimum sample sizes** | | |
| OG eligibility (PDB-having members) | **≥ 3** (`MIN_MEMBERS_WITH_STRUCTURE = 3`) | all per-OG analyses |
| Physchem outlier detection | **≥ 10** length-filtered (`MIN_N_FOR_OUTLIER = 10`) | per-domain physchem |
| Patristic peripherality | **≥ 4 leaves** (`MIN_LEAVES_FOR_PERIPHERALITY = 4`) | per-domain patristic |
| Structural peripherality | **≥ 4 members** (`MIN_MEMBERS = 4`) | per-domain structural |
| Per-OG patristic regression | **≥ 5 pairs** (`MIN_PAIRS_FOR_REGRESSION = 5`) | whole-protein patristic |
| Minimum AA per sequence (ProtParam) | **10 aa** (`MIN_LENGTH = 10`) | physchem feature computation |
| Top-N display shortlist | **500 per modality** (`DEFAULT_TOP_N = 500`) | display only; not used for counts |

## Software versions

Python 3.12.0. Versions below were captured at time of writing; the conda environment (`envs/dev.yml`) does not pin these libraries, so an updated environment may resolve newer compatible releases. MAFFT 7.525 (`--auto`); IQ-TREE 3.1.2 (model LG, `-fast`, no bootstrap); HMMER 3.4 (`hmmscan --cut_ga`, `hmmbuild`, `hmmpress`, `hmmsearch`); `tmtools` 0.3.0 (Python bindings for TM-align); **foldseek 10.941cd33** (pinned in `envs/dev.yml`; `easy-search` vs CATH50, used only by the `foldseek_cath` domain method). BioPython 1.87 (`Bio.SeqUtils.ProtParam.ProteinAnalysis`, `Bio.Align.substitution_matrices.BLOSUM62`); scikit-learn 1.8.0 (`PCA`, `IsolationForest(n_estimators=200, contamination="auto", random_state=0)`, `StandardScaler`); SciPy 1.17.1 (`scipy.special.erfc` for FDR p-values, `scipy.stats.chi2.ppf` for the Mahalanobis informational reference, `scipy.stats.gaussian_kde` for KDE clustering); NumPy 2.3.5; pandas 3.0.2; ete3 3.1.3 (`robinson_foulds` for RF computation); fsspec / s3fs 2026.4.0; boto3 1.42.96; Snakemake 9.23.0.

Reference databases: TED v1 (214M chain-segmentation release; 697,667 *Aspergillus* accessions in the lookup pickle); Pfam-A 38.0 (27,481 families; HMM index built with HMMER 3.3, run with HMMER 3.4 — backward-compatible); CATH50 (foldseek `databases CATH50`, ~195k structural domain representatives; used only by the `foldseek_cath` domain method — see `data/reference/README.md`); NovelTree run snapshot `output_2026_04_20`.
