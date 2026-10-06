# Methods

## Input data

We started from the 16,500 *Aspergillus* orthogroups produced by NovelTree (Arcadia Science) over the curated proteome catalogue at `s3://arcadia-noveltree/rishi/aspergillus/output_2026_04_20/` (snapshot 2026-04-20). For each orthogroup we used: (i) the **OrthoFinder per-OG FASTA** (`orthofinder/mcl/species_tree_og_fas/{OG}.fa` or `gene_tree_og_fas/{OG}.fa` — full, unaligned, untrimmed UniProt chains) as the canonical sequence source for domain slicing; (ii) the WITCH-aligned MSA (`alignments/original/{OG}_witch.fa`) as input to NovelTree's tree builders and to our whole-protein peripherality analyses; and (iii) the two gene-family trees (sequence-divergence and time-calibrated). The full chains are used for slicing because domain-boundary coordinates are in full-chain residue space; WITCH-aligned sequences are not (WITCH discards insertion-only columns per-protein), and slicing those with full-chain coordinates produces silently-wrong residues. Per-protein structural models were obtained from AlphaFoldDB (`alphafold-v6-aspergillus-structures` S3 bucket; AlphaFold2 models, Jumper et al. 2021) indexed by UniProt accession. Domains were defined by structural search of these models against CATH (see *Domain identification* below).

*Justification*: NovelTree provides paralog-aware orthogroup definitions and pre-aligned per-family MSAs, removing two sources of upstream noise. Structure-derived (CATH) domain boundaries preserve fold integrity that sequence-only domain annotation often fragments.

## Domain identification (`domain_splitting`)

Domains are defined **purely by structural search against CATH**, on structured members only. The
step emits, per orthogroup, a manifest, per-domain FASTAs, and sliced PDBs — the artifacts every
downstream modality consumes. Ported from a standalone proof-of-principle
(`2026-aspergillus-domain-splitting`).

For each orthogroup we:

1. **Searched every member's AlphaFold structure against CATH50** with `foldseek easy-search`
   (3Di structural alignment; CATH domains clustered at 50 % sequence identity, ~195k targets).
   Each hit resolves to a CATH `C.A.T.H` superfamily code (`af_*` targets carry it in the
   header; classic CATH domain ids map via `cath-domain-list.txt`).
2. **Tiled hits into non-overlapping segments per protein**, preferring longer alternatives
   with similar scores. Visit hits by descending bit score, then query span length. A hit
   must pass the fitting rules below to act as a seed. Before placing it, consider longer
   hits from the same protein and CATH superfamily that score no more than **50 bits below
   the seed** (`tiling_bits_window`) and overlap at least **80% of the seed's original query
   span** (`tiling_min_seed_overlap`). This overlap is one-directional: the alternative may
   be substantially longer. The score window stays anchored to the seed; replacements do
   not open another window.

   Evaluate the seed and alternatives against already placed tiles using the same rules:
   require at least **40 query residues** and **75% target coverage**; reject overlap
   **greater than 30 residues** with an occupied tile; otherwise trim overlapping ends.
   After trimming, require at least 40 retained residues and target coverage multiplied
   by the retained query fraction of at least 75%. Choose the candidate with the longest
   **retained** segment. If none improves on the seed, keep the seed. Equal retained lengths
   among alternatives favor higher bit score, then longer raw query span, then ascending
   start, end, target ID and CATH label. The selected hit supplies its own target, coordinates,
   CATH label and original bit score to the tile, including the score used by the subsequent
   CATH-merge step. Already placed tiles are not revisited. (`min_hit_length > max_overlap`
   guarantees trimming never has to split a hit.) Mean pLDDT `< 60` flags a protein
   `low_confidence`.
3. **Merged competing CATH labels within the OG.** For each tile, keep the original bit
   score of the hit that defined it, even if tiling trimmed that hit's span. A competing
   hit must overlap at least **80% of both its own query span and the final tile's
   span**, counting endpoints inclusively (`min_reciprocal_overlap`). This permits
   small boundary differences but excludes a short piece within a much larger region.
   The hit must also span at least 40 query residues, cover at least 75% of its target,
   and score no more than 50 bits below the defining hit.
   Merge its CATH label with the tile's label. These unions propagate transitively
   across the OG; all segments carrying an affected label receive the sorted composite
   label. Boundaries stay unchanged. This allows the affected segments to enter the
   same structural comparison pool; it does not establish structural equivalence.
   In particular, trimming must not replace the defining score with a weaker contained
   hit's score and thereby admit weaker competitors.
4. **Subtyped within each CATH-H or merged group**, because a broad superfamily can contain
   structurally distinct domains: excise each segment to a mini-PDB, run `foldseek` all-vs-all,
   build a distance matrix from `1 − max(TMᵢⱼ, TMⱼᵢ)` (foldseek `alntmscore`, **clamped to
   `[0, 1]`** — it overshoots 1.0 by a few thousandths on near-identical hits, which would
   otherwise inject negative distances), and cluster by **average-linkage** hierarchical
   clustering cut at **TM ≥ 0.5**. Subtypes are labelled `H.1, H.2, …` by size.
5. **Mapped subtypes to the pipeline's domain labels.** Each distinct `struct_subtype` becomes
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
folds within a superfamily are broadly similar). If only one protein carries all `k` slots,
its seed segments also remain ambiguous: excluding self-matches leaves no independent
same-slot reference to validate them. The seed still provides positional anchors for
assigning other proteins, whose segments can be scored when independently distinguishable.
Ambiguous segments are recorded in the manifest
for visibility but **excluded from all scored artifacts** (per-domain FASTAs, sliced PDBs,
complete-members) so they never enter any outlier baseline (median / MAD / PCA / IsolationForest).
Over-*long* segments are handled separately by the per-domain length window (above), not this flag.
Supersplit resolves lobe-pooling; it does *not* fix an orthogroup that lumps two families under
one broad CATH superfamily, nor inconsistent tiling extents.

**Structured-only.** Members without an AlphaFold model are *not* covered: they are counted and
logged, but excluded from all modalities. Orthogroups with `< 3` structured members are skipped.

*Justification*: fold-CATH assigns a **fold-classified identity** to each domain, so the cross-member
"same domain" grouping is structural (a CATH superfamily + structural subtype) rather than
positional. The target-coverage and overlap gates keep segments to genuine, near-complete CATH
domains; average-linkage resists both the chaining (single-linkage) and shattering
(complete-linkage) failure modes on the structural continuum within a large superfamily. This
is a proof-of-principle at the scale of hundreds of OGs — it runs one foldseek search per OG;
a corpus-scale design would search all structures against CATH50 once and partition hits by OG.

## Per-domain outlier modalities

For each `(orthogroup, domain)` we computed three complementary modalities at per-`(orthogroup, domain, accession)` granularity. All three return a MAD-based z-score with the matrix diagonal excluded from row-wise means and medians, and treat peripherality as **directional** — only the upper tail (high z) is tested.

**Two z-scores per modality, reported side by side.** A MAD-z divides by the family's own spread, so it measures how *unusual* a member is only to the extent that the family's spread is itself a meaningful ruler. On two of the three axes it is not (see below), so each of those axes reports a **second, rescaled z** computed over the same members on a transformed statistic. The two columns are **additive, never substitutive**: `<modality>_z` is the original and is unchanged, `<modality>_z_rescaled` sits beside it, and each carries its own `z ≥ 3.5` flag and its own agreement counter. Physchem has no rescale, so `physchem_z_rescaled` is defined as an explicit copy of `physchem_z` — which keeps every downstream aggregate free of special-casing and makes physchem a built-in control, since the two columns disagreeing would mean a rescale had leaked onto an axis that has none.

Both rescales are **purely subtractive** on this corpus: neither adds a single flag anywhere (structural 5,247 → 4,051; patristic 2,379 → 1,889; physchem 1,070 either way), and no existing column changes value.

### 1. Physicochemical peripherality (`domain_properties`)

Each domain is described by physicochemical features drawn from **two data sources**, both strictly at the **domain** level (the whole-protein structure is *not* used here — that is the separate `full`-mode whole-protein modality, below):

- **Domain sequence** — the length-filtered per-domain amino-acid sequence (the sliced-domain region as sequence). BioPython `Bio.SeqUtils.ProtParam.ProteinAnalysis` descriptors plus three added composition features.
- **Domain structure** — the member's **whole-protein AlphaFold model**, with solvent accessibility (`Bio.PDB.SASA.ShrakeRupley`) computed **in full-protein context** and then **restricted to the domain's residue range** (from the splitting manifest, full-chain numbering). This is deliberate: running SASA on a domain sliced out in isolation would treat its inter-domain interface — buried in the intact protein — as solvent-exposed and would miss cross-domain salt bridges. Computing exposure on the full model and subsetting to the domain fixes that at the source (a residue buried by neighbouring domains correctly reads ~0 exposure; salt bridges count any ion pair with ≥1 partner in the domain). A residue is "surface" when its full-context relative SASA (residue SASA ÷ Tien et al. 2013 maximum for that residue type) ≥ 0.25. These features are computed only when the model is available; on a run built without structures they are absent and the detector falls back to the sequence features.

The complete feature inventory and the data source for each:

| Feature | Source | In detector | Notes |
|---|---|---|---|
| `aromaticity` | domain sequence | ✅ | |
| `charge_at_pH_7` | domain sequence | ✅ | net charge at neutral pH |
| `isoelectric_point` | domain sequence | ✅ (PCA weight 0.5) | collinear with charge |
| `gravy_kyte_doolittle` | domain sequence | ✅ | mean hydropathy |
| `instability_index` | domain sequence | ✅ (PCA weight 0.5) | weak Guruprasad heuristic |
| `flexibility_mean` | domain sequence | ✅ (PCA weight 0.5) | weak Vihinen heuristic |
| `molar_ext_coeff_reduced` | domain sequence | ✅ (PCA weight 0.5) | collinear with aromaticity |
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

**Outlier detection** uses every feature marked ✅ above (up to 14, including four structure features when available). Entirely missing and constant columns are removed; partial missing values are median-imputed. A family with no varying features is persisted with `score_status=no_feature_variation`, missing scores and false flags; it is not counted as scored. Features are standardized with `StandardScaler`. IsolationForest (`n_estimators=200`, `contamination="auto"`, `random_state=0`) operates directly on these unweighted standardized features. It does not use PCA coordinates or explicitly correct for correlated features. Positive feature scaling does not implement feature weighting for this detector.

**PCA reference outputs** retain the existing fixed `FEATURE_WEIGHTS`: 0.5 for the four annotated features, 1.0 otherwise, applied as √weight to standardized columns. These weights change the PCA geometry; their scientific benefit has not been validated. PCA coordinates feed the scatter plots and an informational Mahalanobis distance using the leading components reaching 90% weighted variance, capped at `min(10, N−1, P)`. The reference χ² flag (α = 0.01) does not determine the primary outlier flag.

**Physicochemical flags** use the same `_mad_z` calculation as the peripherality rollup: `0.6745 × (score − median) / MAD`, falling back to `(score − median) / SD` when MAD is zero, and zero when all scores are identical. The detector flags `z >= analysis.thresholds.iforest_mad_k` (default 3.5). Triage applies its separately configurable `peripherality_z` threshold (also 3.5); agreement requires matching thresholds. Protein-level peripherality aggregates domain z-scores with `max`. These remain heuristic scores, not calibrated significance tests.

**Per-feature explainers ("drivers")** are reported in **two complementary signals**, because the IsolationForest flag is multivariate and non-linear and no single number both flags and explains it:

1. **Univariate z** — a feature is a *marginal* driver when its standardised value exceeds **|z| ≥ 2.0** (two-sided; `DRIVER_Z_THRESHOLD`). This answers "how unusual is this one property on its own", independent of the model. It is deliberately **unweighted** (the fixed `FEATURE_WEIGHTS` apply only to PCA reference outputs), so it describes the true standardised shift.

2. **IsolationForest attribution** — SHAP (`shap.TreeExplainer`, shap 0.51.0) explains the fitted forest's expected isolation path length on the same unweighted standardized features used for fitting. Contributions are sign-oriented toward anomalousness. They are **path-length contributions, not additive anomaly-score units or biochemical causal effects**: the anomaly score is a nonlinear transformation of path length. Each feature is reported as its share of positive model attribution; the driver threshold is share ≥ 0.15 (`DRIVER_ATTR_SHARE_THRESHOLD`). Attribution is explanatory only: a SHAP failure/absence leaves `{feature}_attr` empty and never affects the flag.

The two can disagree, which is the point: a property can be marginally extreme (high z) yet contribute little to the model's decision, or the forest can isolate a member on a *combination* of features where none is marginally extreme (a **multivariate-only** driver, surfaced with high attribution share but |z| < 2). Both signals are persisted per feature (`{feature}_z`, `{feature}_attr`, `{feature}_attr_share`) and rendered side-by-side in the gallery and candidate briefs (a diagonally-split square: top-right = z, bottom-left = attribution). This is a different concept from the outlier flag itself: an outlier at composite z = 4 may have three or four individual features at z = 2 each, all contributing.

Orthogroups with fewer than **10 length-filtered members** (`MIN_N_FOR_OUTLIER = 10`) were skipped — below this floor PCA collapses to ≤2 PCs and IsolationForest builds trees with depth ≤2, so the scores become noise.

### 2. Patristic peripherality (`patristic_peripherality`)

A per-domain alignment was built with MAFFT 7.525 (`--auto`) and a maximum-likelihood tree with IQ-TREE 3.1.2 under the **LG substitution model** with the `-fast` option (no bootstrap; full invocation `iqtree -s ALN -m LG -nt T -pre PREFIX -redo -quiet -fast`). We computed each leaf's mean and median patristic distance to every other leaf (off-diagonal only) and MAD-z-scored both within the domain. Domains with **fewer than 4 leaves** (`MIN_LEAVES_FOR_PERIPHERALITY = 4`) were not scored (z = NaN). High z indicates a leaf on a long, lonely branch.

`patristic_peripherality_z` is the MAD-z of the **raw** `mean_dist`. Alongside it we report `patristic_peripherality_z_rescaled`, the MAD-z of **`sqrt(mean_dist)`** (`PATRISTIC_Z_SCALE = "sqrt"`). `mean_dist` has no upper bound so it never had structural's crowding problem, but it is right-skewed (median within-family skew 1.21; 64% of families asymmetric) and less comparable across families than physchem (fan 1.81 vs 1.40). We evaluated `log` as the direct analogue of structural's transform and **rejected it**: it overshoots, leaving the median family flagging nothing, which makes it worse than the untransformed scale (mean relative distance from five target statistics: sqrt 0.21, log 0.38, raw 0.47). Under `sqrt` the corpus max z falls 49,092 → 26,065 — still absurd, because that row belongs to a degenerate family (below) that no monotone transform can repair.

### 3. Structural peripherality (`structural_peripherality`)

**All-vs-all (no sampling)** TM-align (`tmtools` 0.3.0) over the sliced domain PDBs produced a symmetric TM-score matrix; the **per-row mean off-diagonal TM-score (computed over length-matched neighbours only) was MAD-z-scored** across the length-matched subset of the domain. We used the symmetric `0.5 · (tm_norm_chain1 + tm_norm_chain2)` definition. Domains with **fewer than 4 length-matched members** (`MIN_MEMBERS = 4`) were not scored. **Length-outlier exclusion**: sequences whose ungapped domain length sits outside `mean ± (2·SD + 5 aa)` are dropped from both the MAD-z baseline AND from receiving a z-score (mirrors the hard length filter in `domain_properties`). TM-align is strongly length-sensitive, so without this step a size outlier would (a) score low against the bulk regardless of fold similarity and (b) drag the bulk's baseline mean down. Excluded rows carry `length_filtered=True` in the per-OG CSV and are silently excluded from `is_structural_outlier`. The all-vs-all pair CSV is unchanged — per-pair analyses still see every pair (with `outlier_a` / `outlier_b` flags on length-outlier pairs).

`structural_peripherality_z` is the MAD-z of **`-mean_tm`**. Alongside it we report `structural_peripherality_z_rescaled`, the MAD-z of **`log(1 - mean_tm)`** (`STRUCTURAL_Z_SCALE = "log1m"`; `mean_tm` clipped into `[1e-6, 1-1e-6]` so that an exact TM of 1.0, which TM-align does return for identical structures, cannot produce `log(0)`). TM is bounded above by 1 and conserved families crowd that bound — the corpus median `mean_tm` is 0.9803 and 50.5% of members sit above 0.98 — so the within-family MAD collapses and dividing by it manufactures very large z. In that regime the score reports how *uniform* a family is rather than how *unusual* a member is; 92% of families were affected, so no threshold or filter could patch it and the scale itself had to change. On the log scale the corpus max z falls 1,806.99 → 443.88, the median family's flagged fraction 9.3% → 6.3%, within-family skew 2.49 → 1.61, and cross-family comparability 3.04 → 2.56 (physchem reference: 1.40). A `logit` transform scored identically to two decimals and was rejected on simplicity.

This is **an improvement, not a repair, and it has a real cost**: candidate retention under clade-drop resampling falls from 92% to 82%. Stretching the crowded region is what buys the comparability, and the members whose ordering it newly resolves are the tightly packed ones whose ordering is least stable — both effects follow from the same change. Structural still spreads ~1.8× wider than physchem and 70% of families remain skewed.

*Justification*: the three signals measure different properties: sequence and structure chemistry, phylogenetic-tree distance, and 3D-fold similarity. They share sequences, domain boundaries, structures, and evolutionary history, so their errors and flags are not assumed statistically independent. Agreement is descriptive support for prioritisation; it does not establish a joint false-positive probability. Structural peripherality is **exhaustive** (no sampling, unlike fold-redundancy detection above) because the z-score is the per-row mean of the OFF-diagonal — sampling here would directly degrade the statistic.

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

## Cross-modality integration and score-based screening (`triage_outliers`)

We outer-joined the three per-`(OG, domain, accession)` modality tables, collapsing structural `domainN_copyK` rows to their base `domainN` label after computing each copy family's statistics. The original and rescaled z-scores each retain their independent maximum across copies. The original-z winner supplies the raw measurement, effect, and length-filter status; the rescaled-z winner supplies the degenerate-scale diagnostic. Each score retains its original domain label (`<modality>_source_domain` / `<modality>_rescaled_source_domain`); physchem also retains the source protein IDs so driver values can follow the same winner. Exports carry per-modality residue spans and leave the shared span blank when a single span cannot represent all scored modalities. If older files lack a rescaled score, the original-z winner's raw measurements still supply the diagnostic on the rescaled basis. Ties use the original domain label, then input order. Both sets of flags are recalculated from the corresponding scores using the current triage threshold (3.5 by default), including when source CSVs were produced with a different threshold. Missing scores remain unflagged. Flags are screening rules, not statistical significance tests:

### Score cutoffs

Each modality flags finite scores at or above `analysis.thresholds.peripherality_z`
(default 3.5). Original flags (`is_<modality>_outlier`) and rescaled flags
(`is_<modality>_outlier_rescaled`) are calculated separately from their matching
scores. Missing scores are unflagged, and are not evidence of conservation.
Domain–protein tree discordance remains a separate side table (`norm_rf ≥ 0.5`).

**Why p/q were removed.** A median/MAD score estimated within a finite family
is not a calibrated standard-normal test statistic. Skew, shared ancestry,
and selecting maxima across copies add further calibration requirements.
Converting these scores to normal-tail p-values and applying Benjamini–Hochberg
did not establish a 5% false discovery rate. Neither original nor rescaled scores
now produces p/q values, censor flags, or FDR flags. Score cutoffs also provide
no error-rate guarantee; read them alongside effects and family context.
Modality agreement is descriptive and does not establish independent evidence.

Separately, the per-OG **MSA-difficulty covariate** from `msa_complexity` is joined on (`composite_difficulty`, `composite_zscore`, and the boolean `in_high_difficulty_alignment` at `composite_zscore ≥ 1.0`). It is **contextual, not counted** toward `n_modalities_flagging` — it flags outliers that sit in hypervariable / gappy alignments (more likely alignment artifacts) rather than adding a modality.

### Effect sizes, and what orders the output

A z says a member is unusual *for its family*; it never says by how much. Because the MAD divisor differs per family, a z of 400 in a tightly conserved family and a z of 4 in a loose one can describe the same physical difference. Each modality therefore also reports the raw statistic it was scored from (`<modality>_raw`) and an **effect size** in that statistic's own units:

`<modality>_effect` is the member's distance from its family's median, oriented so peripheral is positive — a TM gap for structural, substitutions/site for patristic, isolation-forest units for physchem. The median and effects use only members with finite z and finite raw measurements, within the original copy family. Unscored members retain their raw measurements for inspection but receive no effect or percentile. On the 430 gate-passing OGs from `2026_08_human473`, 32% of structural flags have a TM gap below 0.01; the effect makes these small differences visible alongside their z-scores.

Because those units are incommensurable, combining across modalities uses `<modality>_effect_pct`, the **within-modality percentile** of finite effects across the complete collapsed table, before top-N selection. A bare maximum over the raw effects is won by whichever axis has the largest numeric scale. On rows where ≥ 2 modalities flag, the winning modality's share is: by `max_z` — physchem 3%, patristic 24%, structural 73%; by raw `max_effect` — 39% / 60% / 1%; by `max_effect_pct` — 42% / 42% / 16%. The percentile is unit-free and monotone in the effect, so it combines across modalities without disturbing any within-modality ordering.

**Degenerate scales.** MADs use the same scored members as effects, with one contribution per original copy family to the corpus reference before copies are collapsed. Unscored rows receive no degenerate-scale flag. A family whose MAD falls below 1% of the corpus median MAD for that modality (`DEGENERATE_MAD_FRACTION = 0.01`) is marked `<modality>_degenerate_scale`; its z is not comparable to anything. The clearest case is patristic `OG0001458 domain1`, which has 20 of its 42 leaves at an identical distance, giving a MAD of 2.6 × 10⁻⁶ and a top z of 49,092 (26,065 after the sqrt rescale). Such families are **marked, never dropped**, so their raw effects and scale-quality context remain available. Critically, this MAD is measured on the scale the rescaled z actually divides by (`log(1 - mean_tm)`, `sqrt(mean_dist)`), not on the raw statistic: judged on raw TM, a family bunched at TM ≈ 0.9985 has a MAD of 1.0 × 10⁻⁴ and looks degenerate, yet its log-scale MAD is 0.067 and its top z an unremarkable 52.9 — precisely the population the rescale exists to rescue.

**Display vs statistics.** Per-modality top-500 shortlists (`DEFAULT_TOP_N = 500`) are written for human inspection. **All counts in the run summary use the untruncated `*_full` frames**, not the top-500 tables, so counts are not capped by the display limit.

**Ordering and score basis.** `analysis.presentation.triage_sort_by` selects:

| Setting | Cross-modality ranking, descending | Flags and displayed scores |
|---|---|---|
| `z` | original flag count, then `max_z` | original |
| `z_rescaled` (default) | rescaled flag count, then `max_z_rescaled` | rescaled |
| `effect` | `max_effect_pct` | original flags as context |

Effect ranking does not put flagged rows ahead of larger effects. Percentiles
are relative ranks in the observed modality dataset, not probabilities or
calibrated evidence of biological importance. Ties retain input order; missing
ranking values sort last. Per-modality top-N tables rank by that modality's
selected score or effect percentile; an entirely unavailable scale has no
shortlist. Both score scales and effects remain in the complete cross-modality
table. `score_basis` and `sort_by` travel with each row through the gallery,
CSV export and MCP tools. Copy spans and structural confidence follow the
selected score's source; effects remain attached to the **original-z winner**,
which can be a different copy from the rescaled winner.

The gallery's domain detail panel displays original z, rescaled z and effect
side by side for each modality, with the active score column marked. A red outline
marks each original or rescaled score independently using its corresponding
cutoff flag. These are screening flags, not statistical significance tests.
Unavailable values display as `—` without an outline; the active scale determines
the main table's flag counts and sparkline, not which comparison cells are outlined.

**Migration.** Re-run triage and regenerate figures to replace saved outputs.
Old CSV/JSON/HTML data are readable: their p/q and FDR fields are ignored,
signatures/counts are recomputed from finite original scores and their flags,
and ranking uses the current rules. New runs default to rescaled scores; older configs that omit `triage_sort_by`
also receive this default. An explicit `z` setting still selects original scores.
Old output files without `score_basis` continue to be read as original scores. Export schema version is now 2; the MCP `fdr` option and
FDR-specific result keys have been removed. The retired `fdr_alpha` YAML key
has no effect. Existing static HTML/PNGs do not change until regenerated.

UniProt annotations (gene primary, gene synonyms, protein name, organism) were joined in via batched queries to `https://rest.uniprot.org/uniprotkb/search` (batch size 75 accessions, ≤ ~3 KB URL length) and cached at `~/.cache/aspergillus-bioutility/uniprot_genes.json` for reproducibility.

*Justification*: scores describe within-family extremeness; effects describe the magnitude of the measured difference. Both require family context and independent validation.

## Whole-protein modalities (`full` mode)

For each orthogroup we additionally computed:

- **All-vs-all TM-align** (no sampling) over full-length AlphaFold structures using the same symmetric TM-score definition as structural peripherality, paired with three sequence-similarity metrics extracted from the MSA columns: **column identity** (matches / columns where at least one side is a residue), **shorter-sequence identity** (matches normalised by `min(len_a, len_b)`), and **BLOSUM62-normalised** (sum of BLOSUM62 over both-residue columns, divided by the matching maximum-self score).
- **Pairwise patristic distances** against both NovelTree tree sets (original sequence-divergence and time-calibrated) and a **per-orthogroup linear regression of original on time-calibrated distance forced through the origin**. The regression requires at least **5 pairs** (`MIN_PAIRS_FOR_REGRESSION = 5`); below this the OG's slope, residual SD, and r² are reported as NaN. Within an OG, per-pair residual z-scores flag rate departures.
- **Whole-protein PCA + IsolationForest + Mahalanobis** using identical hyperparameters as the per-domain physchem step (`n_estimators=200`, `random_state=0`, MAD-z flag at 3.5, 90% PCA variance retention), restricted to the "complete members" subset defined by `domain_splitting`'s length-window filter. The feature set is held in **parity with the per-domain stage** (`_enrich_with_new_features`): NovelTree's per-orthogroup whole-protein property table (the classic ProtParam descriptors) is augmented with the same three added sequence features (`SEQUENCE_EXTRA_PROPERTIES`, computed from each full-protein sequence) and the four structure features (`STRUCTURE_PROPERTIES`) — here computed over the **whole-protein AlphaFold model** (the third data source: *full-protein structure*, as opposed to the sliced-domain PDB used per domain), again via SASA. Structure features are best-effort (NaN, then dropped/imputed, when a model is unavailable; `--no-structure` skips the fetch). The shared scoring core applies the same unweighted IsolationForest, fixed PCA reference weights, no-variation handling and MAD fallback as the domain stage.

These signals act as a whole-protein sanity check for the per-domain candidates, now measuring the same chemistry (surface electrostatics, salt bridges, acid-pH titration, Cys, glycosylation) at whole-protein scale.

## Orchestration and reproducibility

The pipeline was implemented as a **Nextflow** DAG with one process per step and per-orthogroup fan-out, run locally via `-profile local`. Heavy per-orthogroup artefacts (alignments, PDBs, trees, per-pair matrices) were written to `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/{run_id}/`; one-row-per-orthogroup summaries were aggregated locally as the workflow's tracked outputs. Every write is atomic — content is staged to a PID + uuid-suffixed `.partial`, then `os.replace`-d into place — so a crashed worker leaves either nothing or the canonical file, never a corrupt partial. Each run is identified by a `run_id` recorded in `data/summaries/pipeline.lock`; a deterministic 12-character hash of the run-affecting fields (`config.fingerprint()`) detects configuration drift across re-runs. Every process calls the same `lib.*.process_orthogroup` layer; the scientific output was verified **byte-identical** by an independent from-scratch recompute (see `CHANGELOG.md`).

**Determinism.** IsolationForest uses `random_state=0`; fold-redundancy TM-align sampling uses a seed derived from `sha1(og + "0")`. IQ-TREE's `-fast` mode is non-deterministic at the per-bipartition level, which we accept (RF distances against reference trees agreed to within ~1 % across independent re-runs of validation orthogroup OG0002186). Code, configuration, and the exact `run_id` for every figure in this paper are available at <https://github.com/Arcadia-Science/2026-aspergillus-bioutility>.

## Summary: thresholds, cutoffs, and minimum sample sizes

| Parameter | Value | Where used |
|---|---|---|
| **Heuristic outlier flags** | | |
| Per-modality z threshold (one-sided) | **3.5** | physchem, patristic, structural peripherality — applied to the original z AND, independently, to the rescaled z |
| Structural rescaled-z scale | **`log(1 - mean_tm)`** (`STRUCTURAL_Z_SCALE = "log1m"`, clip 1e-6) | `structural_peripherality_z_rescaled` only |
| Patristic rescaled-z scale | **`sqrt(mean_dist)`** (`PATRISTIC_Z_SCALE = "sqrt"`, clip 1e-12) | `patristic_peripherality_z_rescaled` only |
| Degenerate-scale mark | **MAD < 1% of corpus median MAD** (`DEGENERATE_MAD_FRACTION = 0.01`) | marked on the rescaled basis, never dropped |
| Domain–protein RF discordance | **`norm_rf ≥ 0.5`** | RF side table |
| MSA-difficulty covariate (`in_high_difficulty_alignment`) | **`composite_zscore ≥ 1.0`** | triage covariate (contextual, not a modality) |
| Per-feature explainer ("driver") z | `|z| ≥ 2.0` (two-sided) | physchem driver column (not flag) |
| Mahalanobis χ² quantile (informational) | **α = 0.01** | physchem reference column (not flag) |
| **Per-domain physchem internal** | | |
| PCA cumulative-variance retention | **90 %** (K_PCS clamped `[2, min(10, N−1, P)]`) | PCA dimensionality |
| IsolationForest `n_estimators` | **200** | per-protein anomaly score |
| MAD-z multiplier for flag | **3.5** (× 1.4826) | physchem outlier flag |
| **Domain identification (fold-CATH)** | | |
| Structural search | `foldseek easy-search` vs CATH50 | hit generation |
| Minimum painted segment | **≥ 40 aa** (`min_hit_length`) | greedy tiling |
| Trim-vs-reject overlap | **≤ 30 aa trim, > 30 aa reject** (`max_overlap`) | greedy tiling |
| Target-coverage gate | **≥ 0.75** of the reference CATH domain (`min_target_coverage`) | greedy tiling |
| Low-confidence protein flag | mean pLDDT **< 60** (`min_plddt`) | per-protein flag |
| `alntmscore` clamp | **`[0, 1]`** | subtyping distance |
| Structural-subtype cut | **TM ≥ 0.5**, average-linkage (`tm_threshold`) | subtyping within a CATH-H |
| Supersplit ambiguity margin | best − 2nd slot TM **< 0.10** (`ambig_margin`) → `ambiguous`, excluded | `--supersplit` |
| Length-window inclusion | `mean ± (2·SD + 5 aa)` (N ≥ 10) or `median ± (2·MAD·1.4826 + 5 aa)` (N < 10) | physchem / structural |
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

Python 3.12.0. Versions below were captured at time of writing; the conda environment (`envs/dev.yml`) does not pin these libraries, so an updated environment may resolve newer compatible releases. MAFFT 7.525 (`--auto`); IQ-TREE 3.1.2 (model LG, `-fast`, no bootstrap); `tmtools` 0.3.0 (Python bindings for TM-align); **foldseek 9.427df8a** (pinned in `envs/dev.yml`; `easy-search` vs CATH50, the domain-splitting structural search). BioPython 1.87 (`Bio.SeqUtils.ProtParam.ProteinAnalysis`, `Bio.Align.substitution_matrices.BLOSUM62`); scikit-learn 1.8.0 (`PCA`, `IsolationForest(n_estimators=200, contamination="auto", random_state=0)`, `StandardScaler`); SciPy 1.17.1 (`scipy.special.erfc` for normal-tail heuristic scores, `scipy.stats.chi2.ppf` for the Mahalanobis informational reference); NumPy 2.3.5; pandas 3.0.2; ete3 3.1.3 (`robinson_foulds` for RF computation); fsspec / s3fs 2026.4.0; boto3 1.42.96.

Reference databases: CATH50 (foldseek `databases CATH50`, ~195k structural domain representatives; the domain-splitting search target — see `data/reference/README.md`); NovelTree run snapshot `output_2026_04_20`.


### Evidence completeness and persisted query bounds

Structural TM pair tables preserve full domain labels, including `_copyN`, and include a `domain` column. Figures select the matching family; ambiguous legacy base-only tables are omitted when copies exist. Re-run structural peripherality with `--force` to replace previously overwritten evidence.

Domain-scoping divergence tables have one-row `.meta.csv` sidecars recording the conservation floor, or structural deviation floor and background RMSF ceiling, independently of hit rows. Empty supported results are valid; requests below the generation floor and tables without valid metadata are rejected by MCP and candidate briefs. Structural results report their generation bounds. Re-run `domain_scoping` to upgrade older tables (missing metadata invalidates the completion check). Structural evidence can remain unavailable when structures cannot be analyzed.

The MCP functional-novelty shortlist requires finite scores for all three modalities, a physicochemical flag, and no structural or patristic flag. An unflagged comparison does not establish conservation or equivalence. Incomplete rows remain accessible through general queries and receive an incomplete-evidence interpretation.
