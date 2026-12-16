# Aspergillus archive data dictionary

The filename patterns below are the original names recorded in each manifest
entry's `uri`. CSV files are comma-delimited and TSV files are tab-delimited.
See the [archive lookup instructions](README.md#navigating-the-archives).

`OG` in a filename pattern means a zero-padded orthogroup ID such as
`OG0000015`. Domain labels are assigned within an orthogroup. `domainN_copyK`
identifies an exact copy group within `domainN`. Keep the copy suffix when
matching exact-domain property or pairwise tables.

Empty numeric cells indicate unavailable or uncomputed values. Boolean cells
use `True` and `False`. A `False` screen flag can accompany an empty score
when the row was unscored. Check the corresponding score before counting a
row as scored and unflagged. Zero is a numeric value. Text fields with special
empty-cell meanings are described below.

## Domain assignments

`{OG}_domains.tsv` in ZIP 02 has one row per assigned segment of a protein.
An orthogroup with no assignments can have a file containing only the line
`# no domains found`.

| Column | Meaning | Units or scale |
| --- | --- | --- |
| `accession` | Parent protein accession | ID |
| `domain_label` | Assigned domain or exact copy label within the orthogroup | ID |
| `start` | First residue of the assigned segment in the parent protein | 1-based, inclusive |
| `end` | Last residue of the assigned segment in the parent protein | 1-based, inclusive |
| `length` | Segment length, computed as `end - start + 1` | Residues |
| `has_structure` | A source AlphaFold model was indexed for the parent protein | Boolean |
| `source` | Annotation source for the segment | Label |
| `cath` | Assigned CATH superfamily or hyphen-separated IDs for competing superfamilies within the orthogroup | ID |
| `struct_subtype` | Assigned structural subtype | ID |
| `ambiguous` | Uncertain structural subtype assignment, retained in the manifest and excluded from scored artifacts | Boolean |

## Per-orthogroup screen scores

These three CSVs are in ZIP 02. Higher peripherality z-scores indicate more
peripheral members within the scored domain family. The archived screen flags
use an upper-tail cutoff of 3.5 on their corresponding scores.

Median/MAD scores use `0.6745 × (value − median) / MAD`, where MAD is the
median absolute deviation. If MAD is zero, the pipeline divides
`value − median` by the population standard deviation. If that is also zero,
the scores are zero.

### Patristic peripherality

`{OG}_patristic_peripherality.csv` has one row per domain tree leaf. Domains
with fewer than four leaves have empty z-scores and `False` flags.

| Column | Meaning | Units or scale |
| --- | --- | --- |
| `orthogroup` | Orthogroup ID | ID |
| `domain` | Domain tree label within the orthogroup | ID |
| `leaf` | Protein identifier from the tree tip | ID |
| `mean_dist` | Mean tree-path distance from this leaf to all other leaves | Substitutions per site |
| `median_dist` | Median tree-path distance from this leaf to all other leaves | Substitutions per site |
| `n_leaves` | Number of leaves in the domain distance matrix, including this leaf | Count |
| `patristic_peripherality_z` | Robust z-score of `mean_dist` within the domain family | Unitless, median/MAD scale |
| `is_patristic_outlier` | Original z-score reaches the cutoff | Boolean |
| `patristic_peripherality_z_rescaled` | Robust z-score of `sqrt(mean_dist)` within the domain family | Unitless, median/MAD scale |
| `is_patristic_outlier_rescaled` | Rescaled z-score reaches the cutoff | Boolean |

### Structural peripherality

`{OG}_structural_peripherality.csv` has one row per protein and exact domain
label. The baseline requires at least four length-matched members with valid
TM comparisons. A length-filtered row can retain TM summaries with empty
z-scores. If no comparison to a length-matched peer succeeded, the TM summaries
are empty too.

| Column | Meaning | Units or scale |
| --- | --- | --- |
| `orthogroup` | Orthogroup ID | ID |
| `domain` | Exact domain label, including a copy suffix where present | ID |
| `accession` | Parent protein accession | ID |
| `n_members` | Number of members in the structural comparison set before scoring filters | Count |
| `n_valid_members` | Number of members with a valid mean TM-score that passed the length filter | Count |
| `mean_tm` | Mean symmetric TM-score to length-matched peers, excluding self and failed comparisons | TM-score, 0–1 |
| `median_tm` | Median symmetric TM-score over the same comparisons | TM-score, 0–1 |
| `structural_peripherality_z` | Robust z-score of `-mean_tm` within the scoring baseline | Unitless, median/MAD scale |
| `is_structural_outlier` | Original z-score reaches the cutoff | Boolean |
| `structural_peripherality_z_rescaled` | Robust z-score of `log(1 - mean_tm)` within the scoring baseline, after clipping `mean_tm` to `[0.000001, 0.999999]` | Unitless, median/MAD scale |
| `is_structural_outlier_rescaled` | Rescaled z-score reaches the cutoff | Boolean |
| `length_filtered` | Member fell outside the ungapped-length window (mean ± (2 SD + 5 residues)) or was absent from an alignment used to apply the filter | Boolean |

### Physicochemical peripherality

`{OG}_physchem_peripherality_by_domain.csv` has one row per domain sequence
represented in the peripherality output. An unscored sequence can have empty
`iso_score` and `physchem_peripherality_z` cells. The corresponding model table
contains `flagged`. The cross-modality table contains `is_physchem_outlier`.

| Column | Meaning | Units or scale |
| --- | --- | --- |
| `orthogroup` | Orthogroup ID | ID |
| `domain` | Base domain family used for physicochemical scoring | ID |
| `protein_id` | Domain sequence identifier, also used in the property and model tables | ID |
| `parent_protein` | Identifier of the parent protein | ID |
| `iso_score` | Isolation Forest anomaly score, the negative of `score_samples`. Higher values indicate greater anomaly. | Unitless model score |
| `physchem_peripherality_z` | Robust z-score of `iso_score` within the domain family | Unitless, median/MAD scale |
| `is_domain_poor` | Parent protein was missing at least two of the orthogroup's domain labels in the pre-filter domain inventory | Boolean |

## Physicochemical model and driver tables

`{OG}_{domain}_outliers.tsv` in ZIP 02 has one row per domain sequence fitted
or recorded by the family model. Feature columns vary by family because the
model drops features that are constant or entirely missing. The model
median-imputes partially missing retained features. For raw values see
[Exact-domain properties](#exact-domain-properties).

| Column | Meaning | Units or scale |
| --- | --- | --- |
| `protein_id` | Domain sequence identifier | ID |
| `pc1` | First principal component coordinate from the weighted reference PCA | Unitless PCA coordinate |
| `pc2` | Second coordinate from the reference PCA, empty if fewer than two components exist | Unitless PCA coordinate |
| `iso_score` | Isolation Forest anomaly score, as defined in the per-orthogroup physicochemical CSV | Unitless model score |
| `flagged` | Within-family MAD z-score of `iso_score` reaches the cutoff | Boolean |
| `top_drivers` | Top features with absolute standardized value at least 2, with direction and z-value. Empty if none qualify or the row is unscored. | Text list of features and z-scores |
| `top_drivers_iforest` | Top features contributing at least 15% of the row's total positive attribution. Empty if none qualify or attribution is unavailable. | Text list of features and percentages |
| `mahalanobis` | Mahalanobis distance on the retained reference principal components | Unitless distance |
| `maha_outlier_ref` | Squared Mahalanobis distance exceeds its reference chi-square cutoff at α = 0.01 | Boolean, reference flag |
| `score_status` | `scored` or `no_feature_variation`. The latter has empty scores and `False` flags. | Category |
| `<feature>_z` | Standardized value of a retained property, using that family's imputed model inputs | Unitless z-score |
| `<feature>_attr` | Signed SHAP contribution on the forest's expected isolation path length, oriented so positive contributes toward anomaly. Empty if attribution is unavailable. | Model path-length units |

## Cross-modality scores and flags

`cross_modality.csv` in ZIP 02 has one row per orthogroup, base domain, and
protein accession in the joined screen results. When several rows match that
key, the highest original and rescaled scores are selected independently.
In the column patterns below, `M` stands for `physchem`, `patristic`, or
`structural`.

| Column | Meaning | Units or scale |
| --- | --- | --- |
| `accession` | Parent protein accession | ID |
| `gene_primary` | Primary UniProt gene name, empty if unavailable | Text |
| `protein_name` | UniProt protein name, empty if unavailable | Text |
| `organism` | Organism label from the NovelTree alignment headers, empty if unavailable | Text |
| `orthogroup` | Orthogroup ID | ID |
| `domain` | Base domain label used in the join | ID |
| `M_z` | Original score on the corresponding per-orthogroup screen's scale | Unitless, median/MAD scale |
| `M_z_rescaled` | Transformed-input score for patristic and structural screens. For physchem, a copy of `physchem_z`. | Unitless, median/MAD scale |
| `is_M_outlier` | Finite original score reaches the cutoff | Boolean |
| `is_M_outlier_rescaled` | Finite rescaled score reaches the cutoff | Boolean |
| `M_raw` | Original-score row's `iso_score`, `mean_dist`, or `mean_tm`, respectively. A raw value can be present for an unscored row. | Isolation Forest score, substitutions per site, or TM-score |
| `M_effect` | Distance from the original-score family's median raw value among scored members. Positive points toward greater peripherality, so structural uses median minus raw. Empty for unscored rows. | Same units as `M_raw` |
| `M_effect_pct` | Percentile rank of the finite effect within the modality across the joined corpus, stored as a fraction | Rank fraction, 0–1 |
| `M_degenerate_scale` | The family's MAD was below 1% of the corpus median family MAD on the rescaled input scale. Uses the original-score row if the rescaled score is missing. Unscored rows have `False`. | Boolean |
| `M_source_domain` | Original domain label of the row that supplied the original score or raw record | ID |
| `M_rescaled_source_domain` | Original domain label of the row that supplied the rescaled score, empty if unavailable | ID |
| `physchem_source_protein_id` | Domain sequence identifier of the selected original physicochemical row | ID |
| `physchem_rescaled_source_protein_id` | Domain sequence identifier supplying the rescaled physicochemical score, empty if unscored | ID |
| `length_filtered` | Length filter status of the selected original structural row, empty if no structural row joined | Boolean when present |
| `n_modalities_flagging` | Number of original flags set | Count, 0–3 |
| `max_z` | Largest finite original score in this row | Unitless z-score |
| `n_modalities_flagging_rescaled` | Number of rescaled flags set | Count, 0–3 |
| `max_z_rescaled` | Largest finite rescaled score in this row | Unitless z-score |
| `max_effect_pct` | Largest available effect percentile rank in this row | Rank fraction, 0–1 |
| `score_basis` | Score and flag set used for the output, `z_rescaled` in this release | Category |
| `sort_by` | Ranking rule, `z_rescaled` in this release (rescaled flag count, then maximum rescaled z-score, both descending) | Category |
| `has_structure` | A source AlphaFold model was indexed for the parent protein | Boolean |
| `composite_difficulty` | Orthogroup alignment difficulty score combining entropy, gaps, length variation, and sequence identity | Unitless composite, 0–1 |
| `composite_zscore` | Alignment difficulty standardized across the run | Unitless z-score |
| `in_high_difficulty_alignment` | Alignment difficulty z-score is at least 1.0. `False` if the score is missing. | Boolean |
| `n_protein_domains` | Number of domain labels available from the protein's domain inventory and joined scores | Count |
| `n_sibling_domains_flagged` | Number of other domains in the protein flagged in any modality under `score_basis` | Count |
| `sibling_flagged` | At least one other domain in the protein was flagged | Boolean |
| `sibling_same_modalities` | Modalities flagged in both this domain and at least one sibling, empty if none | Comma-separated categories |
| `sibling_diff_modalities` | Modalities flagged in at least one sibling but unflagged in this domain, empty if none | Comma-separated categories |
| `protein_domain_signature` | Domain labels paired with three characters in patristic, physicochemical, structural order. `o` means flagged, `-` scored and unflagged, and `·` unscored, using `score_basis`. | Encoded categories |

## Exact-domain properties

`{OG}_{domain}_properties.tsv` in ZIP 03 has one row per retained domain
sequence. Surface properties use the intact protein model to define solvent
exposure, then restrict the measurement to the domain's residue range.
Surface residues have relative solvent-accessible surface area of at least
0.25. The four structure-derived fields are empty when no usable structure
measurement is available. A modeled domain with no exposed residues gets
zero for the three surface fields.

| Column | Meaning | Units or scale |
| --- | --- | --- |
| `protein_id` | Domain sequence identifier | ID |
| `length` | Length after sequence cleaning | Residues |
| `molecular_weight` | Calculated molecular mass of the domain sequence | Da |
| `aromaticity` | Fraction of residues that are phenylalanine, tryptophan, or tyrosine | Fraction, 0–1 |
| `instability_index` | Guruprasad sequence-based instability index | Unitless index |
| `flexibility_mean` | Mean Vihinen flexibility index from ProtParam | Unitless index |
| `gravy_kyte_doolittle` | Mean Kyte–Doolittle hydropathy over the domain sequence | Kyte–Doolittle scale |
| `isoelectric_point` | Predicted pH at zero net charge | pH |
| `charge_at_pH_7` | Predicted net charge of the domain sequence at pH 7, including termini | Elementary charges |
| `acid_charge_shift` | Predicted net charge at pH 3 minus net charge at pH 7 | Elementary charges |
| `cys_fraction` | Fraction of residues that are cysteine | Fraction, 0–1 |
| `glyc_sequon_density` | Count of N-X-S/T motifs, where X is any residue other than proline, normalized by domain sequence length | Motifs per 100 residues |
| `helix_fraction` | ProtParam's sequence-composition estimate of helix propensity | Fraction, 0–1 |
| `sheet_fraction` | ProtParam's sequence-composition estimate of sheet propensity | Fraction, 0–1 |
| `molar_ext_coeff_reduced` | Calculated molar extinction coefficient at 280 nm with cysteines in the reduced state | M⁻¹ cm⁻¹ |
| `surface_charge_at_pH7` | Approximate charge sum over exposed side chains (D/E −1, K/R +1, H +0.1) | Elementary charges |
| `surface_gravy` | Mean Kyte–Doolittle hydropathy over exposed domain residues | Kyte–Doolittle scale |
| `frac_charged_surface` | Fraction of exposed domain residues that are D, E, K, R, or H | Fraction, 0–1 |
| `n_salt_bridges_per100` | Count of acidic–basic residue pairs with a charged atom pair within 4 Å and at least one residue in the domain, normalized by modeled domain length | Pairs per 100 residues |

## Exact-domain pair comparisons

`{OG}_{domain}_pairs.csv` in ZIP 03 has one row per successful TM-align
comparison. Failed comparisons have no row. With no usable sequence alignment
for a pair, its sequence identity, BLOSUM62 score, and aligned column count
are empty. The length outlier flags refer to eligibility for structural
peripherality scoring. The pair table includes those pairs whenever TM-align
succeeded.

| Column | Meaning | Units or scale |
| --- | --- | --- |
| `orthogroup` | Orthogroup ID | ID |
| `domain_label` | Exact domain or domain copy label | ID |
| `acc_a` | Protein accession for the first member | ID |
| `acc_b` | Protein accession for the second member | ID |
| `tm_norm_chain1` | TM-score normalized by the first member's chain length | TM-score, 0–1 |
| `tm_norm_chain2` | TM-score normalized by the second member's chain length | TM-score, 0–1 |
| `tm_avg` | Mean of the two chain-normalized TM-scores | TM-score, 0–1 |
| `rmsd` | Root-mean-square distance of structurally aligned residues after superposition | Å |
| `column_identity` | Exact residue matches divided by alignment columns with at least one residue | Fraction, 0–1 |
| `shorter_identity` | Exact residue matches divided by the length of the shorter ungapped sequence | Fraction, 0–1 |
| `blosum62_norm` | Sum of BLOSUM62 pair scores over columns with two residues, divided by the mean of the two self-match sums over those columns | Unitless similarity |
| `aligned_cols` | Alignment columns with at least one residue | Count |
| `outlier_a` | First member was length-filtered under the structural screen rule | Boolean |
| `outlier_b` | Second member was length-filtered under the structural screen rule | Boolean |
| `outlier_pair` | At least one member was length-filtered. Length flags are `False` if the length filter could not be applied. | Boolean |
| `length_mean` | Mean ungapped domain length in the family alignment, empty if unavailable | Residues |
| `length_std` | Standard deviation of ungapped domain length in the family alignment, empty if unavailable | Residues |
| `domain` | Same exact domain label as `domain_label` | ID |
