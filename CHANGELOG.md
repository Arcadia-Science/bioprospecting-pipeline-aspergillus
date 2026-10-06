# Changelog

Historical record of pipeline-refactor delivery, captured as the checklists that drove each phase. Design rationale lives in `ARCHITECTURE.md`; this file is the "what got built when" log.

## 2026-10-05 — prefer longer, similarly scoring CATH hits during tiling

- For each viable seed hit, consider longer same-CATH hits within 50 bits that
  cover at least 80% of the seed's query span. Select the longest segment that
  survives the existing overlap, trimming, and coverage rules; keep the seed if
  none improves its retained length. The score window does not chain.
- Preserve the selected hit's own target and bit score alongside its coordinates.
  Expose `tiling_bits_window` and `tiling_min_seed_overlap` in the domain-splitting
  config, independently of the CATH-merging settings.
- Local OG0001458 replay: 142 tiles become 101, one per structured protein, all
  labeled `1.10.510.10` and assigned to one structural subtype. A0A0F8V2Q4 uses
  residues 6–305 from the 794-bit hit. Downstream scoring was not rerun.

## 2026-10-05 — anchor CATH merging to the tile-defining hit

- Preserve the defining hit's original bit score through trimming and use it as
  the reference for competing CATH labels. A weaker contained hit can no longer
  lower the merge threshold after the defining hit is trimmed out of containment.
- Require competing hits to pass the same minimum span and target-coverage gates
  as tiling. Tiling boundaries and OG-wide transitive merge propagation are unchanged.
- Require at least 80% overlap of both the tile and competing hit's query span,
  allowing modest boundary differences while rejecting mismatched extents.
  Expose this threshold as `analysis.domain_splitting.min_reciprocal_overlap`.
- Add a regression using OG0001458 / A0A0F8V2Q4 hits, where the old rule admitted
  a 224-bit rival against a 258-bit contained hit instead of the 304-bit defining hit.

## 2026-09-30 — require explicit resume for an existing run ID

- Add an uncached Nextflow preflight that reserves the run's S3 prefix and
  refuses existing runs without `-resume`, with recovery instructions. Legacy
  outputs are detected too; pre-uploaded provenance does not count as a run.
- Keep the preflight's downstream input constant so resume still reuses cached
  analysis tasks. Rebuild the AWS worker image to include the new preflight CLI.

## 2026-09-29 — retry Batch host termination and document AWS recovery

- Set `aws.batch.maxSpotAttempts = 5` in the AWS profile. Host termination can
  fail a Batch job even when its command reports exit code 0; the existing
  exit-code retry rule alone missed this and aborted the human-473 run.
- Add an AWS run guide covering image pinning, explicit cohorts, isolated launch
  state, monitoring, resume, output verification, and orchestrator placement.
  Remove superseded AWS plans and the one-time review-change summary.

## 2026-09-24 — compare both score scales; default to rescaled z

- Domain details show original z, rescaled z and effect side by side. Each score
  gets a red outline when its own cutoff flag is set, independent of the active
  column. Missing scores have no outline.
- New runs default to rescaled flags and ranking. Explicit original/effect
  settings remain available; legacy outputs without a score basis retain their
  original-score interpretation. Regenerate triage and figures to apply this.

## 2026-09-24 — retire uncalibrated p/q selection

- Remove normal-tail p, BH q, censoring, FDR flags/counts, and their configuration.
  Original/rescaled scores, effects and scale diagnostics remain unchanged.
- Original/rescaled views rank by their matching flag count and maximum score;
  effect view ranks directly by effect percentile. Cutoffs are screening rules.
- Gallery, plots, briefs and MCP use the recorded score basis. Legacy probability
  fields are ignored; exports use schema 2. Regenerate triage and figures to
  refresh saved artifacts. MCP's `fdr` option and FDR-specific keys are retired.
- Cached 430-OG replay: all 45,816 rows preserve scores, effects and score flags.
  Top-50 overlap with the preceding commit: 50/50 original, 50/50 rescaled,
  24/50 effect. Top-500 overlap: 403, 370 and 210 respectively.

## 2026-09-24 — remaining review fixes

- IsolationForest and SHAP now use unweighted standardized features. Fixed
  weights remain confined to PCA plots and the Mahalanobis reference. Methods
  no longer claim that scaling corrects correlated detector features.
- Constant/all-missing feature families persist explicit unscorable rows with
  missing scores. Initial physchem flags and rollups share the MAD/SD fallback.
- Acquisition distinguishes confirmed absence from transfer errors, retains
  successful checkpoints, and retries failed work. Sequence transfer errors
  also block completion; failed forced refreshes invalidate old completion lists.
- Structural pair filenames and their domain column preserve copy labels;
  plots read each family's evidence and omit ambiguous legacy copy tables.
- MCP validates explicit run identity for JSON/HTML as well as CSV, requires
  scored comparison modalities for the functional-novelty shortlist, and labels
  missing evidence explicitly. Unflagged comparisons do not prove conservation.
- Scoping tables persist generation bounds in `.meta.csv` sidecars, even for
  zero hits. MCP and briefs reject unknown or unsupported query bounds; old
  tables need a domain-scoping rerun. Empty structural results retain headers.
- Literature packet hashes include driver directions and modality signatures;
  previous assessments become stale when the finding changes.
- SHAP descriptions and display legends identify signed isolation-path-length
  contributions and shares of positive attribution, without anomaly-score
  additivity or biochemical causal claims.
- Nextflow RF reduction uses the filename expected by the status-plot reader.
- Validation: 572 pipeline/core tests, 76 MCP tests, and 3 actual Nextflow
  workflow tests passed; Ruff and formatting checks passed. Gallery layout
  tests no longer depend on live S3 or test ordering. A comparison against the
  preceding implementation on 15 synthetic families found identical anomaly
  scores, PCA coordinates and Mahalanobis distances. Zero-MAD flag corrections
  are covered separately. No full biological rerun or archived artifact update
  was performed; raw cohort feature matrices were not cached locally.

## 2026-09-24 — critical review fixes

- Normal-tail/BH values are explicitly **uncalibrated heuristics** in methods,
  triage summaries, the gallery, and MCP descriptions. The existing scores,
  flags, schema names, and ranking rules are retained; no 5% FDR guarantee or
  independence-based confidence claim is made. Calibrating a biological null
  remains future work.
- Supersplit keeps a sole complete protein's positional seed assignments and
  marks those segments ambiguous/unscored because no independent same-slot
  reference exists. Partial proteins still use the structural anchors; the
  sole seed's lobes can no longer swap families unnoticed.
- Triage retains original and rescaled winner provenance. Gallery, MCP, and
  briefs carry copy-specific sources and per-modality spans; physicochemical
  drivers come from the exact winning protein ID. A shared span is emitted only
  when the scored modalities agree; ambiguous legacy copy matches remain unknown.
- Limited acquisition no longer publishes full-proteome completion lists or
  replaces the full sequence collection. Full completion lists follow sequence
  upload. Old truncated smoke-run lists require one forced acquisition rerun.
- Domain-tree execution failures propagate and remain retryable. Existing
  summaries containing error rows are retried; legitimate insufficient-data
  skips remain reusable.
- Every Nextflow stage uses `--config`. The old `--run_step_config` override is
  rejected; custom Batch config paths must be accessible in the workers.
- Nextflow reductions read the current run's S3 summaries after synchronous
  aggregate uploads. The unsafe `--driver_source local` workflow override is
  rejected; standalone Python CLIs still support local inputs.
- Verification: **556 offline pipeline/core tests**, **64 MCP tests**, and
  **3 actual Nextflow workflow tests** passed. The Nextflow tests replace
  biological/network work at task boundaries and verify rendered commands and
  preflight rejection; AWS configuration was also evaluated without submitting jobs.
- Replayed all 430 gate-passing OGs and compared with the preceding corrected
  output: all existing columns and row order are exact across 45,816 joined rows
  under each of the three orderings. This replay uses existing measurements;
  it does not rerun domain splitting or other biological computations.

## 2026-09-23 — triage review fixes

- Effects, percentiles, and scale diagnostics now use scored members with finite raw measurements.
  Unscored rows remain visible with their raw measurements, but no effect or percentile.
- Original copy families are enriched before collapsing domain labels. Raw measurement, effect,
  and length-filter status follow the original-z winner; rescaled z and its scale diagnostic
  follow the independent rescaled-z winner. The join preserves these original family baselines.
- Triage and standalone top-table functions reapply the requested threshold to both score versions.
  Physchem mirrors its original score; absent rescaled scores remain unflagged.
- Mixed old/new scoring files retain scale diagnostics even when other families contain copies.
  Without a rescaled score, the original-z winner supplies the diagnostic on the rescaled basis.
- Gallery sorting uses full numeric precision; rounding is applied only to displayed values.
- `analysis.presentation.triage_sort_by` now reaches local and Batch triage; `--sort-by` overrides
  it for one invocation (`make triage TRIAGE_FLAGS="--sort-by effect"`). The default remains `z`.
- Corrected censoring documentation: FDR decisions and uncensored q-values are unchanged;
  censored q-values increase and tie.
- Validation: **542 offline tests passed, 4 deselected**, including regressions through gather,
  reduce, and written CSVs for copy baselines, excluded members, and changed thresholds.
  Includes CLI/config ranking selection and executed gallery JavaScript sorting regressions.
- Compared pre-fix and corrected triage using `testbed/data/{physchem,patristic,structural}.csv.gz`
  from `2026_08_human473`, reconstructing rescaled scores with the production transforms. The
  run's S3 `summaries/domain_index.csv` confirms that all **430 gate-passing OGs** are covered;
  the other 43 of the 473 input OGs had closed gates. Compared all 45,816 joined rows under each
  ordering, with annotation and structure-availability lookups skipped in both runs. Original
  and rescaled z, p/q, flags, agreement counts, and both z-based row orderings match exactly.
  Physchem and patristic effects also match. Structural rows incorrectly receiving an effect
  fall **1,049 → 0**; unscored rows among the 50 largest structural effects fall **39 → 0**.
  With corrected structural effects/percentiles, the cross-modality effect ordering retains
  43 of the prior top 50 and 496 of the prior top 500. This is a triage replay of existing
  measurements, not a rerun of alignments or trees. Cached data contain no copy rows; copy
  behavior is covered by synthetic regressions.
- `scripts/verify_triage_scoring.py` reproduces the comparison from a pinned Git baseline,
  with an optional read-only S3 fetch that rebuilds the input cache (including archived
  physchem raw scores). See the README command; no external author-specific script is needed.

## 2026-09-22 — additive dual-z scoring, effect sizes, p-value censoring

- **Two z-scores per modality, side by side — nothing existing changed value.** `<modality>_z` keeps
  today's numbers exactly; `<modality>_z_rescaled` is a SECOND MAD-z over the same members on a
  better-behaved scale (`log(1 - mean_tm)` for structural via `STRUCTURAL_Z_SCALE`,
  `sqrt(mean_dist)` for patristic via `PATRISTIC_Z_SCALE`), each with its own 3.5 flag and its own
  agreement counter. TM is bounded above by 1 and conserved families crowd the bound, collapsing the
  MAD — the score was reporting how *uniform* a family is rather than how *unusual* a member is, in
  92% of families. Corpus max z 1,807 → 443.9 structural, 49,092 → 26,065 patristic; **zero rows
  gain a flag** on either axis. Patristic uses `sqrt` and not `log` because `log` overshoots: under
  it the median family flags nothing. Physchem has no rescale, so `physchem_z_rescaled` is an
  explicit copy — it keeps the aggregates free of special-casing and acts as a built-in control.
  Addresses the long-standing `FUTURE_WORK.md` entry on implausible structural z; see there for what
  remains open.
- **Effect sizes — "by how much", which z cannot answer.** Each modality carries the raw statistic
  it was scored from (`<modality>_raw`) plus `<modality>_effect` (distance from the family median in
  that statistic's own units) and `<modality>_effect_pct` (its within-modality percentile). The
  percentile is what makes cross-modality comparison meaningful: the three raw units are
  incommensurable, so a bare max over them is won by whichever has the largest numeric scale. Also
  `<modality>_degenerate_scale`, marking families whose MAD is below 1% of the corpus median —
  measured on the scale the rescaled z actually divides by, and **marked, never dropped**, since
  dropping shrinks the BH denominator.
- **Physchem data-loss fix.** `compute_physchem_peripherality` computed `iso_score` and then
  discarded it, so physchem — the reference modality — was the one axis with no effect size.
- **p-values censored at z = 8 before BH** (`P_CENSOR_Z`), with `<modality>_p_censored` marking
  affected rows. Removes the `erfc` underflow to exactly 0.0 above z ≈ 39 (554 structural, 64
  patristic rows), which was passing BH unconditionally. The floor sits nine orders of magnitude
  below the Bonferroni bound so **FDR flags and uncensored q-values are unchanged**; censored
  q-values increase and tie; `_apply_fdr` raises if the constant is
  lowered into the range where it could. The FDR layer stays on the original z only.
- **Ordering is a parameter, not a rewrite.** `sort_by` on `cross_modality` / `reduce` takes `"z"`
  (default, bit-for-bit the previous key), `"z_rescaled"` or `"effect"`; new aggregates
  `n_modalities_flagging_rescaled`, `max_z_rescaled`, `max_effect_pct` are emitted alongside the
  untouched `max_z` / `min_q`. The gallery gained matching columns without displacing `min_q` or
  changing its default sort.
- **Also:** `gather` now reads physchem over every OG rather than only pre-flagged ones (was
  stranded on an unmerged branch) — selecting on the outcome of the z-cut before applying BH
  truncated the FDR family and made surviving q values anti-conservative.
- **Migration.** Per-OG structural and patristic CSVs gained `*_z_rescaled` / `is_*_outlier_rescaled`,
  and the physchem per-member CSV gained `iso_score`. All are optional on read, so **stale CSVs do
  not break** — the rescaled columns come back NaN/False and the effect columns NaN, per the
  documented "not measured" contract. But the new columns are only populated by re-running the
  per-OG scoring steps; a triage-only re-run over old artifacts will emit them empty.
- **Not implemented, deliberately:** the calibrated score and `null_reference.py`. It saturates
  (8.4% of structural rows at the ceiling; its top 500 holds two distinct values), so it is a
  tie-break rather than a primary key. Derived family size and `max_calibrated` are omitted with it
  — they were its only consumers.
- **Verification.** Checked against `aspergillus_rescale_ground_truth.tsv` (1,686 rows) over run
  `2026_08_human473`: every corpus checksum exact, `z_old` unmoved on every row, `z_new` exact,
  0 flags gained, physchem identical, and the set of rows changing state is exactly the expected set.
- **Tests / lint.** 515 passed, 4 deselected (baseline 484). New coverage for the dual-z invariant,
  the `_Z_BASIS` map pinned against the modality libs' own transforms, degenerate-scale on the log
  scale vs raw TM, effect orientation and percentile bounds, censoring parity against the uncensored
  implementation, the `sort_by` default reproducing the previous ordering, and an end-to-end
  `triage()` test asserting the shipped CSV carries no merge-suffixed columns. `ruff check` and
  `ruff format --check` clean.

## 2026-07-23 — asp-core: single-source shared vocabulary + contract

- **New `asp-core` package (stdlib-only).** The concepts multiple consumers had to agree on were
  duplicated as comment-synced copies across the pipeline, the MCP server, the gallery JS, and the
  brief scripts. They now have ONE definition in a tiny dependency-free package installed in every
  env (pipeline, MCP `outlier-scope`, CI): the modality order + glyph codec
  (`encode`/`parse_protein_signature`, `build_sibling_context`), the signature classifier +
  `SIGNATURE_NOTES` + `signature_label`, the 14-feature physchem registry, the driver thresholds,
  the tab10 driver **colours** + alpha ramps, and the **Grantham / driver-distance** tables
  (`substitution.py`). Consumers import instead of copying; the gallery JS is now *generated* from
  asp-core via a `<script id="gallery-constants">` block rather than transcribed.
- **Grantham persisted; MCP divergence tools are pure readers.** `domain_scoping` now writes
  `grantham` + `driver_divergence` columns into the divergent CSV. `analyze_domain_divergence` /
  `analyze_structural_divergence` **require** the precomputed table and **hard-stop** (raise) if it
  is absent — the on-the-fly MSA/FAMSA recompute fallback and the read-time Grantham overlay are
  gone (~355 lines deleted from `mcp/server.py`; `pyfamsa` dropped from `mcp/requirements.txt`).
  `verify_divergence.py` stays an independent oracle.
- **Migration.** The divergent CSV schema gained two columns, so divergent CSVs from prior runs must
  be regenerated by re-running the `domain_scoping` stage; the MCP hard-stops on a stale table with a
  "regenerate" message.
- **Tests / lint.** New `asp-core/tests` (codec round-trip, classifier, substitution, colours) +
  `test_domain_scoping.py`; MCP gains hard-stop + grantham-from-CSV cases. Full offline suite green
  (338 passed); `ruff` (0.4.8) clean.

## 2026-07-22 — driver visuals refined, Arcadia default, run-id + env hardening

- **Driver squares refined (gallery + briefs share one system).** Both triangles now fill
  **continuously**: top-right = z (red higher / blue lower, opacity ∝ |z|), bottom-left = the
  IsolationForest attribution as a **greyscale** intensity (magnitude only, no direction). A **dot**
  marks each signal that crosses the driver threshold (|z| ≥ 2, or 15% share), and exact z +
  attribution are shown on **hover**. This replaces the earlier gated fill and the purple
  "multivariate-only" hue (which dominated the panel). In the candidate brief the panel is a greyscale
  legend (`100% … 0% of IF signal`) and a red/blue legend (`HIGH … LOW for OG`) flanking the squares,
  with the property names alongside.
- **Cross-domain context moved onto the figure.** The brief's standalone "Cross-domain context"
  sub-section is dropped; the per-domain modality glyph now rides on the section-2 architecture domain
  labels (`domain1 --- | domain2 -o-`) with a prose legend. `_sibling_domains` and its CSS were removed.
- **Arcadia styling is the default.** Figures default to `STYLE=arcadia`; candidate briefs default to
  `arcadia_accessible` (WCAG 2.1 AA). `STYLE=default` / `--style default` restores the legacy look.
- **Run-id resolution hardened.** The figures notebook reconciles its run-id from the gallery meta
  sidecar (`figures.reconcile_run_id_with_gallery_meta`), so a standalone `make figures` renders the
  run whose summaries/triage are on disk rather than a stale `pipeline.lock` run-id.
- **Literature stance fix.** The candidate-brief renderer now recognises the `NOVEL_GAP` stance token
  (the `save_literature` enum form); it previously fell through to `UNCLEAR`.
- **Env.** Pinned `cryptography==44.0.1` (`envs/dev.yml` pip section + `pipeline/pyproject.toml` dev
  extra): `moto` otherwise resolves the newest cryptography, which ships no osx-64 wheel and triggers a
  Rust source build that fails under Rosetta.
- **Tests / lint.** `test_figures.py` covers the run-id reconcile + greyscale driver viz; full offline
  suite green (317 passed); `ruff` (0.4.8) clean repo-wide.

## 2026-07-22 — cross-domain (sibling) outlier context in triage / MCP / briefs

- **New per-protein context.** `lib.triage.annotate_sibling_domains` adds to `cross_modality.csv`,
  for every (OG, accession) protein, whether OTHER domains of the same protein are also flagged and
  for the **same** or a **different** modality: columns `n_protein_domains`,
  `n_sibling_domains_flagged`, `sibling_flagged`, `sibling_same_modalities`,
  `sibling_diff_modalities`, and a compact **3-state** `protein_domain_signature`
  (`domain1:-o·|domain2:···`; order patristic, physchem, structural — `o` outlier / `-` tested-clean /
  `·` **not scored**). The canonical carrier is the signature string; `build_sibling_context` +
  `parse_protein_signature` are the shared helpers.
- **Distinguishes "not scored" from "tested-clean".** Per-modality state comes from the row (`o` if
  flagged, `-` if the modality produced a z, `·` if not). Domains a protein *has* but that no modality
  scored are recovered from the per-OG `domain_presence.csv` (`_load_domain_presence_inventory`) and
  shown as all-`·`, so they no longer vanish and a `-` never masquerades as "no data".
- **Surfaced everywhere (codified, not model-authored).** MCP `get_domain_detail` returns a
  `sibling_summary` (parses the signature → full 3-state per-domain breakdown + same/different flag);
  the candidate brief shows the per-domain modality glyph inline on each architecture domain label in
  the "Variable sites" section (`o` outlier / `-` tested-clean / `·` not scored, with a prose legend),
  so a flagged sibling domain is visible at a glance; the gallery detail panel shows the signature +
  summary line. (The earlier standalone "Cross-domain context" sub-section was replaced by these
  inline glyphs — see the 2026-07-22 driver-visuals entry above.)
- **Tests.** `test_triage.py` (3-state context, signature round-trip/padding, clean-vs-unscored,
  inventory-recovered domains, natural sort, empty-frame) + `test_figures.py` gallery block; MCP +
  brief helpers validated. Full offline suite green.

## 2026-07-22 — physchem drivers: add the "true" IsolationForest attribution alongside z

- **Second driver signal.** `lib/domain_properties.run_outlier_analysis` now also emits, per feature,
  a **SHAP IsolationForest attribution** (`shap.TreeExplainer` over the fitted forest, on the same
  weighted matrix it was trained on) — the causal "what made this domain an outlier" signal, next to
  the existing univariate z (the marginal "how unusual is this property" signal). New columns
  `{feature}_attr` (raw) + `top_drivers_iforest`; attribution is explanatory-only (a shap failure
  falls back to empty `*_attr` columns and never affects the flag). Sign oriented empirically so it
  survives shap-version convention changes. New constant `DRIVER_ATTR_SHARE_THRESHOLD = 0.15`.
- **Both signals surfaced everywhere.** `outlier_summary.csv` carries `{feature}_attr` +
  `{feature}_attr_share`; the gallery (`index.html`) and candidate briefs render a **diagonally-split
  square** per feature — top-right = z (red higher / blue lower), bottom-left = attribution share (a
  **greyscale** intensity, darker = larger share). Both triangles fill continuously; a **dot** marks a
  signal crossing the driver threshold (|z| ≥ 2, or 15% share), and exact values are on hover. MCP
  `get_domain_detail` / `list_functional_novelty_candidates` return `attr_share` per driver and rank
  by it when present. (See the 2026-07-22 driver-visuals entry above for the final rendering.)
- **Env.** Pinned `shap==0.51.0` in `envs/dev.yml` (pip section).
- **Tests.** Added attribution unit tests (`test_domain_properties.py`: emits `*_attr`, credits the
  true driver, share-formatter, shap-missing fallback), CSV + gallery-viz regression tests
  (`test_figures.py`). Full offline suite green.
- **Doc drift fix (same PR).** Corrected stale `foldseek=10.941cd33` → `9.427df8a` in
  `README.md` / `METHODS.md` / `data/reference/README.md` (the env pins v9 for Rosetta/AVX2).

## 2026-07-20 — remove the TED (`per_protein`) method; CATH is the sole domain splitter

- **Removed the TED / `per_protein` domain-splitting method entirely.** The structural CATH method
  (`lib/cath_domain_splitting.py`) is now the only way domains are called. Deleted the TED
  algorithm — TED lookup + overlap resolution + KDE clustering, the Pfam-A/`hmmscan` fallback, HMM
  projection, consensus-architecture reconciliation, TM-align fold-redundancy detection, and
  `process_orthogroup` — from the domain-splitting library (~1,950 of 2,705 lines).
- **Renamed `lib/domain_splitting.py` → `lib/domain_common.py`.** What survived the cull is a shared
  substrate (S3/PDB IO, MSA/FASTA loaders, the domain-label grammar, and the manifest/FASTA
  writers) that the CATH splitter and every downstream step import; the old name no longer fit. All
  `import domain_splitting as ds` sites were repointed (no compat shim). The pipeline **step** is
  still named `domain_splitting` (registry, S3 output dirs, Nextflow process unchanged).
- **Collapsed method selection.** Removed the `domain_method` and `enable_subclustering`
  knobs/flags/params everywhere: `lib/dispatch.py`, `steps/run_step.py`,
  `steps/domain_splitting.py`, `nextflow.config`, `modules/analysis.nf`, and the Makefile. The CATH
  `supersplit` knob stays.
- **Removed TED/Pfam acquisition.** Deleted `steps/acquire/acquire_ted.py`,
  `steps/acquire/acquire_pfam.py`, and the `ACQUIRE_TED` / `ACQUIRE_PFAM` Nextflow processes; the
  acquire bootstrap is now structures → CATH. Dropped the `afdb.ted_lookup_pickle` and
  `afdb.pfam_hmm` config keys + `pipeline.yaml` entries (`afdb.present_genes_dir` stays — CATH uses
  it for accession→UPID/S3-key resolution). `hmmer` is retained in `envs/dev.yml` for future use.
- **Deleted `scripts/ab_fold_redundancy.py`** (a TED fold-redundancy A/B diagnostic) along with its
  only-remaining-consumer helpers (`detect_multimodal_within_tms`, the within-cluster TM trio, and
  the `KDE_*` constants).
- **Tests:** renamed `test_domain_splitting.py` → `test_domain_common.py` (kept the shared-helper
  tests, dropped the TED-only ones); pruned the `per_protein` cases from `test_dispatch` /
  `test_run_step` / `test_steps`; rewrote both `test_integration_*` end-to-end tests to drive the
  CATH splitter (CATH50 + `present_genes` fixtures instead of the TED pickle / Pfam HMM).
- Docs scrubbed of the two-method / `DOMAIN_METHOD` framing across README, ARCHITECTURE, Methods,
  FUTURE_WORK, and the pipeline/nextflow READMEs.

## 2026-07-17 — revert to a local-only Nextflow architecture

- **Removed the unbuilt AWS Batch path.** Deleted `pipeline/nextflow/Dockerfile`,
  `environment.container.yml`, `build_and_push.sh`, and `NEXT_STEPS.md`; dropped the `awsbatch`
  and `tower` profiles + the `step_mem` map (and its `memory{}` consumer) from
  `nextflow.config`/`modules/analysis.nf`. Nextflow `-profile local` is now the single execution
  paradigm. **S3 stays as the data store** (inputs read from S3, artifacts stream to S3) — only
  cloud *execution* was removed.
- **Removed the Snakemake orchestrator.** Deleted `pipeline/Snakefile`, the `snakemake*` Make
  targets (renamed the shared `SNAKE_MODE` var → `MODE`), and the `snakemake` dependency from
  `envs/dev.yml` + `pipeline/pyproject.toml [dev]`.
- **CATH50 provisioning is now local-only.** `ensure_cath_reference` no longer downloads from S3;
  it validates the local DB + domain list and fails fast (naming the missing files + the acquire
  step) if absent. Provision once up front with `make stage-cath` /
  `python -m aspergillus_bioutility.steps.acquire.acquire_cath` (`foldseek databases CATH50` + a
  domain-list curl). Removed the `cath.{bucket,db_prefix,domain_list_key}` config keys +
  `pipeline.yaml` entries, and `acquire_cath`'s S3 pull/upload. This also retires the earlier
  per-OG lazy-download concurrency race (there is no download in the analysis hot path anymore).
- **Trimmed the acquisition bootstrap to local builders** — dropped the `--upload` S3-staging
  halves of `acquire_ted` / `acquire_pfam` (they existed only for ephemeral Batch workers).
- **Pinned `envs/dev.yml` to exact versions** for reproducibility (foldseek `9.427df8a` — the v10
  bioconda macOS build is AVX2-only and SIGILLs under Rosetta on Apple Silicon; nextflow `26.04.6`;
  openjdk `23.0.2`; plus the full scientific stack).
- Docs scrubbed of AWS Batch / container / "AWS-scale" framing across README, ARCHITECTURE,
  Methods, and the pipeline/nextflow READMEs.

## 2026-07-15 — `msa_complexity` per-OG step + `acquire_structures --verify`

- **New per-OG step `msa_complexity`** (`lib/msa_complexity.py`, `steps/msa_complexity.py`,
  Snakefile rule + aggregate + `TARGETS`; runs in **both** modes). Scores each OG's whole-OG
  NovelTree MSA into per-column normalised Shannon entropy (÷ `ln 20`), gap fraction, ungapped
  length CV, and sampled pairwise identity (cap 200 pairs, seed 0). Ported verbatim from
  `msa_complexity.ipynb` (cells 6/10/12/16; now quarantined to `notebooks/legacy/`). The **`composite_difficulty`**
  score (min-max `length_cv` + weight-normalised mean, then `composite_zscore` across the run) is
  **corpus-relative**, so it is computed at **aggregate** time, not per-OG — the per-OG step emits
  only the raw components (`aggregate_index` / `compute_composite` add the composite). Triage joins
  it as a **covariate** (`in_high_difficulty_alignment`, `composite_zscore ≥ 1.0`), contextualising
  outliers that sit in hypervariable/gappy alignments **without** counting toward
  `n_modalities_flagging`. The source notebook's optional **Pythia** phylogenetic-difficulty
  section (needs `pypythia` + `raxml-ng`) was intentionally **not** ported — out of scope.
- **`acquire_structures --verify`** — a **read-only S3 integrity audit** (NOT offline: makes S3
  list/get calls, downloads nothing). Per completed proteome it compares UniProt-TSV accessions vs
  S3 PDBs vs S3 FASTA and writes `verification_detail/` + `v6_verification.csv`; exits non-zero on
  genuine problems (missing structures / dups / overlap). Ported from `afdb_download.ipynb` §7.
- Docs updated (README, ARCHITECTURE, Methods).

## 2026-07-15 — fold-CATH + supersplit are now the pipeline defaults

- **`domain_method` default flipped `per_protein` → `foldseek_cath`**, and **`supersplit` default
  `false` → `true`**. `make snakemake` / `make nextflow` / `run_step` now use structural fold-CATH
  domain splitting with within-protein subtype supersplitting out of the box. Opt out with
  `DOMAIN_METHOD=per_protein` and/or `SUPERSPLIT=false` (Snakemake/Make) or `--domain_method` /
  `--supersplit false` (Nextflow/run_step).
- Changed the defaults in every orchestrator layer: `Snakefile` dispatch, `steps/run_step.py`
  CLI, `nextflow/nextflow.config`, and the `Makefile` variables. The `cath_domain_splitting`
  library-function default stays `supersplit=False` (internal API; orchestrators pass explicitly).
- **Behavioural implications now on by default:** foldseek + the CATH50 reference are required
  (auto-fetched), and structureless taxa are dropped (fold-CATH is structured-members-only) —
  use `DOMAIN_METHOD=per_protein` if you need them covered via HMM projection.
- Docs updated throughout (README, ARCHITECTURE, Methods, Makefile, nextflow README) + a new
  `run_step` unit test asserting the foldseek_cath/supersplit default dispatch. Verified: 281
  tests pass, snakemake dry-run + nextflow config parse clean.

## 2026-07-13 — Nextflow port (analysis + acquisition), coexists with Snakemake

- **Nextflow orchestrator added** under `pipeline/nextflow/` for AWS-scale
  per-OG parallelization. It **coexists** with the Snakefile — both call the same
  `lib.*.process_orthogroup` layer, so outputs match. `main.nf` reproduces the
  Snakemake DAG (dual anti-race deps, full/domain_only gating, per-rule CPU hints);
  `acquire.nf` is a separate once-per-species-set bootstrap (structures → TED →
  Pfam/CATH). Profiles: `local`, `conda`, `awsbatch`, `tower`. Full setup + the AWS
  prerequisites checklist live in `pipeline/nextflow/README.md`.
- **Shared fragment/aggregate layer extracted** to `lib/aggregate.py`
  (`write_fragment` / `concatenate_fragments`); the Snakefile now imports these
  (dedupe, no behaviour change) so the two orchestrators stay byte-for-byte in lockstep.
- **New per-task CLIs:** `steps/run_step.py` (single-OG dispatcher mirroring the
  Snakefile `run:` blocks), `steps/aggregate_step.py` (concat + cross-OG discordance),
  `steps/make_figures.py` (flag-driven front-end that drives the figures notebook),
  and `steps/acquire/{structures,ted,pfam,cath}.py` (the four notebook bootstrap steps,
  now idempotent + parameterized with a `--test` smoke mode). `triage_outliers.py`
  gained `--run-id` / `--project-root` for ephemeral tasks.
- **Container:** `nextflow/Dockerfile` + `environment.container.yml` + `build_and_push.sh`.
- **Makefile:** `make nextflow` / `make nextflow-acquire` convenience targets.
- **Verified:** full-DAG `-stub-run` (full=43 / domain_only=31 tasks), a real single-OG
  `domain_only` run (OG0000220, 255 members, status ok), 12 new unit tests, and the
  existing 280-test suite still green.
- **Local-first:** the `local` profile is the verified parity target (per-OG tasks
  `chdir` to the repo so reference data resolves as under Snakemake). AWS Batch needs
  reference-data S3 staging — documented as deferred in the nextflow README.

## 2026-07-08 — Per-OG structural alignment step + second 3D viewer in the candidate brief

**New pipeline step `og_structural_alignment`** (`lib/og_structural_alignment.py`, `steps/`,
Snakefile rule + `aggregate_og_structural_alignment` + `TARGETS`). For each OG it TM-aligns every
structured member's full AlphaFold chain onto the OG **medoid** (highest mean TM to the rest — read
from `tm_scores`' pairwise table in full mode; median-length member as fallback), capturing a 4×4
transform per member. It also computes **focal-domain-centred** transforms for every base domain
carried by >3 members (`MIN_DOMAIN_ABUNDANCE`), fitting on that domain's Cα alone so single- and
multi-domain members co-align on the domain instead of scattering under a whole-chain compromise.
Emits two artifacts: **Artifact A** (`paths.og_structural_alignment`) — a compact transforms JSON
(reference + per-member `transform`/`domain_transforms`/`domain_tm`/`tm_to_reference`/`mean_plddt`/
manifest `domains`, plus `domains_precomputed`) that drives the in-brief viewer; and **Artifact B**
(`paths.og_superposed_bundle`) — a PyMOL-ready `tar.gz` of pre-superposed PDBs + `view.pml`. Like
`structural_peripherality` it needs structures, so it runs in **both** modes and skips OGs with too
few structured members. Transform math verified numerically against `tmtools` (`member @ u.T + t`)
and BioPython's `Structure.transform`.

**Second 3D viewer in the candidate brief** (`scripts/render_og_alignment_viewer.py`, wired via
`build_candidate_brief.py` + `render_candidate_brief._og_alignment_block`, "section 5", directly
below the single-protein viewer). A multi-model 3Dmol.js overlay of a spread of OG members (focal +
reference + nearest/most-divergent by TM, cap ~10), every annotated domain coloured with the shared
`brief_style.domain_colors` map (agrees with the 2D architecture plots), focal protein opaque with
its divergent residues highlighted, per-comparator show/hide toggles, a domain legend, and a
"download the full superposed set for PyMOL" link. Prefers the focal-domain-centred frame when
available; degrades gracefully (missing Artifact A, `Bio.PDB`/`tmtools` not importable, <2 members,
`--no-structure`). No new dependencies (`tmtools`/`biopython` already present); MCP untouched.

**Review hardening (this pass):**
- `og_structural_alignment` now declares `tm_scores` as a direct Snakefile input in full mode, so the
  scheduler can't fire it before `tm_pairs` exists and silently fall back to the median-length
  reference — the medoid (and every stored transform) is now deterministic run-to-run.
- The brief's "download for PyMOL" link embeds the bundle as a base64 `data:` URI (self-contained,
  like the fonts/3Dmol/PDBs) instead of a raw `s3://` href that a browser can't fetch.
- The step re-gates after per-member TM-align failures (`too_few_superposed`) instead of emitting a
  degenerate 1-structure "alignment" with `status: ok`; the cache-skip now requires **both**
  artifacts present, so a crash between the two writes is repaired on rerun rather than skipped.
- The brief omits section 5 (with a clear warning) when the focal protein isn't among the superposed
  members, rather than rendering a viewer whose focal emphasis and lede would be meaningless.

## 2026-07-06 — Arcadia styling (`--style arcadia`) for figures + reports; figure UX; fold-CATH review hardening

**Revertible Arcadia styling, opt-in via `--style arcadia`** (default `default` is byte-for-byte
unchanged). Applies the Arcadia Science style guide. Two independent style universes, one flag each:
- **Matplotlib figures** (`make_figures.ipynb`): a semantic `STY` palette chosen by the
  `FIGURE_STYLE` env var — legacy colours in `default`; `arcadia_pycolor` named colours +
  `apc.mpl.setup()` fonts/rcParams in `arcadia`. Wired via `make figures STYLE=arcadia` and
  `build_figures_for_run.py --style arcadia`. Degrades gracefully (warns + falls back) if
  `arcadia_pycolor`/Atkinson fonts are missing, so figure generation never breaks. The
  peripherality heatmap uses the reversed `apc:sunset_r` under arcadia (high peripherality = the
  saturated end). The gallery `index.html` chrome (`lib/figures.py`) also rebrands under arcadia
  (Arcadia `:root` vars + Atkinson font stack); default gallery unchanged.
- **HTML candidate brief** (`scripts/render_*.py`): new shared `scripts/brief_style.py` palette
  (default = the brief's original tokens; arcadia = Arcadia brand palette + **embedded** Atkinson
  `@font-face`, so the report is self-contained). `--style {default,arcadia}` on
  `build_candidate_brief.py` / `render_candidate_brief.py` / `render_divergence_figure.py` /
  `render_structure_viewer.py`, threaded through `build()`; the divergence-figure residue ramp,
  panel accents (incl. the dark mechanism panel), and the 3Dmol cartoon colours all follow the
  palette. The MCP is untouched (it emits data, not HTML). `arcadia-pycolor` added to `envs/dev.yml`
  (optional — the renderers fall back to `default` without it).

**PCA panels.** Each per-`(OG, domain)` physchem-PCA panel now has a marginal length-distribution
strip on top — black = focal/kept sequences, grey = the too-short/long sequences the physchem
length filter excludes — with the filter bounds marked. Outlier labels sit slightly further right
of their dots for legibility.

**Candidate table (gallery).** The per-modality `patristic`/`physchem`/`structural` z-columns are
hidden by default (de-squashes the table); three checkboxes reveal each on demand. The aggregate
`n_mod` / `max z` / `modalities` columns stay visible.

**fold-CATH review hardening** (`lib/cath_domain_splitting.py`). Per-domain FASTA slices now come
from the PDB chain (same coordinate frame as the tiling coords — no silent row-drops when the
OG-FASTA and AlphaFold-model chain differ); `assign_domains` normalises foldseek's `query` field
(no silent whole-OG `no_clusters`); `theader` parsing tolerates descriptive headers;
`assign_subtypes` fails loudly on an unmapped `struct_subtype`; `segment_tm_matrix` cleans its tmp
dir + logs stderr + tolerates a missing alignment file; `--foldseek-threads` cap under `--parallel`.
Added integration tests for `process_orthogroup_cath` (happy + no-hits paths).

## 2026-07-04 — fold-CATH: `--supersplit` + ambiguous-segment exclusion; skip-summary fix

**`--supersplit` (opt-in, `foldseek_cath` only).** Splits a `struct_subtype` that recurs
within a single protein into separate positional/structural **slots**, each becoming its own
`domainN` — so e.g. a DEAD-box helicase's two RecA-like lobes become `domain1`/`domain2`
instead of `domain1_copy1`/`_copy2` pooled as one domain. The subtyping's CATH-H superfamily
is fold-level and its TM-clustering can chain the lobes into one subtype; supersplit resolves
that downstream: for a subtype whose max-segments-per-protein `k ≥ 2`, seed `k` slots from the
proteins that have all `k` (ordered N→C), build per-slot structural references, and assign
**every** segment — including proteins with only some of the `k` — to a slot by TM to the
references (optimal one-per-protein via `scipy.optimize.linear_sum_assignment`; lone segments by
best match). So a lone lobe is placed by **structure, not chain position**. New helper
`_assign_slots`; `assign_subtypes(..., supersplit=False)`.

**Ambiguous segments highlighted + excluded.** A segment is flagged `ambiguous=True` when it
fails to *prefer* one slot — the gap between its best and second-best slot TM is below
`ambig_margin` (default **0.10**). (An earlier absolute rule — "second slot ≥ 0.5" — was wrong:
folds within one CATH superfamily are all broadly similar, so a cleanly-assigned lobe still
scores moderately on the other slot; on OG0000544 it flagged 291/296. The gap/discrimination
test flags only genuine near-ties — 0/296 on OG0000544, which is correct: every RecA lobe
prefers its own slot. Over-*long* segments are a separate concern, handled by the downstream
length filter, not this flag.) Ambiguous segments are **recorded in the manifest**
(visible/highlighted) but **excluded from every scored artifact** — per-domain FASTAs, sliced
PDBs, complete-members — so they never enter any outlier baseline (median / MAD / PCA /
IsolationForest). `structural_peripherality` `_domain_pdb_uris_for_og` skips `ambiguous=True`
rows (mirrors the `has_structure=False` skip);
`write_domain_manifest` gained an additive `ambiguous` passthrough (no-op for the TED path).

**Skip-summary fix.** `process_orthogroup_cath`'s skip-if-exists path returned a bare dict
(no `n_clusters` etc.), so a resumed run rebuilt `domain_index.csv` without those columns and
`make figures` crashed (`KeyError: n_clusters`). Now it rebuilds the full summary from the
existing manifest (`_summary_from_manifest`), mirroring the TED path.

- **Toggle.** `--supersplit` (step CLI) / `SUPERSPLIT=true` (Makefile) / `supersplit=true`
  (Snakemake `--config`) → `process_orthogroup_cath(supersplit=…)`. Default off.
- **Quieter console.** `run_foldseek_search` now captures foldseek's (very verbose) stdout/stderr
  (`capture_output=True`; stderr tail logged only on failure), so a `foldseek_cath` run no longer
  floods the terminal / buries Snakemake's progress output. (The subtyping search was already quiet.)
- **Run-id-scoped Snakemake fragments.** The per-OG sentinel/summary fragments now live at
  `data/summaries/_fragments/<run_id>/<step>/<og>.csv` (was unscoped `.../_fragments/<step>/`).
  They're **local** (Snakemake tracks only these, not the S3 artifacts), so the old unscoped path
  let a fresh `run_id` silently **reuse another run's stale fragments** — skipping recomputation and
  re-aggregating old results. This bit us twice (the `n_clusters` figures crash, and re-running
  supersplit reusing the buggy 291-ambiguous fragments). A fresh `run_id` (or any config change that
  moves the S3 prefix) now recomputes from scratch, and concurrent runs' sentinels are isolated.
  `FRAGMENTS_ROOT` in the Snakefile keys on `CFG.run_id`; `_fragment` + `_concatenate_fragments`
  derive from it, so both are fixed.
- **Honest limit.** Supersplit fixes lobe-pooling; it does **not** fix an orthogroup that
  lumps two families under one broad CATH superfamily (e.g. eIF4A + FAL1 both P-loop NTPase),
  nor inconsistent tiling extents — those need finer subtyping / a tiling pass.
- Tests: `test_assign_slots_splits_lobes_and_flags_ambiguous` (lobes split, lone segment placed
  by structure not position, merged chunk flagged), `test_to_labelled_carries_ambiguous`,
  `test_domain_pdb_uris_skips_ambiguous_segments`; supersplit verified a no-op on OG0000412
  (348 segments unchanged, 0 ambiguous).

## 2026-07-03 — Alternative domain-splitting method: fold-CATH (`domain_method=foldseek_cath`)

**What.** Added an opt-in, structural alternative to the TED domain-splitting path, ported from a colleague's proof-of-principle (`2026-aspergillus-domain-splitting`). It defines domains by `foldseek easy-search` vs **CATH50** → greedy trim-or-reject tiling → structural subtyping within each CATH-H (foldseek all-vs-all TM + average-linkage clustering), on **structured members only**. New lib `lib/cath_domain_splitting.py` holds the ported algorithm (`load_cath_map`/`resolve_cath`, `tile_domains`/`assign_domains`, `segment_tm_matrix` **with the alntmscore→[0,1] clamp**, `cluster_average_linkage`, `assign_subtypes`) plus the pipeline adapter `process_orthogroup_cath`.

**Integration (schema-identical output → downstream unchanged).** The adapter reuses the existing fetch/download/writer stack (`load_og_full_sequences`, `download_pdb`, `slice_pdb_local`, `write_combined_domain_fastas`, `write_complete_members`, `write_domain_manifest`) so it emits the same manifest / per-domain FASTAs / sliced PDBs as the TED path. **D1**: `struct_subtype` → ordinal `domainN[_copyK]` (ranked by OG span; tandem copies suffixed), with `cath`/`struct_subtype` kept as manifest provenance columns and `source=foldseek_cath`. **D2**: structureless members are skipped (not projected), counted + logged. `write_domain_manifest` gained an additive, gated `cath`/`struct_subtype` passthrough (no-op for the TED path).

**Toggle.** `domain_method` dispatched in the Snakefile `domain_splitting` rule (`per_protein` default → `ds.process_orthogroup`; `foldseek_cath` → `cath.process_orthogroup_cath`); `Makefile DOMAIN_METHOD`; step CLI `--domain-method {per_protein,foldseek_cath}`. TED path byte-for-byte unchanged.

**Env / reference data.** `foldseek=10.941cd33` pinned in `envs/dev.yml`. CATH50 DB + `cath-domain-list.txt` live under `data/reference/` (git-ignored; recreate steps in `data/reference/README.md`); config keys `cath.{db_local,domain_list_local,bucket,db_prefix,domain_list_key}` (`Config.cath_*`, local paths excluded from the fingerprint). Reuses the existing `get_accession_to_upid` map (the colleague's `s3_accession_upid.tsv` is not needed).

**Validation.** Port reproduces the colleague's OG0000412 output exactly (348 segments → 3 subtypes, sizes 176/171/1). Full pipeline run on `ogs_test11.txt` (11 OGs, run-id `2026_07_cath_test11`): splitting 11/11 `ok`; physchem 11/11; structural 6/11 + spot-check all `ok` (outliers detected); rf/scoping consuming — every modality consumes fold-CATH domains. `test_cath_domain_splitting.py` (16 tests). Full suite 253 passed / 1 skipped / 2 pre-existing S3-integration failures (unrelated). **Deferred:** stage CATH50 to S3 for headless runs (see data/reference/README.md); optionally project CATH subtypes onto structureless members for TED-parity.

## 2026-06-29 — Include structureless taxa in the sequence modalities

**Problem.** Members with no AlphaFold model (a whole taxon lacking a UniProt reference proteome, e.g. `Aspergillus-spHF37`; or taxa whose models aren't in the AFDB set, e.g. `melleus`, `aculeatinus`) were **silently dropped at `domain_splitting`** and never reached *any* modality — not even the sequence-only ones (physchem, patristic). Audit across the 11-OG `2026_06_functionaltest` run: **234 members / 20 taxa dropped, 12 taxa lost 100%** of their members. This also explained why `melleus` (an α-amylase pI outlier) was undetectable.

**Root cause.** Both the direct TED path (`cluster_ted_domains`) and the HMM-projection path (`project_missing_members`) gated candidates on `pdb_s3_key(acc) is not None`. The header format (`Species_<GenBankID>`, no `|ACC|`) was **not** the cause — `_accession_from_record` handles it gracefully.

**Fix.** `project_missing_members` now offers members **without** a PDB as projection candidates (new `project_to_structureless` flag, default ON; module const `PROJECT_TO_STRUCTURELESS`). Projection is sequence/HMM-only, so these members get domains placed by sequence and flow into the **domain FASTAs → physchem + patristic**. They carry no PDB, so `slice_pdbs_locally` skips them (`if full is None: continue`), the structural axis excludes them, and the manifest marks `has_structure=False`. Threaded through `process_orthogroup` and the `domain_splitting` step CLI (`--no-structureless-projection` restores the old structure-only gate). Requires a fresh run (splitting is skip-if-exists).

- Tests: `test_projection_includes_structureless_members_by_default` / `..._structure_only_gate_excludes_structureless` (HMMER helpers mocked; assert a no-PDB member is/ isn't offered as a candidate).
- **Follow-ups:** (1) `process_orthogroup` now logs and returns structure-coverage accounting per OG — `no AlphaFold model for N/M members — K placed into the sequence modalities by projection, dropped for no structure: J members / T taxa (names)` — so a whole taxon can never vanish silently again (`n_structureless` / `n_structureless_placed` / `n_structureless_dropped` in the summary; needed an opt-in `species_out` capture on `load_og_full_sequences`). (2) `structural_peripherality._domain_pdb_uris_for_og` now skips `has_structure=False` manifest rows, so the structureless members projected in don't trigger 404 PDB fetches or all-NaN `nanmean`/`nanmedian` rows in the TM-score matrix (the structural axis correctly leaves them unscored). (3) `triage.fetch_uniprot_gene_names` now skips ids that aren't plain alphanumeric (`_UNIPROT_ACC_RE`): a genome id like `Aspergillus-spHF37_RMJ20628` is a malformed `accession:` term that 400s the *entire* UniProt batch — poisoning the valid accessions batched with it, and retrying forever. Non-UniProt ids are cached unannotated (they have no UniProt entry) and never queried; valid accessions in the same call still resolve.

## 2026-06-26 — Expanded per-domain physicochemical feature set + `find_orthogroups_by_function`

**New physchem features (two domain-level data sources).** The per-domain physchem modality previously used 7 sequence-composition features that collapsed to ~3–4 independent axes and were blind to where residues sit. Added (see METHODS.md §1 for the full inventory + data-source table):

- **Domain-sequence** features (always computed): `acid_charge_shift` (charge pH 3 − pH 7, acid-range titration), `cys_fraction` (disulfide proxy), `glyc_sequon_density` (N-glycosylation sequon density).
- **Domain-structure** features (new `lib/structure_properties.py`, `Bio.PDB.SASA.ShrakeRupley` — no new dependency): `surface_charge_at_pH7`, `surface_gravy`, `frac_charged_surface`, `n_salt_bridges_per100`. **Computed in full-protein context**: SASA is run on the member's whole-protein AlphaFold model and restricted to the domain's residue range (from the manifest), so a residue buried at an inter-domain interface isn't mis-counted as surface and cross-domain salt bridges are counted rather than lost. Fetched per member in `process_orthogroup`; degrade to NaN (then dropped/imputed in `run_outlier_analysis`) when the model is unavailable, so offline runs are unaffected. `--no-structure` opts out.
- **Decorrelation/down-weighting** (`FEATURE_WEIGHTS`): collinear (`isoelectric_point`, `molar_ext_coeff_reduced`) and weak (`instability_index`, `flexibility_mean`) features down-weighted 0.5 in the PCA + IsolationForest detection only; reported drivers stay unweighted.
- Driver display wired through end-to-end: `figures._PHYS_DRIVER_FEATURES` (+ JS twin) and the MCP's `PHYS_FEATURES` (now the single source for `_PHYS_FEATURE_KEYS`) list all new features. Requires a fresh run for the new `{feature}_z` columns to reach `outlier_summary.csv`.
- **Full-mode parity** (`properties_outliers._enrich_with_new_features`): the whole-protein modality now augments NovelTree's table with the same three sequence features (from full-protein sequences) and four structure features (from the **whole-protein** AlphaFold model — the third data source, vs the sliced-domain PDB), so `full` mode measures the same chemistry at protein scale. The three sequence features are factored into the shared `domain_properties.extra_sequence_features` so the two stages can't drift.
- Tests: extended `test_domain_properties.py` (new features, NaN handling, unweighted-driver invariant) + new `test_structure_properties.py` (synthetic-PDB surface charge / salt-bridge / graceful-degradation).

**`find_orthogroups_by_function` MCP tool.** Maps a gene/enzyme family (protein-name keyword or EC number) to OG ids across the full OrthoFinder universe via UniProt seeds + the cached `Orthogroups.txt`, ranked with size, species composition, and an `is_in_run` flag. Bridges "I care about enzyme X" to the triaged OG set.

## 2026-06-25 — Consensus-architecture reconciliation in domain splitting + MCP/figure tooling

**Domain splitting: collapse over-split domains to the orthogroup consensus**

- **Root cause (OG0004809):** TED parses each AlphaFold model independently and over-split one bilobed/discontiguous domain into two *interleaved* domains (segments alternate and fill each other's gaps) in a low-confidence minority of members — 11 of 77, plus 2 mis-clustered single hits — while the high-confidence majority kept it single. Investigation: the affected members are structurally indistinguishable from the single-domain members (≈0.99 TM), the natural balanced structural bipartition is interpenetrating (interface ~24%, centroid-sep ratio ~0.2 — one intertwined fold), and the split correlates with TED `med` vs `high` confidence. So `domain2` is not a real extra domain — it's an *inconsistent annotation* of a fold the majority calls one domain. (Framing corrected mid-investigation: an earlier "phantom/spurious" call over-stated it — the fold is genuinely borderline-bilobed; the defect is the inconsistency, not a fabricated domain.)
- **Fix:** new `reconcile_consensus_architecture`, run after clustering + HMM projection and before slicing. Collapses a secondary cluster into the domain that contains it iff it is **minority** (`<0.5` of members) **and envelope-nested** (`≥0.8` containment in `≥0.8` of its members) **and low-confidence** (`≥0.5` TED `med`). Members with the containing domain drop the nested hit; mis-clustered orphans are relabelled to it. The three guards are jointly required because an over-split and a genuine inserted domain are geometrically identical — only the conjunction separates them.
- **Approaches rejected (and why):** a resolver-stage geometry fix — the over-split's segments *interleave with* (don't overlap) the host's, so segment/envelope containment can't detect it; and a within-member structural TM check — the envelope slices are nested by construction, so that TM is ~circular.
- **Tests:** 6 new cases (collapses over-split minority; relabels orphan; keeps real adjacent two-domain; keeps high-confidence nested insertion; keeps majority nested domain; single-cluster no-op). Validated on real OG0004809: clusters **2 → 1**, members-with-2-domains **11 → 0**.
- **Caching caveat:** thresholds are module constants (`RECONCILE_*`), not in `Config.fingerprint()`. `process_orthogroup` skips any OG whose manifest already exists (existence check, not hash), and the fingerprint only *warns* on mismatch — so a **fresh `run_id`** (or deleting prior manifests) is required for the behavior change to take effect; re-running with the same `run_id` reuses stale splitting outputs.

**Outlier-scope MCP + divergence figure**

- `analyze_domain_divergence` now emits per-position `grantham` (0–215) and `driver_divergence` (0–100, charge-aware) so a substitution can be ranked/coloured by how physicochemically different it is, not just that it differs.
- `scripts/render_divergence_figure.py`: focal-residue tiles shaded by that distance with a live Grantham ⇄ charge-aware toggle (`--metric` sets the initial view).
- New `scripts/render_candidate_brief.py` + `candidate-brief` skill: a fixed-format shareable candidate dossier driven by a `brief.json` + the MCP JSONs. `outlier-scoping` skill gained an explicit multi-pronged literature-query recipe and a forward-looking applied-use-cases step.

## 2026-06-22 — Sequence-source refactor + within-cluster sub-clustering

A two-part day. **Part 1** swapped out the WITCH-trimmed MSA as the slicing sequence source (which had a fundamental coord-system mismatch with TED's full-chain `env_from`/`env_to` — see `ARCHITECTURE.md §"Sequence source for slicing"`). **Part 2** discovered that some "domain N" clusters in OG0000220 are actually two structurally distinct sub-populations (KDE clusters by sequence position only, so two folds at the same position get pooled), and added an opt-in detection + splitting step.

**Canonical sequence source: OG FASTA (replaces WITCH MSA)**

- **New config field** `noveltree.og_fasta_prefixes` (list — checks `species_tree_og_fas/` first, falls back to `gene_tree_og_fas/`). Resolved into `Config.noveltree_og_fasta_prefixes: tuple[str, ...]`.
- **New `domain_splitting.og_fasta_uri_for_orthogroup(og, cfg)`** — tries each prefix and returns the first that exists.
- **New `domain_splitting.load_og_full_sequences(og, cfg, write_to=None)`** — streams the OG FASTA, returns `{accession: full UniProt sequence}` (untrimmed; same coord system as TED). Optional local-FASTA write for hmmscan.
- **`process_orthogroup` rewired** to use `full_seqs` from the OG FASTA everywhere — TED clustering input, Pfam hmmscan fallback input, HMM-projection HMM-build refs + hmmsearch targets, per-domain FASTA slicing. The legacy `degap_msa_to_fasta` and `chain_sequence_from_pdb` helpers are retained as utilities but no longer load-bearing.
- **`write_combined_domain_fastas` signature simplified** — single `full_seqs` argument; the per-protein length sanity check + `_coverage_sanity_check` audit stay.
- **Architecture plot uses OG FASTA length** instead of the previous `max(MSA, max_end, TED chain_length)` reconciliation. Single canonical length per protein.
- **WITCH-impact analysis on the full 473-OG corpus** captured at `data/witch_impact/per_protein.csv.gz` + `per_og.csv`: only 35 of 38,963 proteins (0.1 %) were WITCH-trimmed, all of which have AFDB PDBs — so the previously-silent bug bit a small subset (OG0000220 was disproportionately affected at ~10 % of its rows).

**Fold-redundancy: sample size, AB log, contamination detection, KDE-based subclustering**

- **`FOLD_GROUP_SAMPLE_SIZE` bumped 5 → 10.** Within-cluster pairs jump from 10 to 45; cross-cluster pairs per pair from 25 to 100. Gives the KDE-based diagnostic clean enough statistics to detect bimodal within-cluster distributions (the 5-PDB sample was too small).
- **AB log gained `sample_a_accs` / `sample_b_accs` columns** (parallel to `cross_tms` grid + `within_<x>_tms` upper-triangular). Failed TM-aligns now emit NaN slots so the grid is reconstructible. Also **`cluster_a_final` / `cluster_b_final`** for the post-promotion `domainN[_copyM]` labels — much friendlier than the internal `putdomN` numbering.
- **New `_detect_contamination` in `scripts/ab_fold_redundancy.py`** — scans the cross-cluster grid for accessions whose row/column is ≥80 % high-TM (≥0.9) against the other cluster; reports the suspected contaminator with both `current_cluster_final` and `suspected_cluster_final`.
- **New module-level `KDE_*` constants in `lib/domain_splitting.py`** (`KDE_BANDWIDTH`, `KDE_MIN_PEAK_HEIGHT_FRAC`, `KDE_MIN_VALLEY_DROP`, `KDE_MIN_PEAK_SEPARATION`, `KDE_MIN_SAMPLES`) — single source of truth shared by production and diagnostic.
- **New `detect_multimodal_within_tms(tms, …)`** — pure-function KDE + `scipy.signal.find_peaks` on a 1-D within-cluster TM vector. Used by BOTH the AB diagnostic (`_detect_subclusters`) and the new production splitter, so they cannot drift.
- **New opt-in `_split_heterogeneous_clusters` step in `lib/domain_splitting.py`** — for each cluster, computes the full NxN within-cluster TM matrix on a sample, runs the KDE detector; if multimodal, hierarchically-clusters on (1 − TM) at cut height `1 − valley_tm`. Picks a representative per sub-cluster and propagates the assignment to non-sampled members via TM-vs-rep. Sub-clusters get fresh `putdomN` slots so the existing fold-redundancy step naturally merges any sub-cluster that's structurally identical to another existing cluster — i.e. cross-cluster "reassignment" of contaminators happens for free.
- **New `enable_subclustering` flag** in `process_orthogroup` (default OFF — same opt-in pattern as `enable_projection` / `enable_fold_grouping`). Threaded through the Snakefile (`--config enable_subclustering=true|false`) and the step CLI (`--enable-subclustering`). Default-OFF means production behaviour is unchanged until you flip it.
- **`n_sub_split` added to `process_orthogroup`'s result dict** so the per-OG summary CSV reports how many clusters got split in each OG.

**Tree + architecture figure cleanup**

- **Architecture plot text-floating bug fixed** — text labels for multi-segment TED domains used to float past the right edge of the axis when WITCH trimmed the protein. Length reconciliation now uses `max(MSA_len, max_end, TED_chain_length)` (and after the OG-FASTA refactor, just the OG FASTA length, since it IS the chain length).
- **Tree tip dots + outlier rings now centred** — switched from `ax.scatter(facecolors='none', linewidths=1.2)` to `ax.plot(marker='o', markerfacecolor='none', markeredgewidth=1.2)`. Matplotlib 3.x renders hollow scatter markers with a subtle bottom-right offset; `plot` reliably centres them.
- **Per-tree z/q/both outlier-ring legend removed.** The gallery's top filter bar already shows the same ring-colour key once for the whole page; per-tree copy was redundant and overlapped the top of the tree at upper-left.
- **`_save_per_og` local saves now use `bbox_inches='tight'`** to match the S3 upload path.

Tests: 4 new in `test_domain_splitting.py` for the KDE detector + within-cluster TM matrix builder. 208 → 212 offline tests passing.

## 2026-06-21 — FDR triage + audit pass

Twofold pass over the codebase: (a) added Benjamini–Hochberg FDR control to the cross-modality triage so the per-modality flags carry a statistical interpretation, and (b) cleaned up bugs and inconsistencies flagged by a multi-agent review (run separately from the FDR work).

**Triage / FDR**

- **New per-modality p / q / `is_*_outlier_fdr` columns in `cross_modality.csv`.** `lib/triage._apply_fdr` adds `<modality>_p` (one-sided upper-tail of the standard normal at z, computed via `scipy.special.erfc`), `<modality>_q` (BH-adjusted within the modality), and `is_<modality>_outlier_fdr` (`q ≤ DEFAULT_FDR_ALPHA = 0.05`, overridable via `--fdr-alpha`). The new cross-modality count `n_modalities_flagging_fdr ∈ {0,1,2,3}` and per-row `min_q` join the existing z-threshold count `n_modalities_flagging`. The two signals are complementary — a row that's both `n_mod ≥ 2` AND `n_mod_fdr ≥ 2` is the gold tier.
- **`triage._load_modality_per_domain` now collapses `domainN_copyK` rows to base `domainN`.** Structural peripherality emits one row per fold-redundant copy; the cross-modality outer-join was silently dropping copy rows or duplicating them as orphans. Per-modality aggregation: `max` of z, `any` of the bool flag (preserves bool dtype, matches the recent `domain_properties` fix).
- **Bug fix: z-threshold counts in the triage `summary.txt` now use `*_full` frames** instead of the top-N truncated `*_top` frames, so they share the same denominator as the FDR counts.
- **Gallery refactor**: interactive HTML gallery now renders a sortable DataTables-powered candidate table built from `cross_modality.csv`. Per-row sparkline of `(patristic_z, physchem_z, structural_z)` with outline colours encoding which test flagged the cell — red (z-only), blue (q-only), purple (both; gold tier). Filter chips at the top subset rows by `n_modalities_flagging_fdr`. Column indices centralised into a `COL` const block so future column additions are a one-line change.

**Atomic-write hardening (carried over from `420f561`)**

- **`bio_io.atomic_write_dataframe` / `atomic_write_text`** with PID + uuid `.partial` suffixes are now the single path for every CSV/JSON write across the pipeline (Snakefile `_write_fragment`, every `steps/*.py`, `lib/*.py` summary writers, the UniProt cache in `lib/triage`).
- **`aggregate_discordance` writes S3 pair file first, local summary last,** with the Snakefile rule declaring both the local summary AND a `<summary>.s3_pair.ok` sentinel as outputs so the rule re-runs if either is missing.
- **`_concatenate_fragments` now writes `<summary>.incomplete`** (one missing OG per line) when fewer fragments are present than expected, so downstream consumers can tell the canonical summary apart from a partial-progress one. `--keep-going` continues to write the partial summary so progress isn't lost.
- **`make snakemake-clean` extended** to also sweep `*.ok`, `*.incomplete`, and `~/.cache/aspergillus-bioutility/*.partial`.

**RUN_ID override + Makefile cleanup**

- **New `RUN_ID` Makefile variable** threaded through `--config run_id=X` into the Snakefile and `load_config(..., run_id_override=...)`. Pinning a specific `run_id` for a single invocation no longer requires editing `pipeline.yaml`. The override resolves the S3 prefix correctly (`s3.prefix.format(run_id=...)` happens after the override is applied).
- **`make run-domain-only` and `make run-full` deleted.** They were dead code — Snakemake is the canonical orchestrator, and the sequential targets had silently drifted by missing the two new peripherality steps.

**Other correctness fixes**

- `domain_splitting._domain_base` extraction uses a strict `re.match(r'^domain(\d+)$', ...)` instead of `re.sub(r'\D', '', ...)`, so a regression that produces `domain3_copy2` or `putdomN` fails loudly rather than silently writing to the wrong slot.
- `domain_splitting._acc_to_upid_cache` re-keyed by present-genes directory (matches the recent `domain_rf._ref_lookup_by_prefix` fix) so a test config and a production config cannot share a stale lookup.
- `lib/figures._load_triage_rows` guards `str(NaN)` (which is `"nan"`, truthy) with `pd.isna` for OG / domain / accession columns.
- `lib/figures.generate_gallery` gained an explicit `disable_triage_table=False` kwarg so `scripts/build_gallery_for_run.py` can suppress the table on snapshot renders without resorting to a fake `/this/does/not/exist` sentinel path.
- `scripts/consolidate_run_ids.py` now reads bucket + pipeline prefix from `pipeline.yaml` instead of hardcoding them; `scripts/build_gallery_for_run.py` uses `argparse` (with `--out`) instead of manual `sys.argv` parsing.
- `make triage` default `TOP_N` aligned with `lib/triage.py:DEFAULT_TOP_N = 500` (was 200 in the Makefile).

Tests: 2 new in `test_config.py` covering the `run_id_override` keyword and the falls-through-to-YAML behaviour. No test regressions.

## 2026-06-18 — Documentation updates

- README + ARCHITECTURE refreshed to describe the eight-step pipeline (two new peripherality steps now first-class in the DAG) and the new presigned-URL gallery.

## 2026-06-18 — Interactive HTML gallery

- `lib/figures.generate_gallery` rewritten as a DataTables-powered single-page app: sortable candidate table built from `cross_modality.csv`, per-row sparkline, click-to-open detail panel with per-OG figures, lightbox for image zoom, anchor-link index across OGs, vanilla-JS dependencies (only DataTables from CDN). Static HTML is self-contained — open `data/figures/index.html` in any browser and every image loads via 7-day presigned URLs.
- New per-row "show only proteins with human ortholog" detail UI; the human-ortholog TSV (`data/protein_structures/alphafold/ortholog_tsvs/<UPID>.tsv` aggregated) is auto-loaded if present.

## 2026-06-18 — Atomic writes + Snakefile race fixes + mode gating

- Introduced `bio_io.atomic_write_dataframe` / `atomic_write_text` with PID + uuid `.partial` suffixes; routed every step's summary writer through them. A `SIGKILL` mid-write leaves an identifiable orphan that `make snakemake-clean` sweeps; concurrent workers cannot collide on the same `.partial` name.
- Snakefile `pipeline.lock` write now uses tmp + `os.replace` with PID + uuid suffix; corrupt-read tolerated as "no prior lock" (was the rare-but-real cause of crashed worker module-loads on `--cores 8`).
- Per-step `MODES` declarations now consulted by step-driver CLIs to short-circuit cleanly in mode-incompatible runs (was a silent no-op + summary CSV write).
- `domain_rf._ref_lookup` re-keyed by tree prefix (was a process-global "first config wins" cache).
- `lib/patristic_peripherality` and `lib/structural_peripherality` exclude the matrix diagonal before `np.nanmean`/`np.nanmedian`, giving unbiased per-row mean/median distances.
- `lib/domain_splitting` guards `hmm_length <= 0` in the projection path; was a latent silent bug.

## 2026-06-18 — Figures notebook overhaul

- `pipeline/notebooks/make_figures.ipynb` re-organized into a deterministic load-then-render structure: every aggregate plot is a pure function of the local summary CSVs, every per-OG plot a pure function of per-OG S3 artifacts. The notebook now executes cleanly even when a summary CSV is missing (cells skip individually rather than crashing the run).
- Multi-modality domain trees (cell 22) render three coloured dots per tip — patristic / physchem / structural — with red rings at `|z| > 3.5`. Single-tree-per-(OG, domain) layout replaces the prior two-tree pair.
- TM-vs-sequence-divergence per `(OG, domain)` figure ported from the legacy `domain_splitting` notebook.



Cross-modality outlier detection now joins **three** independent per-`(OG, domain, accession)` modalities (physchem · patristic · structural), all at a single uniform `|z| ≥ 3.5` cutoff. Figures consolidated and length-filtering surfaced on the structural side.

- **Outlier threshold bumped 2.0 → 3.5** uniformly across `lib/patristic_peripherality.py`, `lib/structural_peripherality.py`, and the three defaults in `lib/triage.py`. Same threshold the figures notebook uses for tip-ring + red-label highlighting, so data and plots are now in lock-step. The raw `*_z` columns on S3 are unchanged — only `is_*_outlier` booleans + the `*_top.csv` files use the threshold. To refresh existing outputs without re-running each modality, re-run `make triage` alone — the triage step re-thresholds patristic and structural from raw z. `_OUTLIER_SIGMA = 2.0` (length-window width, different concept) and `DRIVER_Z_THRESHOLD = 2.0` (per-feature explanation cutoff, see `lib/domain_properties.py`) were deliberately left alone.
- **Test fixtures bumped to N = 20** in `test_structural_peripherality` and `test_patristic_peripherality`. With one extreme outlier in an otherwise-identical bulk, the SD-z fallback is geometrically capped at `√(N-1)`, which sat above the old 2.0 threshold but below 3.5 at N = 5–10. N = 20 gives `z ≈ √19 ≈ 4.36` so the assertions are robust to future threshold changes (tests now compare against `lib.DEFAULT_*_Z_THRESHOLD`, not a hard-coded number).
- **Per-pair structural CSV gained length-outlier flags.** `lib/structural_peripherality` now computes the same length window as `domain_properties` (`mean ± (LENGTH_FILTER_N_SD · SD + LENGTH_FILTER_PAD_AA)` = `2·SD + 5 aa`) and adds `outlier_a`, `outlier_b`, `outlier_pair`, `length_mean`, `length_std` columns to `<OG>_domain<N>_pairs.csv`. The peripherality MAD-z itself still uses every pair (legacy behaviour); the flag is a soft hint for downstream plotting + triage. Length filtering in `domain_properties` remains a **hard drop**; in `structural_peripherality` it's a **soft flag** only.
- **New per-(OG, domain) TM-vs-sequence-divergence figure.** Ports the legacy `domain_splitting` notebook's two-panel `plot_domain` into the per-OG section of `make_figures.ipynb`: column-identity vs `tm_avg` + shorter-sequence identity vs `tm_avg`, with hollow markers for length-outlier pairs and regression lines + Pearson r / Spearman ρ / n computed on the kept (non-length-outlier) pairs. Saved as `<OG>_domain<d>_tm_vs_seq.png` and indexed into the existing gallery.
- **Multi-modality domain trees.** Cell 22 of `make_figures.ipynb` collapsed two trees per `(OG, domain)` (physchem-coloured + patristic-coloured) into a single tree with **three coloured dots at each tip** — patristic (PuOr) · physchem (coolwarm) · structural (BrBG), left-to-right. Each dot is coloured by that modality's `*_peripherality_z` and ringed red when `|z| > 3.5`. Three colorbars vertically stacked on the right with labels on the outer side so they don't crowd one another. OG-wide symmetric colour scales per modality so colours are comparable across an OG's domains. Missing modality data for a leaf renders as a hollow grey dot. Output filename `<OG>_domain<d>_tree.png` (replaces the old `_tree.png` + `_tree_patristic.png` pair).
- **Architecture-plot red labels now union all three modalities.** `_outlier_proteins_for_og` in cell 24 used to only redden physchem outliers; now reads physchem + patristic + structural and reddens any protein with `|z| > ARCH_OUTLIER_Z_THRESHOLD (3.5)` in any domain in any modality.
- **Cross-modality join is now three-way** in `lib/triage`. `cross_modality.csv` joins physchem · patristic · structural at per-`(OG, domain, accession)` granularity with `n_modalities_flagging ∈ {0,1,2,3}`. RF discordance is kept as a side table (`rf_top.csv`) for drill-down. Per-modality "top" files: `physchem_top.csv`, `patristic_top.csv`, `structural_top.csv`, `rf_top.csv`.

## 2026-06-16 — Sticky `run_id` + recovery hardening

Caught while triaging a live corpus run that had spread its S3 outputs across four `run_id` prefixes (one per commit during the analysis session). Several follow-on bugs surfaced and were fixed in the same pass.

- **`run_id: auto` is now sticky.** `config.load_config` checks `data/summaries/pipeline.lock` first and reuses the recorded `run_id` before falling back to the git short SHA. A multi-commit analysis no longer scatters outputs across N prefixes. `make snakemake-clean` removes the lock to start fresh.
- **`RUN_ID_RE` relaxed.** Was `[0-9a-f]{7,40}` (git SHA only); now `[A-Za-z0-9_\-]+`, allowing pinned labels like `2026_06_consolidated`.
- **Snakefile `pipeline.lock` write is atomic.** With `--cores 8`, concurrent worker module-loads raced on truncate-then-write, and one would observe an empty file → `JSONDecodeError` → killed whichever rule was scheduled at that moment. Now uses tmp + `os.replace` with PID + uuid suffix, and a corrupt-read is tolerated (treated as "no prior lock").
- **`domain_splitting.process_orthogroup` skip-shortcut column-name fix.** `write_domain_manifest` renames `query_name` → `accession` before persisting; the skip-shortcut looked for `query_name` and reported `n_members=0`. Now tolerates either column name.
- **Tree-figure label improvements.** `LABEL_X_OFFSET_FRAC` bumped 0.012 → 0.026 so labels clear the outlier ring. Cell 22 of the figures notebook does a two-pass — collect every leaf accession across every tree, batched UniProt lookup to populate `accession -> "ACC - Species"` labels, then render. Uses the existing UniProt cache shared with `make triage`.
- **`make figures` regression fix.** The notebook's cell 16 patch dropping OGs with NaN `n_clusters` was masking the underlying split-shortcut fragmenting issue; the column-name fix above resolved it at the source.
- **New tool: `scripts/consolidate_run_ids.py`.** Server-side S3 copies that pull every artifact from a list of old `run_id` prefixes into one canonical prefix. Idempotent (skips destinations that already exist), parallel (32 worker threads by default). Used to recover from the scattered-outputs state.

Tests: 3 new in `test_config.py` covering sticky-from-lock, fallback-to-auto, and corrupt-lock tolerance. 175 → 178 offline tests passing; ruff clean.

## 2026-06-15 — Figures to S3 + presigned-URL gallery

- `make figures` now defaults to streaming every figure (aggregate + per-OG) to S3 under `s3://.../figures/aggregate/` and `s3://.../figures/per_og/<OG>/`. A static HTML gallery lands locally at `data/figures/index.html` and references each image via a 7-day presigned URL so the user can browse the whole corpus from a single local file without downloading anything.
- New `paths.figure_aggregate`, `paths.figure_per_og`, `paths.figure_gallery_local` resolvers.
- New `aspergillus_bioutility.lib.figures` module: `upload_pyplot_figure` (PNG → BytesIO → `bio_io.open_for_write`), `presigned_url` (S3 GetObject signer), `generate_gallery` (HTML index with anchor-link index across OGs + `loading="lazy"` images).
- `MAX_PER_OG` env var no longer caps at 50 by default — every OG gets per-OG plots. Set explicitly to spot-check (`make figures MAX_PER_OG=10`).
- `FIGURES_DEST=local` reverts to the legacy `data/figures/` on-disk-only layout.
- Tests: 7 new tests in `tests/test_figures.py` (S3 upload round-trip, presigning, gallery HTML structure for both modes).

## 2026-06-15 — Triage step

- New `aspergillus_bioutility.lib.triage` + `aspergillus_bioutility.steps.triage_outliers` CLI + `make triage` Makefile target.
- Aggregates per-OG physchem peripherality (from S3) and the local domain-RF summary into ranked per-modality tables; joins them into a cross-modality view where proteins flagged by ≥2 modalities are the high-signal shortlist.
- UniProt gene names + protein descriptions + species are pulled from `rest.uniprot.org/uniprotkb/search` in a single batched query, cached at `~/.cache/aspergillus-bioutility/uniprot_genes.json` so re-runs are free.
- Outputs: `data/triage/{physchem_top,rf_top,cross_modality}.csv` + `summary.txt`.
- New `paths.triage_*` / `paths.uniprot_cache_local` resolvers; `requests` listed explicitly in `pyproject.toml`.
- Tests: 14 new tests in `tests/test_triage.py` (UniProt TSV parsing, cache behaviour, per-modality aggregation, cross-modality join, end-to-end + CLI smoke).

## 2026-06-15 — Audit pass

- Bugs: cached boto3 S3 client (one client across millions of `download_pdb` calls); reordered writes in `domain_splitting.process_orthogroup` and `domain_properties.process_orthogroup` so the skip-if-done sentinel is the last artifact written; captured MAFFT/IQ-TREE stderr on `CalledProcessError`; warned when every TM-align fails between two fold clusters; dropped `mode` from `Config.fingerprint` so `pipeline.lock` is consistent with Snakefile mode overrides.
- Tooling: dropped `--exit-zero` from `make lint`; ruff `--fix` + `format` swept 80+ issues; excluded legacy `notebooks/` from ruff; deleted duplicate `ogs_hum_orthologs.txt`; unified error-counting idiom across all 6 step drivers; patristic `aggregate` no longer returns 1 when `n_pairs=0`.
- Stats: `aggregate_discordance` emits NaN slope/SD/r² for OGs with <5 pairs (was producing wild z-scores); uses `n-1` dof; raised `MIN_N_FOR_OUTLIER` from 4 to 10.
- Perf: new `io.listdir_cached` wired into 4 per-OG hot paths; new `lib/patristic_distances.pairwise_patristic_matrix` (LCA-based) replaces ete3 per-pair `get_distance` in both `domain_rf` and `patristic_distances`; narrowed broad `except Exception` in `download_pdb` and the TM-align wrappers.
- Tests: new `tests/test_steps.py` with 22 step-driver smoke tests (`--help`, `MODES` contract, mode-skip short-circuit, summary-CSV write, error-counting). Bumped from 131 to 167 offline tests; ruff clean.

## 2026-06-12 — Outlier-detection feature subset

- New `OUTLIER_FEATURE_EXCLUDE = frozenset({"molecular_weight", "helix_fraction", "sheet_fraction"})` constant in `lib/domain_properties.py`.
- `run_outlier_analysis`'s default-feature selection now filters by `OUTLIER_FEATURE_EXCLUDE`. PCA + IsolationForest + Mahalanobis now run on 9 features instead of 12.
- The per-domain raw property TSV (`paths.domain_property_table`) is unchanged — all 12 properties are still computed and persisted, just not used for outlier detection.
- Both `lib/domain_properties.py` (per-domain) and `lib/properties_outliers.py` (whole-protein) inherit the new default. Callers can still override per-call via `run_outlier_analysis(df, feature_cols=[...])`.

## 2026-06-12 — Phase 5: Final report assembly

- `pipeline/notebooks/make_figures.ipynb` reads only the local summary CSVs (`paths.*_local()`) and renders six summary figures (pipeline status, domains/OG, outlier rate, patristic r², property outliers, TM-score success rate) plus per-OG plots (domain architecture, RF-per-domain, outlier PCA, domain trees).
- Mode-aware — the three whole-protein figures skip gracefully when run from a `domain_only` output set. Cells skip individually when their required summary CSV is missing, so the notebook executes cleanly even before a pipeline run.
- New `make figures` target executes the notebook in place via `conda run -n aspergillus-bioutility-env jupyter nbconvert`. `MAX_PER_OG` env var caps how many OGs get per-OG figures (default 50).

## 2026-06-12 — Phase 4: Orchestration (Snakemake)

- `pipeline/Snakefile` ships per-OG fan-out rules for all six steps + six aggregation rules that concatenate per-OG result fragments into the canonical `paths.*_local()` summary CSVs.
- Mode-aware target list in `rule all` prunes the whole-protein chain when `mode=domain_only`.
- Sentinel-files-are-summary-fragments pattern keeps Snakemake's DAG tracking on small local files while heavy artifacts continue flowing through `paths.*` to S3.
- New `make snakemake`, `make snakemake-dry`, `make snakemake-clean` targets.

## 2026-06-11 — Phase 3: Whole-protein steps

### 3.1 — `properties_outliers`

- `lib/properties_outliers.py` reuses `clean_sequence` / `_mad_z` / `_format_drivers` / `run_outlier_analysis` from `lib.domain_properties`.
- `process_orthogroup` runs outlier analysis twice (all proteins, complete-members only), writes per-OG outlier TSV + PCA plot to S3, returns a summary dict.
- `steps/properties_outliers.py` with `MODES = {"full"}`, CLI flags `--orthogroups --config --parallel --force`, writes the aggregated `paths.properties_outlier_index_local()` summary CSV.
- Tests + ≥1 OG validated.

### 3.2 — `patristic_distances`

- `lib/patristic_distances.py`: `process_one_og(og, tree_set)` pulls OG newick from `cfg.noveltree_tree_prefix + tree_set + "/"`, computes pairwise patristic distances via `ete3.Tree.get_distance`. `process_orthogroup` runs both tree sets and writes per-OG CSVs to `paths.patristic_csv(og, tree_set)`.
- `aggregate_discordance` joins original vs time-calibrated per (OG, pair), fits per-OG regressions, writes `paths.og_discordance_summary_local()` (one row per OG) and `paths.pair_discordance()` (per-pair, large).
- `steps/patristic_distances.py` with `MODES = {"full"}`, two sub-commands (per-OG fan-out + aggregation).
- Tests + ≥3 OGs validated against `data/pairwise_patristic_distances/patristic_distances/*.csv.gz`.

### 3.3 — `tm_scores`

- `lib/tm_scores.py`: `_three_seq_identity_metrics` (raw, ungapped, paired), `_pdb_pair_tm` shared with `domain_splitting`. `process_orthogroup` pulls PDBs + MSA from S3, runs all-vs-all TM-align in parallel, computes identity, writes `paths.tm_pairs(og)` and `paths.tm_plot(og)`, appends a row to the run summary.
- `steps/tm_scores.py` with `MODES = {"full"}`, CLI flags `--parallel` (OGs in parallel) + `--threads` (cores for TM-align inside one OG).
- Tests + ≥3 OGs validated against `data/tm_scores/results/*_pairs.csv`.

### 3.4 — `--mode full` integration smoke

- `tests/test_integration_full.py` chains all six steps on a small OG list and asserts every expected output exists.
- `make run-full` Makefile target.

## 2026-06-11 — Phase 2: Domain-only steps

### 2.1 — `domain_properties`

- `lib/domain_properties.py`: `clean_sequence`, `compute_properties` (12 physchem props via BioPython `ProteinAnalysis`), `_mad_z` (Iglewicz-Hoaglin), `run_outlier_analysis` (PCA + IsolationForest + Mahalanobis + driver analysis), `compute_physchem_peripherality` (per-protein z-rollup), `process_orthogroup`.
- `steps/domain_properties.py` with `MODES = {"full", "domain_only"}`, CLI flags `--orthogroups --config --parallel --force --fasta-dir`.
- Validated byte-identical against `data/domain_properties/OG0001778_domain*_properties.tsv` for deterministic fields; ε-tolerance for stochastic ML.

### 2.2 — `domain_rf`

- `lib/domain_rf.py`: `parse_fasta_name`, `header_to_gene`, `leaf_to_gene`, `relabel_fasta`, `run_mafft`, `run_iqtree`, `patristic_from_tree`, `rf_vs_og` (Robinson-Foulds on shared leaves with thresholding), `get_og_tree`, `process_one_domain`, `process_orthogroup`.
- `steps/domain_rf.py` with `MODES = {"full", "domain_only"}`, adds `--threads`.
- Cross-checked `rf` / `norm_rf` for ≥3 OGs against `data/domain_tree_analysis/domain_vs_og_rf/*.csv`.

### 2.3 — `domain_splitting` (three increments)

**2.3a (2026-06-11): TED-only path.** Reference-data loading from `ted_lookup.pkl`, `accession→UPID` map from legacy `present_genes`, TED domain extraction + overlap resolution + KDE clustering, per-cluster FASTA writers, sliced PDBs, per-OG `domain_manifest.tsv`. OG0001778 validation: identical 4 clusters, 100% agreement on cluster-membership labels for shared proteins.

**2.3b (2026-06-11): Pfam fallback + HMM projection.** `ensure_pfam_hmm`, `parse_domtblout`, `run_hmmscan`, `resolve_overlaps`, `assign_domain_labels` (Pfam path); `build_domain_hmm`, `search_hmm_against_candidates`, `filter_projection_hits`, `project_missing_members` (HMM projection with cross-cluster overlap resolution); wired both into `process_orthogroup` with `source` / `pfam_fallback` / `enable_projection` flags. OG0001778: identical 4 clusters, identical 90 parent accessions, identical 255 total domain rows, zero `legacy_only` and zero `new_only`.

**2.3c (2026-06-11): Fold-redundancy detection + canonical-label promotion.** `base_domain`, `_promote_findom_to_domain`, `_pairwise_tm`, `compute_cluster_fold_groups` (TM-align across cluster representatives with deterministic sampling, union-find merging, copy-aware label assignment), `resolve_within_member_base_domain_overlaps`, `write_combined_domain_fastas`. PDB uploads deferred until after fold-redundancy so per-(member, copy) PDBs land at canonical paths first time. `paths.domain_pdb(og, accession, domain)` accepts label strings (`"domain3_copy2"`) for copies. OG0001778 final-output validation: identical 4 canonical `domainN` labels, identical 90 parent accessions, identical 255 total rows, zero divergence.

### 2.4 — Integration smoke

- `tests/test_integration_domain_only.py`: runs `steps.domain_splitting → steps.domain_properties → steps.domain_rf` on 3 small OGs, marked `@pytest.mark.slow`.
- `make run-domain-only` Makefile target.

## 2026-06-10 — Phase 1: Foundations

### 1.1 — Package bootstrap

- `pipeline/pyproject.toml` (hatchling, `aspergillus-bioutility` v0.1.0, Python ≥3.12, deps: `boto3 s3fs fsspec pyyaml pandas joblib`; dev: `pytest moto[server] snakemake`).
- `aspergillus_bioutility/__init__.py`, `lib/__init__.py`, `steps/__init__.py`, `tests/__init__.py`.
- `pip install -e pipeline/` succeeds.

### 1.2 — Config

- `pipeline.yaml` shipped with canonical content.
- `config.py` with frozen `Config` dataclass, `load_config`, `_auto_run_id` (YYYY_MM + git short sha), mode validation (`full` / `domain_only`).
- Test coverage for shipped YAML loading, run-id regex, invalid-mode error.

### 1.3 — Path abstraction

- `paths.py` with one function per artifact, S3 vs local routing controlled by `Config`.
- S3 URIs for: `domain_fasta`, `domain_pdb`, `domain_manifest`, `complete_members`, `domain_property_table`, `domain_outlier_table`, `domain_alignment`, `domain_tree`, `domain_patristic_matrix`, `domain_patristic_long`, `domain_rf_summary` (per-OG), `tm_pairs`, `tm_plot`, `patristic_csv`, `patristic_combined`, `pair_discordance`, `properties_outlier_table`, `properties_pca_plot`.
- Local paths for: `domain_index_local`, `domain_consensus_outliers_local`, `domain_rf_combined_local`, `tm_run_summary_local`, `og_discordance_summary_local`, `properties_outlier_index_local`.
- Helpers: `is_s3`, `storage_class`. All functions take keyword-only `cfg=None` (lazy-loads singleton).

### 1.4 — I/O helpers

- `io.py`: `exists`, `open_for_read`, `open_for_write` (S3 writes via `.partial` rename), `localised` context manager (S3 download → temp local path → optional upload), `listdir`.
- moto[s3]-backed round-trip tests for both S3 and local paths.

### 1.5 — Orthogroup resolver

- `orthogroups.py`: `OG_RE`, `list_all_orthogroups` (with 24-hour cache at `cfg.local_cache_dir / "og_index.json"`), `resolve_orthogroups` (`all` → list_all; path → parse + validate + warn-on-missing).
- CLI `python -m aspergillus_bioutility.orthogroups --orthogroups SPEC --config PATH --refresh --out PATH`.
- moto-backed tests.

### 1.6 — Smoke test

- `tests/test_smoke.py` marked `@pytest.mark.s3`. Asserts the CLI writes a CSV with ≥1000 rows when AWS credentials are available.

## 2026-06-09 — Project naming + S3 layout decisions

| Date | Decision |
|---|---|
| 2026-06-11 | S3 location: `s3://alphafold-v6-aspergillus-structures/aspergillus_bioutility_pipeline/{run_id}/`. |
| 2026-06-11 | Run-id: `${YYYY_MM}_${git_short_sha}` (e.g. `2026_06_abc1234`). |
| 2026-06-11 | Mode is *not* in the S3 prefix — `full` and `domain_only` share keys for shared steps. |
| 2026-06-11 | Project layout: refactor under `pipeline/`; legacy `notebooks/` + `data/` untouched. |
| 2026-06-11 | Compute target: local for now (Snakemake against a developer box). |
| 2026-06-11 | Existing `data/` outputs: regenerate, do not promote. |
| 2026-06-11 | Domain-RF granularity: per-OG fan-out (Option A) — matches notebook aggregation, ~16k jobs instead of ~48k. |
