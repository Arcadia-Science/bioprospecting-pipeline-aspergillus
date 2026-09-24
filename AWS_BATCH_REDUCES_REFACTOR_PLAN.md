# Plan: fan out the triage & figures reduces onto AWS Batch

> Historical design note: p/q and FDR were subsequently removed. The global reduce still computes effect percentiles and rankings; plots now use score-cutoff flags. See METHODS.md for current behavior.

## Goal

Bring the two finishing reduces — **triage** and **figures** — into the Nextflow/Batch
DAG, so a full `-profile aws` run produces the candidate list and the gallery with
no manual `make triage && make figures` step afterward. The constraint that made
this hard is runtime: at corpus scale each reduce is hours-to-days as a single task,
which is fatal on spot (reclaim = restart from zero). See
`AWS_BATCH_REDUCES_ANALYSIS.md` for the measured numbers.

The design is therefore **not** "run the notebook / triage as one Batch task." It is:
**fan out the per-OG work one task per OG (reusing the existing `RUN_STEP` machinery),
and keep only a small, spot-safe global reduce** (corpus-wide FDR + ranking, the 6
aggregate figures, the gallery).

## Current shape (what we are changing)

- **Fan-out machinery already exists.** `lib/dispatch.py` holds `STEP_NAMES` +
  `process_step`; `steps/run_step.py` is the per-OG task entry point that Nextflow's
  `RUN_STEP` alias fans out. New per-OG work should ride this, not reinvent it.
- **Triage** (`lib/triage.py::triage`) is one function that: loops OGs reading each
  one's modality CSVs + MSA from S3 (the slow, serial, parallelizable part) → joins
  cross-modality → applies **corpus-wide** BH FDR (`_bh_qvalues`/`_apply_fdr`, "single
  family") and top-N ranking (the irreducible global part) → annotates via UniProt →
  writes `data/triage/*` locally + mirrors to S3.
- **Figures** is a monolithic notebook (`pipeline/notebooks/make_figures.ipynb`) run
  via `nbconvert --execute --inplace`. Structure: 6 corpus-global aggregate plots →
  one internal loop over all OGs producing ~9 per-OG plots each → one gallery collect.
  `lib/figures.py` already owns the gallery + outlier-summary code; the **plotting
  logic is inline in the notebook cells** and is the extraction target.
- **On `-profile aws`** both are skipped (`skip_triage`/`skip_figures`), because
  Nextflow forbids mixing `local`+`awsbatch` under an S3 workDir. Once both run on
  Batch, that whole constraint and both skip flags go away.

## Target DAG

```
per-OG analysis (RUN_STEP fan-out)  ──►  AGGREGATE (global, exists)
        │                                      │
        ▼                                      ▼
TRIAGE_GATHER (per-OG fan-out)  ──►  TRIAGE_REDUCE (global: concat + FDR + rank + annotate)
                                               │  writes cross_modality.csv (+ tops) to S3
                                               ▼
                              FIGURE_OG (per-OG fan-out; needs cross_modality)
                                               │
                                               ▼
                              FIGURES_AGGREGATE (global: 6 corpus figs + gallery index.html)
```

Two fan-out waves (`TRIAGE_GATHER`, then `FIGURE_OG`) separated by the small
`TRIAGE_REDUCE` barrier. Every box runs on `awsbatch`; each per-OG task is short
enough to survive spot; each global box is seconds-to-minutes.

---

## Phase 0 — Extract per-OG plotting into a tested library (biggest + riskiest; do first)

The notebook→library extraction is the core of the whole refactor and the main
parity risk. Land it **before** any Batch wiring, validated locally.

### 0a. `lib/figures/plots.py` (new)
- One importable function per per-OG plot family, each taking a single OG's already-
  loaded/S3 artifacts + `cfg` + the `STY` palette, and writing one PNG to a URI via
  `io.open_for_write` (S3 or local, transparently):
  `physchem_pca`, `rf_per_domain`, `annotated_domain_trees`, `domain_architecture`,
  `species_tree_architecture`, `gene_tree_architecture`, `tm_vs_seqid`,
  `patristic_orig_vs_time`, `tm_vs_seq_divergence`.
- Move the styling cell (notebook cell 3, the `STY` dict + `_build_arcadia_sty`) into
  `lib/figures/style.py` so both the library and the interactive notebook import one
  source of truth for colours/fonts.
- Move the 6 aggregate-plot cells (notebook cells 5–15) into
  `lib/figures/aggregate.py` as `aggregate_figures(cfg) -> list[str]`.

### 0b. Thin the notebook
- `make_figures.ipynb` becomes a thin driver that imports `lib/figures/plots.py` +
  `aggregate.py` and loops — so it stays usable interactively with **zero** duplicated
  plotting logic. The pipeline will call the library directly (no `nbconvert`).

### 0c. Parity harness — `tests/test_figures_parity.py` (new)
- Render a fixed small OG set (the trial set) with the pre-refactor notebook and the
  post-refactor library **on the same machine**, and assert per-PNG similarity within
  tolerance (perceptual/pixel-diff, NOT md5 — output is not bit-reproducible even
  same-platform for AA/text). This is what lets us trust the extraction.

### Phase 0 verification (no AWS)
- `make figures` (still works, now library-backed) reproduces the current gallery.
- Parity harness green.

---

## Phase 1 — Split triage into per-OG gather + global reduce

### 1a. `lib/triage.py`
- **`gather_og(og, cfg) -> None`**: the per-OG slice of today's loop — read that OG's
  modality rows + MSA species map from S3, write a compact per-OG **triage fragment**
  (one S3 object per OG, e.g. `paths.triage_fragment(og)`), so the reduce does N cheap
  bundled reads instead of ~15·N scattered GETs.
- **`reduce(cfg) -> dict[str,Path]`**: concat all fragments → cross-modality join →
  corpus-wide BH FDR + top-N ranking (unchanged logic) → UniProt annotation → write
  `cross_modality.csv` + the `*_top.csv` tables. This is the only place that needs the
  whole corpus at once.
- Keep the existing `triage()` as a thin local wrapper = `gather_og` over all OGs +
  `reduce`, so the local `make triage` iteration loop is preserved unchanged.

### 1b. UniProt cache → S3
- Move `uniprot_cache_local` to an S3-backed cache (`paths.uniprot_cache_s3`) so a
  Batch `TRIAGE_REDUCE` doesn't re-fetch the whole corpus every run. Keep the local
  file as a read-through mirror for offline/local runs.

### 1c. Register the new steps in the fan-out contract
- Add `triage_gather` and `figure_og` to `lib/dispatch.py::STEP_NAMES` +
  `process_step`, so they ride the existing `RUN_STEP` per-task entry point and inherit
  its S3 streaming + atomic-write + retry idempotency.

---

## Phase 2 — S3-native FIGURE_OG + global figures step

### 2a. `steps/figure_og.py` (new; or via `run_step.py` dispatch)
- Per-OG task: load that OG's artifacts + the **global** `cross_modality.csv` (needed
  for the FDR-flag overlays in the tree/PCA plots), call the `lib/figures/plots.py`
  functions, write PNGs to `paths.figure_per_og(og, name)` on S3. No local `data/` tree.

### 2b. `steps/make_figures.py` → global aggregate + gallery
- Replace the `nbconvert` invocation with direct calls to `aggregate_figures(cfg)`
  (6 corpus PNGs) + `generate_gallery(...)`. The gallery lists S3 `figures/per_og/*`
  and `figures/aggregate/*`, emits `index.html` with relative `<img>` paths, mirrors
  to S3. Guard the local/S3 layout match (the `figures/aggregate/` subdir bug class).

---

## Phase 3 — Nextflow wiring

### 3a. `modules/analysis.nf` + `main.nf`
- New processes: `TRIAGE_GATHER` (per-OG fan-out, gate on passed OG list),
  `TRIAGE_REDUCE` (global, collects gather sentinels), `FIGURE_OG` (per-OG fan-out,
  gate on `TRIAGE_REDUCE` output so `cross_modality.csv` exists), `FIGURES_AGGREGATE`
  (global, collects `FIGURE_OG` sentinels + writes gallery).
- Wire the barrier: `FIGURE_OG` depends on `TRIAGE_REDUCE.out` (the cross_modality URI),
  not just ordering.

### 3b. `nextflow.config` (`aws` profile)
- Delete `skip_triage`/`skip_figures` — everything runs on `awsbatch` now.
- The per-OG figure/gather tasks join the existing `asp-bioutility-queue`; the tiny
  global reduces can share it.

---

## Phase 4 — Worker image

### `Dockerfile.aws` / `envs/dev.yml`
- Un-exclude `arcadia-pycolor` from the worker env and **bake the Atkinson Hyperlegible
  fonts** into the image, so `FIGURE_STYLE=arcadia` renders identically in-container.
  matplotlib is already present. `jupyter`/`ipykernel` can stay excluded — figures are
  now library calls, not `nbconvert`.
- Verify styling determinism in-container (font registration path from cell 3).

---

## Phase 5 — Validation ladder

1. **Phase 0/1 local**: `make triage`, `make figures` reproduce current outputs;
   parity harness + `pytest` green.
2. **`-stub-run -profile aws`**: DAG wiring + the new fan-out/barrier edges resolve.
3. **Trial-40 hybrid run on Batch**: numeric parity of `cross_modality.csv` vs the
   local baseline (float-level, per the cross-platform caveat — not md5); figure parity
   within tolerance; confirm **no single task exceeds a few minutes**.
4. **~473 human-OG run**, then **`--orthogroups all`**.

---

## Open decisions (recommended default first)

1. **Notebook fate** — *Recommended:* keep `make_figures.ipynb` as a thin interactive
   driver importing the new library (no duplicated plotting), pipeline calls the library
   directly. Alternative: retire the notebook entirely.
2. **Fan-out granularity** — *Recommended:* one task per OG (matches existing `RUN_STEP`;
   simplest idempotency). Switch to shards of N OGs only if per-task overhead dominates
   for tiny OGs (revisit from CloudWatch).
3. **Keep the local reduce path?** — *Recommended:* yes. The library works both locally
   and on Batch; keeping `make triage`/`make figures` preserves the fast re-threshold /
   re-style iteration loop that motivated keeping the reduces off the DAG originally.

## Risks

1. **Figure parity across the notebook→library extraction** — the main risk; Phase 0's
   harness is the mitigation, and it gates everything.
2. **The `FIGURE_OG` → `cross_modality` barrier** — the entire corpus's `TRIAGE_REDUCE`
   must finish before any per-OG figure starts. Acceptable (reduce is small once gather
   is parallel), but it is a real two-wave serialization.
3. **Cross-platform figure determinism** — fonts/AA differ osx↔linux; parity must be
   tolerance-based, and the baked fonts must match.
4. **Gallery layout drift** — S3/local `figures/aggregate/` + `per_og/` layout must
   match the gallery's relative refs exactly (known bug class).

## Sequencing

Phase 0 is the long pole and is independently valuable + fully local-validatable — do
it first and get parity signed off. Phases 1–4 gate on it; Phase 5 runs throughout.
