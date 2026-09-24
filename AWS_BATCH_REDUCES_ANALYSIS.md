# Moving the triage & figures reduces onto AWS Batch: timing analysis and difficulties

> Historical design note: p/q and FDR were subsequently removed. The global reduce still computes effect percentiles and rankings; plots now use score-cutoff flags. See METHODS.md for current behavior.

## Background

In the AWS Batch pipeline, the heavy per-orthogroup (per-OG) analysis runs as a fan-out on Batch under an S3 work directory. The two finishing "reduce" steps — **triage** (fuses per-modality outlier scores into a cross-modality candidate list) and **figures** (renders the plots + browsable gallery) — are *not* on Batch. They're skipped in the Nextflow DAG on the `aws` profile and run afterward as local commands (`make triage`, `make figures`) on the head node, against the summaries the Batch run published.

The question is whether those two reduces can be made S3-native and run on Batch too. The dominant consideration turns out to be runtime, so this analysis starts there with measured numbers from a 40-OG trial, then works through the consequences.

## What a 40-OG trial run actually measured

**Figures: ~37 min for 39 OGs, with the per-OG cap off.** From the output file mtimes of the trial:

- The 6 corpus-level aggregate PNGs finished at `14:47:39`.
- Per-OG PNGs rendered from `14:47:41` to `15:23:50` — 356 PNGs, roughly 9 plot types × 39 OGs.
- `index.html` (written last) landed at `15:24:10`.

So the per-OG rendering tail alone was **~37 minutes**, and `make figures` end-to-end was ~40 min. Note that `MAX_PER_OG` defaults to `null` (pipeline.yaml:128, `null = all`; notebook cell 17 comment: "every OG gets per-OG plots"). Any documentation stating the cap protects corpus-scale runs is out of date — it's off by default, so every processed OG gets a full set of per-OG figures.

**Triage: O(number of OGs) of sequential network I/O.** It is not "seconds-to-minutes." For every candidate OG it performs a batch of per-OG S3 GETs — `_species_map_from_msas` downloads each OG's NovelTree MSA (`triage.py:919`), plus per-OG reads of the physchem / patristic / structural / RF / presence CSVs — followed by one corpus-wide UniProt REST fetch (batched, with a `time.sleep(0.1)` between batches and retries on the intermittent `RemoteDisconnected` errors the code already handles). It's latency-bound serial fan-in; ~10 minutes for 40 OGs is consistent with this.

**Both scale roughly linearly with OG count.** Figures at ~0.95 min/OG implies:

- ~473 human OGs ≈ **7.5 hours** as a single task.
- The full ~16,500-OG corpus ≈ **~260 hours** as a single task.

Triage is the same order of magnitude via its serial per-OG S3 GETs. So at real corpus scale a monolithic reduce is far past any comfortable single-job duration.

## Why a monolithic Batch task is the wrong shape

Making the reduces S3-native but keeping each as *one* Batch task produces a single job of 6 to ~260 hours on a spot instance. That is a poor fit for Batch:

- **Spot reclaim means restart from zero.** Nextflow is configured to retry spot-reclaim exit codes (`nextflow.config:123`, `[143,137,104,134,139]`), but a retry re-runs the whole task from the beginning — there is no checkpoint. A multi-hour task has a low probability of running uninterrupted on spot; reclaimed near the end, it restarts at zero. This forces either on-demand instances (more expensive) or building a checkpointing scheme.
- **Job timeouts.** Batch job-attempt duration limits (and RUNNABLE-state timeouts) work against a multi-hour task.
- **No parallelism, full-duration instance hold.** A single task pins one instance for the entire run — you pay Batch's orchestration overhead and get none of its fan-out benefit. That is strictly worse than running it on the head node, which is the status quo.

In other words, runtime doesn't just complicate a monolithic port; it rules it out.

## The shape that works: fan out the per-OG work, keep a small reduce

The per-OG figure rendering and the per-OG triage gather are embarrassingly parallel and should fan out one-task-per-OG (or per shard of N OGs), exactly as the existing per-OG analysis step already does. That converts hundreds of serial hours into a few minutes of wall-clock across the pool, and each task is short enough to survive spot. Only a small, genuinely global remainder stays single-task. The real difficulty is the reshaping this requires:

1. **Decomposing the monolithic figures notebook.** The plotting is thousands of lines of inline notebook cells that loop internally over the OG list in a single kernel. Fanning out requires extracting a clean per-OG render function (input: one OG's S3 artifacts → output: that OG's PNGs to S3) and a separate aggregate/gallery pass. This is the core of the rewrite and carries real parity risk: the current design wraps and executes the notebook precisely to avoid re-implementing the plotting, because re-implementation risks silently changing every figure.

2. **The parts that genuinely cannot fan out.** Triage's cross-modality FDR is corpus-global — `_bh_qvalues` / `_apply_fdr` correct p-values "as a single family" across all OGs (`triage.py:155-219`) — and the top-N ranking is corpus-wide (`sort_values(...).head(top_n)`). So triage becomes a per-OG gather (parallel) feeding **one small reduce** that needs every OG's z-scores together for the BH correction and ranking. Similarly, the 6 aggregate figures and the gallery `index.html` are collect-all steps. These remain single-task but run in seconds-to-minutes and are spot-safe. The design must cleanly separate "per-OG, parallel" from "corpus-global, tiny."

3. **Idempotent fan-out for spot.** Each per-OG task must be safely re-runnable and write to its own S3 key so a reclaim/retry cannot leave a corrupt partial. The existing per-OG step + atomic-partial write helper (`io.open_for_write`) already provide this pattern and should be reused rather than reinvented.

4. **UniProt lookups inside a container.** The gene-name annotation needs internet egress from Batch, is rate-limited, and is already flaky. Worse, the on-disk cache that makes local re-triage nearly free does not persist on an ephemeral Batch node, so every Batch triage would re-fetch the entire corpus from UniProt. Mitigations: put the cache on S3, or keep just the annotation step on the head node.

5. **Image and styling reproducibility.** The worker image deliberately excludes jupyter / ipykernel / arcadia-pycolor (`Dockerfile.aws:39-46`). matplotlib is present, but the Arcadia styling package and fonts would need to be baked in, and styling verified deterministic in-container — otherwise Linux-rendered figures diverge from locally rendered ones (font substitution, anti-aliasing).

6. **Parity testing can't be byte-exact.** Pipeline outputs are not bit-reproducible across macOS and Linux, and that is even more true of rendered PNGs. The figure-parity tests needed to de-risk the notebook decomposition must therefore be tolerance-based or visual, not checksum-based — which is harder to make trustworthy.

7. **The gallery re-introduces layout-match fragility.** If per-OG PNGs are written to S3 by many independent tasks, the gallery builder must list S3 and emit `index.html` with relative `<img>` paths that resolve against exactly that tree. This is the same failure class already seen once, where local and S3 figure layouts drifted and produced broken images off-machine.

8. **The cheap iteration loop is lost.** Triage is the step a human iterates on — different thresholds, different gene-name lookups — and re-thresholding is currently a ~10-minute local command. On Batch, a re-triage becomes image-push + queue + spot-wait. Even if wall-clock drops via fan-out, the operational loop gets heavier. This is part of why the reduce was kept off the DAG in the first place.

## Bottom line

The measured runtimes cut both ways. The reduces are genuinely too slow to keep as one serial step at corpus scale, but they are also too slow to run as one long Batch task on spot. The version worth building is a **per-OG fan-out (render/gather) feeding a small, spot-safe global reduce (FDR, ranking, aggregate figures, gallery)** — which is the harder, higher-risk rewrite (notebook decomposition, figure parity, in-container styling and UniProt), not a mechanical "point it at S3" change.

A sequencing that de-risks it:

1. Extract the per-OG figure renderer into a tested library function with a parity harness **first**.
2. Split triage into a per-OG gather stage and a corpus-global reduce stage.
3. Only then wire the fan-out into Nextflow.

Two useful follow-ups: (a) quantify the fan-out payoff — estimated wall-clock and cost for the ~473-OG and full ~16,500-OG cases at a given pool size; and (b) map exactly which notebook cells are per-OG versus global, to size the decomposition.
