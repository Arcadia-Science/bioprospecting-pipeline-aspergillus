# What changed in the protein analysis

*A plain-language guide to the review fixes — 24 September 2026*

This covers the fixes from the original PR comments, the seven high-priority findings, and the ten follow-up findings, including the small reporting correction.

## The overall aim

We are looking for protein regions that are unusual enough to deserve further study. We compare related regions in three ways:

- **Chemical properties:** for example, charge and how strongly a region tends to avoid water.
- **Evolutionary relationships:** how different its sequence is from the other members of its family, as measured through their evolutionary tree.
- **Three-dimensional shape:** how closely its predicted structure resembles the others.

A protein region used in these comparisons is called a **domain**. A protein can contain several domains, including repeated copies of a similar domain. A **flag** means a result crossed a chosen cutoff for follow-up.

The changes help make sure each candidate has the right comparison group, the right measurements, an explanation that matches those measurements, and a clear account of what the evidence supports.

## At a glance

| Part of the analysis | What we improved | Can it change which candidates we select? |
|---|---|---|
| Matching protein regions | Keep repeated copies and their supporting evidence correctly identified. | Yes, where regions were assigned to the wrong group or values from different copies were mixed. |
| Calculating and ranking scores | Exclude invalid comparisons, use consistent rules, and handle data with no variation. | Yes, particularly for previously unscored rows and families with many tied values. |
| Explaining the evidence | Remove unsupported confidence claims and distinguish missing evidence from a measured result. | Some changes clarify wording; the shortlist also excludes candidates with incomplete comparison evidence. |
| Running the analysis | Retry failures, use the selected settings, and read the correct run's data. | Yes, when failures or incorrect inputs previously changed the available evidence. |
| Following up candidates | Check what saved results can answer and refresh literature assessments when findings change. | These mainly affect follow-up answers and whether supporting assessments remain current. |

## 1. Matching the right protein regions

### Keep the selected copy and its explanation together

When a protein contains repeated domain copies, the analysis may choose one copy as its most unusual representative. Previously, different parts of the software could independently choose the highest score, the largest raw difference, or the last available explanation. Those values could describe different copies.

**We now keep track of which copy supplied each score.** Its underlying measurement and size information stay attached to it. The displayed chemical explanation is taken from that same copy.

For example, a high-scoring copy with increased charge could previously be explained using another copy with decreased charge. The score and explanation now point to the same region.

The chemical, evolutionary, and shape comparisons can legitimately select different copies. We record those choices separately. The alternative scoring scale can also select a different copy; its source is retained separately.

### Show the actual region, rather than a span joining separate copies

Two copies at positions 10–19 and 100–109 were previously liable to appear as one region spanning 10–109, including the intervening sequence.

We now use the selected copy's boundaries. A single shared region is shown only when all scored comparisons resolve to the same span. When an older result does not identify the copy clearly enough, its location or explanation is left unknown.

### Avoid swapping regions when the reference is too weak

We found a case where only one protein contained every region needed to establish the comparison groups. The grouping procedure could accidentally swap that protein's regions and report the assignment as clear.

The fix preserves their initial order and marks those assignments uncertain because there is no independent matching reference. Those uncertain regions are excluded from scoring. Other members can still be assigned using the available structural comparisons.

### Keep each copy's structural evidence

Different copies previously saved their shape-comparison tables under the same filename. The later table could replace the earlier one even though both sets of scores remained.

Each copy now has its own named evidence file. Plots read the matching table. Older tables that could belong to the wrong copy are omitted when their identity cannot be established.

## 2. Calculating and ranking scores

### Only report a comparison when the region was actually scored

Some regions had a raw shape measurement but had been excluded from scoring—for example, because their lengths were unsuitable for the family comparison. They could still receive a reported difference from the family and appear near the top of a list sorted by that difference.

**We now calculate these differences and relative positions only for eligible, scored members with usable measurements.** An excluded member's raw measurement can remain visible, but it does not receive a comparison that implies it passed the scoring checks.

In the saved dataset we checked, **39 of the 50 largest reported structural differences belonged to unscored rows**. After correction, none of those top 50 entries were unscored. This changed the list sorted by difference size; the original and alternative standardized-score orderings were unchanged in that replay.

### Use the same rule when many values are tied

The early chemical-analysis step and the final candidate table previously handled a family with many identical scores differently. One output could flag a member while the other did not, even with matching cutoffs.

Both now use the same rule for measuring how unusual a score is, including the fallback used when the usual estimate of family variation is zero. Their cutoffs remain configurable, so deliberately choosing different cutoffs can still produce different flags.

### Handle families with no usable variation

If every measured property was constant or entirely missing, the analysis could remove all the input columns and then crash.

It now records that the family could not be scored and continues. Its scores remain missing, and it is not counted as successfully scored. This avoids presenting a made-up score of zero as if a valid comparison had been performed.

### Make the chemical detector's inputs match our description

We kept **Isolation Forest**, the method that looks for unusual combinations of chemical properties.

We had been multiplying four properties by smaller numbers and describing that as reducing their influence on the detector. That multiplication does not meaningfully reduce their influence in Isolation Forest. We removed it from the detector's inputs and corrected the description.

Those fixed weights remain in **PCA**, which compresses the measurements into a few axes for plotting. They also affect a separate reference calculation based on those axes. Neither of these determines the primary chemical outlier flag.

The detector still does not explicitly correct for overlapping information between properties, such as charge and isoelectric point. We have not established that the retained plotting weights improve the science.

### Make ranking controls work consistently

Changes to the requested cutoff are now applied when candidate tables are built, including the alternative score columns. The chosen sorting method reaches both local and cloud runs. Interactive tables sort using the full numerical values, even when the displayed numbers are rounded.

We also corrected the description of the cap on extremely small probability-like values: capping makes some adjusted values larger and tied, although it preserved the tested flag decisions in the reviewed comparison.

## 3. Explaining what the evidence supports

### Remove the unsupported “5% false discovery rate” claim

Some outputs use a column called `q` and a cutoff of 0.05. We had described that as controlling the false discovery rate at 5%: roughly, limiting the expected proportion of false positives among the flagged results.

Our review showed that the score-to-probability conversion had not been validated sufficiently to support that claim.

The existing values remain useful as an approximate prioritization rule, but **the cutoff is no longer presented as a demonstrated 5% guarantee**. Correcting that description did not itself change the score calculations. Establishing a reliable false-positive rate still requires further scientific validation.

Likewise, agreement between the three comparisons can help prioritize a candidate, but the comparisons share data and biological history. We no longer describe their agreement as independent confirmation.

### Separate missing evidence from an unflagged result

A chemical outlier could previously be described as having a conserved shape and an expected evolutionary position even when those two comparisons were missing.

The dedicated shortlist now requires all three comparisons to have usable scores. Incomplete cases remain accessible through general queries, with an explanation that evidence is missing.

Even when all three were measured, an unflagged shape or evolutionary comparison does not prove conservation. The description now says that those comparisons **did not detect an outlier signal**.

### Explain the model without claiming biochemical causation

We use a tool called **SHAP** to describe which properties contribute to the forest's assessment. Its numbers explain an internal quantity: how many splitting steps the model needs, on average, to separate a member from the others.

Those contributions do not add up directly to the final anomaly score. They also do not demonstrate that changing a property would cause a biological effect.

The documentation and legends now explain that a displayed percentage is a **share of the model's positive attribution**. For example, “40% for charge” does not mean charge caused 40% of a functional change.

## 4. Making runs complete and reproducible

### A small test download no longer counts as a complete dataset

A test acquisition that downloaded only five members could previously leave the same completion files as a full acquisition. A subsequent full run could then skip the remaining members.

Limited test runs now retain their successful downloads without declaring the entire dataset complete.

### Failed transfers and calculations remain retryable

A timeout or failed upload could previously be recorded as a missing structure, and that record could suppress future attempts. A failed evolutionary-tree calculation could similarly leave a result file that was later treated as completed work.

We now distinguish confirmed absence from a retrieval failure. Transfer and tree-building failures prevent successful completion and can be retried. Successful download checkpoints are retained. Temporary sequence-fetch failures also prevent completion.

A failed forced refresh no longer leaves old acquisition completion files that would allow the next run to skip the failed work.

### Apply the selected settings throughout the workflow

The workflow could previously use a custom settings file for some stages while worker analyses used another file.

Every stage now uses the selected configuration. The separate, conflicting configuration override is rejected. For cloud workers, the chosen file must still be available at the specified location.

### Read the current run's results

Some stages waited for a calculation to finish, then read a shared local folder whose files might still belong to an earlier run. The folder copy could lag behind the calculation.

The workflow now reads the current run's cloud summaries after their upload has completed. Separately, the assistant query service checks that local CSV, JSON, and HTML inputs match an explicitly requested run. It will not satisfy that request using an unidentified or different run.

We also aligned the filename used by the tree-comparison summary and the status plot, so that the plot can find the summary on a fresh run.

## 5. Keeping follow-up answers current

### Only answer questions that the saved data can support

Some detailed position comparisons are calculated ahead of time and saved only above a chosen cutoff. Suppose we saved positions where at least 70% of the other members agree. A later question using 60% agreement needs positions that may never have been saved.

Previously, that question could return zero, particularly when the selected member had no saved hits. Zero looked like a biological answer even though the stored table could not answer the question.

We now save the calculation's limits separately from its hit rows, including when there are no hits. The query service and candidate reports check those limits. They reject questions that require a broader calculation, and reject older tables whose limits cannot be verified. The same protection covers the structural-deviation cutoff.

### Revisit literature assessments when the finding changes

Previously, a literature assessment could remain marked current when a chemical finding reversed direction—for example, from increased charge to decreased charge. Its identifier tracked the property name but not the direction.

The identifier now includes direction and which of the three comparisons are flagged. A changed finding makes the previous assessment stale so it can be reconsidered. The papers themselves remain saved, and small numerical changes within the same direction do not by themselves invalidate an assessment.

## What we checked

The latest code passed **572 pipeline/core tests, 76 assistant-service tests, and 3 tests that execute the real workflow engine with stand-ins for biological calculations**. Code-style and formatting checks also passed.

We added examples that reproduce the specific failures, including repeated copies, interrupted transfers, missing comparison scores, constant measurements, and empty saved tables. Gallery layout tests were also isolated from live cloud data so they can run reliably on their own.

Two comparisons help define what we know:

- **Saved biological measurements:** the earlier ranking repair was checked across 430 eligible protein groups and 45,816 combined rows. The unscored-row problem was removed. The list sorted by difference size retained 43 of its previous top 50 candidates. This replay reused existing measurements; it did not rebuild structures, alignments, or evolutionary trees. It contained no repeated-copy rows, so those cases were checked with constructed examples.
- **Detector cleanup:** comparing the previous and updated analysis on 15 constructed families gave identical anomaly scores, PCA coordinates, and the separate PCA-based reference distances. The corrected rule for tied scores was tested separately. Raw biological feature tables were not cached locally, so this comparison has not been repeated on the biological cohort.

These checks support the repaired behavior. They do not establish biological function or a calibrated false-positive rate.

## What needs to happen to existing results

The code changes do not automatically update previously saved analyses.

| Existing result potentially affected | What needs to be regenerated |
|---|---|
| Incomplete test acquisitions or transfers recorded as absence | Force a full acquisition refresh, then rerun affected downstream analyses. |
| Regions affected by uncertain grouping or mixed copy identity | Rerun the affected grouping/scoring stages and their downstream tables and figures. |
| Failed evolutionary-tree calculations | Retry the failed stage, then update dependent comparisons. |
| Chemical flags or families with no usable variation | Rerun chemical scoring and refresh the candidate tables. |
| Structural evidence files overwritten by another copy | Force the affected structural calculation and rebuild its plots. |
| Saved position comparisons without recorded calculation limits | Rerun domain scoping, the stage that prepares detailed position comparisons. |
| Old candidate tables, explanations, and reports | Rebuild them from the corrected inputs so the wording and evidence agree. |
| Literature assessments marked stale | Reconsider the assessment against the current finding; retain the stored papers. |

No full biological rerun or archived-data rewrite was performed as part of these fixes.

For implementation details, see [METHODS.md](METHODS.md). For the chronological record and test results, see [CHANGELOG.md](CHANGELOG.md). Recovery guidance is in [README.md](README.md#review-fixes-existing-run-recovery), and query-service behavior is described in [mcp/README.md](mcp/README.md#evidence-contracts).
