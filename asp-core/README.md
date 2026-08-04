# asp-core

Dependency-free (stdlib-only) shared vocabulary and data contract for the
Aspergillus bioutility project. It exists so the concepts that multiple
consumers must agree on have exactly one definition instead of comment-synced
copies.

Consumers: the pipeline package (`aspergillus_bioutility`), the MCP server
(`mcp/server.py`), and the figure/brief scripts (`scripts/`).

Contents:

- `modality` — the three detection modalities and their fixed order, the glyph
  chars, the `protein_domain_signature` codec (`encode`/`parse`), the modality
  signature classifier + interpretive notes, and the per-protein sibling-context
  builder.
- `features` — the physicochemical driver-feature registry (canonical order).
- `thresholds` — driver-detection cutoffs and visual-scaling constants.
- `layout` — the S3 layout of a run: one key builder per artifact, plus
  `run_root(run_id)`. Owns the *shape* of the tree; each consumer supplies its own
  *root*, so the pipeline stays config-driven (`pipeline.yaml`'s `s3.bucket` /
  `s3.prefix`) while out-of-band readers that only know a `run_id` resolve the
  conventional location. Promoted here from four hand-maintained copies —
  `paths.py`, `mcp/server.py`, `scripts/verify_divergence.py` (whose comment read
  "S3 layout, matching mcp/server.py"), and `scripts/build_candidate_brief.py`.
  `pipeline/tests/test_paths.py` asserts every `paths.*` resolver equals its
  layout key and that `layout`'s defaults match `pipeline.yaml`.

Install editable into every environment that reads pipeline outputs:

```
pip install -e asp-core/
```
