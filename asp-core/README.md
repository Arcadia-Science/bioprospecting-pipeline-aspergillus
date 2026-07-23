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

Install editable into every environment that reads pipeline outputs:

```
pip install -e asp-core/
```
