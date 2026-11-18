# asp-core

Dependency-free (stdlib-only) shared vocabulary and data contract for the
Aspergillus bioutility project. It exists so the concepts that multiple
consumers must agree on have exactly one definition instead of comment-synced
copies.

Consumers: the pipeline package (`aspergillus_bioutility`), the MCP server
(`mcp/server.py`), and the figure/brief scripts (`scripts/`).

Contents:

- `cohort` — version-1 portable validation snapshots: comparison datasets, core
  references, manual avoid flags, active context and view controls. Validates
  exact identities, score basis, sequence hashes and snapshot references; emits
  property CSV and full/domain FASTA without scientific dependencies. Its
  `CONTRACT` supplies version, property keys and CSV column order to the browser,
  whose independent runtime is checked for import/export parity. CLI:
  `python -m asp_core.cohort COHORT.json --out NEW_DIRECTORY`.

- `artifacts` — injected-client S3 listing, HEAD, conditional/version-pinned GET,
  verified revision caching and atomic copies. No boto3 or pipeline imports.
  Objects are revalidated on lookup; inventory/name indexes are per session and
  `clear_inventory()` refreshes them. Only confirmed 404/NoSuchKey results count
  as missing; permission/transport/checksum failures propagate.

- `context` — versioned `RunContext` (concrete run ID/root and resolution source),
  exact `DomainId` including copy suffix, run resolution, published-run discovery
  with an injected S3 client, and cache namespaces hashed from the complete run
  root. No AWS or pipeline imports. Run identity does not certify immutable
  object contents; bundle checksums and object versions provide that evidence.
- `properties` — the 21 explorer property keys, labels, units, groups and scientific
  descriptions, shared with candidate briefs. `PROPERTY_SCHEMA_VERSION` versions
  this vocabulary, not the calculation algorithms. `features` below retains the
  established driver subset, compact labels and emission order.

- `modality` — the three detection modalities and their fixed order, the glyph
  chars, the `protein_domain_signature` codec (`encode`/`parse`), the modality
  signature classifier + interpretive notes, and the per-protein sibling-context
  builder.
- `features` — the physicochemical driver-feature registry (canonical order), plus the
  `PROPERTY_CLASS` partition that maps each feature to the coarse class a paper would
  discuss it as ("charge", "aromatic content"). The partition lives here rather than in the
  MCP because it partitions this registry: a test asserts it covers every feature, so adding
  one without a class fails loudly instead of degrading a literature query to "other".
- `thresholds` — driver-detection cutoffs and visual-scaling constants.
- `literature` — the two-axis literature vocabulary: a **specificity** grade 1-5 derived from
  which packet fields a paper matched (`grade_from_matches` — never hand-assigned), and a
  separate **concordance** verdict (SUPPORTS / CONTRADICTS / ORTHOGONAL / INSUFFICIENT) whose
  gate depends on `claim_scope`: a `finding` claim needs grade >= 3, a `family` claim needs only
  `family` in `matched_on` (any organism), because "this family does X" is taxon-portable while
  "this substitution does Y here" is not. That split is what makes a model-organism paper
  contradicting the premise recordable at grade 2. Plus the validators (`validate_paper`,
  `validate_assessment`, `validate_brief_reference`), the non-blocking `assessment_notes`, the
  derived `novelty_statement`, and `legacy_entry_error` for the retired single-`stance` field.
  Replaces a field that conflated "how relevant" with "does it agree" — `NOVEL_GAP` was an
  applicability statement sitting on an agreement scale.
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

Saved cohort evidence for MCP and report writing is available through
`asp_core.handoff`: bounded context/member indexes, exact candidate packets,
and `python -m asp_core.handoff cohort.json --out evidence.md`. It uses only the
standard library and never recalculates properties or contacts S3. Full-model
source discovery in `asp_core.inputs` uses the saved configuration and shared
artifact inventories; nonidentical duplicate models are rejected by reports.
