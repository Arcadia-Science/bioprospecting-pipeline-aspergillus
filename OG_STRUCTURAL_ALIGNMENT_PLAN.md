# Per-OG full-protein structural alignment + interactive OG viewer

**Status:** design → building (Phase 1)
**Owner:** RDK
**Related:** `lib/tm_scores.py` (pairwise TM), `lib/domain_scoping.py` (domain-core Kabsch superposition), `scripts/render_structure_viewer.py` (single-protein 3D viewer), `scripts/render_candidate_brief.py` (brief embedding), `INTEGRATION_PLAN.md` (fold-CATH, same conventions).

## 1. Goal

Give each orthogroup a **full-protein structural superposition of all its structured members**, and surface it two ways:

1. **In the candidate brief** — a *second* interactive 3D viewer (below the existing single-protein one) that overlays a legible **spread** of members on a common frame, with **every annotated domain coloured distinctly** (not just the focal domain), the focal protein's divergent residues highlighted, and **per-comparator show/hide** toggles.
2. **As a downloadable artifact** — the complete set of pre-superposed structures, packaged so a user can open them directly in **PyMOL** and inspect all members themselves.

The reader should be able to see, at a glance: where the focal protein sits in the OG's structural envelope, how its **domain arrangement** compares to the others, and which residues make it an outlier.

## 2. Decisions (locked)

| # | Decision | Choice |
|---|---|---|
| Superposition | domain-anchored (reuse domain_scoping Kabsch) vs whole-chain | **Whole-chain** TM-align of each full chain onto the OG reference |
| Reference | longest / median / medoid | **Medoid** — member with highest mean TM to the rest (from existing `tm_pairs`) |
| Viewer set | all members vs capped | **Capped spread** (~10: focal + a few nearest + a few most-divergent by TM) |
| Full set | — | Also emit **all** members superposed as a **PyMOL-ready bundle** |
| Colouring | focal-vs-rest vs full architecture | **Colour every annotated domain** distinctly, focal domain emphasized |
| Colour source | ad-hoc vs shared | **Shared with the 2D architecture plots** (`brief_style.domain_colors`, arcadia-aware) |
| MCP | new tool vs direct S3 | **Direct S3 read** in `build_candidate_brief` (no MCP change) |

## 3. Architecture

```
domain_splitting (PDBs, manifest spans)   tm_scores (pairwise TM → medoid)
                        \                 /
                         v               v
        NEW STEP: og_structural_alignment  (lib/og_structural_alignment.py)
          - superpose every structured member's FULL chain onto the medoid
          - write Artifact A (transforms JSON, compact)
          - write Artifact B (superposed-PDB bundle + view.pml, PyMOL-ready)
                         |                         |
              build_candidate_brief reads A        download link → B
                         v
        NEW render_og_alignment_viewer.py  (multi-model 3Dmol, domain-coloured, toggles)
                         v
        render_candidate_brief._og_alignment_block()  → 2nd viewer section in the brief
```

## 4. Artifacts

**Artifact A — transforms JSON** (`paths.og_structural_alignment(og)`), compact, machine-readable, drives the viewer:
```json
{
  "orthogroup": "OG0000742",
  "reference_accession": "<medoid>",
  "members": [
    {
      "accession": "A0A2I2F8I7",
      "transform": [[r00,r01,r02,tx],[r10,...],[r20,...],[0,0,0,1]],   // 4x4 row-major, maps member CA onto reference frame
      "tm_to_reference": 0.87,
      "mean_plddt": 97.6,
      "domains": [ {"label":"domain1","start":28,"end":484}, {"label":"domain2","start":...} ]  // from the manifest
    }, ...
  ]
}
```
Notes: `domains` come from the per-OG domain manifest (already written by domain_splitting). Members without a structure are omitted. `tm_to_reference` powers the spread selection.

**Artifact B — superposed-structure bundle** (`paths.og_superposed_bundle(og)`), PyMOL-ready:
- `.tar.gz` of `{accession}.pdb`, each full chain with its transform baked into the coordinates (all in the reference frame).
- plus `view.pml` — loads all, one object per member, a sensible starting view, and the focal/reference tinted.
- Drag-and-drop: `tar xf …; pymol *.pdb` → everything already aligned.
- **Size tradeoff:** full PDBs (~300 KB × N members) — lives on S3 (where large artifacts belong), fetched on demand. Lean fallback if needed: ship only Artifact A + a `.pml` that fetches AFDB PDBs and applies the matrices (`set_object_matrix`).

## 5. Phase 1 — pipeline step

New `lib/og_structural_alignment.py::process_orthogroup(og, *, cfg, threads)`:
1. Load the OG's structured members + manifest domain spans; download full PDBs (reuse `domain_splitting.download_pdb`).
2. Gate: `< MIN_MEMBERS_WITH_STRUCTURE` (3) → skip fragment (mirror other steps).
3. Pick **medoid** from `tm_pairs(og)` (max mean `tm_avg`); fall back to median-length if `tm_pairs` absent.
4. Superpose each member's full chain onto the medoid via TM-align, capturing the **4×4 transform**.
   - **Blocking check (do first):** does `tmtools.tm_align(...)` expose the rotation/translation (`.u`/`.t`)? If yes, build the 4×4 from it. If no, run `USalign`/`TMalign` as a subprocess with `-m matrix.txt` and parse the matrix. (Verify before committing to either path.)
5. Write Artifact A (transforms + manifest domains + TM + pLDDT) and Artifact B (apply transforms to full PDBs → tar.gz + `view.pml`).
6. Return a fragment dict (`orthogroup`, `n_members`, `n_superposed`, `reference_accession`, `status`, `paths_written`) — same shape as `tm_scores`.

Wiring: `paths.og_structural_alignment` / `paths.og_superposed_bundle`; `steps/og_structural_alignment.py` CLI driver; Snakefile rule `og_structural_alignment` (inputs: `domain_splitting` + `tm_scores` fragments; output: its fragment); add to the aggregate/DAG target. Mode-gated to `full` (needs structures).

## 6. Phase 2 — multi-model viewer (`scripts/render_og_alignment_viewer.py`)

Sibling to `render_structure_viewer.py` (keeps the single-protein one simple); reuses the inlined 3Dmol.js lib + `brief_style` tokens.
- Input: array of `{pdb_text, accession, is_focal, is_reference, transform, domains:[{label,start,end}], highlights:[{resi,class}]}`.
- `addModel()` per member; apply each 4×4 transform so all land in one frame.
- **Colour by domain:** for each (model, domain) `setStyle({model,resi:'start-end'},{cartoon:{color: domainColor(label)}})` using the shared `brief_style.domain_colors(labels, style)` map (same as the 2D architecture plots). Focal protein at full opacity + focal domain emphasized + divergent residues in the seq/struct/both scheme; comparators translucent/desaturated.
- **Per-comparator checkboxes** (extend the existing `shown{}`+`paint()` toggle keyed by model index) to reveal/hide each; focal residue toggles retained.
- **Domain-colour legend** (domain1 = …, domain2 = …) + a "download full superposed set (N members) for PyMOL" link to Artifact B.

Shared helper to add to `brief_style.py`: `domain_colors(labels, style)` → `{base_domain_label: hex}`, porting `make_figures._color_for_labels`'s Set2/primary assignment so 2D plots and the 3D viewer agree.

## 7. Phase 3 — brief integration

- `build_candidate_brief.py`: fetch Artifact A from S3; download the **spread** members' PDBs (focal + a few nearest + a few most-divergent by `tm_to_reference`, cap ~10); apply transforms; pass to the new viewer; add the Artifact B download link.
- `render_candidate_brief.py`: new `_og_alignment_block()` mirroring `_structure_block()`, slotted as the **second viewer section** directly below the single-protein structure section (fixed order §5). Inherits `--style` via `brief_style`.
- Degrade gracefully: no Artifact A (older runs) → no second viewer, like the existing viewer degrades without `--pdb`.

## 8. Cross-cutting

- **Styling:** viewer + legend use `brief_style.palette(style)`; charset `<meta>` fix applies; arcadia-aware for free.
- **Consistency:** one domain→colour map across 2D architecture plots, the single-protein viewer (if we extend it), and this viewer.
- **Optional scope:** extend the existing single-protein viewer to colour all domains too (currently focal-teal/rest-grey), so both viewers + 2D plots share one language.
- **Tests:** unit-test transform capture + Artifact A schema; hermetic render smoke for the viewer (canned 2-model input); no network.
- **Docs:** CHANGELOG / ARCHITECTURE / candidate-brief SKILL note on completion.
- **MCP:** unchanged.

## 9. Risks / open items

1. **tmtools transform availability** — the one blocker; resolved by the Phase-1 runtime check (tmtools `.u`/`.t` vs subprocess USalign). Everything else is downstream of the transform.
2. **Artifact B S3 footprint** — accept (on-demand S3) or switch to the lean transforms+`.pml` fallback.
3. **Viewer legibility** at ~10 overlaid multi-domain structures — mitigated by translucent comparators, focal-first emphasis, and the domain legend; revisit the cap if busy.
4. **Reference stability** — medoid is focal-agnostic (per-OG artifact serves any focal); the viewer highlights whichever member is focal at view time.

## 10. Build sequence

1. **Phase 1a:** verify tmtools transform → implement superposition + Artifact A. *(start here)*
2. **Phase 1b:** Artifact B (bundle + `view.pml`); paths/steps/Snakefile wiring; gating.
3. **Phase 2:** `brief_style.domain_colors` + `render_og_alignment_viewer.py`.
4. **Phase 3:** brief wiring + spread selection + download link.
5. Tests + docs.
