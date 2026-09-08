---
name: candidate-brief
description: Use when turning a scoped Aspergillus outlier candidate into a
  shareable one-page validation brief (the dossier with verdict, evidence
  table, divergent-residue panel, literature concordance, first-experiment
  protocol, caveats, and applied-use-cases flag). The layout/style is FIXED by
  `scripts/render_candidate_brief.py`; this skill is the recipe for filling its
  `brief.json` from outlier-scope MCP data + a literature pass. Pairs with the
  `outlier-scoping` skill (which produces the candidate) and reuses the
  `render_divergence_figure.py` visual system. Do NOT load for pipeline
  engineering.
---

# Candidate validation brief

The brief is the **shareable output** of a scoped candidate: one page a colleague
can read to decide whether to pull the protein into the lab. Its structure, palette,
typography, and the residue-panel metric toggle are **owned by the generator**
(`scripts/render_candidate_brief.py`) so every brief looks identical and nothing is
re-derived. Your job is to fill the *content model* (`brief.json`) — never to redesign
the page. If the format needs to change, change the script, not the prose.

## Single source of truth

- **One command builds it:** `scripts/build_candidate_brief.py` (or `make brief`) is the
  orchestrator. Given `(og, domain, accession)` it resolves the run, pulls the per-domain
  MSA + precomputed divergence/structural tables + the full-protein PDB from S3, derives the
  `analyze_domain_divergence` / `get_domain_detail` / `analyze_structural_divergence` JSONs,
  picks slice members, computes the model pLDDT, and renders — so you never re-derive any of
  the mechanical inputs by hand. **Slice members are a phylogenetic spread**, not an
  arbitrary reference set: `pick_slice_members` reads the run's per-domain patristic distance
  matrix (`domain_tree_analysis/domain_matrices/{og}_domain{n}_distmat.csv`, the
  domain-specific tree) and displays the focal protein plus the 3 phylogenetically nearest, 3
  most distant, and 3 mid-band members (the mid-band pick is seeded off the focal accession so
  a brief rebuilds byte-identically). It falls back to a reviewed-accession preference only
  when the distance matrix is absent (older runs). This is display-only — the conservation /
  consensus statistics are computed over the FULL MSA regardless of which rows are shown.
  In the rendered slice these three bands are **bracketed in dashed boxes** (labelled "most
  sequence similar" / blank / "least sequence similar", focal row standing alone above them)
  so the grouping stays legible scrolled into the middle of the alignment, and each row label
  carries its **species name** (resolved from the OG's NovelTree MSA FASTA headers) under the
  accession. The ONLY hand-authored input is the content `brief.json`. See **Run it**.
- **Structure + style:** `scripts/render_candidate_brief.py` (fixed `CSS`, fixed section
  order). It reuses the design tokens and the Grantham / charge-aware metric machinery
  from `scripts/render_divergence_figure.py`, so the brief and the deep divergence figure
  read as one family. Three visual styles, selected with `--style` (all palette tokens
  live in `scripts/brief_style.py`):
  - `default` — the original teal/amber palette + system fonts. No extra dependency.
  - `arcadia` — the Arcadia Science brand palette + embedded Atkinson Hyperlegible fonts
    (self-contained), matching the plotting style guide / arcadiascience.com.
  - `arcadia_accessible` — **`arcadia` re-tuned to meet WCAG 2.1 AA** (and 1.4.11 non-text
    contrast). Same brand look, but muted text is darkened, the concordance/driver colours and the
    rose "sequence-divergent" mark are deepened to ≥4.5:1 (marks ≥3:1), and it adds real
    `<h2>`/`<h3>` heading structure, `lang="en"`, table `scope`, and 3D-viewer ARIA. **Use
    this for anything shared on the web or with people who use assistive tech.** `default`
    and `arcadia` output is byte-for-byte unchanged when this style isn't selected.
- **Interactive 3D viewer:** `scripts/render_structure_viewer.py` owns the embedded WebGL
  viewer (3Dmol.js + the PDB inlined, self-contained). The brief reuses it verbatim — full
  protein in cartoon, the outlier domain tinted, the same divergent residues highlighted in
  3D by class (sequence near-invariant / structural / both), tinted per style — pink/blue/purple
  in the arcadia styles, red/amber/violet in `default`. Don't re-implement it.
- **Content:** a per-candidate `brief.json` (schema below).
- **The full divergence figure is embedded, not re-implemented.** The brief calls
  `render_divergence_figure.build()` and splices in its analytical block verbatim — the
  domain track, the conservation **and** structural-RMSF alignment rows, the real sequence
  slice, and the near-invariant focus cards — so the brief and the standalone figure are
  byte-identical there. This means you MUST pass the figure's inputs too:
  `--divergence`, `--detail`, `--alignment`, `--slice-members`, `--struct-conservation`,
  `--struct-divergent`. Omit them and the brief silently loses those sections. (The
  figure's charge-mechanism panel is intentionally dropped — the brief carries its own
  `mechanism` prose, which is metric-agnostic.)

## Fixed section order (do not reorder)

The page is grouped under **two big serif banner headings** (`<h2>`, `.summary-head`) — a
top-of-report **Summary** and an analytical **Domain details** — each with its own sub-sections.
Numbering restarts at 1 under Domain details and runs 1–9. In the **`arcadia_accessible`** style
the banners are real `<h2>`, their sub-sections real `<h3>` (screen-reader outline; one `<h1>` =
the hero title); in `default`/`arcadia` the same labels are styled paragraphs. **Do not reorder.**

**Hero** — eyebrow, verdict headline (`title`), one-line thesis (`thesis`), and a centred
**provenance text line** (`accession · organism | OG · domain · chain | vs N homologs`) between two
rules. (Plain text, not chips; the old signature + pLDDT chips are intentionally dropped — the
signature lives in Evidence, pLDDT in the structure/footer.)

**Summary** (banner) — three un-numbered sub-sections:
1. **Evidence** — `evidence` table (row = check → result); headline numbers live here in context,
   no separate stat strip. In accessible mode each row label is a `<th scope="row">`.
2. **Applied potential** — `applied` cards.
3. **Literature concordance** — led by a **derived novelty line** (how well covered the finding
   is, and which searches back that claim), then one row per paper as **specificity dots +
   concordance pill**: `●●●●○ SUPPORTS`. Two axes, deliberately: the dots are how precisely the
   paper matches THIS finding (1-5), the pill is whether it agrees. Each row shows the quoted
   `evidence` with its `(abstract)` / `(full text)` provenance and a `highlights:` line naming the
   claim assessed. Dots carry a `title` + `aria-label` so meaning never rests on the glyphs
   (WCAG 1.4.1), same rule the pills already follow. There is **no NOVEL/GAP pill** — novelty is
   the derived line.

   A verdict scoped to the **family** (`claim_scope: family`) gets a `PROTEIN FAMILY` tag beside its
   pill and sorts *below* finding-scope rows, so `SUPPORTS (family)` from a yeast paper cannot be
   misread as corroborating this Aspergillus substitution. Ordering is therefore: finding-scope
   first, then most specific, then agreement before disagreement.

**Domain details** (banner) — the numbered analytical walkthrough (1–9):
1. **Physicochemical drivers** ("What made this domain an outlier") — AUTO-DERIVED from the run
   (`detail["phys_drivers"]`), NOT authored in `brief.json`. Each property carries TWO signals in a
   **diagonally-split box**: **top-right = univariate z** (marginal — how unusual the property is on
   its own) and **bottom-left = IsolationForest SHAP attribution** (causal — how much the fitted model
   used it; `phys_drivers[…]["attr_share"]`). LEFT column: a vertical **gradient colour key**, then one
   row per property — **[z · IF%] [split box] [name]**. RIGHT: the drivers (a z hit at |z|≥2 OR an
   attribution hit at share≥15%), ranked by attribution, each with its bullet, a **hover tooltip**
   (one-line gloss from the **`_PHYS_DRIVER_DESC`** map in `build_candidate_brief.py`, via
   `phys_drivers[…]["desc"]`; core `(prop,label,tip)` **imported** from
   `lib/figures._PHYS_DRIVER_FEATURES` — single source), and a **(multivariate-only)** tag (purple) for
   attribution drivers that are not marginally extreme. Then a **"Known gene ontology"** block. White card.
   - **Cross-domain context** — AUTO-DERIVED from `detail["sibling_summary"]` (parsed from the triage
     `protein_domain_signature` via `lib.triage.parse_protein_signature` + `build_sibling_context`),
     NOT authored. An unnumbered sub-section right after the physchem drivers: every domain of this
     protein with a **3-state** modality glyph (**patristic / physicochemical / structural**) —
     filled dot = outlier, hollow (solid ring) = tested-clean, dashed ring = **not scored** by that
     modality — the focal domain starred, plus a one-line flag of whether OTHER domains are flagged for
     the **same** or a **different** modality. Domains the protein has but that no modality scored show
     as all-dashed. Nothing to fill in `brief.json` — it appears automatically when `--detail` is passed.
2–5. **The embedded divergence figure** (verbatim from `render_divergence_figure.py`), whose own
   `1·/2·/3·` sections are **renumbered 2–5** for this list (in `_figure_block`): **2 · Variable
   sites** (full-protein architecture schematic + a zoom **funnel** — funnel + zoomed-track share the
   arch-bar grey, outline a **solid** colour; grey ticks = variable, the figvar accent = near-invariant,
   shown with a little **Key:** of vertical-line swatches; near-invariant flag labels raise to front on
   **hover** when crowded), **3 · Genus consensus vs. target** (conservation bars **grey**; consensus
   tiles + family-RMSF cells light **grey** with **ink** numbers; live Grantham⇄charge toggle. Arcadia
   groups the rows into labelled **dashed bands** so the data TYPES read as groups — an **"Amino acids"**
   band around conservation/consensus/target and a **"Structure"** band around the family-RMSF row
   (that box outlined in **blue**), each with a rotated left label; the chain-residue row sits below,
   borderless, with all columns kept vertically aligned. The family-RMSF label is **blue** text, and the
   **target** row label is NOT italic. Both legend keys move **below** the white panel, each in its own
   **white-filled** box — the amino-acid keys in a grey **dashed** box, the structural keys in a **blue**
   box — mirroring their bands), **4 · Full length alignment** (real slice; near-invariant columns are
   **bold coloured letters** — the ↑ ruler is dropped and the caption's word "Bold" is coloured;
   brief-only, the focal row's "← outlier" tag and the **middle** similarity band's dashed box are
   removed, and each member's species name sits snug under its accession), **5 · Near-invariant
   positions** (cards;
   role chips are neutral **grey**). Functional-site ◆ markers sit above the full-protein bar, one
   labelled row per kind, **coloured by kind** (active = red, binding = amber, **disulfide = dark grey**
   — green is reserved for domain colours); the in-domain ones also appear on the track (dashed line +
   hollow ◇). Deletions → **▲** below the track. If the outlier has NO substitutions at conserved
   columns, sections 3–5 collapse to a note and the arch + drivers + structural-divergence carry it.
6. **Structure — the outlier domain in context** — the single-protein 3D viewer, **led by the
   `mechanism` prose** (moved here), then the how-to caption (the colour-words *pink / blue / purple*
   are bold and tinted to their marker tones). The drag/zoom hint is an **in-window overlay** (top-left
   of the canvas), not a caption. The **focal domain renders as a pale tint** of its identity colour
   and the **rest of the protein as a pale off-white** (`_paler`), so the coloured residues pop. The
   colour key is boxed in a grey **dashed** `.key-box`. Below it, three toggleable groups of **cards**
   (identical format), each headed **"… — toggle to show/hide"**: **Functional sites (N · from REF)** —
   one card **per kind** (active / binding / disulfide), each toggling all sites of that kind in the
   scene — then **Sequence near-invariant breaks** and **Structurally divergent**. Every card (residue
   OR functional) shares one click/keyboard toggle, and **show all / hide all** covers both. Auto-added
   with `--pdb`.
7. **Structural alignment — target vs. broader orthogroup** — the OG-wide 3D viewer
   (`render_og_alignment_viewer.py`); members superposed, focal opaque, per-protein show/hide as a
   grid of **cards** (fade+dash when off). Drag/zoom hint is an **in-window overlay**; the domain
   colour key is boxed in a `.key-box`, with the report's focal domain tagged **"(focal)"**. Auto-added
   when the `og_structural_alignment` artifact + `Bio.PDB`/`tmtools` are present (**build in the
   pipeline conda env or it silently drops**). No PyMOL-download link by default (`bundle_url=None`).
8. **First experiment** — numbered `protocol` (plain ink numbers, no coloured circle).
9. **Caveats** — honest limitations in a white card, body-sized text. One line each.

Then an optional **Footer** — **frame/provenance ONLY** (OG, domain, accession, organism, run), as the
`--init-brief` scaffold generates it. Do **not** append methods/interpretation boilerplate to the
footer (e.g. "physicochemical-properties functional-novelty lead", "z-scores intrinsic", "signature
FDR-relative to this run's OG set"). Interpretation belongs in Evidence; the FDR/z-score methodology
note belongs in **Caveats**, not the footer.

**Brief-only styling is applied by post-processing** (in `render_candidate_brief.py`): the figure /
3D-viewer / OG-viewer are spliced in verbatim, then retinted and relabelled by matching **exact
literal strings** (`_figure_block` / `_structure_block` / `_og_alignment_block`), so the *standalone*
figure/gallery/viewers are unchanged. Both 3D viewers are spliced starting at their **`<div
class="viewer-wrap">`** wrapper (which holds the `#viewer`/`#ogviewer` canvas **plus** the in-window
hint overlay) so the wrapper's closing `</div>` stays balanced in the brief. That coupling is fragile —
if a shared renderer's wording or CSS drifts, a `.replace()` silently no-ops. `_verify_brief()` guards this: it warns on stderr at
build time when any tweak's output marker is missing (update `_FIG_/_VIEWER_/_OGA_MARKERS` when you
add or change a tweak).

## Producing `brief.json`

`make brief-init OG=… DOMAIN=… ACC=… BRIEF=briefs/content.json` scaffolds a starter file with the
provenance and structure fields auto-filled from the run data and the rest left as
`TODO` placeholders — fill those from the `outlier-scoping` pass. Run that workflow first; it
gives you everything below. Map it as:

- `title` / `thesis` — the verdict and its one-line case (from your ranked pick).
- `provenance` — omit it and the script derives accession/organism/OG/pLDDT from `--detail`.
- `evidence` — the confirmation chain from scoping steps 4–6 (artifact check, drivers,
  divergent-conserved positions, reference-frame location, recurrence).
- `literature` — one entry per graded paper from scoping step 7's three-stage pass. Each needs
  `cite` and `url` (**cite PubMed and include DOI links** per that server's terms), a one-line
  `summary`, and **both axes**: `matched_on` (a subset of
  genus/species/family/region/property_class/residue), `specificity` (1-5, **must equal what
  `matched_on` implies** — the renderer refuses a hand-tuned grade), `evidence` + optional
  `evidence_source` at grade ≥4, and where a verdict is given, `concordance` + `claim_scope` +
  `claim_assessed`. **`claim_scope` decides which gate applies**: `finding` needs specificity ≥3
  (this taxon, this region), `family` needs only `family` in `matched_on` and may sit at grade 2
  — that is how a yeast paper establishing the family's function, or contradicting the premise,
  gets recorded at all. Leave `concordance` null when no honest claim attaches; a paper at
  grade ≥3 must be judged. The retired `stance` field is **rejected outright**: those entries record no
  `matched_on` and cannot be graded, so a brief carrying them fails to render with a message
  telling you to re-run the pass. Reuse the cache first —
  `get_literature(og=…, accession=…, packet_hash=…)` returns everything already graded, joined
  to its papers, and flags anything judged against an older version of the finding as `stale`.
  It is **not** run-scoped, so a fresh `run_id` is not a reason to re-scrape.
- `protocol` — the concrete first experiment, including a decisive reciprocal-mutant test.
- `caveats` — the confidence/artifact notes you would otherwise bury. **Keep them brief**
  (each ~one line); they render as compact, de-emphasised closing fine print at the very
  end of the brief, not a section to expand into.
- `applied` — the step-9 applied-angles flag from `outlier-scoping`: 1–4 cards across
  therapeutics / agriculture / industrial / food science / bioremediation, each tied to the
  family's established role and the property that moved.

## Run it

**Run it in the pipeline conda env, not system python.** Build with the
`aspergillus-bioutility-env` interpreter (`conda run -n aspergillus-bioutility-env python …`,
or `make brief`, which uses it). That env
has **Biopython (`Bio.PDB`) + `tmtools` + `boto3`**. If you build with a bare `python3` that
lacks Biopython/tmtools, the whole-chain download and the single-domain 3D viewer still work,
but the **OG-wide structural-alignment second viewer (section 7) silently drops every member**
(`og_structural_alignment.superpose_from_matrix` → `PDBParser(...)` raises `'NoneType' object
is not callable`, each member is skipped, and with <2 members the viewer is omitted with no
hard error). If section 5 is missing, suspect the interpreter first. See the matching Guardrail.

**Preferred — one command** (`scripts/build_candidate_brief.py`, wrapped by `make brief`).
It gathers every mechanical input from the run's S3 outputs (MSA, divergence/structural
tables, full-protein PDB), derives the JSONs, picks slice members, and renders the complete
brief — figure block, 3D viewer, and all. You only author the content `brief.json`:

Briefs are kept in a **local, gitignored `briefs/` dir** (both the content JSON and the rendered
HTML) — they are **never committed** (they hold unpublished judgment + inlined structures; regenerate
from the JSON). So keep `BRIEF=`/`OUT=` (and the raw `--brief`/`--out`) pointed under `briefs/`:

```bash
make brief OG=OG0004809 DOMAIN=domain1 ACC=A0A3A2ZC54 \
    BRIEF=briefs/content.json OUT=briefs/candidate_brief.html
# RUN_ID: pass RUN_ID=… , else $OUTLIER_RUN_ID (shared with the MCP server), else the run in
# data/figures/outlier_summary.meta.json. Stats/spans are read from that run's table.
# --no-structure (via BRIEF_FLAGS) skips the 3D viewer if AWS/AFDB access is unavailable.
# Style (default | arcadia | arcadia_accessible) — pass via BRIEF_FLAGS, e.g.
#   (omit)                                     # arcadia_accessible — brand look, WCAG 2.1 AA (the default)
#   BRIEF_FLAGS="--style arcadia"              # brand look, not accessibility-tuned
#   BRIEF_FLAGS="--style default"              # legacy palette/fonts
# build_candidate_brief.py forwards --style straight to the renderer.
```

**Which style to build — how the requester specifies it.** The outlier-scope MCP server
only serves *data* (divergence, drivers, features); it does **not** render, and it has no
style parameter. So the style is chosen at *build* time, from whatever the person asking for
the brief says. Read their intent and map it:

- They say **“accessible”, “web”, “share it”, “508 / WCAG”, or name no style** for something
  outward-facing → omit `--style`; the build default is now `arcadia_accessible`, the
  recommended look for anything leaving the team.
- They say **“Arcadia / brand / for the deck”** and accessibility isn't a stated concern →
  `--style arcadia`.
- They say **“plain / legacy / default”** → `--style default`.

If it's ambiguous and the brief will be shared, keep the `arcadia_accessible` default and say so
in your reply. The choice only affects `--style`; every other input and the section order are identical.

Then publish via the Artifact flow for a shareable link.

**Manual fallback** (when you already have the JSONs in hand, or are debugging the renderer).
ALWAYS pass the full figure inputs — and `--pdb`/`--lib` for the embedded 3D viewer — so the
brief renders complete:

```bash
python scripts/render_candidate_brief.py briefs/brief.json \
    --divergence analyze_domain_divergence.json \   # save the MCP tool's JSON output
    --detail     get_domain_detail.json \
    --alignment  OG..._domain<n>.aln \               # from the run's domain_alignments/ on S3
    --slice-members "<target_acc>,<ref1>,<ref2>,<ref3>" \  # target FIRST
    --struct-conservation OG..._domain<n>_struct_conservation.csv \  # domain_scoping/ on S3
    --struct-divergent    OG..._domain<n>_struct_divergent.csv \
    --pdb        <accession>.pdb \                   # full-protein PDB → embeds the 3D viewer
    --lib        scripts/assets/3Dmol-min.js \
    --metric grantham \          # initial residue-panel metric (use `driver` for charge/pI stories)
    --style arcadia_accessible \ # default | arcadia | arcadia_accessible (the default — WCAG 2.1 AA, for shared briefs)
    --out briefs/candidate_brief.html   # briefs/ is a local, gitignored dir — briefs are never committed
```

Pull the `.aln` from `…/domain_tree_analysis/domain_alignments/`, the two struct CSVs from
`…/domain_scoping/`, and the full-protein PDB via `domain_splitting.download_pdb()` (AFDB
bucket) under the run's S3 prefix (run_id from `RUN_ID` / `$OUTLIER_RUN_ID` / the local
`data/figures/outlier_summary.meta.json`). The
full standalone figure (which adds the charge-mechanism panel) is still available from
`render_divergence_figure.py`, and the standalone 3D viewer from `render_structure_viewer.py`,
if you want to link either separately.

## Guardrails

- **Voice: plain, declarative, understated.** Write every prose field (`title`, `thesis`,
  `evidence` results, `mechanism`, `literature` summaries, `applied` notes, `caveats`) as if
  briefing a busy PI. Concretely:
  - **Avoid em-dashes.** Prefer a comma, colon, period, or parentheses. Rewrite
    "only the physicochemical properties moved — chiefly a surface Leu→Glu" as "only the
    physicochemical properties moved, chiefly a surface Leu→Glu." (En/em dashes inside numeric
    *ranges* like `92–95` are fine.)
  - **Never surface the raw modality-signature keys, and always name the modalities in plain
    text.** Do NOT write `physchem_only`, `all_three`, `structural_only`, `patristic_only`,
    `physchem+structural`, etc. in any rendered field. The three modalities are always named:
    **1) sequence tree, 2) domain structural characteristics, 3) physicochemical properties**
    (never "chemistry"/"biochemistry" for the third). Map the signature to plain prose:
    `physchem_only` → "physicochemical properties only" (in a sentence, "only the
    physicochemical properties shifted"); `all_three` → "all three modalities" (then enumerate
    "diverged simultaneously on 1) sequence tree, 2) domain structural characteristics, and 3)
    physicochemical properties"); `structural_only` → "domain structural characteristics only";
    `patristic_only` → "sequence tree only"; a `a+b` combo → the two plain names joined with
    " + ". The renderer enforces this on the auto-derived provenance chip
    (`render_divergence_figure.signature_label`), but authored prose is on you.
  - **No quips, rhetorical flourishes, or "textbook/flagship/clean" editorialising.** State the
    finding and let the evidence carry it; don't tell the reader it's exciting.
  - Short sentences over one long clause-stacked sentence. Active voice. Numbers over adjectives.
- **Build in `aspergillus-bioutility-env`, not system python.** That conda env carries
  Biopython + `tmtools` + `boto3`; a bare `python3` without them still produces a brief but
  **silently omits the OG-wide structural-alignment viewer (section 7)** — every member fails
  superposition with `'NoneType' object is not callable` and the viewer is dropped once <2
  members survive. A brief that has the single-domain 3D viewer (section 6) but no section 7
  is the tell-tale symptom; rebuild with the right interpreter before assuming the OG
  alignment artifact is missing on S3.
- **Don't redesign in JSON.** No inline styles or layout in `brief.json` content beyond the
  light inline tags the fields already allow (`<b>`, `<sub>`). Format changes go in the script.
- **Applied angles are speculative** and rendered under a banner that says so — never let them
  read as findings, and tie each to a real precedent (or write none).
- **Pick the metric that fits the signal.** Use `--metric driver` when the story is
  electrostatic (charge/pI), `grantham` otherwise; either way the reader can toggle.
- **Attribute literature.** PubMed/bioRxiv-sourced claims carry their DOIs; flag anything
  unverified before the brief leaves triage.
- **Always pass the figure inputs.** A brief without `--alignment` / `--slice-members` /
  `--struct-conservation` / `--struct-divergent` silently drops the domain track, the
  structural-RMSF row, the real slice, and/or the focus cards — render it incomplete and it
  no longer matches the standalone figure. If a struct table is genuinely absent (the run's
  structural step didn't produce one), say so in `caveats` rather than quietly omitting it.
- **Do not put q-values in the evidence table.** As of 2026-09-08 the FDR layer no longer
  orders the shortlist and must not appear in anything a person reads. The null it assumes was
  measured as **3× too permissive at the z ≥ 3.5 threshold and 1,434× at z = 6.31**, so a
  printed `q=0.0006` claims a confidence the experiment cannot support. The columns remain in
  `cross_modality.csv` for anyone who asks; they are not brief material.
  **State the size of the difference instead, in its own units** — `structural_effect` is a
  TM gap, `patristic_effect` is substitutions per site, `physchem_effect` is isolation-forest
  score. So: `"result": "structural — fold sits 0.27 TM from the family median (98th pct
  within modality)"`, not `"result": "structural q=3e-9"`. Quote `*_effect` for the magnitude
  and `*_effect_pct` for where it sits among that modality's candidates.
- **A high z is not by itself evidence.** z divides the difference by the family's own spread,
  so a large z in a tightly conserved family can describe a physically tiny difference — 29%
  of structural flags rest on a TM gap below 0.01, which is not a structural distinction.
  Always sanity-check `*_effect` before writing a modality up as strong, and if the effect is
  small say so rather than leaning on the z.
- **`signature` is run-relative.** The modality `signature` comes from a Benjamini–Hochberg
  correction pooled over every domain in the run, so it depends on which OG set was triaged —
  the z-scores and effects are intrinsic, the signature is not. Two rules: (1) compare
  candidates only across runs that triaged the **same OG set**; (2) add a one-line `caveats`
  entry noting the signature is FDR-relative to this run's OG set (and that z-scores are
  reproducible once IQ-TREE is seeded). Don't present the signature as an immutable property
  of the protein.
