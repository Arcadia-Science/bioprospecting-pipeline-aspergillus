---
name: outlier-scoping
description: Use when scoping tractable study areas from the Aspergillus
  domain-level comparative-proteomics outlier set — combining the
  `outlier-scope` MCP server's triage data (signature, drivers, recurrence,
  divergent-conserved positions) with PubMed / bioRxiv literature lookups
  to produce a ranked list of candidate study areas for human triage, each with a
  forward-looking applied-use-cases flag (therapeutics / agriculture / industrial /
  food science / bioremediation).
  Do NOT load for pipeline / Snakemake / domain_splitting / make figures /
  make triage / lib code-edit work — that's pipeline engineering, not scoping.
---

# Outlier scoping playbook

You are scoping tractable areas of study from a domain-level comparative-proteomics
outlier set, by combining the outlier signal with literature and knowledge lookups.
Tools come from three MCP servers: `outlier-scope` (the results), `pubmed`, and
`biorxiv`. Produce a **ranked list of candidate study areas for human triage** — not
verdicts.

## The signal

Every domain in an orthogroup (OG) is scored on three independent axes — patristic
(sequence-tree divergence), physchem (biochemistry across a panel of domain-sequence
and sliced-domain-structure features — surface charge/hydropathy, salt bridges,
acid-pH titration, Cys, glycosylation, plus the classic ProtParam descriptors),
structural (all-pairwise TM-score) — each flagged at |z|>=3.5 and at BH q<=0.05. The
**modality signature** (which axes fire) is the interpretive key:

- **`physchem_only` — TOP PRIORITY: functional-novelty candidates.** Conserved fold,
  expected tree position, shifted biochemistry. Points at altered binding / substrate
  specificity / stability / localization without gross structural change. This is the
  most interesting class precisely because it is *subtle* — it is not "different on
  every axis." Always surface these first.
- **`all_three` — strong divergence / neofunctionalization candidates.** Genuine, but
  large structural divergence can also mean the function simply broke, or the structure
  is a low-confidence model. Verify before trusting (see artifact check).
- **`structural_only` — treat with suspicion.** Either real structural plasticity or a
  predicted-structure / domain-segmentation artifact. Check model confidence first.
- **`patristic_only`** — usually drift / relaxed constraint. Lower priority.
- Mixed signatures — interpret per `signature_notes` from `get_outlier_summary`.

## Workflow

0. **If the user names a gene/enzyme family instead of an OG id** (e.g. "scope the
   phytases", "look at glucoamylase"), resolve it first with `find_orthogroups_by_function`
   (a protein-name keyword or EC number). It searches the FULL OrthoFinder universe — not
   just this run's triaged OGs — and returns OGs ranked by seed-match count with size,
   species composition, and an `is_in_run` flag. Read its result two ways: pick the top OG
   whose annotation matches what the user meant (families legitimately split across several
   OGs — paralogs / distinct CAZy families — so confirm, don't assume the #1 is the only
   one), and note `is_in_run`. If `is_in_run=true`, proceed to the steps below on that OG;
   if `false`, the family isn't in the current run — say so and flag it as a candidate to
   add to a future run rather than inventing evidence. Skip this step when the user already
   gives an OG id.

1. **Orient.** Call `get_outlier_summary` once. Read the signature counts and which OGs
   carry the most flagged domains. Do not pull rows yet.

2. **Start with functional novelty.** Call `list_functional_novelty_candidates`. For
   each, the top physicochemical drivers tell you *which* properties moved (e.g. a shift
   in charge / pI suggests altered electrostatics or binding; a hydropathy/GRAVY shift
   suggests membrane or interface changes). An empty driver list means the divergence is
   distributed across features with no single dominant one — note that, don't discard it.

3. **Check for recurrence.** Use `get_orthogroup_context` on any OG that keeps appearing.
   A signature that **repeats across many species within one OG** is far harder to
   dismiss as artifact than a single flagged domain, and makes a cleaner project ("the
   divergent X domain across the genus") — call this out explicitly when you see it.

4. **Artifact check before you invest a hypothesis.** For `structural_only` and
   `all_three` candidates, call `get_domain_detail` and read `structure_confidence`
   (mean pLDDT / coverage; null until the S3 tier is wired). A structural outlier on a
   hyper-conserved enzyme with low model confidence is a model artifact, not biology —
   rank it `check-the-model-first`, not as a finding.

5. **Locate the divergence in the orthogroup's OWN frame.** Before any cross-species
   reasoning, call `analyze_domain_divergence`. It uses the OG's MSA to report the columns
   that are conserved across the group but where this outlier carries a different residue,
   mapped to the outlier's own residue numbers. These positions are the concrete "where it
   breaks the rules" — computed within your tree, with no human anchoring and no
   cross-species numbering. (Conservation is measured over the other members, so the
   outlier can't mask its own signal.)

6. **Confirm against the CLOSEST informative reference — not human by default.** Reference
   frame priority, nearest first:
   a. **The orthogroup itself.** The conserved consensus and any functional sites annotated
      on a characterized OG member are the most faithful reference. Use
      `list_orthogroup_members` to find a non-outlier, likely-reviewed member, then
      `get_uniprot_features` on it. Because every member shares the MSA, that member's
      feature residues project onto the same alignment columns as the outlier's divergent
      positions — so a feature landing on a divergent-conserved column is a residue-level
      hit, established entirely within the group.
   b. **Nearest annotated homolog of any species** (often another fungus or a model
      organism). Species-agnostic literature entry points — Pfam/InterPro family, EC
      number, the conserved `protein_name` — are usually better than a gene symbol.
   c. **Human ortholog: last resort, always labelled.** Only when nothing closer is
      annotated. Report it as "via human ortholog at N% identity" so it reads as weaker
      than a within-group confirmation. Do not let it become the anchor.

7. **Literature concordance pass — build queries from the family, not the identifier.**
   **Check the cache first.** Call `get_literature(og=…, accession=…)` before touching
   `pubmed`/`biorxiv`. If it returns entries, a prior pass on *this run* already scraped and
   judged this candidate — reuse those entries (they carry `stance` + `summary` + `cite` +
   `url`) and skip the web search entirely. The cache is run-scoped, so a genuinely fresh run
   returns nothing here and you scrape as normal. Only when it comes back empty (or you are
   deliberately redoing the pass) do the searches below.

   Search `pubmed` / `biorxiv` for the family's known function and which lineages it has
   actually been studied in. Construct each query from the most specific *recognizable*
   terms — not from identifiers a database won't index. Run several complementary queries,
   don't rely on one:

   - **Lead with the family.** EC number + the conserved `protein_name` (strip strain
     suffixes), plus the Pfam/InterPro family if you have it. This is the highest-yield
     entry point and should almost always be your first query.
   - **Use the lineage as a filter, both ways.** Run it once scoped to the clade
     (`… Aspergillus`, `… fungal`) for lineage-specific work, and once unscoped for the
     mechanism in any organism. Sparse clade-scoped hits beside a rich unscoped literature
     is itself a signal — a well-studied family that is unstudied in this genus (a NOVEL/GAP
     lead).
   - **Name the within-OG reference.** If a characterized OG member supplied the annotation
     (step 6a), search its protein/gene name too — it is a closer reference than human.
   - **Let the driver shape the query.** Add the moved property as a mechanism term
     (a charge/pI shift → `electrostatic`/`substrate binding`/`pH optimum`; a GRAVY shift →
     `membrane`/`interface`; a stability shift → `thermostability`) so you find work on the
     *kind* of change flagged, not just the family in general.
   - **Human ortholog: a labelled fallback only**, when the above return little. Search the
     human gene's biology then, and report it as "via human ortholog." Do NOT default to the
     human gene — the `get_human_ortholog` tool's own blurb overstates this; treat human as
     last, per step 6.
   - **Don't** query by a raw UniProt accession or by a single strain name alone — PubMed
     rarely indexes either, so you'll get false silence and mistake it for novelty.

   Then label each candidate, reading the result BOTH ways:

   - **CONFIRMED** — literature/annotation corroborates the *specific* signal, ideally a
     divergent-conserved position overlapping a known functional element (via step 5/6a).
   - **SUPPORTED** — the family/phenomenon is studied and consistent, but not at the
     specific level flagged.
   - **NOVEL / GAP** — clear, concordant, or recurrent signal with sparse literature for
     this family in this lineage. High-value scoping target.
   - **CONTRADICTED** — literature argues against the signal (e.g. the position is reported
     invariant / essential and unlikely to tolerate the change); route to the
     model-confidence check as likely-artifact.
   - **UNCLEAR** — ambiguous; state why.

   State the reference frame and level achieved (residue / family / via-human). A CONFIRMED
   finding is a credibility anchor and validation lead; a NOVEL/GAP finding is a
   new-question lead. Report both — they are equally useful outputs.

   **Persist the results** so the pass is not repeated. When you scraped (i.e. it was not a
   cache hit), call `save_literature(entries=[…])` once with the concordance results — the
   same entries you will put in the brief's `literature` field, each with `og` (and
   `accession`/`domain` where specific), `stance`, a one-line `summary`, `cite`, and `url`
   (DOI/PMID). They are stamped with the current run and merged into the sidecar keyed by
   paper, so re-running the brief on this run reuses them instead of re-scraping. (Pass
   `replace_scope=True` only when redoing a candidate from scratch, to drop papers you
   dropped.)

8. **Write each candidate study area** as: the outlier evidence (signature, axes, drivers,
   recurrence, divergent-conserved positions), what is already known (from the reference
   you chose + literature, with that reference named), the apparent gap, a
   confidence/artifact caveat, a concrete first experiment or analysis that would move it
   forward, and the applied-use-cases flag from step 9.

9. **Applied use-cases flag (forward-looking, clearly speculative).** Close each candidate
   with a short **"Applied angles"** note: where a *confirmed* shift in this family's biology
   could matter beyond basic science. Anchor every angle in what the protein/enzyme FAMILY is
   already used or targeted for, then say what THIS divergence might add. Scan across these
   domains (not all will apply — pick the ones with a real precedent):

   - **Human therapeutics / health** — is the family a drug target or disease gene, or is the
     fungal version an antifungal target / virulence factor? (e.g. the human ortholog is a
     known drug target, or the fungal enzyme is essential for infection).
   - **Agriculture / agrochemicals** — herbicide, fungicide, or pesticide targets; plant-
     pathogen biology; crop-protection or crop-spoilage angles.
   - **Industrial biocatalysis** — a more stable, more active, or differently-selective
     variant of an industrially used enzyme (altered pH optimum, thermostability, substrate
     range) — *Aspergillus* is already a major industrial enzyme source.
   - **Food science / fermentation** — *Aspergillus* is a workhorse of food fermentation and
     enzyme production; flavour, processing-enzyme, spoilage, or mycotoxin angles.
   - **Bioremediation / environment** — degradation of pollutants, aromatics, or plastics;
     detoxification pathways.

   Rules: (1) Label this section explicitly as **speculative / opportunity-framing** — it is a
   prompt for human triage, kept separate from the evidence-based CONFIRMED/NOVEL labels, never
   a claim. (2) Tie each angle to the family's established role and, where possible, to the
   *specific* property that moved (a charge/pH shift → altered pH optimum for biocatalysis; a
   thermostability shift → industrial variant; a substrate-pocket shift → new selectivity). (3)
   Prefer 1–3 concrete angles over an exhaustive list; if there is no real precedent, write
   "no obvious applied angle" rather than inventing one. (4) You may draw on broad world
   knowledge here (unlike the within-frame evidence steps), but flag any specific factual claim
   (a named drug, a market use) as needing a citation before it leaves triage.

## Guardrails

- Default to the orthogroup's own frame; reach outside it only when the OG isn't
  informative, and label how far you reached (other species / via-human + identity).
- Report literature absence as *ambiguous* (novel opportunity vs. dead end vs. studied
  under another name), never as proof of novelty.
- Keep the applied-use-cases flag (step 9) walled off from the evidence: it is speculative
  opportunity-framing for human triage, drawn from broad knowledge, not a finding. Never let
  an applied angle inflate a candidate's evidence-based ranking.
- Cite what you pull; the underlying DBs change over time.
- Keep context cheap: summary first, then narrow with filters, then pull single-domain
  detail only for candidates you are actually scoping. Don't request large pages.
