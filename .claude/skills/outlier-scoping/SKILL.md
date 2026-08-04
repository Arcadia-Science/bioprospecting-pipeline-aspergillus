---
name: outlier-scoping
description: Use when scoping tractable study areas from the Aspergillus
  domain-level comparative-proteomics outlier set — combining the
  `outlier-scope` MCP server's triage data (signature, drivers, recurrence,
  divergent-conserved positions) with PubMed / bioRxiv literature lookups
  to produce a ranked list of candidate study areas for human triage, each with a
  forward-looking applied-use-cases flag (therapeutics / agriculture / industrial /
  food science / bioremediation).
  Do NOT load for pipeline / Nextflow / domain_splitting / make figures /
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

7. **Literature pass — three stages, two independent scales.** A paper's *relevance* and its
   *agreement* are different questions. Conflating them (the retired single `stance` field)
   made a tangential paper that happened to agree look like corroboration. So grade both.

   **Stage 1 — build the data packet.** Call
   `build_literature_packet(og, domain, accession)`. It returns the finding in searchable
   form: genus/species, family identity (protein name, gene, Pfam/InterPro, any UniProt
   FUNCTION text), the region and its span, which properties moved and by how much, the
   specific residue changes with Grantham distances, recurrence across species, a
   `packet_hash`, and `suggested_queries` derived from those fields. **Use those queries**
   rather than improvising: it is what makes a pass repeatable and a *negative* result
   meaningful. Note `known_function: null` when it appears — an unreviewed family with no
   annotation is a fact the brief must state, not paper over.

   **Check the cache first.** `get_literature(og=…, accession=…, packet_hash=…)` returns what
   is already known, joined to its papers, plus `searched` (queries already run) and a derived
   `novelty` line. Anything marked `stale: true` was judged against a *different version of
   this finding* — the paper still counts, the verdict must be re-made. The cache is **not**
   run-scoped: curated literature survives a new `run_id`, so a fresh run is not a reason to
   re-scrape.

   **Stage 2 — grade specificity (1-5), derived not asserted.** Run the packet's queries
   against `pubmed` / `biorxiv`, then for each hit call
   `grade_paper(packet_hash, text, og, domain, accession)` with the abstract. It mechanically
   finds the family name, genus, species and each residue in several notations (`Y113F`,
   `Y113`, `Tyr113`, `tyrosine 113`) and returns proposed `matched_on` **with the sentence
   justifying each hit** — those snippets become the entry's `evidence`.

   It proposes; **you decide**. Two things it cannot do:
   - **Residue numbering is not portable.** A paper may use precursor, mature or construct
     numbering, so a real match can be missed and an unrelated protein's `Y113` can hit.
     Always read the text before concluding a paper is *not* a 5.
   - **`region` and `property_class` are judgement.** Does "the ATP pocket" mean this domain?
     Is "a more hydrophobic surface" the same class of change? Decide, and quote the line.

   The ladder (each rung is one thing; `grade_from_matches` computes it, so never hand-assign):

   | Grade | Matched | Meaning |
   |---|---|---|
   | 5 | + residue | Names one of the same residue changes |
   | 4 | + region | Same family, taxon, and the same domain/region |
   | 3 | family + genus/species | The family in this taxon, elsewhere in the protein |
   | 2 | family alone, or organism alone | Same family in another organism, or another protein here |
   | 1 | anything less | Tangential |

   **Abstract first, full text at grade 3+.** Abstracts almost never name residues, so grade
   every hit on its abstract, then fetch full text (`get_full_text_article`, after
   `get_copyright_status`) only for those already at 3 and re-grade. Record
   `evidence_source: abstract | full_text`; a grade 5 resting on an abstract alone is allowed
   but flagged. Cap the effort: run the derived queries, take ~5 hits each, assess at most
   ~15 papers, and record every search.

   **Stage 3 — assess concordance, and declare what the claim is ABOUT.** Every verdict
   carries a `claim_scope`, because the two kinds of claim need different evidence:

   | `claim_scope` | Requires | Because |
   |---|---|---|
   | `finding` | specificity ≥ 3 | A claim about THIS domain in THIS taxon needs taxon + region |
   | `family` | `family` in `matched_on` (any organism) | "This family does X" is taxon-portable: a yeast paper settles it |

   The `family` gate is `family` in `matched_on`, **not** grade ≥ 2 — grade 2 also covers
   "same organism, different protein", which says nothing about the family.

   Why this exists: gating everything at ≥ 3 made the most valuable negative result
   unrecordable. A model-organism paper showing the substituted residues are catalytically
   essential **CONTRADICTS** the finding's premise, and it arrives at grade 2. It has to be
   sayable. Conversely a well-characterised family with zero genus-level literature would
   otherwise produce a literature section with no verdicts at all, reading as "nothing is
   known" when the truth is "nothing is known *here*".

   The verdicts:

   - **SUPPORTS** — independently backs the claim.
   - **CONTRADICTS** — incompatible with it (e.g. the position is reported invariant or
     essential); route to the model-confidence check as a likely artifact.
   - **ORTHOGONAL** — specific enough to be relevant but silent on this claim. Use it
     honestly: a paper on the *host* GSK-3 matches family and genus yet says nothing about a
     fungal substitution.
   - **INSUFFICIENT** — bears on the claim, evidence too weak to call.

   Leave `concordance` null when no honest claim attaches (an archaeal paralog matched the
   family but speaks to neither scope). A paper at grade ≥ 3 **must** be judged, though: that
   specific and unassessed is an omission.

   Every verdict carries `claim_assessed`, the specific assertion it bears on. "Agrees" is
   meaningless without naming what it agrees with, and it is the check that catches a
   same-name-different-molecule hit the rubric cannot. Scope the claim to what the paper can
   actually settle: `family` for "the family is functionally characterised", `finding` for
   "this substitution alters inhibitor affinity".

   **Novelty is derived, not declared.** There is no NOVEL/GAP verdict any more.
   `novelty_statement` reports the best finding-scope grade *and*, separately, how many papers
   were assessed at family level — so "novel in this lineage" and "the family is documented"
   can both be true at once. It also names the searches behind the claim, which is why you must
   `record_search(packet_hash, source, query, n_hits, max_grade)` for every query including the
   fruitless ones. Otherwise "nothing published" is an assumption a reader cannot audit.

   **Persist once.** `save_literature(papers=[…], assessments=[…])`. Papers carry `cite`
   (required — PubMed/bioRxiv terms) plus a `doi` or `pmid` as key; assessments carry `paper`,
   `packet_hash`, `matched_on`, `specificity`, `evidence` (+`evidence_source` at ≥4), and where
   a verdict is given, `concordance` + `claim_scope` + `claim_assessed`. Papers are stored once
   and reused across candidates in the same family, graded differently per finding. An invalid
   batch is rejected whole with reasons, so fix and re-call rather than half-writing.
   `replace_packet=<hash>` when redoing a finding from scratch.

   **Still true from before:** lead with the family (EC number + conserved `protein_name`,
   strip strain suffixes), run the clade-scoped and unscoped forms of each query (a
   well-studied family unstudied in this genus is itself the signal), search a characterized
   within-OG member's name when step 6a supplied one, let the moved property shape a mechanism
   term, treat the human ortholog as a labelled last resort, and never query a raw UniProt
   accession or a lone strain name — PubMed indexes neither, so you get false silence and
   mistake it for novelty.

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
