#!/usr/bin/env nextflow
// Aspergillus bioutility — acquisition bootstrap (run ONCE per NovelTree species set).
//
// Produces the reference/structure data the analysis pipeline consumes:
//   AFDB structures + *_present_genes.txt  ->  ted_lookup.pkl
//   Pfam-A.hmm (pressed)                       (species-independent)
//   CATH50 foldseek DB                         (species-independent; foldseek_cath only)
//
// Idempotent: re-run to verify wiring without re-downloading (each CLI skips work
// whose artifact already exists unless --acquire_force). Cheap smoke test:
// --acquire_test (smallest proteome / rebuild pickle from cache).
//
// Usage:
//   nextflow run pipeline_refactor/nextflow/acquire.nf -profile local \
//     --samplesheet data/noveltree_inputs/noveltree_samplesheet_aspergillus_2026_04_20.csv \
//     --acquire_test
//
// This is SEPARATE from the analysis workflow (main.nf) — bootstrap runs on demand,
// not on every analysis run.

nextflow.enable.dsl = 2

include {
    ACQUIRE_STRUCTURES;
    ACQUIRE_TED;
    ACQUIRE_PFAM;
    ACQUIRE_CATH;
} from './modules/acquire.nf'


workflow {
    if (!params.samplesheet) {
        error "--samplesheet is REQUIRED for the structure fetch + TED lookup. " +
              "e.g. --samplesheet data/noveltree_inputs/noveltree_samplesheet_<date>.csv"
    }
    log.info "acquisition bootstrap  test=${params.acquire_test}  force=${params.acquire_force}"

    // Species-dependent chain: structures -> present_genes -> TED lookup.
    structures = ACQUIRE_STRUCTURES()
    ACQUIRE_TED( structures )

    // Species-independent references (run in parallel with the above).
    ACQUIRE_PFAM()
    ACQUIRE_CATH()
}
