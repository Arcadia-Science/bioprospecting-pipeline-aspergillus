#!/usr/bin/env nextflow
// Aspergillus bioutility — acquisition bootstrap (run ONCE per NovelTree species set).
//
// Produces the reference/structure data the analysis pipeline consumes:
//   AFDB structures + *_present_genes.txt      (species-dependent)
//   CATH50 foldseek DB                         (species-independent)
//
// Idempotent: re-run to verify wiring without re-downloading (each CLI skips work
// whose artifact already exists unless --acquire_force). Cheap smoke test:
// --acquire_test (smallest proteome).
//
// Usage:
//   nextflow run pipeline/nextflow/acquire.nf -profile local \
//     --samplesheet data/noveltree_inputs/noveltree_samplesheet_aspergillus_2026_04_20.csv \
//     --acquire_test
//
// This is SEPARATE from the analysis workflow (main.nf) — bootstrap runs on demand,
// not on every analysis run.

nextflow.enable.dsl = 2

include {
    ACQUIRE_STRUCTURES;
    ACQUIRE_CATH;
} from './modules/acquire.nf'


workflow {
    if (!params.samplesheet) {
        error "--samplesheet is REQUIRED for the structure fetch. " +
              "e.g. --samplesheet data/noveltree_inputs/noveltree_samplesheet_<date>.csv"
    }
    log.info "acquisition bootstrap  test=${params.acquire_test}  force=${params.acquire_force}"

    // Species-dependent: AFDB structures + per-proteome present_genes lists.
    ACQUIRE_STRUCTURES()

    // Species-independent reference (runs in parallel with the above).
    ACQUIRE_CATH()
}
