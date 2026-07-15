#!/usr/bin/env nextflow
// Aspergillus bioutility — analysis pipeline (per-OG fan-out + reduces).
//
// Reproduces the Snakemake DAG (pipeline_refactor/Snakefile) in Nextflow:
// the same dependency edges (including the intentional anti-race dual deps),
// the same full/domain_only mode gating, and the same per-rule CPU hints.
// Every per-OG process calls aspergillus_bioutility.steps.run_step, which
// dispatches to the identical lib.*.process_orthogroup used by the Snakefile.
//
// Usage:
//   nextflow run pipeline_refactor/nextflow/main.nf -profile local \
//     --run_id 2026_07_parity01 --orthogroups ogs_functionaltest.txt --mode domain_only
//
// The acquisition bootstrap is a SEPARATE entry — see acquire.nf.

nextflow.enable.dsl = 2

include {
    RESOLVE_OGS;
    RUN_STEP as DOMAIN_SPLITTING;
    RUN_STEP as DOMAIN_PROPERTIES;
    RUN_STEP as DOMAIN_RF;
    RUN_STEP as DOMAIN_SCOPING;
    RUN_STEP as PATRISTIC_PERIPHERALITY;
    RUN_STEP as MSA_COMPLEXITY;
    RUN_STEP as STRUCTURAL_PERIPHERALITY;
    RUN_STEP as TM_SCORES;
    RUN_STEP as PATRISTIC_DISTANCES;
    RUN_STEP as PROPERTIES_OUTLIERS;
    RUN_STEP as OG_STRUCTURAL_ALIGNMENT;
    AGGREGATE;
    AGGREGATE_DISCORDANCE;
    TRIAGE;
    FIGURES;
} from './modules/analysis.nf'


workflow {
    if (!params.run_id) {
        error "--run_id is REQUIRED (no sticky pipeline.lock on ephemeral tasks). " +
              "e.g. --run_id 2026_07_abc1234"
    }
    if (!(params.mode in ['full', 'domain_only'])) {
        error "--mode must be 'full' or 'domain_only' (got '${params.mode}')"
    }
    log.info "mode=${params.mode}  run_id=${params.run_id}  orthogroups=${params.orthogroups}"

    // ---- resolve OG list -> channel of OG ids + a file for the aggregates ----
    RESOLVE_OGS()
    // og_list is a value channel (single file) — reusable across every AGGREGATE
    // emission and the OG fan-out below.
    og_list = RESOLVE_OGS.out.og_list
    ogs = og_list.splitText().map { it.trim() }.filter { it }

    // ---- per-OG DAG (edges mirror the Snakefile exactly) ----
    // domain_splitting is the root gate (no deps).
    ds = DOMAIN_SPLITTING( ogs.map { og -> tuple('domain_splitting', og, []) } )

    // domain_properties, domain_rf depend on domain_splitting.
    dp = DOMAIN_PROPERTIES( ds.map { og, f -> tuple('domain_properties', og, [f]) } )
    rf = DOMAIN_RF( ds.map { og, f -> tuple('domain_rf', og, [f]) } )

    // msa_complexity has NO upstream dep — it only reads the NovelTree MSA (an
    // input), so it runs in parallel with domain_splitting. Both modes.
    mc = MSA_COMPLEXITY( ogs.map { og -> tuple('msa_complexity', og, []) } )

    // Dual deps (domain_splitting + domain_rf) — the "OG0000220 incident" anti-race.
    ds_rf = ds.join(rf)  // tuple(og, ds_frag, rf_frag)
    scoping = DOMAIN_SCOPING(
        ds_rf.map { og, d, r -> tuple('domain_scoping', og, [d, r]) } )
    pperi = PATRISTIC_PERIPHERALITY(
        ds_rf.map { og, d, r -> tuple('patristic_peripherality', og, [d, r]) } )
    speri = STRUCTURAL_PERIPHERALITY(
        ds_rf.map { og, d, r -> tuple('structural_peripherality', og, [d, r]) } )

    // ---- full-only whole-protein steps ----
    tm = null
    pd_ = null
    po = null
    if (params.mode == 'full') {
        tm  = TM_SCORES( ds.map { og, f -> tuple('tm_scores', og, [f]) } )
        pd_ = PATRISTIC_DISTANCES( ogs.map { og -> tuple('patristic_distances', og, []) } )
        po  = PROPERTIES_OUTLIERS( ds.map { og, f -> tuple('properties_outliers', og, [f]) } )
    }

    // og_structural_alignment runs in every mode; full mode adds the tm_scores dep
    // for a deterministic medoid reference (Snakefile _OG_ALIGN_INPUTS).
    if (params.mode == 'full') {
        oga_in = ds.join(tm).map { og, d, t -> tuple('og_structural_alignment', og, [d, t]) }
    } else {
        oga_in = ds.map { og, d -> tuple('og_structural_alignment', og, [d]) }
    }
    oga = OG_STRUCTURAL_ALIGNMENT( oga_in )

    // ---- aggregates: one AGGREGATE process, one emission per step ----
    // Each emission: [step, outname, collected_frags]; .combine(og_list) appends
    // the OG-list file for the partial-run / .incomplete detection.
    agg_specs = Channel.empty().mix(
        ds.map      { o, f -> f }.collect().map { tuple('domain_splitting',         'domain_index.csv', it) },
        dp.map      { o, f -> f }.collect().map { tuple('domain_properties',        'domain_consensus_outliers.csv', it) },
        rf.map      { o, f -> f }.collect().map { tuple('domain_rf',                'domain_rf_combined.csv', it) },
        scoping.map { o, f -> f }.collect().map { tuple('domain_scoping',           'domain_scoping_index.csv', it) },
        pperi.map   { o, f -> f }.collect().map { tuple('patristic_peripherality',  'patristic_peripherality_index.csv', it) },
        mc.map      { o, f -> f }.collect().map { tuple('msa_complexity',           'msa_complexity_index.csv', it) },
        speri.map   { o, f -> f }.collect().map { tuple('structural_peripherality', 'structural_peripherality_index.csv', it) },
        oga.map     { o, f -> f }.collect().map { tuple('og_structural_alignment',  'og_structural_alignment_index.csv', it) },
    )
    if (params.mode == 'full') {
        agg_specs = agg_specs.mix(
            tm.map { o, f -> f }.collect().map { tuple('tm_scores',           'tm_run_summary.csv', it) },
            po.map { o, f -> f }.collect().map { tuple('properties_outliers', 'properties_outlier_index.csv', it) },
        )
    }
    AGGREGATE( agg_specs, og_list )

    // Collect every summary (for triage/figures ordering).
    summaries = AGGREGATE.out.collect()
    if (params.mode == 'full') {
        // Cross-OG discordance recomputes from S3; gate on all patristic fragments.
        disc = AGGREGATE_DISCORDANCE( pd_.map { o, f -> f }.collect(), og_list )
        summaries = AGGREGATE.out.mix(disc).collect()
    }

    // ---- reduces: triage -> figures ----
    if (params.skip_triage) {
        triage_sig = summaries
    } else {
        TRIAGE( summaries )
        triage_sig = TRIAGE.out
    }

    if (!params.skip_figures) {
        FIGURES( triage_sig )
    }
}
