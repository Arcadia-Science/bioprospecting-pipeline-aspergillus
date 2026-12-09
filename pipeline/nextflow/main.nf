#!/usr/bin/env nextflow
// Aspergillus bioutility — analysis pipeline (per-OG fan-out + reduces).
//
// The per-OG DAG: dependency edges (including the intentional anti-race dual
// deps), full/domain_only mode gating, and per-step CPU hints. Every per-OG
// process calls aspergillus_bioutility.steps.run_step, which dispatches to the
// lib.*.process_orthogroup layer.
//
// Usage:
//   nextflow run pipeline/nextflow/main.nf -profile local \
//     --run_id 2026_07_parity01 --orthogroups ogs_functionaltest.txt --mode domain_only
//
// The acquisition bootstrap is a SEPARATE entry — see acquire.nf.

nextflow.enable.dsl = 2

include {
    CHECK_RUN_ID;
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
    FIGURE_OG;
    FIGURES_AGGREGATE;
} from './modules/analysis.nf'

def bindRunRoot(binding, runId, root) {
    def files = java.nio.file.Files
    def identity = groovy.json.JsonOutput.toJson([run_id: runId, run_root: root])
    files.createDirectories(binding.parent)
    def receipt = files.createTempFile(binding.parent, 'pending-', '.txt')
    try {
        files.writeString(receipt, identity)
        try {
            files.createLink(binding, receipt)
        } catch (java.nio.file.FileAlreadyExistsException ignored) {
            if (files.readString(binding) != identity) {
                error "This Nextflow session is already bound to a different run"
            }
        }
    } finally {
        files.deleteIfExists(receipt)
    }
}

workflow {
    if (params.run_step_config != null) {
        error "--run_step_config is retired; use --config for every pipeline stage. " +
              "The config path must be accessible inside each worker."
    }
    if (params.driver_source != 's3') {
        error "Nextflow reductions require --driver_source s3: local publishDir copies " +
              "are asynchronous and may belong to an earlier run. " +
              "Standalone triage/figure CLIs still support local driver tables."
    }
    if (!params.run_id) {
        error "--run_id is REQUIRED (no sticky pipeline.lock on ephemeral tasks). " +
              "e.g. --run_id 2026_07_abc1234"
    }
    if (params.mode != null && !(params.mode in ['full', 'domain_only'])) {
        error "--mode must be 'full' or 'domain_only' (got '${params.mode}')"
    }

    // ---- resolve OG list -> channel of OG ids + a file for the aggregates ----
    // The launcher can read this session receipt and the work directory outputs.
    // Only the worker reads the configured YAML, cohort and reference files.
    binding = workflow.launchDir.resolve(".nextflow/aspergillus-runs/${workflow.sessionId}.json")
    prior = binding.exists() ? new groovy.json.JsonSlurper().parseText(binding.text) : [:]
    if (prior && prior.run_id != params.run_id) {
        error "This Nextflow session belongs to run ID ${prior.run_id}"
    }
    CHECK_RUN_ID(prior.run_root ?: '')
    execution = CHECK_RUN_ID.out.settings.map { file ->
        def settings = new groovy.json.JsonSlurper().parseText(file.text)
        if (settings.run_root) bindRunRoot(binding, params.run_id, settings.run_root)
        log.info "mode=${settings.mode}  run_id=${params.run_id}  orthogroups=${params.orthogroups}"
        settings
    }
    run_mode = execution.map { it.mode }
    validated_cohort = CHECK_RUN_ID.out.cohort.combine(execution).map { cohort, settings -> cohort }.first()
    RESOLVE_OGS(validated_cohort)
    // og_list is a value channel (single file) — reusable across every AGGREGATE
    // emission and the OG fan-out below.
    og_list = RESOLVE_OGS.out.og_list
    ogs = og_list.splitText().map { it.trim() }.filter { it }

    // ---- per-OG DAG ----
    // domain_splitting is the root gate (no deps).
    ds = DOMAIN_SPLITTING( ogs.map { og -> tuple('domain_splitting', og, []) }, run_mode )

    // ---- early-stop gate ----
    // domain_splitting reports `gate_open` in its fragment: true iff some base
    // domain has at least run.gating.min_domain_members unambiguous carriers. OGs that fail the
    // gate are dropped from EVERY downstream per-OG step here at the DAG level —
    // no downstream task is launched for them (a true early stop). They still
    // appear in domain_index.csv (gate_open=false) and carry a durable
    // domain_splitting/gate/<og>_gate.json on S3.
    ds_passed = ds.filter { og, frag ->
        frag.splitCsv(header: true).first().gate_open?.toString()?.toLowerCase() == 'true'
    }
    // The gate-passed OG-id list file, fed as the expected-OG list to every
    // downstream AGGREGATE so gated OGs don't read as missing in `.incomplete`.
    passed_og_list = ds_passed
        .map { og, f -> og }
        .mix(Channel.of(''))
        .collectFile(name: 'passed_ogs.txt', newLine: true)
        .first()

    // domain_properties, domain_rf depend on domain_splitting (gate-passed only).
    dp = DOMAIN_PROPERTIES( ds_passed.map { og, f -> tuple('domain_properties', og, [f]) }, run_mode )
    rf = DOMAIN_RF( ds_passed.map { og, f -> tuple('domain_rf', og, [f]) }, run_mode )

    // msa_complexity reads only the NovelTree MSA, but a gated OG is dropped
    // entirely, so it too runs only for gate-passed OGs (now via ds_passed).
    mc = MSA_COMPLEXITY( ds_passed.map { og, f -> tuple('msa_complexity', og, []) }, run_mode )

    // Dual deps (domain_splitting + domain_rf) — the "OG0000220 incident" anti-race.
    ds_rf = ds_passed.join(rf)  // tuple(og, ds_frag, rf_frag)
    scoping = DOMAIN_SCOPING(
        ds_rf.map { og, d, r -> tuple('domain_scoping', og, [d, r]) }, run_mode )
    pperi = PATRISTIC_PERIPHERALITY(
        ds_rf.map { og, d, r -> tuple('patristic_peripherality', og, [d, r]) }, run_mode )
    speri = STRUCTURAL_PERIPHERALITY(
        ds_rf.map { og, d, r -> tuple('structural_peripherality', og, [d, r]) }, run_mode )

    // ---- full-only whole-protein steps (gate-passed only) ----
    by_mode = ds_passed.combine(run_mode).branch { og, fragment, mode ->
        full: mode == 'full'
            return tuple(og, fragment)
        domain_only: mode == 'domain_only'
            return tuple(og, fragment)
    }
    tm = TM_SCORES( by_mode.full.map { og, f -> tuple('tm_scores', og, [f]) }, run_mode )
    pd_ = PATRISTIC_DISTANCES(
        by_mode.full.map { og, f -> tuple('patristic_distances', og, []) }, run_mode )
    po = PROPERTIES_OUTLIERS(
        by_mode.full.map { og, f -> tuple('properties_outliers', og, [f]) }, run_mode )

    // og_structural_alignment runs in every mode; full mode adds the tm_scores dep
    // for a deterministic medoid reference.
    oga_full = by_mode.full.join(tm).map { og, d, t -> tuple('og_structural_alignment', og, [d, t]) }
    oga_domain = by_mode.domain_only.map { og, d -> tuple('og_structural_alignment', og, [d]) }
    oga = OG_STRUCTURAL_ALIGNMENT( oga_full.mix(oga_domain), run_mode )

    // ---- aggregates: one AGGREGATE process, one emission per step ----
    // Each emission: [step, outname, collected_frags, og_list]. domain_splitting
    // aggregates against the FULL resolved list (gated OGs are legitimate rows);
    // every downstream step aggregates against the GATE-PASSED list so the gated
    // OGs it never ran for don't trip the `.incomplete` "missing = failed" check.
    agg_specs = Channel.empty().mix(
        ds.map      { o, f -> f }.collect().map { tuple('domain_splitting',         'domain_index.csv', it) }.combine(og_list),
        dp.map      { o, f -> f }.collect().map { tuple('domain_properties',        'domain_consensus_outliers.csv', it) }.combine(passed_og_list),
        rf.map      { o, f -> f }.collect().map { tuple('domain_rf',                'domain_vs_og_rf.csv', it) }.combine(passed_og_list),
        scoping.map { o, f -> f }.collect().map { tuple('domain_scoping',           'domain_scoping_index.csv', it) }.combine(passed_og_list),
        pperi.map   { o, f -> f }.collect().map { tuple('patristic_peripherality',  'patristic_peripherality_index.csv', it) }.combine(passed_og_list),
        mc.map      { o, f -> f }.collect().map { tuple('msa_complexity',           'msa_complexity_index.csv', it) }.combine(passed_og_list),
        speri.map   { o, f -> f }.collect().map { tuple('structural_peripherality', 'structural_peripherality_index.csv', it) }.combine(passed_og_list),
        oga.map     { o, f -> f }.collect().map { tuple('og_structural_alignment',  'og_structural_alignment_index.csv', it) }.combine(passed_og_list),
    )
    full_og_list = passed_og_list.combine(run_mode).filter { file, mode -> mode == 'full' }
        .map { file, mode -> file }.first()
    full_specs = Channel.empty().mix(
        tm.map { o, f -> f }.collect().map { tuple('tm_scores',           'tm_run_summary.csv', it) }.combine(full_og_list),
        po.map { o, f -> f }.collect().map { tuple('properties_outliers', 'properties_outlier_index.csv', it) }.combine(full_og_list),
    )
    AGGREGATE( agg_specs.mix(full_specs) )

    // Collect every summary (for triage/figures ordering).
    // Cross-OG discordance recomputes from S3; gate on the passed patristic fragments.
    disc = AGGREGATE_DISCORDANCE( pd_.map { o, f -> f }.toList(), full_og_list )
    summaries = AGGREGATE.out.mix(disc).collect()

    // ---- reduces: triage -> per-OG figure fan-out -> figures aggregate ----
    // triage writes cross_modality (the selected-score overlays the per-OG figures need).
    if (params.skip_triage) {
        // triage skipped: figures gate on the summaries; cross_modality is
        // assumed already on S3 from a prior triage (q-views degrade to z-only
        // if absent).
        fig_gate = summaries
    } else {
        TRIAGE( summaries, run_mode )
        fig_gate = TRIAGE.out.first()
    }

    if (!params.skip_figures) {
        // Fan out one FIGURE_OG task per gate-passed OG, each gated on the
        // triage/summaries signal; then the single FIGURES_AGGREGATE barrier.
        figure_ogs = passed_og_list.combine(execution).flatMap { file, settings ->
            def eligible = file.readLines().collect { it.trim() }.findAll { it }.sort()
            settings.max_per_og == null ? eligible : eligible.take(settings.max_per_og as int)
        }
        per_og_done = FIGURE_OG( figure_ogs, fig_gate, run_mode )
        FIGURES_AGGREGATE( per_og_done.toList(), fig_gate, run_mode )
    }
}
