// Analysis processes for the Aspergillus bioutility Nextflow pipeline.
//
// Design (see pipeline/nextflow/README.md):
//   * Per-OG steps run in isolated work dirs but resolve references via --base-dir
//     so the config's repo-relative reference data (CATH50 DB)
//     resolves. Heavy artifacts stream to S3 via paths.py; the only tracked local
//     output is the per-OG fragment CSV (the sentinel).
//   * Upstream fragments are staged purely to create the DAG edge (the Python
//     re-reads everything it needs from S3) — the sentinel model.
//   * Aggregates concat the collected fragments -> a canonical summary published to
//     data/summaries/ (+ mirrored to S3). The reduces (TRIAGE + the FIGURE_OG /
//     FIGURES_AGGREGATE fan-out) are S3-native: they read their driver tables
//     from the run's S3 mirror in every profile. Ordered via sentinels; local
//     publishDir copies are for inspection, not downstream process inputs.

def shellQuote(value) {
    "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

// Always check before releasing any analysis task, including cached tasks.
// Resolve settings in the worker, where the Batch image's YAML is available.
process CHECK_RUN_ID {
    tag "check_run_id"
    cache false
    input:
        val expected_root
    output:
        path "execution_settings.json", emit: settings
        path "resolved_ogs.txt", emit: cohort
    script:
        def resume_flag = workflow.resume ? '--resume' : ''
        def mode_flag = params.mode == null ? '' : "--mode ${params.mode}"
        def root_flag = expected_root ? "--expected-root ${shellQuote(expected_root)}" : ''
        def image_flag = params.batch_image ? "--worker-image ${shellQuote(params.batch_image)}" : ''
        def legacy_flag = params.allow_legacy_resume ? '--allow-legacy-resume' : ''
        """
        python -m aspergillus_bioutility.steps.check_run_id \\
            --config ${shellQuote(params.config)} --run-id ${shellQuote(params.run_id)} \\
            --session-id ${workflow.sessionId} ${mode_flag} ${resume_flag} ${root_flag} ${legacy_flag} ${image_flag} \\
            --orthogroups ${shellQuote(params.orthogroups)} --base-dir ${shellQuote(params.run_step_base_dir)} \\
            --repo-root ${shellQuote(params.repo_root)} \\
            --settings-out execution_settings.json --ogs-out resolved_ogs.txt
        """
    stub:
        def mode_flag = params.mode == null ? '' : "--mode ${params.mode}"
        """
        python -m aspergillus_bioutility.steps.check_run_id \\
            --config ${shellQuote(params.config)} --run-id ${shellQuote(params.run_id)} \\
            --session-id ${workflow.sessionId} ${mode_flag} \\
            --settings-only --settings-out execution_settings.json
        SPEC=${shellQuote(params.orthogroups)}
        if [ -f "\$SPEC" ]; then
            head -n 3 "\$SPEC" > resolved_ogs.txt
        elif [ -f "${params.repo_root}/\$SPEC" ]; then
            head -n 3 "${params.repo_root}/\$SPEC" > resolved_ogs.txt
        else
            printf 'OG0000001\\nOG0000002\\n' > resolved_ogs.txt
        fi
        """
}

// Validate the exact cohort read by preflight. Deep caching keeps the same
// result path when a resumed preflight emits identical cohort bytes.
process RESOLVE_OGS {
    tag "resolve_ogs"
    cache 'deep'
    input:
        path resolved_cohort
    output:
        path "ogs.txt", emit: og_list
    script:
        """
        python - <<'PY'
        from pathlib import Path
        from aspergillus_bioutility.config import load_config
        from aspergillus_bioutility import orthogroups
        cfg = load_config("${params.config}", run_id_override="${params.run_id}",
                          base_dir="${params.run_step_base_dir}")
        cohort = Path("resolved_ogs.txt").read_text()
        ogs = cohort.splitlines()
        # Hard pre-flight: abort the whole run BEFORE any per-OG task if any OG
        # exceeds the member ceiling (its O(N^2) all-vs-all TM is intractable).
        orthogroups.assert_og_sizes_within_limit(ogs, cfg)
        Path("ogs.txt").write_text(cohort)
        print(f"resolved {len(ogs)} orthogroup(s)")
        PY
        """
    stub:
        """
        cp "${resolved_cohort}" ogs.txt
        """
}

// One per-OG step. Aliased per step in the workflow; `step` is passed as an input
// val so every alias shares this body. cpus comes from the step_cpus param map.
process RUN_STEP {
    tag "${step}:${og}"
    cpus   { params.step_cpus[step] ?: 1 }
    input:
        tuple val(step), val(og), path(deps, stageAs: 'upstream_*')
    output:
        tuple val(og), path("${og}.csv")
    script:
        """
        python -m aspergillus_bioutility.steps.run_step \\
            --step ${step} --og ${og} \\
            --config ${params.config} --run-id ${params.run_id} \\
            --mode ${params.mode} --threads ${task.cpus} \\
            --base-dir ${params.run_step_base_dir} \\
            --out \$PWD/${og}.csv
        """
    stub:
        // Emit gate_open=true so `-stub-run` passes the early-stop gate and
        // exercises the full downstream DAG (incl. the figure fan-out).
        """
        printf 'orthogroup,gate_open\\n${og},true\\n' > ${og}.csv
        """
}

// Concatenate every per-OG fragment for a step into the canonical summary CSV.
// One process, many emissions (one per step) — no aliasing needed.
process AGGREGATE {
    tag "${step}"
    publishDir "${params.outdir}/data/summaries", mode: 'copy', overwrite: true
    input:
        // og_list is per-spec: domain_splitting uses the FULL resolved list (so
        // gated OGs still appear in domain_index.csv), every downstream step uses
        // the GATE-PASSED list (so gated OGs aren't miscounted as missing/failed).
        tuple val(step), val(outname), path(frags), path(og_list)
    output:
        path(outname)
    script:
        """
        python -m aspergillus_bioutility.steps.aggregate_step \\
            --step ${step} --out ${outname} --og-list ${og_list} \\
            --config ${params.config} --run-id ${params.run_id} \\
            ${frags}
        """
    stub:
        """
        touch ${outname}
        """
}

// Cross-OG patristic discordance (full mode only). Recomputes from the per-OG S3
// tables + writes an S3 pair file, so it takes the per-OG fragments only for
// ordering.
process AGGREGATE_DISCORDANCE {
    tag "patristic_discordance"
    publishDir "${params.outdir}/data/summaries", mode: 'copy', overwrite: true
    input:
        path frags
        path og_list
    output:
        path("og_discordance_summary.csv")
    script:
        """
        python -m aspergillus_bioutility.steps.aggregate_step \\
            --discordance --og-list ${og_list} \\
            --config ${params.config} --run-id ${params.run_id}
        # aggregate_discordance writes to the config's local_results_dir, which
        # resolves against ASP_BASE_DIR (\${ASP_BASE_DIR}/data/summaries in the
        # Batch container; ./data/summaries on the head node where it's unset).
        # Copy from THAT base into the work dir as the tracked output — a bare
        # `cp data/summaries/...` assumed CWD==base, which is false on Batch.
        cp "\${ASP_BASE_DIR:-.}/data/summaries/og_discordance_summary.csv" og_discordance_summary.csv
        """
    stub:
        """
        touch og_discordance_summary.csv
        """
}

// Triage reduce. S3-native: reads the summary driver tables (domain_index,
// domain_consensus_outliers, msa_complexity_index) + per-OG artifacts per
// `driver_source`, writes cross_modality (+ the shortlist tables) and mirrors
// them to S3 — the selected-score overlays the per-OG figures need. `summaries` gates
// ordering. Corpus-global (effect percentiles + top-N ranking), so it stays one task.
process TRIAGE {
    tag "triage"
    input:
        path summaries
    output:
        path "triage.done"
    script:
        def local_dir = params.reduce_local_dir ? "--local-dir ${params.reduce_local_dir}" : ""
        def skip_uniprot = params.triage_skip_uniprot ? "--skip-uniprot" : ""
        """
        python -m aspergillus_bioutility.steps.triage_outliers \\
            --config ${params.config} --run-id ${params.run_id} \\
            --base-dir ${params.run_step_base_dir} \\
            --driver-source ${params.driver_source} ${local_dir} ${skip_uniprot}
        touch triage.done
        """
    stub:
        """
        touch triage.done
        """
}

// Per-OG figure render (fan-out) — one task per orthogroup. Reads the OG's
// artifacts from S3 + the driver tables (domain_index, cross_modality) per
// `driver_source`, renders every per-OG figure, mirrors PNGs to S3.
// `gate` (triage sentinel, or summaries when triage is skipped) orders it after
// cross_modality exists.
process FIGURE_OG {
    tag "figure_og:${og}"
    input:
        tuple val(og), path(gate)
    output:
        path "figure_og_${og}.done"
    script:
        def local_dir = params.reduce_local_dir ? "--local-dir ${params.reduce_local_dir}" : ""
        """
        python -m aspergillus_bioutility.steps.figure_og \\
            --og ${og} --run-id ${params.run_id} \\
            --config ${params.config} --base-dir ${params.run_step_base_dir} \\
            --driver-source ${params.driver_source} ${local_dir}
        touch figure_og_${og}.done
        """
    stub:
        """
        touch figure_og_${og}.done
        """
}

// Global figures reduce: the 6 corpus figures + the browsable gallery. Collects
// every FIGURE_OG sentinel (barrier) so the gallery sees every per-OG figure.
process FIGURES_AGGREGATE {
    tag "figures_aggregate"
    input:
        path per_og_done
        path gate
    output:
        path "figures_aggregate.done"
    script:
        def local_dir = params.reduce_local_dir ? "--local-dir ${params.reduce_local_dir}" : ""
        """
        python -m aspergillus_bioutility.steps.figures_aggregate \\
            --run-id ${params.run_id} \\
            --config ${params.config} --base-dir ${params.run_step_base_dir} \\
            --driver-source ${params.driver_source} ${local_dir}
        touch figures_aggregate.done
        """
    stub:
        """
        touch figures_aggregate.done
        """
}
