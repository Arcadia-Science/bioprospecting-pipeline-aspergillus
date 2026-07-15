// Analysis processes for the Aspergillus bioutility Nextflow pipeline.
//
// Design (see pipeline_refactor/nextflow/README.md):
//   * Per-OG steps run in isolated work dirs but chdir to repo_root (--project-root)
//     so the config's repo-relative reference data (TED pickle, Pfam) resolves
//     exactly as under Snakemake. Heavy artifacts stream to S3 via paths.py; the
//     only tracked local output is the per-OG fragment CSV (the sentinel).
//   * Upstream fragments are staged purely to create the DAG edge (the Python
//     re-reads everything it needs from S3) — mirroring the Snakefile sentinel model.
//   * Aggregates concat the collected fragments -> a canonical summary published to
//     data/summaries/. Triage + figures chdir to repo_root and read/write the real
//     data/ tree (like `make triage` / `make figures`), ordered via sentinels.

// Resolve the OG list once (handles "all" via the S3 listing, or a file path).
process RESOLVE_OGS {
    tag "resolve_ogs"
    output:
        path "ogs.txt", emit: og_list
    script:
        """
        python - <<'PY'
        import os
        from aspergillus_bioutility.config import load_config
        from aspergillus_bioutility import orthogroups
        spec = "${params.orthogroups}"
        if spec != "all" and not os.path.isabs(spec):
            spec = os.path.join("${params.repo_root}", spec)
        cfg = load_config("${params.config}", run_id_override="${params.run_id}")
        ogs = orthogroups.resolve_orthogroups(spec, cfg=cfg)
        with open("ogs.txt", "w") as fh:
            fh.write("".join(og + "\\n" for og in ogs))
        print(f"resolved {len(ogs)} orthogroup(s)")
        PY
        """
    stub:
        """
        # -stub-run: emit a few OG ids (from the list file if present) so the DAG
        # wiring can be validated without touching S3.
        SPEC="${params.orthogroups}"
        if [ "\$SPEC" != "all" ] && [ -f "${params.repo_root}/\$SPEC" ]; then
            head -n 3 "${params.repo_root}/\$SPEC" > ogs.txt
        else
            printf 'OG0000001\\nOG0000002\\n' > ogs.txt
        fi
        """
}

// One per-OG step. Aliased per step in the workflow; `step` is passed as an input
// val so every alias shares this body. cpus/memory come from the params maps.
process RUN_STEP {
    tag "${step}:${og}"
    cpus   { params.step_cpus[step] ?: 1 }
    memory { params.step_mem[step]  ?: '4 GB' }
    input:
        tuple val(step), val(og), path(deps, stageAs: 'upstream_*')
    output:
        tuple val(og), path("${og}.csv")
    script:
        def extra = ''
        if (step == 'domain_splitting') {
            extra = "--domain-method ${params.domain_method} " +
                    "--enable-subclustering ${params.enable_subclustering} " +
                    "--supersplit ${params.supersplit}"
        }
        """
        python -m aspergillus_bioutility.steps.run_step \\
            --step ${step} --og ${og} \\
            --config ${params.config} --run-id ${params.run_id} \\
            --mode ${params.mode} --threads ${task.cpus} \\
            --project-root ${params.repo_root} \\
            --out \$PWD/${og}.csv ${extra}
        """
    stub:
        """
        printf 'orthogroup\\n${og}\\n' > ${og}.csv
        """
}

// Concatenate every per-OG fragment for a step into the canonical summary CSV.
// One process, many emissions (one per step) — no aliasing needed.
process AGGREGATE {
    tag "${step}"
    publishDir "${params.outdir}/data/summaries", mode: 'copy', overwrite: true
    input:
        tuple val(step), val(outname), path(frags)
        path og_list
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
// ordering. Mirrors Snakefile rule aggregate_patristic_discordance.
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
        # aggregate_discordance writes to the config's local_results_dir
        # (data/summaries/... relative to CWD). Surface it as the tracked output.
        cp data/summaries/og_discordance_summary.csv og_discordance_summary.csv
        """
    stub:
        """
        touch og_discordance_summary.csv
        """
}

// Triage reduce. chdir to repo_root and read the published summaries / write
// data/triage directly (like `make triage`). `summaries` gates ordering.
process TRIAGE {
    tag "triage"
    input:
        path summaries
    output:
        path "triage.done"
    script:
        """
        python -m aspergillus_bioutility.steps.triage_outliers \\
            --config ${params.config} --run-id ${params.run_id} \\
            --project-root ${params.repo_root}
        touch triage.done
        """
    stub:
        """
        touch triage.done
        """
}

// Figures reduce. Drives the figures notebook (which chdir's to repo_root itself),
// reading the published summaries + triage output and writing data/figures +
// outlier_summary.csv. `ordering` gates it after triage (or aggregates if triage
// is skipped).
process FIGURES {
    tag "figures"
    input:
        path ordering
    output:
        path "figures.done"
    script:
        def cap = params.max_per_og ? "--max-per-og ${params.max_per_og}" : ''
        """
        python -m aspergillus_bioutility.steps.make_figures \\
            --run-id ${params.run_id} --project-root ${params.repo_root} \\
            --figures-dest ${params.figures_dest} --style ${params.figure_style} ${cap}
        touch figures.done
        """
    stub:
        """
        touch figures.done
        """
}
