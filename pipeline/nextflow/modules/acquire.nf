// Acquisition-bootstrap processes (reference/structure data prep).
//
// These port the once-per-species-set notebook steps. They write large reference
// artifacts to the repo's data/ tree, so each process cd's to repo_root and runs
// like the original notebook did; the tracked Nextflow output is a small sentinel
// used only for ordering.

// AFDB v6 structure fetch -> S3 + per-proteome *_present_genes.txt.
process ACQUIRE_STRUCTURES {
    tag 'structures'
    // The Python checkpoint verifies actual S3 keys on every invocation.
    cache false
    output:
        path 'structures.done'
    script:
        def testf  = params.acquire_test  ? '--test'  : ''
        def forcef = params.acquire_force ? '--force' : ''
        """
        WORK=\$PWD
        cd ${params.repo_root}
        python -m aspergillus_bioutility.steps.acquire.acquire_structures \\
            --samplesheet ${params.samplesheet} --config ${params.config} \\
            ${testf} ${forcef}
        cd "\$WORK"
        touch structures.done
        """
    stub:
        """
        touch structures.done
        """
}

// CATH50 foldseek DB (species-independent; needed for the CATH domain-splitting method).
// Builds the DB locally from source: `foldseek databases CATH50` + curl of the domain list,
// into data/reference/. Run once up front; the per-OG steps then read the local DB.
process ACQUIRE_CATH {
    tag 'cath'
    output:
        path 'cath.done'
    script:
        def forcef = params.acquire_force ? '--force' : ''
        """
        WORK=\$PWD
        cd ${params.repo_root}
        python -m aspergillus_bioutility.steps.acquire.acquire_cath \\
            --config ${params.config} ${forcef}
        cd "\$WORK"
        touch cath.done
        """
    stub:
        """
        touch cath.done
        """
}
