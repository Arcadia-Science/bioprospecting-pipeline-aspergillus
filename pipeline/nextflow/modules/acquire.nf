// Acquisition-bootstrap processes (reference/structure data prep).
//
// These port the once-per-species-set notebook steps. They write large reference
// artifacts to the repo's data/ tree, so each process cd's to repo_root and runs
// like the original notebook did; the tracked Nextflow output is a small sentinel
// used only for ordering. acquire_structures' present_genes files are written to
// the shared data/ tree where acquire_ted picks them up.

// AFDB v6 structure fetch -> S3 + per-proteome *_present_genes.txt.
process ACQUIRE_STRUCTURES {
    tag 'structures'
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

// TED bulk -> filtered by present_genes -> ted_lookup.pkl.
// Depends on ACQUIRE_STRUCTURES (present_genes files).
process ACQUIRE_TED {
    tag 'ted'
    input:
        path structures_done
    output:
        path 'ted.done'
    script:
        def testf   = params.acquire_test  ? '--test'   : ''
        def forcef  = params.acquire_force ? '--force'  : ''
        """
        WORK=\$PWD
        cd ${params.repo_root}
        python -m aspergillus_bioutility.steps.acquire.acquire_ted \\
            --config ${params.config} ${testf} ${forcef}
        cd "\$WORK"
        touch ted.done
        """
    stub:
        """
        touch ted.done
        """
}

// Pfam-A.hmm download + hmmpress (species-independent).
process ACQUIRE_PFAM {
    tag 'pfam'
    output:
        path 'pfam.done'
    script:
        def forcef  = params.acquire_force ? '--force' : ''
        """
        WORK=\$PWD
        cd ${params.repo_root}
        python -m aspergillus_bioutility.steps.acquire.acquire_pfam \\
            --config ${params.config} ${forcef}
        cd "\$WORK"
        touch pfam.done
        """
    stub:
        """
        touch pfam.done
        """
}

// CATH50 foldseek DB (species-independent; needed for the default domain_method=foldseek_cath).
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
