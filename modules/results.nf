// 5. Wide local-ancestry table at the protein's target variants.
process EXTRACT_LOCAL {
    label 'python'

    input:
    tuple path(phased), path(phased_tbi), path(ref)
    path anc
    path targets
    val chrom

    output:
    path "${params.cohort}_${params.protein}.local_ancestry.tsv", emit: table
    path 'targets_notes.tsv',                                      emit: notes

    script:
    """
    extract_local_ancestry.py --phased ${phased} --anc ${anc} --targets ${targets} \\
      --protein ${params.protein} --chrom ${chrom} --max-distance ${params.max_proxy_distance} \\
      --out ${params.cohort}_${params.protein}.local_ancestry.tsv --notes targets_notes.tsv
    """
}

// 5b. Cohort-level tables (counts and percentages only): global ancestry, and per
//     target variant the haplotype ancestry pairs, local vs global agreement, confusion
//     matrix and alleles by local ancestry. The script checks every total.
process TABLES {
    label 'python'

    input:
    path global_anc
    path local_table
    path targets
    val chrom

    output:
    path '*.tsv',             emit: tables
    path 'tables_notes.tsv',  emit: notes

    script:
    """
    summarise_ancestry.py --global ${global_anc} --local ${local_table} --targets ${targets} \\
      --cohort ${params.cohort} --protein ${params.protein} --chrom ${chrom} --notes tables_notes.tsv
    """
}

// 6. PCA of the cohort on its own phased chromosome, to check its structure:
//    MAF >= pca_maf, LD pruning (window 50 SNPs, step 5, r2 < 0.2), top n_pcs PCs
//    (same steps as the earlier Preliminary_Analysis_PCA/run_pca.job).
//    plink2's approximate algorithm above 5000 participants, as plink2 recommends.
process PCA {
    label 'plink2'

    input:
    tuple path(phased), path(phased_tbi), path(ref)
    val prefix

    output:
    tuple path("${prefix}_pca.eigenvec"), path("${prefix}_pca.eigenval"), emit: pcs
    path 'pca_notes.tsv',                                                  emit: notes

    script:
    def opts = "--threads ${task.cpus} --memory ${(task.memory.toMega() * 0.9) as long}"
    """
    plink2 --vcf ${phased} --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 200 missing \\
           --make-pgen --out cohort ${opts}
    n_samples=\$(grep -vc '^#' cohort.psam)
    n_markers=\$(grep -vc '^#' cohort.pvar)
    bad_ld=\$([ "\$n_samples" -lt 50 ] && echo --bad-ld || true)
    approx=\$([ "\$n_samples" -gt 5000 ] && echo approx || true)
    plink2 --pfile cohort --maf ${params.pca_maf} --indep-pairwise 50 5 0.2 \$bad_ld --out prune ${opts}
    plink2 --pfile cohort --extract prune.prune.in --pca ${params.n_pcs} \$approx --out ${prefix}_pca ${opts}
    printf 'participants\\t%s\\nmarkers\\t%s\\nmarkers_after_maf_and_ld_pruning\\t%s\\nalgorithm\\t%s\\n' \\
      "\$n_samples" "\$n_markers" "\$(wc -l < prune.prune.in)" "\${approx:-exact}" > pca_notes.tsv
    awk '{ printf "PC%d_eigenvalue\\t%s\\n", NR, \$1 }' ${prefix}_pca.eigenval >> pca_notes.tsv
    """
}

// 7. Figures: local vs global ancestry confusion matrix and PCA coloured by
//    local ancestry, per target variant; PCA coloured by global ancestry.
process PLOTS {
    label 'plot'

    input:
    path global_anc
    path local_table
    tuple path(eigenvec), path(eigenval)
    val chrom

    output:
    path '*.{png,pdf}',      emit: figures
    path 'plots_notes.tsv',  emit: notes

    script:
    """
    export MPLCONFIGDIR=\$PWD/.matplotlib
    plot_ancestry.py --global ${global_anc} --local ${local_table} \\
      --eigenvec ${eigenvec} --eigenval ${eigenval} \\
      --cohort ${params.cohort} --protein ${params.protein} --chrom ${chrom} \\
      --maf ${params.pca_maf} --notes plots_notes.tsv
    """
}

// 8. run_report.txt: what was run, with which versions, and what came out.
process REPORT {
    label 'python'

    input:
    path sanity
    path notes
    path tables_notes
    path pca_notes
    path plots_notes
    path beagle_log
    path flare_log
    val chrom
    val panel_name

    output:
    path 'run_report.txt'

    script:
    """
    build_report.py --cohort ${params.cohort} --protein ${params.protein} --chrom ${chrom} \\
      --input '${params.vcf}' --panel '${panel_name}' --sanity ${sanity} --notes ${notes} \\
      --tables-notes ${tables_notes} --pca-notes ${pca_notes} --plots-notes ${plots_notes} \\
      ${params.individual_files ? '--individual-files' : ''} \\
      --beagle-log ${beagle_log} --flare-log ${flare_log} \\
      --pipeline-version '${workflow.commitId ?: 'local copy'}' --out run_report.txt
    """
}
