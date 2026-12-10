// List the expected cohort/phenotype inputs that were not found (empty file if none)
process WRITE_DROPPED_FILE {
    label 'process_single'
    publishDir "${params.outdir}/Summary/", mode: params.publish_dir_mode

    input:
        val dropped   // list of [cohort, pheno, path]
    output:
        path 'sumstats_dropped.txt'
    script:
        def rows = dropped.collect { it.join('\t') }.sort()
        def body = rows ? rows.join('\n') + '\n' : ''
        """
        printf 'cohort\\tphenotype\\tpath\\n' > sumstats_dropped.txt
        cat >> sumstats_dropped.txt <<'ROWS_EOF'
${body}ROWS_EOF
        """
    stub:
        """
        touch sumstats_dropped.txt
        """
}
