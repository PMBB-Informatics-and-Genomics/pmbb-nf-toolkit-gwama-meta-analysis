// GWAMA output -> GWAS-SSF summary statistics (I/O standard v0)
process FORMAT_META_SUMSTATS {
    tag "${analysis}.${pheno}"
    label 'process_medium'
    publishDir "${params.outdir}/Meta/Sumstats/", mode: params.publish_dir_mode

    input:
        tuple val(analysis), val(pheno), val(cohorts), path(gwama_out), path(snp_coords)
    output:
        tuple val(analysis), val(pheno), val(cohorts), path("${analysis}.${pheno}.meta.gz")
    script:
        """
        format_gwama_output.py \\
            --gwama ${gwama_out} \\
            --coords ${snp_coords} \\
            --out ${analysis}.${pheno}.meta.gz
        """
    stub:
        """
        touch ${analysis}.${pheno}.meta.gz
        """
}
