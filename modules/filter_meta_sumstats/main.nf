// Rows with p_value <= p_cutoff_summarize, plus the analysis sample size
process FILTER_META_SUMSTATS {
    tag "${analysis}.${pheno}"
    label 'process_low'
    publishDir "${params.outdir}/Meta/Suggestive/", mode: params.publish_dir_mode, pattern: '*.meta_filtered.txt'

    input:
        tuple val(analysis), val(pheno), val(cohorts), path(sumstats)
    output:
        path "${analysis}.${pheno}.meta_filtered.txt", emit: filtered
        path "${analysis}.${pheno}.meta_n.tsv", emit: sizes
    script:
        """
        filter_meta_sumstats.py \\
            --sumstats ${sumstats} \\
            --analysis ${analysis} \\
            --pheno ${pheno} \\
            --cohorts ${cohorts.join(',')} \\
            --p_cutoff ${params.p_cutoff_summarize}
        """
    stub:
        """
        touch ${analysis}.${pheno}.meta_filtered.txt ${analysis}.${pheno}.meta_n.tsv
        """
}
