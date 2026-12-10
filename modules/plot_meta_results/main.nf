// Manhattan and QQ plots for one meta-analysis
process PLOT_META_RESULTS {
    tag "${analysis}.${pheno}"
    label 'process_medium'
    publishDir "${params.outdir}/Plots/", mode: params.publish_dir_mode
    errorStrategy { params.skip_postprocessing_errors ? 'ignore' : 'terminate' }

    input:
        tuple val(analysis), val(pheno), val(cohorts), path(sumstats)
    output:
        path "${analysis}.${pheno}.{manhattan.png,qq.png,qq.csv}"
    script:
        """
        export MPLCONFIGDIR=\$PWD/.matplotlib
        plot_meta_results_manhattan.py \\
            --pheno ${pheno} \\
            --analysis ${analysis} \\
            --sumstats ${sumstats}
        """
    stub:
        """
        touch ${analysis}.${pheno}.manhattan.png ${analysis}.${pheno}.qq.png ${analysis}.${pheno}.qq.csv
        """
}
