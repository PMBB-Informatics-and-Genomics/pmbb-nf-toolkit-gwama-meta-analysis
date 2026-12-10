// Run-level tables: all suggestive hits, and sample size per analysis and phenotype
process MAKE_SUMMARY_TABLES {
    label 'process_single'
    publishDir "${params.outdir}/Summary/", mode: params.publish_dir_mode

    input:
        path filtered, stageAs: 'filtered/*'
        path sizes, stageAs: 'sizes/*'
    output:
        path 'gwama_meta_all_suggestive.csv', emit: suggestive
        path 'gwama_meta_analysis_sizes.csv', emit: sizes
    script:
        """
        make_summary_tables.py --filtered filtered/* --sizes sizes/*
        """
    stub:
        """
        touch gwama_meta_all_suggestive.csv gwama_meta_analysis_sizes.csv
        """
}
