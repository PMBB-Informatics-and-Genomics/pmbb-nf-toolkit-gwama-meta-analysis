// Meta-analyse one phenotype across the cohorts of one analysis with GWAMA
process RUN_GWAMA {
    tag "${analysis}.${pheno}"
    label 'process_medium'
    publishDir "${params.outdir}/Meta/${analysis}/", mode: params.publish_dir_mode,
        pattern: "${pheno}.{sumstats.in,meta.gc.out,meta.log.out}"

    input:
        tuple val(analysis), val(pheno), val(cohorts), path(munged)
    output:
        tuple val(analysis), val(pheno), val(cohorts), path("${pheno}.meta.out"), path("${pheno}.snp_coords.txt"), emit: meta
        path "${pheno}.sumstats.in", emit: infile
        path "${pheno}.meta.gc.out", emit: gc
        path "${pheno}.meta.log.out", emit: log
    script:
        def random = params.random_effect_analyses.contains(analysis) ? '--random' : ''
        def quant = params.quant_pheno_list.contains(pheno) ? '--quantitative' : ''
        def files = (munged instanceof List ? munged : [munged]).collect { it.name }.sort()
        """
        printf '%s\\n' ${files.join(' ')} > ${pheno}.sumstats.in

        # GWAMA drops chromosome and position; keep them from the munged inputs (CHR POS MARKERNAME)
        { printf 'CHR\\tPOS\\tMARKERNAME\\n'; awk -F'\\t' 'FNR > 1 { print \$1 "\\t" \$2 "\\t" \$3 }' ${files.join(' ')} | LC_ALL=C sort -u; } \\
            > ${pheno}.snp_coords.txt

        GWAMA \\
            --filelist ${pheno}.sumstats.in \\
            --output ${pheno}.meta \\
            --genomic_control \\
            --indel_alleles \\
            ${random} ${quant}
        """
    stub:
        """
        touch ${pheno}.sumstats.in ${pheno}.meta.out ${pheno}.snp_coords.txt ${pheno}.meta.gc.out ${pheno}.meta.log.out
        """
}
