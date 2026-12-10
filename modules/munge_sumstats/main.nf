// Rename one cohort's summary statistics to GWAMA input columns and filter by EAF
process MUNGE_SUMSTATS {
    tag "${cohort}.${pheno}"
    label 'process_medium'

    input:
        tuple val(cohort), val(pheno), path(sumstats)
    output:
        tuple val(cohort), val(pheno), path("${cohort}.${pheno}.munged.txt")
    script:
        def traitType = params.quant_pheno_list.contains(pheno) ? 'quant' : 'bin'
        def colmap = groovy.json.JsonOutput.toJson(params.input_col_names)
        """
        cat > colmap.json <<'JSON_EOF'
${colmap}
JSON_EOF
        munge_sumstats_for_gwama.py \\
            --sumstats ${sumstats} \\
            --cohort ${cohort} \\
            --pheno ${pheno} \\
            --trait_type ${traitType} \\
            --colmap colmap.json \\
            --min_eaf ${params.min_meta_input_EAF}
        """
    stub:
        """
        touch ${cohort}.${pheno}.munged.txt
        """
}
