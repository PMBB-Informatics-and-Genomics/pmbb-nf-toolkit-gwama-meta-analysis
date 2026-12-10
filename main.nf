#!/usr/bin/env nextflow
/*
 * pmbb-nf-toolkit-gwama-meta-analysis
 *
 * Fixed- or random-effects meta-analysis of GWAS summary statistics with GWAMA.
 * For every analysis in --analyses (a named list of cohorts) and every phenotype in
 * --bin_pheno_list / --quant_pheno_list it:
 *   1. finds each cohort's sumstats through --sumstats_pattern ({cohort}, {pheno});
 *      missing files are listed in Summary/sumstats_dropped.txt and skipped
 *   2. renames columns to GWAMA's (--input_col_names) and filters by EAF (MUNGE_SUMSTATS)
 *   3. runs GWAMA with genomic control, random effects for --random_effect_analyses (RUN_GWAMA)
 *   4. writes GWAS-SSF meta sumstats (FORMAT_META_SUMSTATS), the suggestive hits
 *      (FILTER_META_SUMSTATS), Manhattan and QQ plots and two summary tables.
 */

nextflow.enable.dsl = 2

include { validateParameters }   from 'plugin/nf-schema'

include { WRITE_DROPPED_FILE }   from './modules/write_dropped_file/main.nf'
include { MUNGE_SUMSTATS }       from './modules/munge_sumstats/main.nf'
include { RUN_GWAMA }            from './modules/run_gwama/main.nf'
include { FORMAT_META_SUMSTATS } from './modules/format_meta_sumstats/main.nf'
include { FILTER_META_SUMSTATS } from './modules/filter_meta_sumstats/main.nf'
include { PLOT_META_RESULTS }    from './modules/plot_meta_results/main.nf'
include { MAKE_SUMMARY_TABLES }  from './modules/make_summary_tables/main.nf'

// Checks the schema can't express
def checkParams() {
    def errors = []
    if (!(params.analyses instanceof Map) || params.analyses.isEmpty()) {
        errors << '--analyses must map each analysis name to a list of cohorts, e.g. {ALL: [POP1, POP2]}'
    } else {
        params.analyses.each { name, cohorts ->
            if (!(cohorts instanceof List) || cohorts.isEmpty()) errors << "--analyses: '${name}' needs a non-empty list of cohorts"
        }
    }
    def phenos = params.bin_pheno_list + params.quant_pheno_list
    if (!phenos) errors << 'set at least one phenotype in --bin_pheno_list or --quant_pheno_list'
    def both = params.bin_pheno_list.intersect(params.quant_pheno_list)
    if (both) errors << "phenotypes in both --bin_pheno_list and --quant_pheno_list: ${both}"
    if (!params.sumstats_pattern.contains('{cohort}') || !params.sumstats_pattern.contains('{pheno}')) {
        errors << '--sumstats_pattern must contain {cohort} and {pheno}'
    }
    def unknown = params.random_effect_analyses.findAll { !(params.analyses instanceof Map) || !params.analyses.containsKey(it) }
    if (unknown) errors << "--random_effect_analyses names analyses not in --analyses: ${unknown}"
    def required = ['MARKERNAME', 'EA', 'NEA', 'CHR', 'POS'].findAll { !params.input_col_names?.containsKey(it) }
    if (required) errors << "--input_col_names needs ${required}"
    if (errors) error errors.collect { "  - ${it}" }.join('\n').with { "Invalid parameters:\n${it}" }
}

workflow {
    validateParameters()
    checkParams()

    def phenos  = params.bin_pheno_list + params.quant_pheno_list
    def cohorts = params.analyses.values().flatten().unique().sort()

    // Every cohort x phenotype input the analyses could use; keep the ones that exist
    def expected = [cohorts, phenos].combinations().collect { c, p ->
        def path = params.sumstats_pattern.replace('{cohort}', c).replace('{pheno}', p)
        [c, p, path]
    }
    def found   = expected.findAll { c, p, path -> file(path).exists() }
    def dropped = expected - found
    if (!found) error "No summary statistics found. First expected path: ${expected[0][2]}"
    dropped.each { c, p, path -> log.warn "Missing sumstats for ${c} / ${p}: ${path}" }

    WRITE_DROPPED_FILE(Channel.value(dropped))

    munged = MUNGE_SUMSTATS(Channel.fromList(found).map { c, p, path -> tuple(c, p, file(path)) })

    // (cohort, analysis) pairs x phenotypes, joined to the munged files by (cohort, pheno),
    // then grouped into one GWAMA run per (analysis, pheno) with cohorts in sorted order
    def cohortAnalysis = params.analyses.collectMany { a, cl -> cl.collect { c -> [c, a] } }
    gwama_input = Channel.fromList(cohortAnalysis)
        .combine(Channel.fromList(phenos))
        .map { c, a, p -> tuple(c, p, a) }
        .combine(munged, by: [0, 1])
        .map { c, p, a, f -> tuple(groupKey([a, p], params.analyses[a].size()), c, f) }
        .groupTuple(remainder: true)
        .map { key, cl, fl ->
            def pairs = [cl, fl].transpose().sort { it[0] }
            tuple(key[0], key[1], pairs.collect { it[0] }, pairs.collect { it[1] })
        }

    RUN_GWAMA(gwama_input)
    meta_sumstats = FORMAT_META_SUMSTATS(RUN_GWAMA.out.meta)

    FILTER_META_SUMSTATS(meta_sumstats)
    PLOT_META_RESULTS(meta_sumstats)
    MAKE_SUMMARY_TABLES(
        FILTER_META_SUMSTATS.out.filtered.toSortedList { a, b -> a.name <=> b.name },
        FILTER_META_SUMSTATS.out.sizes.toSortedList { a, b -> a.name <=> b.name }
    )
}

// manifest.json per the I/O standard v0 (pmbb-geno-pheno-toolkit standards/v0/manifest.schema.json)
def writeRunManifest() {
    def outdir = file(params.outdir)
    // Formats are limited to the manifest schema's enum (no txt/json)
    def formatOf = { String rel ->
        def name = rel.tokenize('/').last()
        if (rel.startsWith('Meta/Sumstats/') && name.endsWith('.meta.gz')) return 'gwas-ssf'
        if (name.endsWith('.meta_filtered.txt') || name == 'sumstats_dropped.txt') return 'tsv'
        def ext = name.toLowerCase().tokenize('.').last()
        ['tsv', 'csv', 'png', 'html'].contains(ext) ? ext : 'other'
    }
    def skip = ['manifest.json', 'pipeline_report.html', 'pipeline_timeline.html'] as Set
    def outputs = []
    outdir.eachFileRecurse(groovy.io.FileType.FILES) { f ->
        def rel = outdir.relativize(f).toString()
        if (!skip.contains(rel)) outputs << [path: rel, format: formatOf(rel)]
    }
    outputs.sort { it.path }
    def manifest = [
        pipeline   : workflow.manifest.name,
        version    : workflow.manifest.version,
        io_standard: 'v0',
        started    : workflow.start.toString(),
        params     : new TreeMap(params.findAll { k, v -> !(k instanceof String && k.contains('-')) && !(k in ['help', 'helpFull', 'showHidden']) }),
        outputs    : outputs,
    ]
    outdir.resolve('manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest)) + '\n'
}

workflow.onComplete {
    if (workflow.success && !workflow.stubRun) writeRunManifest()
}
