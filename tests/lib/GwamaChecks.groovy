import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.Paths
import java.util.zip.GZIPInputStream

/**
 * Output checks shared by tests/main.nf.test. Each method throws an AssertionError with a
 * readable message, so a failing nf-test says what was wrong.
 */
class GwamaChecks {

    static final List<String> SSF = ['chromosome', 'base_pair_location', 'effect_allele', 'other_allele', 'beta',
                                     'standard_error', 'effect_allele_frequency', 'p_value', 'variant_id', 'n']
    static final List<String> MANIFEST_FORMATS = ['gwas-ssf', 'phenotype-table', 'sample-sheet', 'tsv', 'csv', 'png', 'html', 'other']

    static List<String> lines(Path p) {
        def stream = p.toString().endsWith('.gz') ? new GZIPInputStream(Files.newInputStream(p)) : Files.newInputStream(p)
        return stream.withReader { it.readLines() }
    }

    /** Header + rows of a TSV/CSV (separator guessed from the header). These files have no quoted separators. */
    static Map table(String path) {
        def p = Paths.get(path)
        assert Files.exists(p) : "missing ${path}"
        def ls = lines(p).findAll { it.trim() }
        assert ls : "${path} is empty"
        def sep = ls[0].contains('\t') ? '\t' : ','
        def header = ls[0].split(sep, -1) as List
        def rows = ls.drop(1).collect { l -> [header, l.split(sep, -1) as List].transpose().collectEntries { it } }
        return [header: header, rows: rows]
    }

    /** A meta sumstats file: GWAS-SSF columns first, at least minRows rows, p in [0, 1], no chr prefix, sorted. */
    static Map checkMetaSumstats(String path, int minRows) {
        def t = table(path)
        assert t.header.take(SSF.size()) == SSF : "${path}: first columns ${t.header.take(SSF.size())}, expected ${SSF}"
        assert t.rows.size() >= minRows : "${path}: ${t.rows.size()} rows, expected >= ${minRows}"
        def badP = t.rows.findAll { r -> !(r.p_value.isNumber() && r.p_value.toDouble() >= 0d && r.p_value.toDouble() <= 1d) }
        assert !badP : "${path}: ${badP.size()} p_value outside [0, 1], e.g. ${badP.take(2)}"
        assert !t.rows.any { it.chromosome.startsWith('chr') } : "${path}: chromosome keeps a chr prefix"
        def keys = t.rows.collect { [it.chromosome.isInteger() ? it.chromosome.toInteger() : 99, it.base_pair_location.toLong()] }
        assert keys == keys.sort(false) { a, b -> a[0] <=> b[0] ?: a[1] <=> b[1] } : "${path}: not sorted by chromosome and position"
        return t
    }

    /** The row of a variant has p < pMax and a beta of the given sign. */
    static void checkSignal(Map t, String variant, double pMax, int sign) {
        def row = t.rows.find { it.variant_id == variant }
        assert row : "variant ${variant} not in the meta-analysis"
        assert row.p_value.toDouble() < pMax : "${variant}: p_value ${row.p_value}, expected < ${pMax}"
        assert Math.signum(row.beta.toDouble()) == sign : "${variant}: beta ${row.beta}, expected sign ${sign}"
    }

    /** manifest.json: I/O standard v0, formats from the schema enum, every listed output exists. */
    static Map checkManifest(String outdir) {
        def m = new groovy.json.JsonSlurper().parse(new File("${outdir}/manifest.json"))
        assert m.io_standard == 'v0'
        assert m.pipeline.endsWith('pmbb-nf-toolkit-gwama-meta-analysis')
        assert m.outputs : 'manifest lists no outputs'
        def bad = m.outputs.findAll { !(it.format in MANIFEST_FORMATS) }
        assert !bad : "manifest formats outside the schema enum: ${bad.take(3)}"
        def missing = m.outputs.findAll { !new File("${outdir}/${it.path}").exists() }
        assert !missing : "manifest lists missing files: ${missing.take(3)}"
        return m
    }
}
