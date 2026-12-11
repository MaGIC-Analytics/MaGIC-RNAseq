//
// Contaminant screening with Kraken2 and Bracken (PLAN.md 5.8, 14.5 items 5 and 7).
//
//   kraken_input 'unmapped' : the STAR unmapped reads
//   kraken_input 'trimmed'  : read guard, then FQ_SUBSAMPLE_KRAKEN on the fastp output (before
//                             BBSplit/SortMeRNA); fq 0.12.0 crashes on a FASTQ without records
//   -> read guard   : a sample whose FASTQ holds no record never reaches Kraken2
//   -> KRAKEN2_KRAKEN2(reads, db, save_output_fastqs = false, save_reads_assignment = false)
//   -> Bracken guard: a report goes to Bracken only if one taxon at exactly rank bracken_level
//                     has a clade read count of at least Bracken's threshold
//   -> BRACKEN_BRACKEN
//
// MultiQC gets one file per screened sample: the Bracken kraken-style report when Bracken ran,
// otherwise the Kraken2 report. Samples removed by a guard get a log warning and still finish
// the pipeline. In stub runs both guards pass every sample (stub files are empty by design).
//
// KRAKEN_SCREEN_TABLE (one task for all screened samples) turns the screen into shares of the
// library (PLAN.md 14.16 item 17): it reads each sample's Kraken2 report, its Bracken table when
// Bracken ran, its STAR Log.final.out ('unmapped': library size and pool) and its fastp JSON
// ('trimmed': pool and library, the fastp output the subsample is drawn from), and writes two
// MultiQC custom-content files (emit screen_mqc).
//
// Krona (PLAN.md 14.17 item 9): every screened sample's Kraken2 report is converted
// (KRAKENTOOLS_KREPORT2KRONA, <id>.txt) and rendered twice with KRONA_KTIMPORTTEXT: one HTML per
// sample (<id>.krona.html) and one combined HTML of all screened samples (kraken2_krona.html,
// datasets sorted by sample ID, so -resume holds). A report without classified reads gives a
// plot with only "Unclassified" (both tools exit 0 on it); such a sample is in the combined file
// too.
//

include { FQ_SUBSAMPLE as FQ_SUBSAMPLE_KRAKEN } from '../../../modules/nf-core/fq/subsample/main'
include { KRAKEN2_KRAKEN2                     } from '../../../modules/nf-core/kraken2/kraken2/main'
include { BRACKEN_BRACKEN                     } from '../../../modules/nf-core/bracken/bracken/main'
include { KRAKEN_SCREEN_TABLE                 } from '../../../modules/local/kraken_screen_table/main'
include { KRAKENTOOLS_KREPORT2KRONA           } from '../../../modules/nf-core/krakentools/kreport2krona/main'
include { KRONA_KTIMPORTTEXT as KRONA_SAMPLE  } from '../../../modules/nf-core/krona/ktimporttext/main'
include { KRONA_KTIMPORTTEXT as KRONA_COMBINED } from '../../../modules/nf-core/krona/ktimporttext/main'

//
// True when read 1 (the first file; the only one for single-end data) holds at least one FASTQ
// record. The reads element is a bare path (single end) or a list (paired end). Reads at most
// the first four lines through a gzip stream: this runs in the head process, and unmapped
// FASTQs can be large. A zero-byte gzip, a gzip without records or a blank line is no record.
//
def fastqHasRecord(reads) {
    def files = reads == null ? [] : [ reads ].flatten().findAll { item -> item != null }
    if (!files) {
        return false
    }
    def read1 = files[0] instanceof java.nio.file.Path ? files[0] : file(files[0].toString())
    def raw = java.nio.file.Files.newInputStream(read1)
    def lines = []
    try {
        def stream = read1.name.endsWith('.gz') ? new java.util.zip.GZIPInputStream(raw) : raw
        def reader = new java.io.BufferedReader(new java.io.InputStreamReader(stream))
        lines = (1..4).collect { _line_number -> reader.readLine() }.findAll { line -> line != null }
    } catch (java.io.EOFException _e) {
        // a zero-byte file, or a gzip stream that ends before its first record
        lines = []
    }
    raw.close()
    return lines.size() == 4 && lines[0].startsWith('@') && lines[1].length() > 0 && lines[2].startsWith('+')
}

//
// True when a Kraken2 report has a taxon whose rank code equals `level` exactly ('S' passes,
// 'S1' does not) and whose clade read count is at least `threshold`. Report columns are
// tab-separated: percentage, clade reads, direct reads, [two minimizer columns with
// --report-minimizer-data], rank code, taxid, name; the rank code is read as the third column
// from the end.
//
def krakenReportHasRank(report, level, threshold) {
    def report_path = report instanceof java.nio.file.Path ? report : file(report.toString())
    return report_path.readLines().any { line ->
        def fields = line.split('\t', -1)
        def clade  = fields.size() >= 6 ? fields[1].trim() : ''
        fields.size() >= 6 && fields[fields.size() - 3].trim() == level && clade.isLong() && clade.toLong() >= threshold
    }
}

//
// [ meta, item ] -> [ meta.id, item ], to join channels whose meta maps differ (declared and
// resolved strandedness)
//
def keyedById(ch) {
    return ch.map { meta, item -> [ meta.id, item ] }
}

workflow CONTAMINANT_SCREEN {

    take:
    ch_unmapped_fastq // channel: [ meta, fastq | [ fastq, fastq ] ], STAR unmapped reads
    ch_trimmed_reads  // channel: [ meta, fastq | [ fastq, fastq ] ], fastp output (FASTQ_PREPROCESS.out.trimmed)
    ch_kraken_db      // value: [ [:], dir ], Kraken2 database with the Bracken kmer distributions
    kraken_input      // string: 'unmapped' or 'trimmed'
    bracken_level     // string: Bracken rank code, e.g. 'S'
    ch_star_log       // channel: [ meta, Log.final.out ], STAR log of every aligned sample
    ch_fastp_json     // channel: [ meta, json ], fastp JSON of every trimmed sample

    main:

    def stub_run = workflow.stubRun

    // Bracken 3.1's wrapper passes -t 10 unless told otherwise; the pipeline passes no -t
    def bracken_threshold = 10

    if (!(kraken_input in [ 'unmapped', 'trimmed' ])) {
        error("CONTAMINANT_SCREEN: kraken_input must be 'unmapped' or 'trimmed', got '${kraken_input}'")
    }

    //
    // Read guard: a sample whose FASTQ holds no record is dropped with one warning line. On the
    // 'trimmed' branch it also runs before FQ_SUBSAMPLE_KRAKEN (PLAN.md 14.14 item 4): fq 0.12.0
    // ('fq subsample') panics on an empty FASTQ ("Uniform::new called with low >= high", exit 101).
    // A sample removed before the subsample never reaches the second guard, so it is warned once.
    //
    def read_guard = { meta, reads ->
        def keep = stub_run || fastqHasRecord(reads)
        if (!keep) {
            log.warn("Sample '${meta.id}': no reads to screen for contaminants (${kraken_input} reads are empty); Kraken2 and Bracken are skipped for this sample")
        }
        keep
    }

    def ch_reads = channel.empty()
    if (kraken_input == 'trimmed') {
        FQ_SUBSAMPLE_KRAKEN(ch_trimmed_reads.filter(read_guard))
        ch_reads = FQ_SUBSAMPLE_KRAKEN.out.fastq
    } else {
        ch_reads = ch_unmapped_fastq
    }

    //
    // Read guard before Kraken2 (PLAN.md 5.8): never launch Kraken2 on a FASTQ without records
    //
    def ch_kraken_input = ch_reads.filter(read_guard)

    KRAKEN2_KRAKEN2(ch_kraken_input, ch_kraken_db, false, false)

    //
    // Bracken guard (PLAN.md 14.5 item 7): Bracken exits non-zero when no taxon at the
    // requested rank reaches its threshold
    //
    def ch_bracken_input = KRAKEN2_KRAKEN2.out.report.filter { meta, report ->
        def keep = stub_run || krakenReportHasRank(report, bracken_level, bracken_threshold)
        if (!keep) {
            log.warn("Sample '${meta.id}': no taxon at rank '${bracken_level}' with at least ${bracken_threshold} reads in the Kraken2 report; Bracken is skipped for this sample")
        }
        keep
    }

    BRACKEN_BRACKEN(ch_bracken_input, ch_kraken_db)

    //
    // One MultiQC file per screened sample: Bracken's kraken-style report, else Kraken2's
    //
    def ch_multiqc_files = KRAKEN2_KRAKEN2.out.report
        .join(BRACKEN_BRACKEN.out.txt, by: [0], remainder: true)
        .map { _meta, kraken_report, bracken_txt -> bracken_txt ?: kraken_report }

    //
    // Screening table: one row per screened sample, joined on meta.id (the trimmed reads carry the
    // declared strandedness, the STAR log the resolved one). With 'trimmed' the library is the
    // fastp output, so a sample dropped at filtering (no STAR log) still gets its share.
    //
    def ch_screen_rows = KRAKEN2_KRAKEN2.out.report
        .map { meta, report -> [ meta.id, [ meta, report ] ] }
        .join(keyedById(BRACKEN_BRACKEN.out.reports), by: [0], remainder: true)
        .join(keyedById(ch_star_log), by: [0], remainder: true)
        .join(keyedById(ch_fastp_json), by: [0], remainder: true)
        .filter { row -> row[1] != null }

    def ch_screen_input = ch_screen_rows
        .toSortedList { a, b -> a[0] <=> b[0] }
        .filter { rows -> rows.size() > 0 }
        .map { rows ->
            def samples = rows.collect { row ->
                [
                    id: row[0],
                    single_end: row[1][0].single_end,
                    kraken2: row[1][1].name,
                    bracken: row[2] != null ? row[2].name : null,
                    star: row[3] != null ? row[3].name : null,
                    fastp: row[4] != null ? row[4].name : null
                ]
            }
            [
                [ id: 'kraken_screen' ],
                samples,
                rows.collect { row -> row[1][1] },
                rows.findAll { row -> row[2] != null }.collect { row -> row[2] },
                rows.findAll { row -> row[3] != null }.collect { row -> row[3] },
                rows.findAll { row -> row[4] != null }.collect { row -> row[4] }
            ]
        }

    KRAKEN_SCREEN_TABLE(ch_screen_input, kraken_input, bracken_level)

    def ch_screen_mqc = KRAKEN_SCREEN_TABLE.out.mqc
        .flatMap { _meta, screening, library -> [ screening, library ] }

    //
    // Krona: one plot per screened sample and one combined plot, from the Kraken2 reports
    //
    KRAKENTOOLS_KREPORT2KRONA(KRAKEN2_KRAKEN2.out.report)

    KRONA_SAMPLE(KRAKENTOOLS_KREPORT2KRONA.out.txt)

    KRONA_COMBINED(
        KRAKENTOOLS_KREPORT2KRONA.out.txt
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            .filter { rows -> rows.size() > 0 }
            .map { rows -> [ [ id: 'kraken2_krona' ], rows.collect { _meta, txt -> txt } ] }
    )

    emit:
    kraken_report  = KRAKEN2_KRAKEN2.out.report   // channel: [ meta, <id>.kraken2.report.txt ]
    bracken_report = BRACKEN_BRACKEN.out.reports  // channel: [ meta, <id>.tsv ]
    multiqc_files  = ch_multiqc_files             // channel: path, one Kraken-type report per screened sample
    screen_mqc     = ch_screen_mqc                // channel: path, the screening table and the General Statistics file (custom content)
    krona_html     = KRONA_SAMPLE.out.html.mix(KRONA_COMBINED.out.html) // channel: [ meta, html ], <id>.krona.html per sample and kraken2_krona.html
}
