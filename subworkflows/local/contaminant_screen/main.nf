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

include { FQ_SUBSAMPLE as FQ_SUBSAMPLE_KRAKEN } from '../../../modules/nf-core/fq/subsample/main'
include { KRAKEN2_KRAKEN2                     } from '../../../modules/nf-core/kraken2/kraken2/main'
include { BRACKEN_BRACKEN                     } from '../../../modules/nf-core/bracken/bracken/main'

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

workflow CONTAMINANT_SCREEN {

    take:
    ch_unmapped_fastq // channel: [ meta, fastq | [ fastq, fastq ] ], STAR unmapped reads
    ch_trimmed_reads  // channel: [ meta, fastq | [ fastq, fastq ] ], fastp output (FASTQ_PREPROCESS.out.trimmed)
    ch_kraken_db      // value: [ [:], dir ], Kraken2 database with the Bracken kmer distributions
    kraken_input      // string: 'unmapped' or 'trimmed'
    bracken_level     // string: Bracken rank code, e.g. 'S'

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

    emit:
    kraken_report  = KRAKEN2_KRAKEN2.out.report   // channel: [ meta, <id>.kraken2.report.txt ]
    bracken_report = BRACKEN_BRACKEN.out.reports  // channel: [ meta, <id>.tsv ]
    multiqc_files  = ch_multiqc_files             // channel: path, one Kraken-type report per screened sample
}
