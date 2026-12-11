//
// Read pre-processing: merge multi-run FASTQs, FastQC before and after fastp, optional BBSplit
// and SortMeRNA filtering, a zero-read guard after every step that can empty a sample, and
// Salmon 2.x strandedness inference for samples declared 'auto' (PLAN.md 5.3, 5.5, 14.5, 14.10).
//
// Every sample on ch_reads_raw ends either as one item on `reads` or as one row of
// failed_samples.tsv, never both and never neither (stub runs: every sample passes the guard).
//

include { CAT_FASTQ                 } from '../../../modules/nf-core/cat/fastq/main'
include { FASTQC as FASTQC_RAW      } from '../../../modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_TRIM     } from '../../../modules/nf-core/fastqc/main'
include { FASTP                     } from '../../../modules/nf-core/fastp/main'
include { BBMAP_BBSPLIT             } from '../../../modules/nf-core/bbmap/bbsplit/main'
include { SORTMERNA                 } from '../../../modules/nf-core/sortmerna/main'
include { BBSPLIT_TABLE             } from '../../../modules/local/bbsplit_table/main'
include { FASTQ_SUBSAMPLE_FQ_SALMON } from '../../nf-core/fastq_subsample_fq_salmon/main'

//
// Classify library strandedness from a Salmon 2.x lib_format_counts.json (PLAN.md 5.5).
// Reads only num_assigned_fragments and strand_mapping_bias; the per-format counts (ISF, ISR,
// SF, SR, ...) are not fragment-exclusive under Salmon 2.x and are never used.
// Returns [ strandedness: forward|reverse|unstranded|undetermined, forward_pct, reverse_pct ];
// the percentages are null when they cannot be computed. A missing key, a null value, n == 0,
// an empty file or text that is not JSON is 'undetermined' and never raises an exception.
//
def classifyStrandedness(json_file, stranded_threshold, unstranded_threshold) {
    def undetermined = [ strandedness: 'undetermined', forward_pct: null, reverse_pct: null ]
    def counts = null
    try {
        def json_path = json_file instanceof java.nio.file.Path ? json_file : file(json_file.toString())
        def text = json_path.text
        counts = text.trim() ? new groovy.json.JsonSlurper().parseText(text) : null
    } catch (Exception _e) {
        counts = null
    }
    if (!(counts instanceof Map)) {
        return undetermined
    }
    // Presence is tested as presence: a bias of 0.0 is a valid value ("fully reverse")
    def n_value = counts.containsKey('num_assigned_fragments') ? counts.get('num_assigned_fragments') : null
    def b_value = counts.containsKey('strand_mapping_bias') ? counts.get('strand_mapping_bias') : null
    if (!(n_value instanceof Number) || !(b_value instanceof Number)) {
        return undetermined
    }
    def n = n_value as double
    def b = b_value as double
    if (Double.isNaN(n) || Double.isNaN(b) || !(n > 0) || b < 0 || b > 1) {
        return undetermined
    }
    def fwd   = b * n
    def rev   = (1.0d - b) * n
    def total = fwd + rev
    def stranded   = stranded_threshold as double
    def unstranded = unstranded_threshold as double
    def strandedness = 'undetermined'
    if (fwd / total >= stranded) {
        strandedness = 'forward'
    } else if (rev / total >= stranded) {
        strandedness = 'reverse'
    } else if (Math.abs(fwd - rev) / total <= unstranded) {
        strandedness = 'unstranded'
    }
    return [ strandedness: strandedness, forward_pct: fwd / total * 100, reverse_pct: rev / total * 100 ]
}

//
// True when read 1 (the first file; the only one for single-end data) holds at least one FASTQ
// record. Reads at most the first four lines through a gzip stream; never counts a whole file
// and never looks at the file size. null (the tool emitted no reads file) means zero reads.
//
def fastqHasReads(reads) {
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
// Format a percentage for strandedness_summary.tsv: two decimals with '.', or NA
//
def formatPct(value) {
    return value == null ? 'NA' : String.format(java.util.Locale.ROOT, '%.2f', value as double)
}

workflow FASTQ_PREPROCESS {

    take:
    ch_reads_raw         // channel: [ meta, [ fastq, ... ] ]; flat list or one sub-list per run
    ch_fasta             // value: path, genome FASTA (unused slot of FASTQ_SUBSAMPLE_FQ_SALMON)
    ch_transcript_fasta  // value: path
    ch_gtf               // value: path, uncompressed
    ch_salmon_index      // value: path (directory); may be empty when no sample is 'auto'
    ch_bbsplit_index     // value: path (directory); read only when run_bbsplit
    ch_sortmerna_fastas  // value: [ [:], [ fasta, ... ] ]; read only when run_sortmerna
    ch_sortmerna_index   // value: [ [:], dir ]; read only when run_sortmerna
    run_bbsplit          // boolean
    run_sortmerna        // boolean
    stranded_threshold   // number
    unstranded_threshold // number
    outdir               // string: pipeline_info/ tables are written below it

    main:

    def stub_run = workflow.stubRun

    //
    // Merge: exactly one gzipped file per end passes through; anything else goes to CAT_FASTQ.
    // The flattened list keeps samplesheet order (R1a, R2a, R1b, R2b, ...), which CAT_FASTQ
    // splits by alternating position.
    //
    def ch_reads_flat = ch_reads_raw
        .map { meta, reads -> [ meta, [ reads ].flatten() ] }
        .branch { meta, reads ->
            single: reads.size() == (meta.single_end ? 1 : 2) && reads.every { read -> read.toString().endsWith('.gz') }
            multiple: true
        }

    CAT_FASTQ(ch_reads_flat.multiple)

    def ch_reads_cat = ch_reads_flat.single
        .map { meta, reads -> [ meta, meta.single_end ? reads[0] : reads ] }
        .mix(CAT_FASTQ.out.reads)

    //
    // FastQC on the merged raw reads, then fastp
    //
    FASTQC_RAW(ch_reads_cat)

    FASTP(ch_reads_cat.map { meta, reads -> [ meta, reads, [] ] }, false, false, false)

    //
    // Zero-read guard, stage 'trimming': join fastp's optional reads output to its input on the
    // whole meta, so that a sample for which fastp emitted no file is recorded and not lost
    //
    def ch_trim_checked = ch_reads_cat
        .join(FASTP.out.reads, remainder: true)
        .map { meta, _input, trimmed -> [ meta, trimmed, stub_run || fastqHasReads(trimmed) ] }
        .branch { _meta, _trimmed, has_reads ->
            pass: has_reads
            fail: true
        }

    def ch_trimmed = ch_trim_checked.pass.map { meta, trimmed, _has_reads -> [ meta, trimmed ] }
    def ch_failed  = ch_trim_checked.fail.map { meta, _trimmed, _has_reads -> [ meta.id, 'trimming' ] }

    FASTQC_TRIM(ch_trimmed)

    def ch_multiqc_files = FASTQC_RAW.out.zip
        .mix(FASTP.out.json)
        .mix(FASTQC_TRIM.out.zip)

    //
    // Optional filters, each followed by the zero-read guard at stage 'filtering'
    //
    def ch_reads_clean = ch_trimmed
    def ch_bbsplit_mqc = channel.empty()

    if (run_bbsplit) {
        BBMAP_BBSPLIT(ch_reads_clean, ch_bbsplit_index, [], [ [], [] ], false)

        def ch_bbsplit_checked = ch_reads_clean
            .join(BBMAP_BBSPLIT.out.primary_fastq, remainder: true)
            .map { meta, _input, primary -> [ meta, primary, stub_run || fastqHasReads(primary) ] }
            .branch { _meta, _primary, has_reads ->
                pass: has_reads
                fail: true
            }
        ch_reads_clean   = ch_bbsplit_checked.pass.map { meta, primary, _has_reads -> [ meta, primary ] }
        ch_failed        = ch_failed.mix(ch_bbsplit_checked.fail.map { meta, _primary, _has_reads -> [ meta.id, 'filtering' ] })
        ch_multiqc_files = ch_multiqc_files.mix(BBMAP_BBSPLIT.out.stats)

        //
        // What BBSplit kept and assigned, per sample, in STAR's unit (PLAN.md 14.17 items 1 and 2):
        // one task for all samples BBSplit ran on, sorted by sample ID; its two MultiQC
        // custom-content files are the emit bbsplit_mqc
        //
        def ch_bbsplit_table_input = BBMAP_BBSPLIT.out.stats
            .join(BBMAP_BBSPLIT.out.log, failOnDuplicate: true)
            .toSortedList { a, b -> a[0].id <=> b[0].id }
            .filter { rows -> rows.size() > 0 }
            .map { rows ->
                [
                    [ id: 'bbsplit' ],
                    rows.collect { meta, stats, log_file -> [ id: meta.id, single_end: meta.single_end, stats: stats.name, log: log_file.name ] },
                    rows.collect { _meta, stats, _log_file -> stats },
                    rows.collect { _meta, _stats, log_file -> log_file }
                ]
            }
        BBSPLIT_TABLE(ch_bbsplit_table_input)
        ch_bbsplit_mqc = BBSPLIT_TABLE.out.mqc.flatMap { _meta, table, general -> [ table, general ] }
    }

    if (run_sortmerna) {
        SORTMERNA(ch_reads_clean, ch_sortmerna_fastas, ch_sortmerna_index)

        def ch_sortmerna_checked = ch_reads_clean
            .join(SORTMERNA.out.reads, remainder: true)
            .map { meta, _input, non_rrna -> [ meta, non_rrna, stub_run || fastqHasReads(non_rrna) ] }
            .branch { _meta, _non_rrna, has_reads ->
                pass: has_reads
                fail: true
            }
        ch_reads_clean   = ch_sortmerna_checked.pass.map { meta, non_rrna, _has_reads -> [ meta, non_rrna ] }
        ch_failed        = ch_failed.mix(ch_sortmerna_checked.fail.map { meta, _non_rrna, _has_reads -> [ meta.id, 'filtering' ] })
        ch_multiqc_files = ch_multiqc_files.mix(SORTMERNA.out.log)
    }

    //
    // failed_samples.tsv: header line first, then one row per dropped sample sorted by sample ID.
    // toSortedList emits one (possibly empty) list, so the file is written in every run.
    //
    def ch_failed_table = ch_failed
        .map { id, stage ->
            log.warn("Sample '${id}' has no reads after ${stage}; it is dropped from the analysis and listed in pipeline_info/failed_samples.tsv")
            [ id, stage ]
        }
        .toSortedList { a, b -> a[0] <=> b[0] }
        .map { rows -> ([ 'sample\tstage\treason' ] + rows.collect { id, stage -> "${id}\t${stage}\tno_reads" }).join('\n') + '\n' }
        .collectFile(name: 'failed_samples.tsv', storeDir: "${outdir}/pipeline_info")

    //
    // Strandedness: samples declared 'auto' are subsampled and pseudo-aligned with Salmon
    // (--skipQuant, no --libType); the full cleaned reads continue with the inferred value
    //
    def ch_strand_branch = ch_reads_clean
        .branch { meta, _reads ->
            auto: meta.strandedness == 'auto'
            known: true
        }

    FASTQ_SUBSAMPLE_FQ_SALMON(
        ch_strand_branch.auto,
        ch_fasta,
        ch_transcript_fasta,
        ch_gtf,
        ch_salmon_index,
        false
    )

    // lib_format_counts is an optional output: join with remainder, so a sample without a
    // JSON stops the run with its name instead of disappearing
    def ch_inferred = ch_strand_branch.auto
        .join(FASTQ_SUBSAMPLE_FQ_SALMON.out.lib_format_counts, remainder: true)
        .map { meta, reads, json ->
            if (json == null) {
                error("Strandedness inference produced no Salmon lib_format_counts.json for sample '${meta.id}' (strandedness 'auto'). Check that a Salmon index is available.")
            }
            def result   = classifyStrandedness(json, stranded_threshold, unstranded_threshold)
            def resolved = result.strandedness == 'undetermined' ? 'unstranded' : result.strandedness
            def status   = result.strandedness == 'undetermined' ? 'undetermined' : 'inferred'
            [ meta + [ strandedness: resolved ], reads, [ meta.id, 'auto', resolved, formatPct(result.forward_pct), formatPct(result.reverse_pct), status ] ]
        }

    def ch_reads_final = ch_inferred
        .map { meta, reads, _row -> [ meta, reads ] }
        .mix(ch_strand_branch.known)

    //
    // strandedness_summary.tsv: one row per sample on `reads`, sorted by sample ID
    //
    def ch_strand_table = ch_inferred
        .map { _meta, _reads, row -> row }
        .mix(ch_strand_branch.known.map { meta, _reads -> [ meta.id, meta.strandedness, meta.strandedness, 'NA', 'NA', 'declared' ] })
        .toSortedList { a, b -> a[0] <=> b[0] }
        .map { rows -> ([ [ 'sample', 'declared', 'resolved', 'forward_pct', 'reverse_pct', 'status' ] ] + rows).collect { row -> row.join('\t') }.join('\n') + '\n' }
        .collectFile(name: 'strandedness_summary.tsv', storeDir: "${outdir}/pipeline_info")

    emit:
    reads         = ch_reads_final                                                          // channel: [ meta, fastq | [ fastq, fastq ] ], strandedness resolved
    trimmed       = ch_trimmed                                                              // channel: [ meta, fastq | [ fastq, fastq ] ], fastp output, declared strandedness
    strand_table  = ch_strand_table                                                         // channel: path, pipeline_info/strandedness_summary.tsv
    failed        = ch_failed_table                                                         // channel: path, pipeline_info/failed_samples.tsv
    fastp_json    = FASTP.out.json                                                          // channel: [ meta, json ], declared strandedness
    multiqc_files = ch_multiqc_files.flatMap { _meta, files -> [ files ].flatten() }        // channel: path, one file per item
    bbsplit_mqc   = ch_bbsplit_mqc                                                          // channel: path, BBSPLIT_TABLE's table and General Statistics file; empty unless run_bbsplit
}
