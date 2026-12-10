//
// STAR alignment (genome BAM, transcriptome BAM, optional unmapped reads) and Salmon
// quantification of the STAR transcriptome BAM in alignment mode (PLAN.md 5.3, 14.5 item 6).
// The Salmon library type comes from meta.single_end and the resolved meta.strandedness
// (conf/modules.config), so strandedness must be forward, reverse or unstranded here.
//

include { STAR_ALIGN   } from '../../../modules/nf-core/star/align/main'
include { SALMON_QUANT } from '../../../modules/nf-core/salmon/quant/main'

workflow ALIGN_QUANT {

    take:
    ch_reads            // channel: [ meta, fastq | [ fastq, fastq ] ], strandedness resolved
    ch_star_index       // value: [ [:], dir ]
    ch_gtf              // value: path, uncompressed
    ch_transcript_fasta // value: path

    main:

    //
    // A leaked 'auto' (or any other value) would be quantified as unstranded without a warning
    //
    def ch_reads_checked = ch_reads.map { meta, reads ->
        if (!(meta.strandedness in [ 'forward', 'reverse', 'unstranded' ])) {
            error("Sample '${meta.id}' reached ALIGN_QUANT with strandedness '${meta.strandedness}'; expected forward, reverse or unstranded")
        }
        [ meta, reads ]
    }

    STAR_ALIGN(
        ch_reads_checked,
        ch_star_index,
        ch_gtf.map { gtf -> [ [:], gtf ] },
        false
    )

    //
    // Alignment mode is chosen by the BAM input; the index slot is empty. The reference tuple
    // is a value channel, so Salmon runs once per sample.
    //
    def ch_salmon_reference = ch_gtf
        .combine(ch_transcript_fasta)
        .map { gtf, transcript_fasta -> [ [:], [], gtf, transcript_fasta ] }
        .first()

    SALMON_QUANT(STAR_ALIGN.out.bam_transcript, ch_salmon_reference)

    def ch_multiqc_files = STAR_ALIGN.out.log_final
        .map { _meta, log_final -> log_final }
        .mix(SALMON_QUANT.out.results.map { _meta, quant_dir -> quant_dir })

    emit:
    genome_bam        = STAR_ALIGN.out.bam            // channel: [ meta, bam ], unsorted
    transcriptome_bam = STAR_ALIGN.out.bam_transcript // channel: [ meta, bam ]
    unmapped_fastq    = STAR_ALIGN.out.fastq          // channel: [ meta, fastq | [ fastq, fastq ] ]; empty without --outReadsUnmapped Fastx
    salmon_results    = SALMON_QUANT.out.results      // channel: [ meta, dir ], dir named meta.id
    star_log          = STAR_ALIGN.out.log_final      // channel: [ meta, Log.final.out ]
    multiqc_files     = ch_multiqc_files              // channel: path (STAR Log.final.out files, Salmon directories)
}
