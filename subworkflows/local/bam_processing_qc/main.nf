//
// BAM processing and QC on the STAR genome BAM (PLAN.md 5.3): coordinate sort and index,
// Picard duplicate marking (duplicates flagged, never removed), samtools statistics of the
// marked BAM, seven RSeQC tools, Qualimap RNA-seq on a name-sorted copy and dupRadar.
// Every step after Picard reads the duplicate-marked BAM; only Picard reads the unmarked one.
//
// Qualimap and dupRadar take the library type from meta.strandedness, so it must be resolved
// (forward, reverse or unstranded) here: an 'auto' that leaked through would silently run as
// unstranded, and stops the run instead.
//

include { BAM_SORT_STATS_SAMTOOLS                } from '../../nf-core/bam_sort_stats_samtools/main'
include { BAM_MARKDUPLICATES_PICARD              } from '../../nf-core/bam_markduplicates_picard/main'
include { BAM_RSEQC                              } from '../../nf-core/bam_rseqc/main'
include { SAMTOOLS_SORT as SAMTOOLS_SORT_QUALIMAP } from '../../../modules/nf-core/samtools/sort/main'
include { QUALIMAP_RNASEQ                        } from '../../../modules/nf-core/qualimap/rnaseq/main'
include { DUPRADAR                               } from '../../../modules/nf-core/dupradar/main'

workflow BAM_PROCESSING_QC {

    take:
    ch_genome_bam // channel: [ meta, bam ], STAR genome BAM, unsorted; strandedness resolved
    ch_fasta_fai  // value: [ [:], fasta, fai ]
    ch_gene_bed   // value: path, BED12
    ch_gtf        // value: [ [:], gtf ]

    main:

    def ch_bam_checked = ch_genome_bam.map { meta, bam ->
        if (!(meta.strandedness in [ 'forward', 'reverse', 'unstranded' ])) {
            error("Sample '${meta.id}' reached BAM_PROCESSING_QC with strandedness '${meta.strandedness}'; expected forward, reverse or unstranded")
        }
        [ meta, bam ]
    }

    //
    // Coordinate sort and index; the sorted BAM feeds Picard only
    //
    BAM_SORT_STATS_SAMTOOLS(ch_bam_checked, ch_fasta_fai)

    //
    // Mark duplicates (--REMOVE_DUPLICATES false, conf/modules.config) and index the marked BAM
    //
    BAM_MARKDUPLICATES_PICARD(BAM_SORT_STATS_SAMTOOLS.out.bam, ch_fasta_fai)

    def ch_bam_md  = BAM_MARKDUPLICATES_PICARD.out.bam
    def ch_bai_md  = BAM_MARKDUPLICATES_PICARD.out.index
    def ch_bam_bai = ch_bam_md.join(ch_bai_md, by: [0])

    //
    // RSeQC: exactly seven tools; 'tin' is never requested. BAM_RSEQC wants [ meta, [ bam, bai ] ].
    //
    def rseqc_modules = [ 'bam_stat', 'inner_distance', 'infer_experiment', 'junction_annotation', 'junction_saturation', 'read_distribution', 'read_duplication' ]
    BAM_RSEQC(
        ch_bam_bai.map { meta, bam, bai -> [ meta, [ bam, bai ] ] },
        ch_gene_bed,
        rseqc_modules
    )

    //
    // Qualimap RNA-seq on a name-sorted copy of the marked BAM (--sorted, -p from meta.strandedness)
    //
    SAMTOOLS_SORT_QUALIMAP(ch_bam_md, ch_fasta_fai, '')
    QUALIMAP_RNASEQ(SAMTOOLS_SORT_QUALIMAP.out.bam, ch_gtf)

    //
    // dupRadar on the marked, coordinate-sorted BAM; it reads meta.strandedness and meta.single_end
    //
    DUPRADAR(ch_bam_md, ch_gtf)

    def ch_multiqc_files = BAM_MARKDUPLICATES_PICARD.out.metrics
        .mix(BAM_MARKDUPLICATES_PICARD.out.stats)
        .mix(BAM_MARKDUPLICATES_PICARD.out.flagstat)
        .mix(BAM_MARKDUPLICATES_PICARD.out.idxstats)
        .mix(BAM_RSEQC.out.bamstat_txt)
        .mix(BAM_RSEQC.out.inferexperiment_txt)
        .mix(BAM_RSEQC.out.innerdistance_freq)
        .mix(BAM_RSEQC.out.junctionannotation_log)
        .mix(BAM_RSEQC.out.junctionsaturation_rscript)
        .mix(BAM_RSEQC.out.readdistribution_txt)
        .mix(BAM_RSEQC.out.readduplication_pos_xls)
        .mix(QUALIMAP_RNASEQ.out.results)
        .mix(DUPRADAR.out.multiqc)
        .flatMap { _meta, files -> [ files ].flatten() }

    emit:
    bam           = ch_bam_md        // channel: [ meta, bam ], coordinate-sorted, duplicates marked (not removed)
    bai           = ch_bai_md        // channel: [ meta, bai ]
    bam_bai       = ch_bam_bai       // channel: [ meta, bam, bai ]
    multiqc_files = ch_multiqc_files // channel: path, one file or directory per item
}
