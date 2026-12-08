//
// bigWig coverage tracks from the duplicate-marked genome BAM (PLAN.md 5.7).
//
//   meta.strandedness   tracks                                       genomecov arguments (conf/modules.config)
//   unstranded          <id>.bigWig                                  -split -bg
//   forward             <id>.bigWig, <id>.forward.bigWig,            combined -split -bg; forward -split -du -strand + -bg;
//                       <id>.reverse.bigWig                          reverse -split -du -strand - -bg
//   reverse             same three tracks                            combined -split -bg; forward -split -du -strand - -bg;
//                                                                    reverse -split -du -strand + -bg
//
// "Forward" always means coverage from transcripts on the + genomic strand, whatever the
// library protocol: -du gives both mates the strand of read 1, and read 1 lies on the
// transcript's strand in a forward library and on the opposite strand in a reverse library.
// A library flagged 'undetermined' is treated as 'unstranded'.
//

include { BEDTOOLS_GENOMECOV as BEDTOOLS_GENOMECOV_COMBINED                             } from '../../../modules/nf-core/bedtools/genomecov/main'
include { BEDTOOLS_GENOMECOV as BEDTOOLS_GENOMECOV_FORWARD                              } from '../../../modules/nf-core/bedtools/genomecov/main'
include { BEDTOOLS_GENOMECOV as BEDTOOLS_GENOMECOV_REVERSE                              } from '../../../modules/nf-core/bedtools/genomecov/main'
include { BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG as BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_COMBINED } from '../../nf-core/bedgraph_bedclip_bedgraphtobigwig/main'
include { BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG as BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_FORWARD  } from '../../nf-core/bedgraph_bedclip_bedgraphtobigwig/main'
include { BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG as BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_REVERSE  } from '../../nf-core/bedgraph_bedclip_bedgraphtobigwig/main'

workflow BIGWIG {

    take:
    ch_bam         // channel: [ meta, bam ], duplicate-marked genome BAM
    ch_chrom_sizes // value: path, chromosome sizes (name, length)

    main:

    def ch_bam_scaled = ch_bam
        .map { meta, bam ->
            if (!(meta.strandedness in [ 'forward', 'reverse', 'unstranded', 'undetermined' ])) {
                error("Sample '${meta.id}' reached BIGWIG with strandedness '${meta.strandedness}'; expected forward, reverse or unstranded")
            }
            [ meta, bam, 1 ]
        }

    def ch_bam_stranded = ch_bam_scaled.filter { meta, _bam, _scale -> meta.strandedness in [ 'forward', 'reverse' ] }

    //
    // Combined track for every sample; strand tracks only for stranded libraries.
    // The BAM input makes genomecov run with -ibam, so its sizes slot stays empty.
    //
    BEDTOOLS_GENOMECOV_COMBINED(ch_bam_scaled, [], 'bedGraph', true)
    BEDTOOLS_GENOMECOV_FORWARD(ch_bam_stranded, [], 'bedGraph', true)
    BEDTOOLS_GENOMECOV_REVERSE(ch_bam_stranded, [], 'bedGraph', true)

    BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_COMBINED(BEDTOOLS_GENOMECOV_COMBINED.out.genomecov, ch_chrom_sizes)
    BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_FORWARD(BEDTOOLS_GENOMECOV_FORWARD.out.genomecov, ch_chrom_sizes)
    BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_REVERSE(BEDTOOLS_GENOMECOV_REVERSE.out.genomecov, ch_chrom_sizes)

    def ch_bigwig = BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_COMBINED.out.bigwig
        .mix(BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_FORWARD.out.bigwig)
        .mix(BEDGRAPH_BEDCLIP_BEDGRAPHTOBIGWIG_REVERSE.out.bigwig)

    def ch_genomecov = BEDTOOLS_GENOMECOV_COMBINED.out.genomecov
        .mix(BEDTOOLS_GENOMECOV_FORWARD.out.genomecov)
        .mix(BEDTOOLS_GENOMECOV_REVERSE.out.genomecov)

    emit:
    bigwig    = ch_bigwig    // channel: [ meta, bigWig ], one item per track
    genomecov = ch_genomecov // channel: [ meta, bedGraph ], raw genomecov output, one item per track
}
