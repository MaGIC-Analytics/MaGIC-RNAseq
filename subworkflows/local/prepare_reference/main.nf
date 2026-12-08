//
// Prepare every reference file and index the pipeline needs.
// All inputs are plain values; every emit is a value channel (or an empty channel when the
// corresponding step is switched off).
//

include { GUNZIP as GUNZIP_FASTA            } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_GTF              } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_TRANSCRIPT_FASTA } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_GENE_BED         } from '../../../modules/nf-core/gunzip/main'
include { GUNZIP as GUNZIP_SORTMERNA_FASTA  } from '../../../modules/nf-core/gunzip/main'
include { UNTAR as UNTAR_STAR_INDEX         } from '../../../modules/nf-core/untar/main'
include { UNTAR as UNTAR_SALMON_INDEX       } from '../../../modules/nf-core/untar/main'
include { UNTAR as UNTAR_KRAKEN_DB          } from '../../../modules/nf-core/untar/main'
include { UNTAR as UNTAR_BBSPLIT_INDEX      } from '../../../modules/nf-core/untar/main'
include { UNTAR as UNTAR_SORTMERNA_INDEX    } from '../../../modules/nf-core/untar/main'
include { SAMTOOLS_FAIDX                    } from '../../../modules/nf-core/samtools/faidx/main'
include { GFFREAD as GFFREAD_TRANSCRIPTS    } from '../../../modules/nf-core/gffread/main'
include { EAUTILS_GTF2BED                   } from '../../../modules/nf-core/eautils/gtf2bed/main'
include { STAR_GENOMEGENERATE               } from '../../../modules/nf-core/star/genomegenerate/main'
include { SALMON_INDEX                      } from '../../../modules/nf-core/salmon/index/main'
include { BBMAP_BBSPLIT as BBMAP_BBSPLIT_INDEX } from '../../../modules/nf-core/bbmap/bbsplit/main'
include { SORTMERNA as SORTMERNA_INDEX      } from '../../../modules/nf-core/sortmerna/main'

workflow PREPARE_REFERENCE {

    take:
    fasta                // string: genome FASTA, may be gzipped
    gtf                  // string: GTF, may be gzipped
    transcript_fasta     // string or null: transcript FASTA, may be gzipped
    star_index           // string or null: STAR index directory or .tar.gz
    salmon_index         // string or null: Salmon index directory or .tar.gz (Salmon 2.x)
    gene_bed             // string or null: BED12 of genes, may be gzipped
    kraken_db            // string or null: Kraken2 + Bracken database directory or .tar.gz
    bbsplit_fasta_list   // string or null: two-column CSV without header, short_name,fasta
    bbsplit_index        // string or null: BBSplit index directory or .tar.gz
    sortmerna_fasta_list // string or null: one rRNA FASTA path or URL per line
    sortmerna_index      // string or null: SortMeRNA index directory or .tar.gz
    need_salmon_index    // boolean: any samplesheet row has strandedness 'auto'
    run_kraken           // boolean: !params.skip_kraken
    run_bbsplit          // boolean
    run_sortmerna        // boolean
    bracken_read_length  // integer

    main:

    //
    // Genome FASTA and GTF, uncompressed
    //
    def ch_fasta = channel.empty()
    if (fasta.toString().endsWith('.gz')) {
        ch_fasta = GUNZIP_FASTA([ [:], file(fasta, checkIfExists: true) ]).gunzip.map { _meta, fasta_file -> fasta_file }
    } else {
        ch_fasta = channel.value(file(fasta, checkIfExists: true))
    }

    def ch_gtf = channel.empty()
    if (gtf.toString().endsWith('.gz')) {
        ch_gtf = GUNZIP_GTF([ [:], file(gtf, checkIfExists: true) ]).gunzip.map { _meta, gtf_file -> gtf_file }
    } else {
        ch_gtf = channel.value(file(gtf, checkIfExists: true))
    }

    //
    // FASTA index and chromosome sizes
    //
    SAMTOOLS_FAIDX(ch_fasta.map { fasta_file -> [ [:], fasta_file, [] ] }, true)
    def ch_fasta_fai = ch_fasta
        .combine(SAMTOOLS_FAIDX.out.fai)
        .map { fasta_file, _meta, fai -> [ [:], fasta_file, fai ] }
        .first()
    def ch_chrom_sizes = SAMTOOLS_FAIDX.out.sizes.map { _meta, sizes -> sizes }

    //
    // Transcript FASTA: given, or derived from the GTF and the genome with gffread -w
    //
    def ch_transcript_fasta = channel.empty()
    if (transcript_fasta) {
        if (transcript_fasta.toString().endsWith('.gz')) {
            ch_transcript_fasta = GUNZIP_TRANSCRIPT_FASTA([ [:], file(transcript_fasta, checkIfExists: true) ]).gunzip.map { _meta, tx_fasta -> tx_fasta }
        } else {
            ch_transcript_fasta = channel.value(file(transcript_fasta, checkIfExists: true))
        }
    } else {
        GFFREAD_TRANSCRIPTS(ch_gtf.map { gtf_file -> [ [id: gtf_file.baseName], gtf_file ] }, ch_fasta)
        ch_transcript_fasta = GFFREAD_TRANSCRIPTS.out.gffread_fasta.map { _meta, tx_fasta -> tx_fasta }
    }

    //
    // Gene BED12: given, or derived from the GTF
    //
    def ch_gene_bed = channel.empty()
    if (gene_bed) {
        if (gene_bed.toString().endsWith('.gz')) {
            ch_gene_bed = GUNZIP_GENE_BED([ [:], file(gene_bed, checkIfExists: true) ]).gunzip.map { _meta, bed -> bed }
        } else {
            ch_gene_bed = channel.value(file(gene_bed, checkIfExists: true))
        }
    } else {
        ch_gene_bed = EAUTILS_GTF2BED(ch_gtf.map { gtf_file -> [ [id: gtf_file.baseName], gtf_file ] }).bed.map { _meta, bed -> bed }
    }

    //
    // STAR index: given (directory or .tar.gz), or built
    //
    def ch_star_index = channel.empty()
    if (star_index) {
        if (star_index.toString().endsWith('.tar.gz')) {
            ch_star_index = UNTAR_STAR_INDEX([ [:], file(star_index, checkIfExists: true) ]).untar
        } else {
            ch_star_index = channel.value([ [:], file(star_index, checkIfExists: true) ])
        }
    } else {
        ch_star_index = STAR_GENOMEGENERATE(
            ch_fasta.map { fasta_file -> [ [:], fasta_file ] },
            ch_gtf.map { gtf_file -> [ [:], gtf_file ] }
        ).index
    }

    //
    // Salmon index (Salmon 2.x): given, or built when any sample has strandedness 'auto'.
    // Decoy-aware: the genome FASTA is passed as in nf-core/rnaseq.
    //
    def ch_salmon_index = channel.empty()
    if (salmon_index) {
        if (salmon_index.toString().endsWith('.tar.gz')) {
            ch_salmon_index = UNTAR_SALMON_INDEX([ [:], file(salmon_index, checkIfExists: true) ]).untar.map { _meta, index -> index }
        } else {
            ch_salmon_index = channel.value(file(salmon_index, checkIfExists: true))
        }
    } else if (need_salmon_index) {
        def ch_salmon_index_input = ch_transcript_fasta
            .combine(ch_fasta)
            .map { tx_fasta, fasta_file -> [ [:], tx_fasta, fasta_file ] }
            .first()
        ch_salmon_index = SALMON_INDEX(ch_salmon_index_input).index.map { _meta, index -> index }
    }

    //
    // Kraken2 + Bracken database. A directory is checked at start-up; an archive is checked
    // here, after unpacking, so the channel never emits an unchecked database.
    //
    def ch_kraken_db = channel.empty()
    if (run_kraken) {
        if (kraken_db.toString().endsWith('.tar.gz')) {
            ch_kraken_db = UNTAR_KRAKEN_DB([ [:], file(kraken_db, checkIfExists: true) ]).untar
                .map { meta, db ->
                    def distrib = "database${bracken_read_length}mers.kmer_distrib"
                    if (!db.resolve(distrib).exists()) {
                        error("Kraken2 database '${kraken_db}' has no ${distrib}: Bracken cannot run with --bracken_read_length ${bracken_read_length}. Use a read length the database was built for, or rebuild it.")
                    }
                    [ meta, db ]
                }
        } else {
            ch_kraken_db = channel.value([ [:], file(kraken_db, checkIfExists: true) ])
        }
    }

    //
    // BBSplit index: given, or built from the genome and the FASTA list
    //
    def ch_bbsplit_index = channel.empty()
    if (run_bbsplit) {
        if (bbsplit_index) {
            if (bbsplit_index.toString().endsWith('.tar.gz')) {
                ch_bbsplit_index = UNTAR_BBSPLIT_INDEX([ [:], file(bbsplit_index, checkIfExists: true) ]).untar.map { _meta, index -> index }
            } else {
                ch_bbsplit_index = channel.value(file(bbsplit_index, checkIfExists: true))
            }
        } else {
            def bbsplit_refs = readBbsplitFastaList(bbsplit_fasta_list)
            ch_bbsplit_index = BBMAP_BBSPLIT_INDEX(
                [ [:], [] ],
                [],
                ch_fasta,
                [ bbsplit_refs.names, bbsplit_refs.paths ],
                true
            ).index
        }
    }

    //
    // SortMeRNA rRNA FASTAs (uncompressed: --ref rejects gzipped FASTA) and index
    //
    def ch_sortmerna_fastas = channel.empty()
    def ch_sortmerna_index  = channel.empty()
    if (run_sortmerna) {
        def rrna_fastas = file(sortmerna_fasta_list, checkIfExists: true)
            .readLines()
            .collect { line -> line.trim() }
            .findAll { line -> line }
            .collect { line -> file(line, checkIfExists: true) }
        def rrna_gz = rrna_fastas.findAll { rrna -> rrna.name.endsWith('.gz') }
        def ch_rrna = channel.fromList(rrna_fastas.findAll { rrna -> !rrna.name.endsWith('.gz') })
        if (rrna_gz) {
            ch_rrna = ch_rrna.mix(
                GUNZIP_SORTMERNA_FASTA(channel.fromList(rrna_gz.collect { rrna -> [ [:], rrna ] })).gunzip.map { _meta, rrna -> rrna }
            )
        }
        ch_sortmerna_fastas = ch_rrna
            .toSortedList { a, b -> a.name <=> b.name }
            .map { rrna_list -> [ [:], rrna_list ] }

        if (sortmerna_index) {
            if (sortmerna_index.toString().endsWith('.tar.gz')) {
                ch_sortmerna_index = UNTAR_SORTMERNA_INDEX([ [:], file(sortmerna_index, checkIfExists: true) ]).untar
            } else {
                ch_sortmerna_index = channel.value([ [:], file(sortmerna_index, checkIfExists: true) ])
            }
        } else {
            ch_sortmerna_index = SORTMERNA_INDEX(
                [ [], [] ],
                ch_sortmerna_fastas,
                [ [:], [] ]
            ).index
        }
    }

    emit:
    fasta            = ch_fasta            // value: path, uncompressed
    fasta_fai        = ch_fasta_fai        // value: [ [:], fasta, fai ]
    chrom_sizes      = ch_chrom_sizes      // value: path
    gtf              = ch_gtf              // value: path, uncompressed
    transcript_fasta = ch_transcript_fasta // value: path
    gene_bed         = ch_gene_bed         // value: path (BED12)
    star_index       = ch_star_index       // value: [ [:], dir ]
    salmon_index     = ch_salmon_index     // value: path (directory); empty when not needed
    kraken_db        = ch_kraken_db        // value: [ [:], dir ]; empty when !run_kraken
    bbsplit_index    = ch_bbsplit_index    // value: path (directory); empty when !run_bbsplit
    sortmerna_index  = ch_sortmerna_index  // value: [ [:], dir ]; empty when !run_sortmerna
    sortmerna_fastas = ch_sortmerna_fastas // value: [ [:], [ fasta, ... ] ]; empty when !run_sortmerna
}

//
// Read the BBSplit FASTA list: two columns without header, short_name,fasta
//
def readBbsplitFastaList(list_file) {
    def names = []
    def paths = []
    file(list_file, checkIfExists: true).readLines().each { line ->
        def trimmed = line.trim()
        if (trimmed) {
            def fields = trimmed.split(',', -1).collect { field -> field.trim() }
            if (fields.size() != 2 || !fields[0] || !fields[1]) {
                error("--bbsplit_fasta_list must have two columns per line, short_name,fasta; got: ${trimmed}")
            }
            names << fields[0]
            paths << file(fields[1], checkIfExists: true)
        }
    }
    if (!names) {
        error("--bbsplit_fasta_list '${list_file}' holds no entries")
    }
    return [ names: names, paths: paths ]
}
