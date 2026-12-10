/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_rnaseq_pipeline'
include { optionalModuleFlags    } from '../subworkflows/local/utils_nfcore_rnaseq_pipeline'
include { PREPARE_REFERENCE      } from '../subworkflows/local/prepare_reference'
include { FASTQ_PREPROCESS       } from '../subworkflows/local/fastq_preprocess'
include { ALIGN_QUANT            } from '../subworkflows/local/align_quant'
include { BAM_PROCESSING_QC      } from '../subworkflows/local/bam_processing_qc'
include { BIGWIG                 } from '../subworkflows/local/bigwig'
include { CONTAMINANT_SCREEN     } from '../subworkflows/local/contaminant_screen'
include { SALMON_QC              } from '../modules/local/salmon_qc/main'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow RNASEQ {

    take:
    ch_samplesheet    // channel: [ meta, [ fastq, ... ] ], meta = [ id, single_end, strandedness ]
    references        //     map: resolved reference values (fasta, gtf, ..., species), see main.nf
    need_salmon_index // boolean: any sample has strandedness 'auto'
    multiqc_config
    multiqc_logo
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // Per-sample reads, one item per sample, FASTQs flat in samplesheet row order
    //
    def ch_reads_raw = ch_samplesheet

    //
    // Per-analysis values
    //
    def ameta          = [id: params.analysis_id]
    def run_de         = params.metadata && params.contrasts ? true : false   // contrasts are never generated
    def species        = references.species                                    // may be null when !run_de
    def module_flags   = optionalModuleFlags(species, params.run_gsva, params.run_string_ppi, params.pathway_gmt, params.pathway_geneset_db, params.string_db_dir)
    def run_gsva       = module_flags.run_gsva
    def run_string_ppi = module_flags.run_string_ppi

    //
    // SUBWORKFLOW: Prepare reference files and indices
    //
    PREPARE_REFERENCE (
        references.fasta,
        references.gtf,
        references.transcript_fasta,
        references.star_index,
        references.salmon_index,
        references.gene_bed,
        references.kraken_db,
        params.bbsplit_fasta_list,
        references.bbsplit_index,
        references.sortmerna_fasta_list,
        references.sortmerna_index,
        need_salmon_index,
        !params.skip_kraken,
        params.run_bbsplit,
        params.run_sortmerna,
        params.bracken_read_length
    )
    def ch_fasta            = PREPARE_REFERENCE.out.fasta            // value: path
    def ch_fasta_fai        = PREPARE_REFERENCE.out.fasta_fai        // value: [ [:], fasta, fai ]
    def ch_chrom_sizes      = PREPARE_REFERENCE.out.chrom_sizes      // value: path
    def ch_gtf              = PREPARE_REFERENCE.out.gtf              // value: path
    def ch_transcript_fasta = PREPARE_REFERENCE.out.transcript_fasta // value: path
    def ch_gene_bed         = PREPARE_REFERENCE.out.gene_bed         // value: path
    def ch_star_index       = PREPARE_REFERENCE.out.star_index       // value: [ [:], dir ]
    def ch_salmon_index     = PREPARE_REFERENCE.out.salmon_index     // value: path; empty when not needed
    def ch_kraken_db        = PREPARE_REFERENCE.out.kraken_db        // value: [ [:], dir ]; empty with --skip_kraken
    def ch_bbsplit_index    = PREPARE_REFERENCE.out.bbsplit_index    // value: path; empty unless --run_bbsplit
    def ch_sortmerna_index  = PREPARE_REFERENCE.out.sortmerna_index  // value: [ [:], dir ]; empty unless --run_sortmerna
    def ch_sortmerna_fastas = PREPARE_REFERENCE.out.sortmerna_fastas // value: [ [:], [ fasta, ... ] ]; empty unless --run_sortmerna

    // === TASK 09 BEGIN: FASTQ_PREPROCESS, ALIGN_QUANT ===

    //
    // SUBWORKFLOW: Merge, FastQC, fastp, optional BBSplit / SortMeRNA, zero-read guard,
    // strandedness inference for 'auto' samples
    //
    FASTQ_PREPROCESS (
        ch_reads_raw,
        ch_fasta,
        ch_transcript_fasta,
        ch_gtf,
        ch_salmon_index,
        ch_bbsplit_index,
        ch_sortmerna_fastas,
        ch_sortmerna_index,
        params.run_bbsplit,
        params.run_sortmerna,
        params.stranded_threshold,
        params.unstranded_threshold,
        outdir
    )
    def ch_reads_final     = FASTQ_PREPROCESS.out.reads        // [ meta, fastq(s) ]; strandedness resolved; dropped samples absent
    def ch_reads_trimmed   = FASTQ_PREPROCESS.out.trimmed      // [ meta, fastq(s) ]; fastp output; declared strandedness (may be 'auto')
    def ch_strand_table    = FASTQ_PREPROCESS.out.strand_table // path: pipeline_info/strandedness_summary.tsv
    def ch_failed_samples  = FASTQ_PREPROCESS.out.failed       // path: pipeline_info/failed_samples.tsv (header only when none dropped)
    ch_multiqc_files = ch_multiqc_files.mix(FASTQ_PREPROCESS.out.multiqc_files)

    //
    // SUBWORKFLOW: STAR alignment and Salmon quantification in alignment mode
    //
    ALIGN_QUANT (
        ch_reads_final,
        ch_star_index,
        ch_gtf,
        ch_transcript_fasta
    )
    def ch_genome_bam        = ALIGN_QUANT.out.genome_bam        // [ meta, bam ], unsorted
    def ch_transcriptome_bam = ALIGN_QUANT.out.transcriptome_bam // [ meta, bam ]
    def ch_unmapped_fastq    = ALIGN_QUANT.out.unmapped_fastq    // [ meta, fastq(s) ]; empty unless kraken_input 'unmapped' and Kraken runs
    def ch_salmon_results    = ALIGN_QUANT.out.salmon_results    // [ meta, dir ], dir named meta.id
    ch_multiqc_files = ch_multiqc_files.mix(ALIGN_QUANT.out.multiqc_files)

    //
    // MODULE: % rRNA and % Mt rRNA from the Salmon results and the GTF gene types, and Salmon's
    // mean insert size, for MultiQC's General Statistics (one task for all samples; PLAN.md 14.16
    // items 9 and 11)
    //
    SALMON_QC (
        ch_salmon_results
            .map { _meta, quant_dir -> quant_dir }
            .collect(sort: true)
            .map { quant_dirs -> [ [ id: 'salmon_qc' ], quant_dirs ] },
        ch_gtf
    )
    ch_multiqc_files = ch_multiqc_files.mix(SALMON_QC.out.mqc.map { _meta, mqc -> mqc })

    // === TASK 09 END ===

    // === TASK 10 BEGIN: BAM_PROCESSING_QC, BIGWIG, CONTAMINANT_SCREEN ===

    //
    // SUBWORKFLOW: Coordinate sort, Picard duplicate marking (flagged, never removed), samtools
    // statistics, seven RSeQC tools, Qualimap and dupRadar, all on the marked genome BAM
    //
    BAM_PROCESSING_QC (
        ch_genome_bam,
        ch_fasta_fai,
        ch_gene_bed,
        ch_gtf.map { gtf -> [ [:], gtf ] }
    )
    ch_multiqc_files = ch_multiqc_files.mix(BAM_PROCESSING_QC.out.multiqc_files)

    //
    // SUBWORKFLOW: bigWig coverage tracks from the marked BAM (PLAN.md 5.7), only with
    // --save_bigwig: without it the tracks are not computed (PLAN.md 14.16 item 12)
    //
    if (params.save_bigwig) {
        BIGWIG (
            BAM_PROCESSING_QC.out.bam,
            ch_chrom_sizes
        )
    }

    //
    // SUBWORKFLOW: Kraken2 and Bracken on the STAR unmapped reads or on the subsampled fastp
    // output (FASTQ_PREPROCESS.out.trimmed, never the filtered reads; PLAN.md 14.5 item 5), and
    // the screen as shares of the library (PLAN.md 14.16 item 17)
    //
    if (!params.skip_kraken) {
        CONTAMINANT_SCREEN (
            ch_unmapped_fastq,
            ch_reads_trimmed,
            ch_kraken_db,
            params.kraken_input,
            params.bracken_level,
            ALIGN_QUANT.out.star_log,
            FASTQ_PREPROCESS.out.fastp_json
        )
        ch_multiqc_files = ch_multiqc_files
            .mix(CONTAMINANT_SCREEN.out.multiqc_files)
            .mix(CONTAMINANT_SCREEN.out.screen_mqc)
    }

    // === TASK 10 END ===

    // === TASK 12 BEGIN: quantification merge, DIFFERENTIAL_ANALYSIS ===
    // === TASK 12 END ===

    // === TASK 10 BEGIN: versions collation, MULTIQC ===

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_versions_yaml = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)

    // The same content twice: the copy MultiQC reads (*_mqc_versions.yml) and
    // pipeline_info/software_versions.yml (PLAN.md 4.3, 5.10). MULTIQC's own version is not on
    // the topic: the collated file is one of its inputs.
    def ch_collated_versions = ch_versions_yaml
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'rnaseq_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )
    ch_versions_yaml
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name: 'software_versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC. Files: every multiqc_files emit, the strandedness table, failed_samples.tsv
    // (in every run, header-only or not; MultiQC writes its section only when it holds a row),
    // the collated versions and the workflow summary. Configs: the pipeline's, then
    // --multiqc_config, so the user's file overrides the pipeline's.
    //
    ch_multiqc_files = ch_multiqc_files
        .mix(ch_strand_table)
        .mix(ch_failed_samples)
        .mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def multiqc_configs = [ file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true) ] +
        (multiqc_config ? [ file(multiqc_config, checkIfExists: true) ] : [])
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'multiqc'],
                files,
                multiqc_configs,
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    def ch_multiqc_data = MULTIQC.out.data // [ [id: 'multiqc'], multiqc_data dir ]; SUMMARY_JSON input (task 12)
    // === TASK 10 END ===

    // === TASK 12 BEGIN: SUMMARY_JSON ===
    // === TASK 12 END ===

    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
