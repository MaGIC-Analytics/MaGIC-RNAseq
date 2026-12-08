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
    // === TASK 09 END ===

    // === TASK 10 BEGIN: BAM_PROCESSING_QC, BIGWIG, CONTAMINANT_SCREEN ===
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

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'rnaseq_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'rnaseq'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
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
