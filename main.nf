#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    magic/rnaseq
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/MaGIC-Analytics/MaGIC-RNAseq
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { RNASEQ  } from './workflows/rnaseq'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_rnaseq_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_rnaseq_pipeline'
include { resolveReferences       } from './subworkflows/local/utils_nfcore_rnaseq_pipeline'
include { samplesheetHasAutoStrandedness } from './subworkflows/local/utils_nfcore_rnaseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    PARAMETER TYPES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Types only: the defaults stay in nextflow.config. Under the strict syntax parser a value
    given on the command line arrives as text (`--skip_kraken false` would be the truthy
    string 'false'); Nextflow converts it to the type declared here, and a value that cannot
    be converted stops the run at start-up with a message naming the parameter. Every
    boolean, integer and number parameter of nextflow_schema.json is listed (Float for the
    schema type number); `help` (boolean or string) is left out on purpose.
*/

params {
    // Reference
    save_reference: Boolean

    // Strandedness
    strand_subsample_n: Integer
    stranded_threshold: Float
    unstranded_threshold: Float

    // Toggles
    run_bbsplit: Boolean
    run_sortmerna: Boolean

    // Contaminants
    skip_kraken: Boolean
    kraken_subsample_n: Integer
    bracken_read_length: Integer

    // DE
    de_alpha: Float
    de_lfc: Float
    de_min_replicates: Integer
    de_top_n: Integer

    // Pathway
    pathway_ora_min_degs: Integer

    // Optional
    run_gsva: Boolean
    run_wgcna: Boolean
    wgcna_min_samples: Integer
    run_string_ppi: Boolean
    string_score: Integer
    string_top_n: Integer

    // QC thresholds
    qc_pass_uniquely_mapped_pct: Float
    qc_warn_uniquely_mapped_pct: Float
    qc_pass_aligned_reads: Integer
    qc_warn_aligned_reads: Integer
    qc_pass_replicate_spearman: Float
    qc_warn_replicate_spearman: Float

    // Published outputs
    save_bam: Boolean
    save_qc_files: Boolean
    save_bigwig: Boolean
    publish_manifests: Boolean

    // Boilerplate options
    monochrome_logs: Boolean
    help_full: Boolean
    show_hidden: Boolean
    version: Boolean
    validate_params: Boolean
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOWS FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// WORKFLOW: Run main analysis pipeline depending on type of input
//
workflow MAGIC_RNASEQ {

    take:
    samplesheet       // channel: [ meta, [ fastq, ... ] ] read in from --input
    references        //     map: resolved reference values (fasta, gtf, ..., species)
    need_salmon_index // boolean: any sample has strandedness 'auto'

    main:

    //
    // WORKFLOW: Run pipeline
    //
    RNASEQ (
        samplesheet,
        references,
        need_salmon_index,
        params.multiqc_config,
        params.multiqc_logo,
        params.outdir,
    )
    emit:
    multiqc_report = RNASEQ.out.multiqc_report // channel: /path/to/multiqc_report.html
}
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    //
    // SUBWORKFLOW: Run initialisation tasks
    //
    PIPELINE_INITIALISATION (
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
        params
    )

    //
    // Resolve the references (an explicit parameter wins over params.genomes[params.genome])
    // and decide whether a Salmon index is needed, as plain values for the workflow
    //
    def references        = resolveReferences(params)
    def need_salmon_index = samplesheetHasAutoStrandedness(params.input)

    //
    // WORKFLOW: Run main workflow
    //
    MAGIC_RNASEQ (
        PIPELINE_INITIALISATION.out.samplesheet,
        references,
        need_salmon_index
    )
    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION (
        params.monochrome_logs,
    )
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
