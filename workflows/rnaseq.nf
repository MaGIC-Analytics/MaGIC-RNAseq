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
include { CUSTOM_TX2GENE         } from '../modules/nf-core/custom/tx2gene/main'
include { TXIMPORT               } from '../modules/magic/tximport/main'
include { DIFFERENTIAL_ANALYSIS  } from '../subworkflows/magic/differential_analysis/main'
include { SUMMARY_JSON           } from '../modules/local/summary_json/main'
include { BUNDLE_WITHOUT_MANIFEST } from '../modules/local/bundle_without_manifest/main'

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
    ch_multiqc_files = ch_multiqc_files
        .mix(FASTQ_PREPROCESS.out.multiqc_files)
        .mix(FASTQ_PREPROCESS.out.bbsplit_mqc)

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

    //
    // Quantification merge, in every run (PLAN.md 5.3). One value item: the list of all Salmon
    // quant directories sorted by directory name (= sample ID), so the task hashes of
    // CUSTOM_TX2GENE and TXIMPORT, and -resume after them, do not depend on arrival order
    // (PLAN.md 14.5 item 11). A sample dropped for having no reads has no quant directory.
    //
    def ch_quant_dirs = ch_salmon_results
        .map { _meta, quant_dir -> quant_dir }
        .collect(sort: { a, b -> a.name <=> b.name })

    CUSTOM_TX2GENE (
        ch_gtf.map { gtf -> [ [:], gtf ] },
        ch_quant_dirs.map { quant_dirs -> [ [:], quant_dirs ] },
        'salmon',
        'gene_id',
        'gene_name'
    )

    //
    // MODULE: merged gene and transcript tables and the tximport object (ext.prefix
    // 'salmon.merged' gives nf-core/rnaseq's file names, PLAN.md 14.16 item 13)
    //
    TXIMPORT (
        ch_quant_dirs.map { quant_dirs -> [ ameta, quant_dirs ] },
        CUSTOM_TX2GENE.out.tx2gene
    )

    //
    // SUBWORKFLOW: differential expression, plots, pathways, optional modules and the Quarto
    // report, only when both --metadata and --contrasts are given. Nothing from it reaches
    // MultiQC (PLAN.md 4.3).
    //
    def ch_de_bundles = channel.of([ ameta, [] ])   // SUMMARY_JSON's bundles in a QC-only run
    if (run_de) {
        def ch_matrix = TXIMPORT.out.counts
            .join(TXIMPORT.out.txi, failOnMismatch: true, failOnDuplicate: true)  // [ ameta, counts, txi ]
        // The design follows the matrix: when no sample reached quantification, TXIMPORT does not
        // run and neither channel holds an item, so the subworkflow's joins have nothing to pair
        // (PLAN.md 14.17 item 3)
        def metadata_file  = file(params.metadata, checkIfExists: true)
        def contrasts_file = file(params.contrasts, checkIfExists: true)
        def ch_design = TXIMPORT.out.counts.map { meta, _counts -> [ meta, metadata_file, contrasts_file ] }
        // Reference inputs are value channels holding a path or [] (PLAN.md 14.5 item 22)
        def ch_geneset_db = channel.value(params.pathway_geneset_db ? file(params.pathway_geneset_db, checkIfExists: true) : [])
        def gmt_paths     = params.pathway_gmt ? params.pathway_gmt.toString().tokenize(',').collect { p -> p.trim() }.findAll { p -> p } : []
        def ch_extra_gmt  = channel.value(gmt_paths.collect { p -> file(p, checkIfExists: true) })
        def ch_string_db  = channel.value(params.string_db_dir ? file(params.string_db_dir, checkIfExists: true) : [])
        def ch_report_qmd = channel.value(params.report_template ? file(params.report_template, checkIfExists: true) : [])
        // --genes_of_interest: an existing file is passed as it is; otherwise the value is a comma
        // list, written one gene per line in the given order (PLAN.md 14.5 item 20)
        def ch_genes_of_interest = channel.value([])
        if (params.genes_of_interest) {
            def goi_file = file(params.genes_of_interest.toString())
            def goi_list = params.genes_of_interest.toString().tokenize(',').collect { g -> g.trim() }.findAll { g -> g }
            if (goi_file.isFile()) {
                ch_genes_of_interest = channel.value(goi_file)
            }
            else if (goi_list) {
                ch_genes_of_interest = channel.fromList(goi_list)
                    .collectFile(name: "${params.analysis_id}.genes_of_interest.txt", newLine: true, sort: 'index')
                    .first()
            }
        }

        DIFFERENTIAL_ANALYSIS (
            ch_matrix,
            ch_design,
            ch_geneset_db,
            ch_extra_gmt,
            ch_string_db,
            ch_genes_of_interest,
            ch_report_qmd,
            run_gsva,
            params.run_wgcna,
            run_string_ppi,
            true
        )
        // No bundle when no sample reached quantification: SUMMARY_JSON still runs, with no
        // bundle, and reports de.status empty / no_samples_quantified (ext.args --de_requested)
        ch_de_bundles = DIFFERENTIAL_ANALYSIS.out.bundles.ifEmpty([ ameta, [] ])

        //
        // MODULE: with --publish_manifests false, each bundle is published as a copy without its
        // manifest.json (publishDir cannot leave out a file inside a directory output; the bundles'
        // own publishDir is off then). The report and the summary use the work copies, manifests
        // included (PLAN.md 14.17 item 8).
        //
        if (!params.publish_manifests) {
            BUNDLE_WITHOUT_MANIFEST(
                DIFFERENTIAL_ANALYSIS.out.bundles.flatMap { _meta, bundle_dirs ->
                    bundle_dirs.collect { bundle_dir -> [ [ id: bundlePublishName(bundle_dir.name) ], bundle_dir ] }.findAll { item -> item[0].id }
                }
            )
        }

        //
        // Console warnings from the deseq2 manifest, one log.warn line per selected warning in
        // manifest order (PLAN.md 14.11 items 7 and 13)
        //
        DIFFERENTIAL_ANALYSIS.out.bundles
            .flatMap { _meta, bundle_dirs -> bundle_dirs.findAll { d -> d.name.endsWith('.deseq2') } }
            .subscribe { bundle_dir ->
                def manifest = new groovy.json.JsonSlurper().parseText(bundle_dir.resolve('manifest.json').text)
                deWarningLines(manifest.warnings).each { line -> log.warn(line) }
            }
    }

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
    // the collated versions and the workflow summary. Configs: the pipeline's, then with
    // --run_bbsplit the BBSplit titles (assets/multiqc_config_bbsplit.yml: the STAR columns and
    // the Kraken note say "after BBSplit", PLAN.md 14.17 item 2), then --multiqc_config, so the
    // user's file overrides the pipeline's. Branding (task 18): assets/multiqc_branding/ (logos,
    // favicon, CSS) is the first file of the list, so the module stages it as 1/multiqc_branding,
    // beside 1/multiqc_config.yml, whose paths are relative to its own folder.
    //
    ch_multiqc_files = ch_multiqc_files
        .mix(ch_strand_table)
        .mix(ch_failed_samples)
        .mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def multiqc_configs = [ file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true) ] +
        (params.run_bbsplit ? [ file("${projectDir}/assets/multiqc_config_bbsplit.yml", checkIfExists: true) ] : []) +
        (multiqc_config ? [ file(multiqc_config, checkIfExists: true) ] : [])
    def multiqc_branding = file("${projectDir}/assets/multiqc_branding", checkIfExists: true)
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'multiqc'],
                [ multiqc_branding ] + files,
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

    //
    // MODULE: pipeline_info/magic_summary.json, after MultiQC, in every run, also when no sample
    // reached quantification (PLAN.md 14.17 item 3). One item:
    // [ ameta, multiqc_data, bundles or [], failed_samples.tsv ]. MultiQC's own meta is replaced
    // by ameta and the bundles are matched to it by that key (PLAN.md 14.5 item 13, 14.10
    // item 1). Its versions.yml is not on the versions topic and is consumed by nothing
    // (PLAN.md 4.3): the topic must close before MultiQC starts.
    //
    SUMMARY_JSON (
        ch_multiqc_data
            .map { _meta, multiqc_data -> [ ameta, multiqc_data ] }
            .join(ch_de_bundles, failOnDuplicate: true)
            .combine(ch_failed_samples)
    )

    // === TASK 12 END ===

    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// The publish name in secondary/ of a bundle directory <prefix>.<module_key> (the names the
// bundles' publishDir rules use); null for any other directory
//
def bundlePublishName(dir_name) {
    def names = [ deseq2: 'de', de_plots: 'plots', pathway: 'pathway', gsva: 'gsva', wgcna: 'wgcna', string_ppi: 'string_ppi' ]
    def key = dir_name.toString().tokenize('.').last()
    return dir_name.toString().contains('.') ? names[key] : null
}

//
// Console lines for the warnings of a deseq2 manifest (PLAN.md 14.11 item 7): one line
// "DE warning: <warning>" per entry whose code (the part before the first ':') is one of the
// eight listed below, in the given (manifest) order; every other code gives no line.
//
def deWarningLines(warnings) {
    def console_codes = [
        'samples_missing_from_matrix',
        'contrast_skipped_low_replicates',
        'contrast_skipped_unfittable_design',
        'design_unfittable_after_drop',
        'low_replication',
        'size_factors_poscounts_fallback',
        'dispersion_fit_fallback',
        'vst_log2_fallback'
    ]
    def entries = warnings instanceof Collection ? warnings : []
    return entries
        .findAll { warning -> warning instanceof CharSequence && warning.toString().split(':', 2)[0] in console_codes }
        .collect { warning -> "DE warning: ${warning}".toString() }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
