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
include { QUARTO_STAGE as STAGE_DE     } from '../modules/magic/quarto/stage/main'
include { QUARTO_STAGE as STAGE_ENRICH } from '../modules/magic/quarto/stage/main'
include { QUARTO_ASSEMBLE        } from '../modules/magic/quarto/assemble/main'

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
    // The kernels file of this release (the images the stage notebooks are rendered in and
    // reopened on), copied unchanged to pipeline_info/ in every run
    //
    file("${projectDir}/assets/magic_kernels.json", checkIfExists: true).copyTo("${outdir}/pipeline_info/magic_kernels.json")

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
    // mean insert size, for MultiQC's General Statistics (one task for all samples)
    //
    SALMON_QC (
        ch_salmon_results
            .map { _meta, quant_dir -> quant_dir }
            .collect(sort: true)
            .map { quant_dirs -> [ [ id: 'salmon_qc' ], quant_dirs ] },
        ch_gtf
    )
    ch_multiqc_files = ch_multiqc_files.mix(SALMON_QC.out.mqc.map { _meta, mqc -> mqc })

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
    // SUBWORKFLOW: bigWig coverage tracks from the marked BAM, only with --save_bigwig:
    // without it the tracks are not computed
    //
    if (params.save_bigwig) {
        BIGWIG (
            BAM_PROCESSING_QC.out.bam,
            ch_chrom_sizes
        )
    }

    //
    // SUBWORKFLOW: Kraken2 and Bracken on the STAR unmapped reads or on the subsampled fastp
    // output (FASTQ_PREPROCESS.out.trimmed, never the filtered reads), and the screen as shares
    // of the library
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

    //
    // Quantification merge, in every run. One value item: the list of all Salmon
    // quant directories sorted by directory name (= sample ID), so the task hashes of
    // CUSTOM_TX2GENE and TXIMPORT, and -resume after them, do not depend on arrival order
    // A sample dropped for having no reads has no quant directory.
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
    // 'salmon.merged' gives nf-core/rnaseq's file names)
    //
    TXIMPORT (
        ch_quant_dirs.map { quant_dirs -> [ ameta, quant_dirs ] },
        CUSTOM_TX2GENE.out.tx2gene
    )

    //
    // SUBWORKFLOW: differential expression, plots, pathways and optional modules, then the stage
    // notebooks and the report, only when both --metadata and --contrasts are given. Nothing from
    // it reaches MultiQC, and nothing in it reads a MultiQC output.
    //
    def ch_de_bundles = channel.of([ ameta, [] ])   // SUMMARY_JSON's bundles in a QC-only run
    if (run_de) {
        def ch_matrix = TXIMPORT.out.counts
            .join(TXIMPORT.out.txi, failOnMismatch: true, failOnDuplicate: true)  // [ ameta, counts, txi ]
        // The design follows the matrix: when no sample reached quantification, TXIMPORT does not
        // run and neither channel holds an item, so the subworkflow's joins have nothing to pair
        def metadata_file  = file(params.metadata, checkIfExists: true)
        def contrasts_file = file(params.contrasts, checkIfExists: true)
        def ch_design = TXIMPORT.out.counts.map { meta, _counts -> [ meta, metadata_file, contrasts_file ] }
        // Reference inputs are value channels holding a path or []
        def ch_geneset_db = channel.value(params.pathway_geneset_db ? file(params.pathway_geneset_db, checkIfExists: true) : [])
        def gmt_paths     = params.pathway_gmt ? params.pathway_gmt.toString().tokenize(',').collect { p -> p.trim() }.findAll { p -> p } : []
        def ch_extra_gmt  = channel.value(gmt_paths.collect { p -> file(p, checkIfExists: true) })
        def ch_string_db  = channel.value(params.string_db_dir ? file(params.string_db_dir, checkIfExists: true) : [])
        // --genes_of_interest: an existing file is passed as it is; otherwise the value is a comma
        // list, written one gene per line in the given order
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
            run_gsva,
            params.run_wgcna,
            run_string_ppi
        )
        // No bundle when no sample reached quantification: SUMMARY_JSON still runs, with no
        // bundle, and reports de.status empty / no_samples_quantified (ext.args --de_requested)
        ch_de_bundles = DIFFERENTIAL_ANALYSIS.out.bundles.ifEmpty([ ameta, [] ])

        //
        // MODULES: the stage notebooks of assets/notebooks/. Each page is rendered in the image of
        // the tier its notebook names (STAGE_DE: magic-r-de, STAGE_ENRICH: magic-r-enrich; see
        // assets/magic_kernels.json), from the bundles it reads, with the conventions file, the
        // notebook helpers and the figure code it sources beside it. A page is rendered when every
        // bundle it reads exists, the run summary when any bundle does; a bundle with status empty
        // or skipped exists. No bundle (no sample quantified): no page and no report.
        //
        def notebooks_dir = "${projectDir}/assets/notebooks"
        def stages        = notebookStages()
        def notebooks     = stages.collectEntries { s -> [ (s.stage): file("${notebooks_dir}/${s.stage}.qmd", checkIfExists: true) ] }
        def shared_files  = [ 'magic_conventions.yml', 'magic_notebook.R' ].collect { n -> file("${notebooks_dir}/${n}", checkIfExists: true) }
        def ch_stage_inputs = DIFFERENTIAL_ANALYSIS.out.bundles
            .combine(DIFFERENTIAL_ANALYSIS.out.figure_code.map { code_files -> [ code_files ] })
            .flatMap { meta, bundle_dirs, code_files ->
                def by_key = bundle_dirs.collectEntries { d -> [ (d.name.tokenize('.').last()): d ] }
                stages
                    .findAll { s -> s.reads == null ? !by_key.isEmpty() : s.reads.every { k -> by_key.containsKey(k) } }
                    .collect { s ->
                        [ s.tier, meta, notebooks[s.stage], s.reads == null ? bundle_dirs : s.reads.collect { k -> by_key[k] },
                          shared_files + code_files.findAll { f -> f.name in s.code } ]
                    }
            }
            .branch { item ->
                de: item[0] == 'de'
                enrich: item[0] == 'enrich'
            }
        def ch_stage_de = ch_stage_inputs.de
            .multiMap { _tier, meta, qmd, bundle_dirs, shared ->
                notebook: [ meta, qmd ]
                bundles: bundle_dirs
                shared: shared
            }
        def ch_stage_enrich = ch_stage_inputs.enrich
            .multiMap { _tier, meta, qmd, bundle_dirs, shared ->
                notebook: [ meta, qmd ]
                bundles: bundle_dirs
                shared: shared
            }
        STAGE_DE (ch_stage_de.notebook, ch_stage_de.bundles, [], ch_stage_de.shared)
        STAGE_ENRICH (ch_stage_enrich.notebook, ch_stage_enrich.bundles, [], ch_stage_enrich.shared)

        //
        // MODULE: the report, secondary/report/, from the frozen results of every stage of the
        // analysis: index.html shows the run summary. The stage tuples are grouped by meta and
        // each list is sorted by file name, so the task's inputs do not depend on which stage
        // finished first. The shared files are the two notebook files and the figure code of
        // every module that ran; the assembly publishes them once, in secondary/notebooks/.
        //
        def ch_stages = STAGE_DE.out.stage
            .mix(STAGE_ENRICH.out.stage)
            .groupTuple(sort: { a, b -> a.name <=> b.name })
        QUARTO_ASSEMBLE (
            ch_stages,
            file("${projectDir}/modules/magic/quarto/assemble/assets/theme", checkIfExists: true),
            DIFFERENTIAL_ANALYSIS.out.figure_code.map { code_files -> shared_files + code_files }
        )

        //
        // Console warnings from the deseq2 manifest, one log.warn line per selected warning in
        // manifest order
        //
        DIFFERENTIAL_ANALYSIS.out.bundles
            .flatMap { _meta, bundle_dirs -> bundle_dirs.findAll { d -> d.name.endsWith('.deseq2') } }
            .subscribe { bundle_dir ->
                def manifest = new groovy.json.JsonSlurper().parseText(bundle_dir.resolve('manifest.json').text)
                deWarningLines(manifest.warnings).each { line -> log.warn(line) }
            }
    }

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
    // pipeline_info/software_versions.yml. MULTIQC's own version is not on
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
    // the collated versions, the workflow summary and the methods description. Configs: the
    // pipeline's, then with --run_bbsplit the BBSplit titles (assets/multiqc_config_bbsplit.yml:
    // the STAR columns and the Kraken note say "after BBSplit"), then --multiqc_config, so a file
    // given there overrides the pipeline's. Branding: assets/multiqc_branding/ (logos, favicon,
    // CSS) is the first file of the list, so the module stages it as 1/multiqc_branding, beside
    // 1/multiqc_config.yml, whose paths are relative to its own folder.
    //
    ch_multiqc_files = ch_multiqc_files
        .mix(ch_strand_table)
        .mix(ch_failed_samples)
        .mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    // Methods and tool citations: the citations name only the tools and data sources this run used
    def ch_methods_description = channel.value(methodsDescriptionText(file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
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
    def ch_multiqc_data = MULTIQC.out.data // [ [id: 'multiqc'], multiqc_data dir ]; SUMMARY_JSON input

    //
    // MODULE: pipeline_info/magic_summary.json, after MultiQC, in every run, also when no sample
    // reached quantification. One item:
    // [ ameta, multiqc_data, bundles or [], failed_samples.tsv ]. MultiQC's own meta is replaced
    // by ameta and the bundles are matched to it by that key. Its versions.yml is not on the
    // versions topic and is consumed by nothing: the topic must close before MultiQC starts, so a
    // process downstream of MultiQC that emitted on it would deadlock the run.
    //
    SUMMARY_JSON (
        ch_multiqc_data
            .map { _meta, multiqc_data -> [ ameta, multiqc_data ] }
            .join(ch_de_bundles, failOnDuplicate: true)
            .combine(ch_failed_samples)
    )

    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// The stage notebooks of assets/notebooks/: the tier whose image renders each one (de:
// magic-r-de, enrich: magic-r-enrich), the module keys of the bundles it reads (null: every
// bundle of the analysis) and the figure-code files it sources besides the two shared files
//
def notebookStages() {
    return [
        [ stage: '00_summary',                 tier: 'de',     reads: null,                       code: [] ],
        [ stage: '10_exploratory',             tier: 'de',     reads: [ 'deseq2', 'de_plots' ],   code: [ 'magic_de_plots.R' ] ],
        [ stage: '20_differential_expression', tier: 'de',     reads: [ 'deseq2', 'de_plots' ],   code: [ 'magic_de_plots.R' ] ],
        [ stage: '30_pathway',                 tier: 'enrich', reads: [ 'deseq2', 'pathway' ],    code: [ 'magic_pathway_plots.R' ] ],
        [ stage: '40_gsva',                    tier: 'enrich', reads: [ 'deseq2', 'gsva' ],       code: [ 'magic_gsva_plots.R' ] ],
        [ stage: '50_wgcna',                   tier: 'enrich', reads: [ 'deseq2', 'wgcna' ],      code: [ 'magic_wgcna_plots.R' ] ],
        [ stage: '60_string_ppi',              tier: 'enrich', reads: [ 'deseq2', 'string_ppi' ], code: [ 'magic_string_ppi_plots.R' ] ]
    ]
}

//
// Console lines for the warnings of a deseq2 manifest: one line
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
