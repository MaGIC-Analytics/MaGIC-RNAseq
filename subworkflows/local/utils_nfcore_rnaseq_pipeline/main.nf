//
// Subworkflow with functionality specific to the magic/rnaseq pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { paramsSummaryMap          } from 'plugin/nf-schema'
include { samplesheetToList         } from 'plugin/nf-schema'
include { paramsHelp                } from 'plugin/nf-schema'
include { completionSummary         } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NFCORE_PIPELINE     } from '../../nf-core/utils_nfcore_pipeline'
include { UTILS_NEXTFLOW_PIPELINE   } from '../../nf-core/utils_nextflow_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW TO INITIALISE PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_INITIALISATION {

    take:
    version           // boolean: Display version and exit
    validate_params   // boolean: Boolean whether to validate parameters against the schema at runtime
    monochrome_logs   // boolean: Do not use coloured log outputs
    nextflow_cli_args //   array: List of positional nextflow CLI args
    outdir            //  string: The output directory where the results will be saved
    input             //  string: Path to input samplesheet
    help              // boolean: Display help message and exit
    help_full         // boolean: Show the full help message
    show_hidden       // boolean: Show hidden parameters in the help message
    pipeline_params   //     map: params, for the start-up checks after schema validation

    main:

    ch_versions = channel.empty()

    //
    // Print version and exit if required and dump pipeline parameters to JSON file
    //
    UTILS_NEXTFLOW_PIPELINE (
        version,
        true,
        outdir,
        workflow.profile.tokenize(',').intersect(['conda', 'mamba']).size() >= 1
    )

    //
    // Validate parameters and generate parameter summary to stdout
    //

    def before_text = ""
    def after_text = ""
    if (monochrome_logs) {
        before_text = before_text.replaceAll(/\033\[[0-9;]*m/, '')
    }

    command = "nextflow run ${workflow.manifest.name} -profile <docker/singularity/.../institute> --input samplesheet.csv --outdir <OUTDIR>"

    UTILS_NFSCHEMA_PLUGIN (
        workflow,
        validate_params,
        null,
        help,
        help_full,
        show_hidden,
        before_text,
        after_text,
        command,
        null
    )

    //
    // Check config provided to the pipeline
    //
    UTILS_NFCORE_PIPELINE (
        nextflow_cli_args
    )

    //
    // Read the samplesheet (nf-schema validates it), group rows by sample and run every
    // start-up check synchronously, so that a failure stops the run before any task starts
    //
    def samples = groupSamplesheet(samplesheetToList(input, "${projectDir}/assets/schema_input.json"))
    validateStartup(pipeline_params, samples)

    // One item per sample: [ meta, [ fastq, ... ] ], meta = [ id, single_end, strandedness ],
    // the FASTQ list flat and in samplesheet row order (R1a, R2a, R1b, R2b, ...)
    def ch_samplesheet = channel.fromList(samples)

    emit:
    samplesheet = ch_samplesheet
    versions    = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW FOR PIPELINE COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PIPELINE_COMPLETION {

    take:
    monochrome_logs // boolean: Disable ANSI colour codes in log output

    main:

    //
    // Completion email and summary
    //
    workflow.onComplete {

        completionSummary(monochrome_logs)

    }

    workflow.onError {
        log.error "Pipeline failed. Please refer to troubleshooting docs for common issues: https://nf-co.re/docs/running/troubleshooting"
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Reference keys that a params.genomes entry may define (PLAN.md 14.5 item 18)
//
def referenceKeys() {
    return [
        'fasta', 'gtf', 'transcript_fasta', 'star_index', 'salmon_index', 'gene_bed',
        'species', 'kraken_db', 'bbsplit_index', 'sortmerna_index', 'sortmerna_fasta_list'
    ]
}

//
// Resolve the reference keys: an explicitly set (non-null) parameter wins; otherwise the value
// under params.genomes[params.genome]; otherwise null. Pure function of the map it is given.
//
def resolveReferences(pipeline_params) {
    def genomes = pipeline_params.genomes instanceof Map ? pipeline_params.genomes : [:]
    def genome  = pipeline_params.genome
    def entry   = genome && genomes.containsKey(genome) && genomes.get(genome) instanceof Map ? genomes.get(genome) : [:]
    return referenceKeys().collectEntries { key ->
        def value = pipeline_params.get(key)
        if (value == null && entry.containsKey(key)) {
            value = entry.get(key)
        }
        // A key that is absent or empty in a config-built map is null, never an empty map
        if (value instanceof Map && value.isEmpty()) {
            value = null
        }
        [ (key): value ]
    }
}

//
// One message per reference path that this run uses, that is local and that does not exist
// (PLAN.md 14.18 item 5). A value with a URL scheme (https://, s3://, ...) is left to Nextflow,
// so a start never depends on the network; a reference that a toggle makes unused is not
// checked. A value that came from the --genome entry (its parameter is unset) names the key.
//
def missingReferenceMessages(pipeline_params, refs) {
    def run_sortmerna = pipeline_params.run_sortmerna ? true : false
    def used = [
        fasta               : true,
        gtf                 : true,
        transcript_fasta    : true,
        gene_bed            : true,
        star_index          : true,
        salmon_index        : true,
        kraken_db           : !pipeline_params.skip_kraken,
        bbsplit_index       : pipeline_params.run_bbsplit ? true : false,
        sortmerna_index     : run_sortmerna,
        sortmerna_fasta_list: run_sortmerna
    ]
    return used
        .findAll { key, is_used -> is_used && refs.get(key) }
        .collect { key, _is_used -> [ key, refs.get(key).toString() ] }
        .findAll { entry -> !(entry[1] ==~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\/.*/) }
        .findAll { entry -> !file(entry[1], checkIfExists: false).exists() }
        .collect { entry ->
            def from_genome = pipeline_params.get(entry[0]) == null
            from_genome
                ? "--genome ${pipeline_params.genome}: ${entry[0]} '${entry[1]}' does not exist"
                : "--${entry[0]} '${entry[1]}' does not exist"
        }
}

//
// True when any samplesheet row asks for strandedness inference
//
def samplesheetHasAutoStrandedness(input) {
    return readTable(input).rows.any { row -> row.strandedness == 'auto' }
}

//
// Optional modules that can run for the resolved species (PLAN.md 14.5 item 16)
//
def optionalModuleFlags(species, run_gsva, run_string_ppi, pathway_gmt, pathway_geneset_db, string_db_dir) {
    def is_other = species == 'other'
    return [
        run_gsva      : (run_gsva ? true : false) && !(is_other && !pathway_gmt && !pathway_geneset_db),
        run_string_ppi: (run_string_ppi ? true : false) && !(is_other && !string_db_dir)
    ]
}

//
// Read a small CSV or TSV table (delimiter from the file extension) into a header list and
// a list of row maps. Values are kept as strings: design variables are factors, never numbers.
//
def readTable(path) {
    def table_file = file(path.toString(), checkIfExists: true)
    def delimiter = table_file.name.toLowerCase().endsWith('.tsv') ? '\t' : ','
    def lines = table_file.readLines().findAll { line -> line.trim() }
    if (!lines) {
        error("Table '${path}' is empty")
    }
    def header = splitTableLine(lines[0], delimiter)
    def rows = lines.drop(1).collect { line ->
        def fields = splitTableLine(line, delimiter)
        def row = [:]
        header.eachWithIndex { column, idx -> row[column] = idx < fields.size() ? fields[idx] : '' }
        row
    }
    return [ header: header, rows: rows ]
}

def splitTableLine(line, delimiter) {
    return line
        .split(java.util.regex.Pattern.quote(delimiter), -1)
        .collect { field -> field.trim().replaceAll(/^"(.*)"$/, '$1') }
}

//
// Group samplesheet rows by sample. Rows of one sample must agree on strandedness and on
// single-end or paired-end layout. Returns [ [ id, single_end, strandedness ], [ fastq, ... ] ]
// per sample, in order of first appearance, FASTQs flat in row order.
//
def groupSamplesheet(rows) {
    def grouped = [:]
    rows.each { row ->
        def meta    = row[0]
        def fastq_1 = row[1]
        def fastq_2 = row[2]
        def single_end = fastq_2 ? false : true
        if (!grouped.containsKey(meta.id)) {
            grouped[meta.id] = []
        }
        grouped[meta.id] << [
            single_end  : single_end,
            strandedness: meta.strandedness,
            fastqs      : single_end ? [ fastq_1 ] : [ fastq_1, fastq_2 ]
        ]
    }
    def errors = []
    def samples = grouped.collect { id, runs ->
        def strandedness = runs.collect { run -> run.strandedness }.unique()
        if (strandedness.size() > 1) {
            errors << "Sample '${id}' has conflicting strandedness across its rows in --input: ${strandedness.join(', ')}"
        }
        def layouts = runs.collect { run -> run.single_end }.unique()
        if (layouts.size() > 1) {
            errors << "Sample '${id}' mixes single-end and paired-end rows in --input"
        }
        [ [ id: id, single_end: layouts[0], strandedness: strandedness[0] ], runs.collectMany { run -> run.fastqs } ]
    }
    if (errors) {
        error(errors.join('\n'))
    }
    return samples
}

//
// A design column must exist in the metadata and hold only values matching ^[A-Za-z0-9_.-]+$
//
def checkDesignColumn(meta_table, column, source) {
    if (!(column in meta_table.header)) {
        error("'${column}' (${source}) is not a column of --metadata")
    }
    meta_table.rows.each { row ->
        def value = row[column]
        if (!(value ==~ /^[A-Za-z0-9_.-]+$/)) {
            error("Metadata column '${column}' is used in a design (${source}), but sample '${row.sample}' has the value '${value}', which does not match ^[A-Za-z0-9_.-]+\$")
        }
    }
}

//
// Start-up checks that nf-schema cannot express (task 08 brief, section 4.5). Every check runs
// on plain lists before any task is submitted. Design variables are treated as factors only.
//
def validateStartup(pipeline_params, samples) {
    def refs = resolveReferences(pipeline_params)

    // Rule 11: the genome key, FASTA and GTF resolve
    def genomes = pipeline_params.genomes instanceof Map ? pipeline_params.genomes : [:]
    if (pipeline_params.genome && !genomes.containsKey(pipeline_params.genome)) {
        error("--genome '${pipeline_params.genome}' is not defined in params.genomes. Load the genome definitions (for example with -c magic-configs/nextflow.config) or choose a defined key.")
    }
    if (!refs.fasta) {
        error("--fasta is required: set --fasta, or --genome with an entry that defines fasta")
    }
    if (!refs.gtf) {
        error("--gtf is required: set --gtf, or --genome with an entry that defines gtf")
    }

    // Rule 1: no silent skip of the contaminant screen
    def run_kraken = !pipeline_params.skip_kraken
    if (run_kraken && !refs.kraken_db) {
        error("--kraken_db is required unless --skip_kraken is set")
    }

    // Every resolved, used, local reference path exists (PLAN.md 14.18 item 5); before Rule 2,
    // so a missing database is reported as missing and not as a database without kmer_distrib
    def missing_refs = missingReferenceMessages(pipeline_params, refs)
    if (missing_refs) {
        error(missing_refs.join('\n'))
    }

    // Rule 2, directory form (an archive is checked after unpacking, in PREPARE_REFERENCE)
    if (run_kraken && !refs.kraken_db.toString().endsWith('.tar.gz')) {
        def distrib = "database${pipeline_params.bracken_read_length}mers.kmer_distrib"
        if (!file(refs.kraken_db.toString()).resolve(distrib).exists()) {
            error("Kraken2 database '${refs.kraken_db}' has no ${distrib}: Bracken cannot run with --bracken_read_length ${pipeline_params.bracken_read_length}. Use a read length the database was built for, or rebuild it.")
        }
    }

    // Rule 3: strandedness inference needs a transcript FASTA, given or derivable
    def any_auto = samples.any { sample -> sample[0].strandedness == 'auto' }
    if (any_auto && !refs.transcript_fasta && !(refs.fasta && refs.gtf)) {
        error("strandedness 'auto' requires a transcript FASTA: set --transcript_fasta, or --fasta and --gtf so that one can be derived")
    }

    // Rule 10: toggles need their inputs
    if (pipeline_params.run_bbsplit && !refs.bbsplit_index && !pipeline_params.bbsplit_fasta_list) {
        error("--run_bbsplit requires --bbsplit_index or --bbsplit_fasta_list")
    }
    if (pipeline_params.run_sortmerna && !refs.sortmerna_fasta_list) {
        error("--run_sortmerna requires --sortmerna_fasta_list (SortMeRNA is given the rRNA FASTA files even with a pre-built index)")
    }

    // Rule 4
    if (pipeline_params.contrasts && !pipeline_params.metadata) {
        error("--contrasts requires --metadata")
    }

    if (pipeline_params.metadata) {
        def meta_table    = readTable(pipeline_params.metadata)
        def meta_samples  = meta_table.rows.collect { row -> row.sample }
        def sheet_samples = samples.collect { sample -> sample[0].id }

        // Rule 5: samplesheet and metadata name the same samples
        def missing = sheet_samples.findAll { id -> !(id in meta_samples) }
        if (missing) {
            error("Samples in --input missing from --metadata: ${missing.join(', ')}")
        }
        def extra = meta_samples.findAll { id -> !(id in sheet_samples) }
        if (extra) {
            error("Samples in --metadata not present in --input: ${extra.join(', ')}")
        }

        // Rule 8: design columns exist and hold valid factor levels
        if (pipeline_params.batch_col) {
            checkDesignColumn(meta_table, pipeline_params.batch_col, '--batch_col')
        }
        if (pipeline_params.contrasts) {
            readTable(pipeline_params.contrasts).rows.each { row ->
                def source = "contrast '${row.contrast_id}'"
                checkDesignColumn(meta_table, row.variable, "variable of ${source}")
                if (row.formula) {
                    row.formula
                        .replaceAll(/[~+*:]/, ' ')
                        .trim()
                        .split(/\s+/)
                        .findAll { word -> word }
                        .each { word -> checkDesignColumn(meta_table, word, "formula of ${source}") }
                }
                if (!row.comparison) {
                    def levels = meta_table.rows.collect { meta_row -> meta_row[row.variable] }.unique()
                    [ row.reference, row.target ].each { level ->
                        if (!(level in levels)) {
                            error("'${level}' (${source}) is not a level of metadata column '${row.variable}'")
                        }
                    }
                }
            }
        }
    }

    // Rule 9: species, required only when differential expression runs
    def run_de  = pipeline_params.metadata && pipeline_params.contrasts
    def species = refs.species
    if (run_de) {
        if (!species) {
            error("--species is required when differential expression runs (--metadata and --contrasts): set --species human, mouse or other, or use a --genome entry that defines species")
        }
        if (!(species in [ 'human', 'mouse', 'other' ])) {
            error("--species must be one of human, mouse, other; got '${species}'")
        }
        if (species == 'other' && !pipeline_params.pathway_gmt && !pipeline_params.pathway_geneset_db) {
            error("--species other requires --pathway_gmt or --pathway_geneset_db (no bundled gene sets exist for other organisms)")
        }
    }
    def flags = optionalModuleFlags(species, pipeline_params.run_gsva, pipeline_params.run_string_ppi, pipeline_params.pathway_gmt, pipeline_params.pathway_geneset_db, pipeline_params.string_db_dir)
    if (pipeline_params.run_gsva && !flags.run_gsva) {
        log.warn("GSVA will not run: --species other needs --pathway_gmt or --pathway_geneset_db")
    }
    if (pipeline_params.run_string_ppi && !flags.run_string_ppi) {
        log.warn("STRING_PPI will not run: --species other needs --string_db_dir")
    }
}
//
// Generate methods description for MultiQC
//
def toolCitationText() {
    // TODO nf-core: Optionally add in-text citation tools to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "Tool (Foo et al. 2023)" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def citation_text = [
            "Tools used in the workflow included:",
            "MultiQC (Ewels et al. 2016)",
            "."
        ].join(' ').trim()

    return citation_text
}

def toolBibliographyText() {
    // TODO nf-core: Optionally add bibliographic entries to this list.
    // Can use ternary operators to dynamically construct based conditions, e.g. params["run_xyz"] ? "<li>Author (2023) Pub name, Journal, DOI</li>" : "",
    // Uncomment function in methodsDescriptionText to render in MultiQC report
    def reference_text = [
            "<li>Ewels, P., Magnusson, M., Lundin, S., & Käller, M. (2016). MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics , 32(19), 3047–3048. doi: /10.1093/bioinformatics/btw354</li>"
        ].join(' ').trim()

    return reference_text
}

def methodsDescriptionText(mqc_methods_yaml) {
    // Convert  to a named map so can be used as with familiar NXF ${workflow} variable syntax in the MultiQC YML file
    def meta = [:]
    meta.workflow = workflow.toMap()
    meta["manifest_map"] = workflow.manifest.toMap()

    // Pipeline DOI
    if (meta.manifest_map.doi) {
        // Using a loop to handle multiple DOIs
        // Removing `https://doi.org/` to handle pipelines using DOIs vs DOI resolvers
        // Removing ` ` since the manifest.doi is a string and not a proper list
        def temp_doi_ref = ""
        def manifest_doi = meta.manifest_map.doi.tokenize(",")
        manifest_doi.each { doi_ref ->
            temp_doi_ref += "(doi: <a href=\'https://doi.org/${doi_ref.replace("https://doi.org/", "").replace(" ", "")}\'>${doi_ref.replace("https://doi.org/", "").replace(" ", "")}</a>), "
        }
        meta["doi_text"] = temp_doi_ref.substring(0, temp_doi_ref.length() - 2)
    } else meta["doi_text"] = ""
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>If available, make sure to update the text to include the Zenodo DOI of version of the pipeline used. </li>"

    // Tool references
    meta["tool_citations"] = ""
    meta["tool_bibliography"] = ""

    // TODO nf-core: Only uncomment below if logic in toolCitationText/toolBibliographyText has been filled!
    // meta["tool_citations"] = toolCitationText().replaceAll(", \\.", ".").replaceAll("\\. \\.", ".").replaceAll(", \\.", ".")
    // meta["tool_bibliography"] = toolBibliographyText()


    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
