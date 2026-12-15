//
// Subworkflow with functionality specific to the magic/rnaseq pipeline
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { UTILS_NFSCHEMA_PLUGIN     } from '../../nf-core/utils_nfschema_plugin'
include { samplesheetToList         } from 'plugin/nf-schema'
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
// Reference keys that a params.genomes entry may define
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
// One message per reference path that this run uses, that is local and that does not exist.
// A value with a URL scheme (https://, s3://, ...) is left to Nextflow, so a start never depends
// on the network; a reference that a toggle makes unused is not checked. A value that came from the --genome entry (its parameter is unset) names the key.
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
// Optional modules that can run for the resolved species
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
// Start-up checks that nf-schema cannot express. Every check runs
// on plain lists before any task is submitted. Design variables are treated as factors only.
//
def validateStartup(pipeline_params, samples) {
    def refs = resolveReferences(pipeline_params)

    // The genome key, FASTA and GTF resolve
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

    // No silent skip of the contaminant screen
    def run_kraken = !pipeline_params.skip_kraken
    if (run_kraken && !refs.kraken_db) {
        error("--kraken_db is required unless --skip_kraken is set")
    }

    // Every resolved, used, local reference path exists; checked before the Bracken k-mer
    // distribution below, so a missing database is reported as missing and not as a database without kmer_distrib
    def missing_refs = missingReferenceMessages(pipeline_params, refs)
    if (missing_refs) {
        error(missing_refs.join('\n'))
    }

    // The Kraken2 database holds Bracken's k-mer distribution for --bracken_read_length;
    // directory form only (an archive is checked after unpacking, in PREPARE_REFERENCE)
    if (run_kraken && !refs.kraken_db.toString().endsWith('.tar.gz')) {
        def distrib = "database${pipeline_params.bracken_read_length}mers.kmer_distrib"
        if (!file(refs.kraken_db.toString()).resolve(distrib).exists()) {
            error("Kraken2 database '${refs.kraken_db}' has no ${distrib}: Bracken cannot run with --bracken_read_length ${pipeline_params.bracken_read_length}. Use a read length the database was built for, or rebuild it.")
        }
    }

    // Strandedness inference needs a transcript FASTA, given or derivable
    def any_auto = samples.any { sample -> sample[0].strandedness == 'auto' }
    if (any_auto && !refs.transcript_fasta && !(refs.fasta && refs.gtf)) {
        error("strandedness 'auto' requires a transcript FASTA: set --transcript_fasta, or --fasta and --gtf so that one can be derived")
    }

    // Toggles need their inputs
    if (pipeline_params.run_bbsplit && !refs.bbsplit_index && !pipeline_params.bbsplit_fasta_list) {
        error("--run_bbsplit requires --bbsplit_index or --bbsplit_fasta_list")
    }
    if (pipeline_params.run_sortmerna && !refs.sortmerna_fasta_list) {
        error("--run_sortmerna requires --sortmerna_fasta_list (SortMeRNA is given the rRNA FASTA files even with a pre-built index)")
    }

    // Contrasts need metadata
    if (pipeline_params.contrasts && !pipeline_params.metadata) {
        error("--contrasts requires --metadata")
    }

    if (pipeline_params.metadata) {
        def meta_table    = readTable(pipeline_params.metadata)
        def meta_samples  = meta_table.rows.collect { row -> row.sample }
        def sheet_samples = samples.collect { sample -> sample[0].id }

        // Samplesheet and metadata name the same samples
        def missing = sheet_samples.findAll { id -> !(id in meta_samples) }
        if (missing) {
            error("Samples in --input missing from --metadata: ${missing.join(', ')}")
        }
        def extra = meta_samples.findAll { id -> !(id in sheet_samples) }
        if (extra) {
            error("Samples in --metadata not present in --input: ${extra.join(', ')}")
        }

        // Design columns exist and hold valid factor levels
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

    // Species, required only when differential expression runs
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
// Methods description for MultiQC: tool citations of this run. One entry per tool or data
// source, cited when the run uses it according to the parameters (a step that a parameter
// switches off is not cited). Each reference is the one its own source gives (the tool's
// citation page or package metadata, or CITATIONS.md of nf-core/rnaseq); a tool without a
// published reference is named with its URL. CITATIONS.md lists the same entries.
//
def citationEntries() {
    def refs        = resolveReferences(params)
    def run_de      = params.metadata && params.contrasts ? true : false
    def flags       = optionalModuleFlags(refs.species, params.run_gsva, params.run_string_ppi, params.pathway_gmt, params.pathway_geneset_db, params.string_db_dir)
    def run_kraken  = !params.skip_kraken
    def any_auto    = params.input ? samplesheetHasAutoStrandedness(params.input) : false
    def db_keys     = citationKeys(params.pathway_dbs) + (flags.run_gsva ? citationKeys(params.gsva_dbs ?: params.pathway_dbs) : [])
    // The bundled MSigDB tables are used for human and mouse unless a custom gene-set directory is given
    def msigdb      = run_de && !params.pathway_geneset_db && refs.species in [ 'human', 'mouse' ]
    def engine      = workflow.containerEngine ?: ''
    return [
        [ true, 'FastQC (Andrews 2010)',
          "Andrews, S. (2010). FastQC: A Quality Control Tool for High Throughput Sequence Data [Online]. ${citationLink('https://www.bioinformatics.babraham.ac.uk/projects/fastqc/')}" ],
        [ true, 'fastp (Chen et al. 2018)',
          "Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. Bioinformatics. 2018 Sep 1;34(17):i884-i890. ${citationDoi('10.1093/bioinformatics/bty560')}" ],
        [ params.run_bbsplit, 'BBSplit of BBMap',
          "BBMap (BBSplit). ${citationLink('https://sourceforge.net/projects/bbmap/')}" ],
        [ params.run_sortmerna, 'SortMeRNA (Kopylova et al. 2012)',
          "Kopylova E, Noé L, Touzet H. SortMeRNA: fast and accurate filtering of ribosomal RNAs in metatranscriptomic data. Bioinformatics. 2012 Dec 15;28(24):3211-7. ${citationDoi('10.1093/bioinformatics/bts611')}" ],
        [ any_auto || (run_kraken && params.kraken_input == 'trimmed'), 'fq',
          "fq. ${citationLink('https://github.com/stjude-rust-labs/fq')}" ],
        [ !refs.transcript_fasta, 'GffRead (Pertea and Pertea 2020)',
          "Pertea G, Pertea M. GFF Utilities: GffRead and GffCompare. F1000Res. 2020 Apr 28;9:ISCB Comm J-304. ${citationDoi('10.12688/f1000research.23297.2')}" ],
        [ !refs.gene_bed, 'ea-utils (gtf2bed)',
          "ea-utils. ${citationLink('https://github.com/ExpressionAnalysis/ea-utils')}" ],
        [ true, 'STAR (Dobin et al. 2013)',
          "Dobin A, Davis CA, Schlesinger F, Drenkow J, Zaleski C, Jha S, Batut P, Chaisson M, Gingeras TR. STAR: ultrafast universal RNA-seq aligner. Bioinformatics. 2013 Jan 1;29(1):15-21. ${citationDoi('10.1093/bioinformatics/bts635')}" ],
        [ true, 'Salmon (Patro et al. 2017)',
          "Patro R, Duggal G, Love MI, Irizarry RA, Kingsford C. Salmon provides fast and bias-aware quantification of transcript expression. Nat Methods. 2017 Apr;14(4):417-419. ${citationDoi('10.1038/nmeth.4197')}" ],
        [ true, 'SAMtools (Li et al. 2009)',
          "Li H, Handsaker B, Wysoker A, Fennell T, Ruan J, Homer N, Marth G, Abecasis G, Durbin R; 1000 Genome Project Data Processing Subgroup. The Sequence Alignment/Map format and SAMtools. Bioinformatics. 2009 Aug 15;25(16):2078-9. ${citationDoi('10.1093/bioinformatics/btp352')}" ],
        [ true, 'Picard',
          "Picard. ${citationLink('http://broadinstitute.github.io/picard')}" ],
        [ true, 'RSeQC (Wang et al. 2012)',
          "Wang L, Wang S, Li W. RSeQC: quality control of RNA-seq experiments. Bioinformatics. 2012 Aug 15;28(16):2184-5. ${citationDoi('10.1093/bioinformatics/bts356')}" ],
        [ true, 'Qualimap 2 (Okonechnikov et al. 2016)',
          "Okonechnikov K, Conesa A, García-Alcalde F. Qualimap 2: advanced multi-sample quality control for high-throughput sequencing data. Bioinformatics. 2016 Jan 15;32(2):292-4. ${citationDoi('10.1093/bioinformatics/btv566')}" ],
        [ true, 'dupRadar (Sayols et al. 2016)',
          "Sayols S, Scherzinger D, Klein H. dupRadar: a Bioconductor package for the assessment of PCR artifacts in RNA-Seq data. BMC Bioinformatics. 2016 Oct 21;17(1):428. ${citationDoi('10.1186/s12859-016-1276-2')}" ],
        [ params.save_bigwig, 'BEDTools (Quinlan and Hall 2010)',
          "Quinlan AR, Hall IM. BEDTools: a flexible suite of utilities for comparing genomic features. Bioinformatics. 2010 Mar 15;26(6):841-2. ${citationDoi('10.1093/bioinformatics/btq033')}" ],
        [ params.save_bigwig, 'UCSC tools (Kent et al. 2010)',
          "Kent WJ, Zweig AS, Barber G, Hinrichs AS, Karolchik D. BigWig and BigBed: enabling browsing of large distributed datasets. Bioinformatics. 2010 Sep 1;26(17):2204-7. ${citationDoi('10.1093/bioinformatics/btq351')}" ],
        [ run_kraken, 'Kraken2 (Wood et al. 2019)',
          "Wood, D. E., Lu, J., & Langmead, B. (2019). Improved metagenomic analysis with Kraken 2. Genome Biology, 20(1), 257. ${citationDoi('10.1186/s13059-019-1891-0')}" ],
        [ run_kraken, 'Bracken (Lu et al. 2017)',
          "Lu, J., Breitwieser, F. P., Thielen, P., & Salzberg, S. L. (2017). Bracken: estimating species abundance in metagenomics data. PeerJ. Computer Science, 3(e104), e104. ${citationDoi('10.7717/peerj-cs.104')}" ],
        [ run_kraken, 'KrakenTools (Lu et al. 2022)',
          "Lu J, Rincon N, Wood D E, Breitwieser F P, Pockrandt C, Langmead B, Salzberg S L, Steinegger M. Metagenome analysis using the Kraken software suite. Nature Protocols (2022). ${citationDoi('10.1038/s41596-022-00738-y')}" ],
        [ run_kraken, 'Krona (Ondov et al. 2011)',
          "Ondov BD, Bergman NH, and Phillippy AM. Interactive metagenomic visualization in a Web browser. BMC Bioinformatics. 2011 Sep 30; 12(1):385. ${citationLink('http://www.ncbi.nlm.nih.gov/pubmed/21961884')}" ],
        [ true, 'tximport (Soneson et al. 2015)',
          "Soneson C, Love MI, Robinson MD (2015). Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. F1000Research, 4. ${citationDoi('10.12688/f1000research.7563.1')}" ],
        [ true, 'R (R Core Team 2026)',
          "R Core Team (2026). R: A Language and Environment for Statistical Computing. R Foundation for Statistical Computing, Vienna, Austria. ${citationLink('https://www.R-project.org/')}" ],
        [ run_de, 'DESeq2 (Love et al. 2014)',
          "Love MI, Huber W, Anders S (2014). Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biology, 15, 550. ${citationDoi('10.1186/s13059-014-0550-8')}" ],
        [ run_de && params.de_shrink == 'apeglm', 'apeglm (Zhu et al. 2018)',
          "Zhu A, Ibrahim JG, Love MI (2018). Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. Bioinformatics. ${citationDoi('10.1093/bioinformatics/bty895')}" ],
        [ run_de && params.de_shrink in [ 'ashr', 'apeglm' ], 'ashr (Stephens et al. 2023)',
          "Stephens M, Carbonetto P, Gerard D, Lu M, Sun L, Willwerscheid J, Xiao N (2023). ashr: Methods for Adaptive Shrinkage, using Empirical Bayes. ${citationDoi('10.32614/CRAN.package.ashr')}" ],
        [ run_de && params.batch_col, 'limma (Ritchie et al. 2015)',
          "Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK (2015). limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Research, 43(7), e47. ${citationDoi('10.1093/nar/gkv007')}" ],
        [ run_de, 'fgsea (Korotkevich et al. 2019)',
          "Korotkevich G, Sukhov V, Sergushichev A (2019). Fast gene set enrichment analysis. bioRxiv. ${citationDoi('10.1101/060012')}" ],
        [ run_de, 'clusterProfiler (Wu et al. 2021)',
          "Wu T, Hu E, Xu S, Chen M, Guo P, Dai Z, Feng T, Zhou L, Tang W, Zhan L, Fu x, Liu S, Bo X, Yu G (2021). clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. The Innovation, 2(3), 100141. ${citationDoi('10.1016/j.xinn.2021.100141')}" ],
        [ msigdb, 'MSigDB (Subramanian et al. 2005; Liberzon et al. 2011)',
          "Molecular Signatures Database (MSigDB), bundled release 2026.1: Subramanian, Tamayo, et al. (2005), PNAS, ${citationLink('https://www.pnas.org/content/102/43/15545')}; Liberzon, et al. (2011), Bioinformatics, ${citationDoi('10.1093/bioinformatics/btr260')}. Licence: CC BY 4.0." ],
        [ msigdb && 'hallmark' in db_keys, 'the MSigDB hallmark collection (Liberzon et al. 2015)',
          "Liberzon, et al. (2015), Cell Systems (the hallmark collection), ${citationLink('https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4707969/')}" ],
        [ msigdb && db_keys.any { key -> key.startsWith('go_') }, 'Gene Ontology (Ashburner et al. 2000; Gene Ontology Consortium 2025)',
          "Ashburner et al., Gene ontology: tool for the unification of biology, Nat Genet 2000, ${citationDoi('10.1038/75556')}; The Gene Ontology Consortium, The Gene Ontology knowledgebase in 2026, Nucleic Acids Res 2025, ${citationDoi('10.1093/nar/gkaf1292')}. Licence: CC BY 4.0." ],
        [ msigdb && 'reactome' in db_keys, 'Reactome',
          "Reactome, ${citationLink('https://reactome.org/')}; citation: ${citationLink('http://www.reactome.org/cite')}. Licence: CC0 1.0." ],
        [ msigdb && 'kegg' in db_keys, 'KEGG MEDICUS gene sets',
          "MSigDB gene sets derived from the freely available subset of KEGG MEDICUS, (c) 2009- 2023 Kanehisa Laboratories, ${citationLink('https://www.genome.jp/kegg/medicus.html')}. Licence: CC BY-SA 4.0." ],
        [ msigdb && 'c2' in db_keys, 'WikiPathways',
          "WikiPathways, ${citationLink('https://www.wikipathways.org/')}; citation: ${citationLink('https://www.wikipathways.org/cite.html')}. Licence: CC0 1.0." ],
        [ run_de && flags.run_gsva, 'GSVA (Hänzelmann et al. 2013)',
          "Hänzelmann S, Castelo R, Guinney J (2013). GSVA: gene set variation analysis for microarray and RNA-Seq data. BMC Bioinformatics, 14, 7. ${citationDoi('10.1186/1471-2105-14-7')}" ],
        [ run_de && params.run_wgcna, 'WGCNA (Langfelder and Horvath 2008)',
          "Langfelder P, Horvath S (2008). WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics, 559. ${citationLink('https://link.springer.com/article/10.1186/1471-2105-9-559')}" ],
        [ run_de && flags.run_string_ppi, 'STRING (Szklarczyk et al. 2023)',
          "Szklarczyk D, Kirsch R, Koutrouli M, Nastou K, Mehryary F, Hachilif R, Gable AL, Fang T, Doncheva NT, Pyysalo S, Bork P, Jensen LJ, von Mering C. The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. Nucleic Acids Res. 2023;51(D1):D638-D646. PubMed 36370105. Licence: CC BY 4.0." ],
        [ run_de && flags.run_string_ppi, 'igraph (Csárdi and Nepusz 2006)',
          "Csárdi G, Nepusz T (2006). The igraph software package for complex network research. InterJournal, Complex Systems, 1695. ${citationLink('https://igraph.org')}" ],
        [ run_de, 'Quarto (Allaire et al.)',
          "Allaire J.J., Teague C., Scheidegger C., Xie Y., Dervieux C., Woodhull G. Quarto. ${citationDoi('10.5281/zenodo.5960048')}" ],
        [ true, 'MultiQC (Ewels et al. 2016)',
          "Ewels P, Magnusson M, Lundin S, Käller M. MultiQC: summarize analysis results for multiple tools and samples in a single report. Bioinformatics. 2016 Oct 1;32(19):3047-8. ${citationDoi('10.1093/bioinformatics/btw354')}" ],
        [ engine == 'docker', 'Docker (Merkel 2014)',
          "Merkel, D. (2014). Docker: lightweight linux containers for consistent development and deployment. Linux Journal, 2014(239), 2. ${citationDoi('10.5555/2600239.2600241')}" ],
        [ engine == 'singularity', 'Singularity (Kurtzer et al. 2017)',
          "Kurtzer GM, Sochat V, Bauer MW. Singularity: Scientific containers for mobility of compute. PLoS One. 2017 May 11;12(5):e0177459. ${citationDoi('10.1371/journal.pone.0177459')}" ],
        [ engine == 'apptainer', 'Apptainer',
          "Apptainer. ${citationLink('https://apptainer.org/')}" ],
    ].findAll { entry -> entry[0] }.collect { entry -> [ text: entry[1], reference: entry[2].toString() ] }
}

//
// Helpers of citationEntries(): a DOI or URL as a link, and a comma list of keys as a list
//
def citationDoi(id) {
    return "doi: <a href=\"https://doi.org/${id}\">${id}</a>"
}

def citationLink(url) {
    return "<a href=\"${url}\">${url}</a>"
}

def citationKeys(value) {
    return value ? value.toString().tokenize(',').collect { key -> key.trim() }.findAll { key -> key } : []
}

def toolCitationText() {
    return "Tools and data used in this run: " + citationEntries().collect { entry -> entry.text }.join(', ') + "."
}

def toolBibliographyText() {
    return citationEntries().collect { entry -> "<li>${entry.reference}</li>" }.join(' ')
}

def methodsDescriptionText(mqc_methods_yaml) {
    // A named map, so that the MultiQC template can use the familiar ${workflow} variable syntax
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
    meta["nodoi_text"] = meta.manifest_map.doi ? "" : "<li>magic/rnaseq v${workflow.manifest.version} has no DOI: cite it by name, version and repository (<a href=\"https://github.com/MaGIC-Analytics/MaGIC-RNAseq\">https://github.com/MaGIC-Analytics/MaGIC-RNAseq</a>).</li>"

    // Tool references
    meta["tool_citations"] = toolCitationText()
    meta["tool_bibliography"] = toolBibliographyText()

    def methods_text = mqc_methods_yaml.text

    def engine =  new groovy.text.SimpleTemplateEngine()
    def description_html = engine.createTemplate(methods_text).make(meta)

    return description_html.toString()
}
