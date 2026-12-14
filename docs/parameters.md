# magic/rnaseq pipeline parameters

Lean bulk RNA-seq pipeline with STAR and Salmon quantification, QC, DESeq2 differential expression and reporting

## Input

Samplesheet, optional metadata and contrasts, output directory and analysis ID.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `input` | Samplesheet (CSV or TSV) with columns sample, fastq_1, fastq_2 and strandedness. <details><summary>Help</summary><small>One row per FASTQ file or pair. Rows with the same sample are merged; they must agree on strandedness (auto, forward, reverse, unstranded) and on single-end or paired-end layout. FASTQ paths may be local paths or URLs.</small></details>| `string` |  | True |  |
| `metadata` | Sample metadata (CSV or TSV): sample, condition and any further covariate columns. <details><summary>Help</summary><small>Must name exactly the samples of --input. Every design variable is treated as a categorical factor: a batch coded 1, 2, 3 is three groups, not a numeric slope. --metadata alone gives a QC and quantification run; differential expression needs --contrasts too.</small></details>| `string` |  |  |  |
| `contrasts` | Contrasts table (CSV or TSV): contrast_id, variable, reference, target, and optional formula and comparison. <details><summary>Help</summary><small>Requires --metadata. Contrasts are never generated automatically: differential expression runs only when both --metadata and --contrasts are given. log2 fold changes are target over reference.</small></details>| `string` |  |  |  |
| `outdir` | The output directory where the results will be saved. You have to use absolute paths to storage on Cloud infrastructure. | `string` |  | True |  |
| `save_bam` | Publish the STAR logs and splice-junction tables to <outdir>/star/ and the duplicate-marked BAM with its index to <outdir>/markduplicates/. <details><summary>Help</summary><small>By default the alignments stay in the work directory; their statistics reach the MultiQC report either way.</small></details>| `boolean` |  |  |  |
| `save_qc_files` | Publish the per-sample QC files: fastqc/, fastp/, rseqc/, qualimap/, dupradar/, the Picard metrics and samtools statistics under markduplicates/, and the Kraken2 and Bracken reports (kraken2/, bracken/). <details><summary>Help</summary><small>By default these files stay in the work directory; their statistics reach the MultiQC report either way.</small></details>| `boolean` |  |  |  |
| `save_bigwig` | Compute bigWig coverage tracks and publish them to <outdir>/bigwig/. <details><summary>Help</summary><small>Without this option the tracks are not computed at all.</small></details>| `boolean` |  |  |  |
| `publish_manifests` | Publish the manifest.json of every bundle under secondary/. <details><summary>Help</summary><small>With false, the bundles under secondary/ are published without their manifest.json; everything else is unchanged. The Quarto report and magic_summary.json are built from the bundles in the work directory either way.</small></details>| `boolean` | True |  |  |
| `analysis_id` | Analysis ID: the prefix of per-analysis files and the meta.id of per-analysis channels. <details><summary>Help</summary><small>1 to 64 characters from A-Z, a-z, 0-9, '_', '.' and '-'.</small></details>| `string` | magic_rnaseq |  |  |

## Reference

Reference genome, annotation and indices. An explicit parameter always wins over the --genome entry.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `genome` | Key into params.genomes (the genome definitions supplied by magic-configs). <details><summary>Help</summary><small>An entry may define fasta, gtf, transcript_fasta, star_index, salmon_index, gene_bed, species, kraken_db, bbsplit_index, sortmerna_index and sortmerna_fasta_list. An explicitly set parameter of the same name wins over the entry.</small></details>| `string` |  |  |  |
| `fasta` | Genome FASTA, may be gzipped. | `string` |  |  |  |
| `gtf` | Gene annotation GTF, may be gzipped. | `string` |  |  |  |
| `transcript_fasta` | Transcript FASTA, may be gzipped. Derived from --fasta and --gtf with gffread when not given. | `string` |  |  |  |
| `star_index` | STAR index directory or .tar.gz archive. Built from --fasta and --gtf when not given. | `string` |  |  |  |
| `salmon_index` | Salmon index directory or .tar.gz archive, built with Salmon 2.x. Salmon 1.x indices do not work with Salmon 2.11.0. <details><summary>Help</summary><small>Only needed for samples with strandedness 'auto'. Built from the transcript FASTA (decoy-aware, with the genome) when not given.</small></details>| `string` |  |  |  |
| `gene_bed` | BED12 file of genes, may be gzipped. Derived from --gtf when not given. | `string` |  |  |  |
| `species` | Species for gene-set and STRING data: human, mouse or other. Resolved from this parameter or the --genome entry; required only when differential expression runs. (accepted: `human`\|`mouse`\|`other`) <details><summary>Help</summary><small>No default on purpose: a silent default would analyse other organisms against the wrong gene sets. With 'other' the pathway step needs --pathway_gmt or --pathway_geneset_db, GSVA runs only if one of those is set, and STRING runs only if --string_db_dir is set.</small></details>| `string` |  |  |  |
| `save_reference` | Publish the prepared reference files and indices to <outdir>/reference/. | `boolean` |  |  |  |

## Strandedness

Inference of library strandedness for samples declared 'auto'.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `strand_subsample_n` | Reads subsampled per sample for strandedness inference with Salmon. | `integer` | 1000000 |  |  |
| `stranded_threshold` | Minimum fraction of fragments on one strand to call a library forward or reverse. | `number` | 0.8 |  |  |
| `unstranded_threshold` | Maximum strand difference, as a fraction of fragments, to call a library unstranded. | `number` | 0.1 |  |  |

## Toggles

Optional read filtering steps.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `run_bbsplit` | Remove reads that map better to other genomes with BBSplit. Requires --bbsplit_index or --bbsplit_fasta_list. <details><summary>Help</summary><small>BBSplit keeps for STAR the reads that map to the primary genome, including those that map equally well to another genome; reads that map better to another genome or to none are removed. Every figure from STAR onward is then counted on the reads kept: MultiQC says 'after BBSplit' in the titles of the STAR columns and shows % Kept by BBSplit, and magic_summary.json has a bbsplit block per sample.</small></details>| `boolean` |  |  |  |
| `bbsplit_fasta_list` | Two-column CSV without header, short_name,fasta, listing the non-primary genomes for the BBSplit index. | `string` |  |  |  |
| `bbsplit_index` | BBSplit index directory or .tar.gz archive. Built from the genome and --bbsplit_fasta_list when not given. | `string` |  |  |  |
| `run_sortmerna` | Remove rRNA reads with SortMeRNA. Requires --sortmerna_fasta_list. | `boolean` |  |  |  |
| `sortmerna_fasta_list` | Text file with one rRNA FASTA path or URL per line (gzipped entries are decompressed). Needed even with a pre-built index. | `string` |  |  |  |
| `sortmerna_index` | SortMeRNA index directory or .tar.gz archive. Built from --sortmerna_fasta_list when not given. | `string` |  |  |  |

## Contaminants

Contaminant screening with Kraken2 and Bracken.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `skip_kraken` | Skip contaminant screening. Without it, --kraken_db is required: the screen is never skipped silently. | `boolean` |  |  |  |
| `kraken_db` | Kraken2 database directory or .tar.gz archive, holding the Bracken files database<N>mers.kmer_distrib for --bracken_read_length. <details><summary>Help</summary><small>Required unless --skip_kraken is set. A .tar.gz archive is unpacked once. Bracken runs for a sample only when Kraken2 classified some of its reads, and needs the Bracken file database{N}mers.kmer_distrib for N = --bracken_read_length.</small></details>| `string` |  |  |  |
| `kraken_input` | Reads screened: STAR's unmapped reads, or subsampled trimmed reads (fastp output, before BBSplit and SortMeRNA). (accepted: `unmapped`\|`trimmed`) | `string` | unmapped |  |  |
| `kraken_subsample_n` | Reads subsampled per sample when --kraken_input is 'trimmed'. | `integer` | 1000000 |  |  |
| `bracken_read_length` | Read length for Bracken; the database must contain database<N>mers.kmer_distrib for it. | `integer` | 150 |  |  |
| `bracken_level` | Taxonomic rank for Bracken abundance re-estimation. (accepted: `D`\|`P`\|`C`\|`O`\|`F`\|`G`\|`S`) | `string` | S |  |  |

## DE

Differential expression with DESeq2. Runs only when both --metadata and --contrasts are given.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `batch_col` | Metadata column added to the default design as a batch term (~ batch + variable), and used for the batch-corrected VST. <details><summary>Help</summary><small>Treated as a categorical factor whatever its values look like.</small></details>| `string` |  |  |  |
| `de_alpha` | Adjusted p-value cut-off. One alpha for everything: it is both the DEG cut and the gene-set cut of the pathway step. | `number` | 0.05 |  |  |
| `de_lfc` | Minimum absolute log2 fold change (unshrunk) for a gene to count as differentially expressed; 0 (the default) means no fold-change cut-off. <details><summary>Help</summary><small>A gene is differentially expressed (a DEG) when padj < --de_alpha and its unshrunk log2 fold change is not 0; up and down follow the sign of the fold change. A positive value adds a fold-change cut-off: |log2FC| >= --de_lfc. The same rule is used for the DEG counts of the DE summary and magic_summary.json, the volcano plot, the STRING network and the ORA lists (all, up, down).</small></details>| `number` | 0 |  |  |
| `de_shrink` | Log2 fold-change shrinkage method. (accepted: `ashr`\|`apeglm`\|`none`) | `string` | ashr |  |  |
| `de_min_replicates` | Minimum samples in the reference and target groups; DESeq2 skips a contrast with a smaller group. <details><summary>Help</summary><small>A contrast is skipped when its reference or target group has fewer samples than this: it gets no results table, is marked resolved_as skipped in the resolved contrasts table, and is reported as the warning contrast_skipped_low_replicates with the contrast ID in the deseq2 manifest, a warning box of the report, de.skipped_contrasts of magic_summary.json and a 'DE warning:' console line. A tested contrast with a group of fewer than 3 samples is reported as low_replication with the contrast ID. Rows that use the comparison column are not group-checked.</small></details>| `integer` | 2 |  |  |
| `de_sf_type` | DESeq2 size-factor type: median of ratios (ratio) or poscounts. (accepted: `ratio`\|`poscounts`) <details><summary>Help</summary><small>ratio is DESeq2's median-of-ratios method, the standard for bulk RNA-seq. It cannot be computed when every gene that passes the filter has a zero count in at least one sample (sparse counts such as pseudobulk from single-cell or spatial data); ratio then falls back automatically to poscounts (geometric means over the positive counts of each gene) for every fit of the run, and the run reports the warning size_factors_poscounts_fallback in the deseq2 manifest, a warning box of the report, de.warnings of magic_summary.json and a 'DE warning:' console line. poscounts is used for every run that requests it, without a warning. The deseq2 manifest records the requested type (params.sf_type) and the type used (metrics.sf_type_used).</small></details>| `string` | ratio |  |  |
| `genes_of_interest` | Genes to plot: a comma-separated list or a file with one gene per line (gene_id, unversioned gene_id or gene_name). | `string` |  |  |  |
| `de_top_n` | Number of top genes in the DE plots. Drives the DE plots only, not the pathway step. | `integer` | 20 |  |  |

## Pathway

Gene-set enrichment (GSEA and ORA).

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `pathway_dbs` | Comma-separated gene-set database keys, each matching ^[a-z0-9_]{1,64}$, no spaces. Any key is accepted, so a custom --pathway_geneset_db can be selected; the seven bundled keys are only the default. <details><summary>Help</summary><small>Keys are not compared with any table at start-up: a requested key that the gene-set table lacks becomes the warning db_not_found:<key> in the pathway step, not an error.</small></details>| `string` | hallmark,c2,kegg,reactome,go_bp,go_mf,go_cc |  |  |
| `pathway_gmt` | GMT file of extra gene sets (database key 'custom'); its identifiers are of the type --pathway_gmt_id_type. | `string` |  |  |  |
| `pathway_gmt_id_type` | Identifier type in --pathway_gmt: gene symbols or Ensembl gene IDs. (accepted: `symbol`\|`ensembl`) | `string` | symbol |  |  |
| `pathway_geneset_db` | Directory with a custom genesets.tsv.gz. When not given, the gene sets bundled in the image are used. | `string` |  |  |  |
| `gsea_rank` | Gene ranking statistic for GSEA. (accepted: `stat`\|`shrunken_lfc`) | `string` | stat |  |  |
| `pathway_ora_min_degs` | Minimum number of DEG-list genes in a database's gene sets for ORA to be run on that contrast, database and direction; 0 disables the rule. <details><summary>Help</summary><small>ORA is run per contrast, database and direction (up, down, all) only when at least this many genes of the DEG list are present in that database's gene sets within the tested universe; this is the number the ORA table reports as n_query. The count is per database on purpose: the genes must be both in the list and annotated in the database, so that a short effective query cannot skew the ORA statistics. A combination below the minimum gets no ORA rows and no dot-plot panel, cannot enter top_pathways of the summary, and is recorded as the pathway manifest warning ora_skipped_few_degs, followed by the contrast, the database and the direction. GSEA is unaffected.</small></details>| `integer` | 25 |  |  |

## Optional

Optional downstream analyses, all off by default.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `run_gsva` | Run GSVA on the VST matrix. With --species other it runs only if --pathway_gmt or --pathway_geneset_db is set. | `boolean` |  |  |  |
| `gsva_method` | GSVA method. (accepted: `gsva`\|`ssgsea`) | `string` | gsva |  |  |
| `gsva_dbs` | Comma-separated gene-set database keys for GSVA, each matching ^[a-z0-9_]{1,64}$. When not set, --pathway_dbs is used. <details><summary>Help</summary><small>Narrows GSVA in configuration. A requested key that the gene-set table lacks becomes the warning db_not_found:<key> inside GSVA, not a start-up error.</small></details>| `string` |  |  |  |
| `run_wgcna` | Run WGCNA co-expression analysis. | `boolean` |  |  |  |
| `wgcna_min_samples` | WGCNA is skipped (status skipped) below this number of samples. | `integer` | 12 |  |  |
| `run_string_ppi` | Run the STRING protein interaction network of top DEGs. With --species other it runs only if --string_db_dir is set. | `boolean` |  |  |  |
| `string_db_dir` | Directory with custom STRING edges.tsv.gz and nodes.tsv.gz. When not given, the tables bundled in the image are used. | `string` |  |  |  |
| `string_score` | Minimum STRING combined score (the bundled tables have a floor of 400). | `integer` | 700 |  |  |
| `string_top_n` | Number of top DEGs in the STRING network. | `integer` | 100 |  |  |

## Reporting

Report template and MultiQC options.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `report_template` | Quarto template for the differential expression report. When not given, the subworkflow's default template is used. | `string` |  |  |  |
| `multiqc_title` | MultiQC report title. Printed as page header. | `string` |  |  |  |
| `multiqc_logo` | Logo for the MultiQC report. It replaces the MaGIC logo in the light and the dark colour mode. | `string` |  |  |  |
| `multiqc_config` | Extra MultiQC config file, added to the pipeline's built-in one. | `string` |  |  |  |

## QC thresholds

Per-sample QC flags in magic_summary.json: pass at or above the pass value, warn at or above the warn value, fail below it.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `qc_pass_uniquely_mapped_pct` | Pass value for the alignment flag. STAR uniquely mapped reads, in percent of input reads. ENCODE sets no mapping-rate threshold. <details><summary>Help</summary><small>Two-tier QC thresholds (PLAN.md 14.10 item 4): a flag is pass at or above the pass value, warn at or above the warn value, and fail below it; na when the metric is missing. The warn value must not be above the pass value. A sample's qc_status in magic_summary.json is its worst flag (fail > warn > na > pass).</small></details>| `number` | 80.0 |  |  |
| `qc_warn_uniquely_mapped_pct` | Warn value for the alignment flag (fail below it). STAR uniquely mapped reads, in percent of input reads. <details><summary>Help</summary><small>Two-tier QC thresholds (PLAN.md 14.10 item 4): a flag is pass at or above the pass value, warn at or above the warn value, and fail below it; na when the metric is missing. The warn value must not be above the pass value. A sample's qc_status in magic_summary.json is its worst flag (fail > warn > na > pass).</small></details>| `number` | 50.0 |  |  |
| `qc_pass_aligned_reads` | Pass value for the read-depth flag. Aligned reads after STAR, as ENCODE measures depth: STAR uniquely mapped reads plus reads mapped to multiple loci (read pairs for paired-end data). Not reads after trimming. The 30 million bar follows ENCODE4. <details><summary>Help</summary><small>Two-tier QC thresholds (PLAN.md 14.10 item 4): a flag is pass at or above the pass value, warn at or above the warn value, and fail below it; na when the metric is missing. The warn value must not be above the pass value. A sample's qc_status in magic_summary.json is its worst flag (fail > warn > na > pass).</small></details>| `integer` | 30000000 |  |  |
| `qc_warn_aligned_reads` | Warn value for the read-depth flag (fail below it). Aligned reads after STAR, as ENCODE measures depth: STAR uniquely mapped reads plus reads mapped to multiple loci (read pairs for paired-end data). Not reads after trimming. <details><summary>Help</summary><small>Two-tier QC thresholds (PLAN.md 14.10 item 4): a flag is pass at or above the pass value, warn at or above the warn value, and fail below it; na when the metric is missing. The warn value must not be above the pass value. A sample's qc_status in magic_summary.json is its worst flag (fail > warn > na > pass).</small></details>| `integer` | 5000000 |  |  |
| `qc_pass_replicate_spearman` | Pass value for the replicate-correlation flag. Lowest pairwise Spearman correlation between replicates of one group (normalized counts of genes that pass filtering). The 0.9 bar follows ENCODE4. <details><summary>Help</summary><small>Two-tier QC thresholds (PLAN.md 14.10 item 4): a flag is pass at or above the pass value, warn at or above the warn value, and fail below it; na when the metric is missing. The warn value must not be above the pass value. A sample's qc_status in magic_summary.json is its worst flag (fail > warn > na > pass).</small></details>| `number` | 0.9 |  |  |
| `qc_warn_replicate_spearman` | Warn value for the replicate-correlation flag (fail below it). Lowest pairwise Spearman correlation between replicates of one group (normalized counts of genes that pass filtering). <details><summary>Help</summary><small>Two-tier QC thresholds (PLAN.md 14.10 item 4): a flag is pass at or above the pass value, warn at or above the warn value, and fail below it; na when the metric is missing. The warn value must not be above the pass value. A sample's qc_status in magic_summary.json is its worst flag (fail > warn > na > pass).</small></details>| `number` | 0.8 |  |  |

## Generic options

Less common options for the pipeline, typically set in a config file.

| Parameter | Description | Type | Default | Required | Hidden |
|-----------|-----------|-----------|-----------|-----------|-----------|
| `version` | Display version and exit. | `boolean` |  |  | True |
| `publish_dir_mode` | Method used to save pipeline results to output directory. (accepted: `symlink`\|`rellink`\|`link`\|`copy`\|`copyNoFollow`\|`move`) <details><summary>Help</summary><small>The Nextflow `publishDir` option specifies which intermediate files should be saved to the output directory. This option tells the pipeline what method should be used to move these files. See [Nextflow docs](https://www.nextflow.io/docs/latest/process.html#publishdir) for details.</small></details>| `string` | copy |  | True |
| `max_multiqc_email_size` | File size limit when attaching MultiQC reports to summary emails. | `string` | 25.MB |  | True |
| `monochrome_logs` | Do not use coloured log outputs. | `boolean` |  |  | True |
| `validate_params` | Boolean whether to validate parameters against the schema at runtime | `boolean` | True |  | True |
| `pipelines_testdata_base_path` | Base URL or local path to location of pipeline test dataset files | `string` | https://raw.githubusercontent.com/nf-core/test-datasets/ |  | True |
| `trace_report_suffix` | Suffix to add to the trace report filename. Default is the date and time in the format yyyy-MM-dd_HH-mm-ss. | `string` |  |  | True |
| `help` | Display the help message. | `['boolean', 'string']` |  |  |  |
| `help_full` | Display the full detailed help message. | `boolean` |  |  |  |
| `show_hidden` | Display hidden parameters in the help message (only works when --help or --help_full are provided). | `boolean` |  |  |  |
