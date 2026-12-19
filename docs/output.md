# magic/rnaseq: Output

## Introduction

This document describes the results directory (`--outdir`) of a finished run. All paths are
relative to it. `<analysis_id>` is the value of `--analysis_id` (default `magic_rnaseq`).

## Published directories

```text
<outdir>/
  multiqc/                         MultiQC report and data
  pipeline_info/                   execution reports, versions, strandedness_summary.tsv,
                                   failed_samples.tsv, magic_summary.json, magic_kernels.json
  krona/                           contaminant screen as Krona plots, whenever the screen ran
  primary/
    salmon/<sample>/               Salmon quantification directory of each sample
    salmon.merged.gene_counts.tsv
    salmon.merged.gene_tpm.tsv
    salmon.merged.gene_lengths.tsv
    salmon.merged.gene_counts_scaled.tsv
    salmon.merged.gene_counts_length_scaled.tsv
    salmon.merged.transcript_counts.tsv
    salmon.merged.transcript_tpm.tsv
    salmon.merged.txi.rds
    tx2gene.tsv
  secondary/                       only when differential expression ran
    <analysis_id>.deseq2/          DESeq2 bundle
    <analysis_id>.de_plots/        DE plots bundle
    <analysis_id>.pathway/         pathway enrichment bundle
    <analysis_id>.gsva/            optional bundles, only when enabled
    <analysis_id>.wgcna/
    <analysis_id>.string_ppi/
    notebooks/                     the stage notebooks, their parameters and frozen results
    report/                        the report: index.html and one page per notebook
```

Everything else stays in the work directory; the statistics of every QC tool still reach the
MultiQC report. On request:

| Option | Publishes |
|---|---|
| `--save_reference` | `reference/`: the prepared reference files and indices |
| `--save_bam` | `star/` (STAR logs and splice-junction tables) and the duplicate-marked BAM with its index in `markduplicates/` |
| `--save_qc_files` | `fastqc/raw/`, `fastqc/trimmed/`, `fastp/`, `rseqc/`, `qualimap/`, `dupradar/`, the Picard metrics and samtools statistics (`markduplicates/samtools_stats/`) in `markduplicates/`, and the contaminant screen's `kraken2/` and `bracken/` |
| `--save_bigwig` | `bigwig/`; without this option the coverage tracks are not computed |

No `versions.yml` of a single process is published; the collated versions are in
`pipeline_info/`.

## MultiQC

- `multiqc/multiqc_report.html`: the QC report of the run, titled "MaGIC RNA-seq QC report",
  with the MaGIC logo (the knock-out logo in MultiQC's dark mode), the MaGIC icon as favicon and
  the MaGIC colours (`assets/multiqc_branding/`). `--multiqc_title` replaces the title and
  `--multiqc_logo` the logo, in both colour modes. The report shows no work-directory path and
  no AI buttons.
- `multiqc/multiqc_data/`: the parsed statistics, including `multiqc_data.json`, which
  `magic_summary.json` is built from.
- `multiqc/multiqc_plots/`: the report's plots as static images.

The report opens with a **Failed samples** section only when a sample was dropped (see
`failed_samples.tsv` below); with nothing dropped the section is absent. The General Statistics
table follows, then the sections in the order of the analysis:

1. Read quality and trimming: FastQC (raw), fastp, FastQC (trimmed).
2. Other genomes and rRNA, when they ran: BBTools (BBSplit), BBSplit reads kept, SortMeRNA.
3. Alignment and quantification: STAR, Samtools, Salmon.
4. Duplication: Picard (MarkDuplicates), dupRadar.
5. RNA-seq QC: RSeQC, QualiMap, Strandedness.
6. Contaminant screen: Kraken, Kraken screening.
7. Methods and tool citations: a methods paragraph (pipeline and Nextflow version, the command
   line), the tools and data sources this run used with their references, and how to cite
   magic/rnaseq. A tool or data source is listed only when the run's parameters use it (for
   example BBSplit only with `--run_bbsplit`, the Kraken2 tools only without `--skip_kraken`,
   DESeq2 and the enrichment packages only with differential expression, GSVA, WGCNA and STRING
   only when they run, the MSigDB collections only when the bundled gene sets are used).
   `CITATIONS.md` lists every reference with its source.
8. Software versions and the workflow summary (the run's parameters).

Subsections that repeat another section are left out: fastp's sequence quality, GC and N content
plots (FastQC shows them before and after trimming), the Samtools flagstat table in percent (the
table in counts stays), RSeQC's bam_stat table (Samtools holds the same counts) and MultiQC's
stock BBSplit statistics table (see below). Their parsed tables stay in `multiqc_data/`.

**General Statistics** shows these columns, in this order (read counts in millions):

| Column                 | Source                                                                    |
| ---------------------- | ------------------------------------------------------------------------- |
| Total reads            | FastQC on the raw reads; both mates of paired-end data, summed per sample |
| Reads after filtering  | fastp; both mates                                                         |
| % rRNA                 | Salmon assignments to rRNA genes (see below)                              |
| Aligned reads          | STAR, unique and multi-mapped; read pairs for paired-end data             |
| Uniquely aligned reads | STAR; read pairs for paired-end data                                      |
| % Aligned              | STAR's uniquely mapped percentage                                         |
| % Duplication          | Picard MarkDuplicates on the genome alignments                            |
| % PF reads             | fastp, reads passing its filters                                          |
| % Adapter              | fastp, adapter-trimmed reads                                              |
| GC content             | fastp, after filtering                                                    |
| % Mt rRNA              | Salmon assignments to mitochondrial rRNA genes (see below)                |
| Insert size            | Salmon's mean fragment length (paired-end samples)                        |
| Error rate             | Samtools stats                                                            |
| % Proper pairs         | Samtools stats                                                            |
| 5'-3' bias             | QualiMap RNA-seq                                                          |
| Top species, % library | Kraken2 or Bracken, as a share of the library (see below)                 |
| Top species            | Its name                                                                  |

Every other column MultiQC collects (FastQC's duplication and GC, Salmon's mapping rate and
strand bias, further Samtools, RSeQC and QualiMap figures, dupRadar's intercept, MultiQC's stock
Kraken and BBSplit columns, and so on) is hidden, not removed: "Configure columns" above the
table shows it. A column whose tool did not run, or found nothing (for example the top species
when no read was classified), is absent.

- **BBSplit** (`--run_bbsplit`): the three STAR columns are titled **Aligned reads (after
  BBSplit)**, **Uniquely aligned reads (after BBSplit)** and **% Aligned (after BBSplit)**, and
  are followed by **Reads kept by BBSplit**, **% Kept by BBSplit** (the reads BBSplit kept for the
  primary genome in percent of the reads it was given, the fastp output) and one **Assigned to
  `<genome>`** column per other genome of `--bbsplit_fasta_list`; the rest of the list follows
  from % Duplication. These counts are in STAR's unit, read pairs for paired-end data and reads
  for single-end data (BBSplit itself counts both mates; the pipeline halves its counts for
  paired-end samples). Reads kept include the reads that map equally well to the primary and
  another genome (`ambiguous2=all` writes them to both), so they are exactly what STAR receives;
  such reads also count for every other genome they map to, so the shares can add up to more
  than 100 %. Reads that map to none of the genomes are not kept either, as in nf-core/rnaseq:
  they are never aligned, and with `--kraken_input unmapped` never screened, so a contaminant
  that matches none of the genomes cannot show in the screen of a BBSplit run
  (`--kraken_input trimmed` screens the reads before BBSplit). MultiQC's stock BBSplit columns
  and statistics table (reads with both mates counted, and an ambiguous read counted for one
  genome only) are hidden and left out; the BBTools section still shows BBSplit's alignment
  plot, and the **BBSplit, reads kept** table after it gives reads in, reads kept, % kept and
  the reads and share per other genome.
- **How to read a BBSplit run:** STAR receives only the reads BBSplit kept, so **every figure
  from STAR onward is a share of the reads left after BBSplit**: the aligned and uniquely
  aligned reads, % Aligned, the Salmon, Picard, RSeQC and Qualimap figures, and, with
  `--kraken_input unmapped`, the screened reads and the library of the contaminant screen. A
  sample that lost most of its reads to another genome can therefore show a high % Aligned;
  % Kept by BBSplit and the read depth show the loss. With BBSplit the titles of the three STAR
  columns and of the share-of-library column end in "(after BBSplit)", and the Kraken
  section says so (a second MultiQC configuration, `assets/multiqc_config_bbsplit.yml`, that the
  pipeline adds only when BBSplit runs).

- **% rRNA and % Mt rRNA**: the share of Salmon's assigned reads that fall on transcripts of
  genes of type `rRNA` or `rRNA_pseudogene` (and, separately, `Mt_rRNA`), from the GTF attribute
  `gene_type` (GENCODE) or `gene_biotype` (Ensembl). Only reads that align to annotated rRNA genes
  are counted. **Limit on human annotations:** the human GENCODE annotation holds almost none of
  the 45S rDNA copies, so a human library can show about 0 % however much rRNA it contains; on
  mouse (GENCODE M39) the figure is informative. With no gene type in the GTF the columns are
  left out.
- **Insert size**: Salmon's mean fragment length (`frag_length_mean` in
  `aux_info/meta_info.json`), shown for paired-end samples only.
- **Top species, % library**: the most abundant screened taxon as a share of the whole library
  (see the contaminant screen below); MultiQC's stock Kraken columns, which are shares of the
  screened reads, are hidden.

## Pipeline information

- `pipeline_info/execution_report_<time>.html`, `execution_timeline_<time>.html`,
  `execution_trace_<time>.txt`, `pipeline_dag_<time>.html`: Nextflow's reports.
- `pipeline_info/params_<time>.json`: the parameters of the run that have a value; a parameter
  that is not set is left out.
- `pipeline_info/software_versions.yml` (and the identical copy MultiQC reads,
  `rnaseq_software_mqc_versions.yml`): the versions of every tool, collected from the `versions`
  topic. `SUMMARY_JSON` is absent from it by design: it runs after MultiQC, and a process
  downstream of MultiQC must not emit on the topic, because MultiQC waits for the topic to close.
- `pipeline_info/strandedness_summary.tsv`: columns `sample, declared, resolved, forward_pct,
  reverse_pct, status`, one row per sample sorted by sample ID. `status` is `declared` (taken
  from the samplesheet), `inferred` (resolved from a Salmon run on a subsample for an `auto`
  sample) or `undetermined` (treated as unstranded); the two percentages are filled for inferred
  samples (two decimals) and `NA` otherwise.
- `pipeline_info/failed_samples.tsv`: columns `sample, stage, reason`. `stage` is `trimming` (no
  reads left after fastp) or `filtering` (none left after BBSplit or SortMeRNA); `reason` is
  `no_reads`. The file holds only its header when nothing was dropped. A sample dropped at stage
  `filtering` still has its trimmed reads, so it is still screened when `--kraken_input trimmed`.
- `pipeline_info/magic_summary.json`: the run summary, described below.
- `pipeline_info/magic_kernels.json`: the kernels file of this release, a copy of
  `assets/magic_kernels.json` written in every run. It names the pipeline version, the images
  the stage notebooks are rendered in (`magic-r-de` and `magic-r-enrich`, with their versions),
  the image that assembles the report (`magic-quarto-assemble`) and the image of each notebook;
  MaGIC-Workbench reads it to open the notebooks of the run on kernels of the same images (see
  [Notebooks](#notebooks)).

## primary/

- `salmon/<sample>/`: Salmon's quantification directory per sample (`quant.sf`,
  `quant.genes.sf`, `aux_info/`, `libParams/`, `lib_format_counts.json`, `cmd_info.json`,
  `logs/`). The directory name is the sample ID.
- `salmon.merged.gene_counts.tsv`, `salmon.merged.gene_tpm.tsv`,
  `salmon.merged.gene_lengths.tsv`, `salmon.merged.gene_counts_scaled.tsv`,
  `salmon.merged.gene_counts_length_scaled.tsv`: gene-level tables from tximport, columns
  `gene_id`, `gene_name`, then the samples that reached quantification in sorted order (a dropped
  sample has no column). The scaled tables follow nf-core/rnaseq.
- `salmon.merged.transcript_counts.tsv`, `salmon.merged.transcript_tpm.tsv`: transcript-level
  tables, columns `tx`, `gene_id`, then the samples.
- `salmon.merged.txi.rds`: the tximport object (R), the input of DESeq2.
- `tx2gene.tsv`: the transcript-to-gene table derived from the GTF, header
  `transcript_id, gene_id, gene_name`.

These files are written in every run, QC-only runs included.

## secondary/

Present only when differential expression ran (`--metadata` and `--contrasts`).

### Bundles

Every downstream module writes one bundle directory, `<analysis_id>.<module>`, published under
that name with its `manifest.json`:

| Directory | Module | Content |
|---|---|---|
| `<analysis_id>.deseq2/` | DESeq2 | `manifest.json`, `tables/` (per-contrast results `<analysis_id>.<contrast>.deseq2.results.tsv`, normalized counts, VST, batch-corrected VST with `--batch_col`, size factors, sample metadata, resolved contrasts, DE summary, and `<analysis_id>.samples_removed.tsv` only when samples were removed), `<analysis_id>.dds.rds` |
| `<analysis_id>.de_plots/` | DE plots | `manifest.json`; at the top the whole-analysis figures (PCA, PCA of the batch-corrected VST with `--batch_col`, sample distances, Venn and UpSet across contrasts), the PCA coordinate tables `<analysis_id>.pca.scores.tsv` (sample coordinates on the first 10 components) and `<analysis_id>.pca.variance.tsv` (variance explained per component), with `--batch_col` also `<analysis_id>.pca_batch_corrected.scores.tsv` and `.variance.tsv` (the same computation as the PCA figures; the report draws its interactive PCA from them), and `<analysis_id>.requested_genes.tsv` when genes were requested; one folder `<contrast_id>/` per tested contrast with its volcano plot, top-DEG heatmap and gene-expression pages (box-and-whisker plots per group with every sample as a point) of the top and the requested genes. Every figure as PNG and PDF; the PCA figures outline each group of samples |
| `<analysis_id>.pathway/` | pathway enrichment | `manifest.json`; one folder per gene-set database, `<db>/tables/` (GSEA and ORA table per contrast, `<analysis_id>.<contrast_id>.<db>.{gsea,ora}.tsv`; the ranking GSEA was given, `<analysis_id>.<contrast_id>.<db>.gsea_ranking.tsv`, and, when the contrast has a significant GSEA set in the database, the genes of each set of the GSEA dot plot, `<analysis_id>.<contrast_id>.<db>.gsea_members.tsv`) and `<db>/plots/` (dot plots and GSEA curves, only when a contrast has an enriched set); a database without any GSEA or ORA row has no folder |
| `<analysis_id>.gsva/`, `<analysis_id>.wgcna/`, `<analysis_id>.string_ppi/` | optional modules | `manifest.json` and their tables and plots |

A real tree, from a test run with two tested contrasts and the GMT database `custom` (no
enriched set, so no `custom/plots/` and no members table; `<analysis_id>` is `magic_rnaseq`;
the frozen results and the theme folder are shortened):

```text
secondary/magic_rnaseq.de_plots/RAP1_IAA_30M_vs_WT/magic_rnaseq.RAP1_IAA_30M_vs_WT.gene_expression.top.p1.pdf
secondary/magic_rnaseq.de_plots/RAP1_IAA_30M_vs_WT/magic_rnaseq.RAP1_IAA_30M_vs_WT.gene_expression.top.p1.png
secondary/magic_rnaseq.de_plots/RAP1_IAA_30M_vs_WT/magic_rnaseq.RAP1_IAA_30M_vs_WT.top_deg_heatmap.pdf
secondary/magic_rnaseq.de_plots/RAP1_IAA_30M_vs_WT/magic_rnaseq.RAP1_IAA_30M_vs_WT.top_deg_heatmap.png
secondary/magic_rnaseq.de_plots/RAP1_IAA_30M_vs_WT/magic_rnaseq.RAP1_IAA_30M_vs_WT.volcano.pdf
secondary/magic_rnaseq.de_plots/RAP1_IAA_30M_vs_WT/magic_rnaseq.RAP1_IAA_30M_vs_WT.volcano.png
secondary/magic_rnaseq.de_plots/RAP1_UNINDUCED_vs_WT/magic_rnaseq.RAP1_UNINDUCED_vs_WT.gene_expression.top.p1.pdf
secondary/magic_rnaseq.de_plots/RAP1_UNINDUCED_vs_WT/magic_rnaseq.RAP1_UNINDUCED_vs_WT.gene_expression.top.p1.png
secondary/magic_rnaseq.de_plots/RAP1_UNINDUCED_vs_WT/magic_rnaseq.RAP1_UNINDUCED_vs_WT.top_deg_heatmap.pdf
secondary/magic_rnaseq.de_plots/RAP1_UNINDUCED_vs_WT/magic_rnaseq.RAP1_UNINDUCED_vs_WT.top_deg_heatmap.png
secondary/magic_rnaseq.de_plots/RAP1_UNINDUCED_vs_WT/magic_rnaseq.RAP1_UNINDUCED_vs_WT.volcano.pdf
secondary/magic_rnaseq.de_plots/RAP1_UNINDUCED_vs_WT/magic_rnaseq.RAP1_UNINDUCED_vs_WT.volcano.png
secondary/magic_rnaseq.de_plots/magic_rnaseq.pca.pdf
secondary/magic_rnaseq.de_plots/magic_rnaseq.pca.png
secondary/magic_rnaseq.de_plots/magic_rnaseq.pca.scores.tsv
secondary/magic_rnaseq.de_plots/magic_rnaseq.pca.variance.tsv
secondary/magic_rnaseq.de_plots/magic_rnaseq.sample_distance.pdf
secondary/magic_rnaseq.de_plots/magic_rnaseq.sample_distance.png
secondary/magic_rnaseq.de_plots/magic_rnaseq.upset.pdf
secondary/magic_rnaseq.de_plots/magic_rnaseq.upset.png
secondary/magic_rnaseq.de_plots/magic_rnaseq.venn.pdf
secondary/magic_rnaseq.de_plots/magic_rnaseq.venn.png
secondary/magic_rnaseq.de_plots/manifest.json
secondary/magic_rnaseq.deseq2/magic_rnaseq.dds.rds
secondary/magic_rnaseq.deseq2/manifest.json
secondary/magic_rnaseq.deseq2/tables/magic_rnaseq.RAP1_IAA_30M_vs_WT.deseq2.results.tsv
secondary/magic_rnaseq.deseq2/tables/magic_rnaseq.RAP1_UNINDUCED_vs_WT.deseq2.results.tsv
secondary/magic_rnaseq.deseq2/tables/magic_rnaseq.contrasts.resolved.tsv
secondary/magic_rnaseq.deseq2/tables/magic_rnaseq.de_summary.tsv
secondary/magic_rnaseq.deseq2/tables/magic_rnaseq.normalized_counts.tsv
secondary/magic_rnaseq.deseq2/tables/magic_rnaseq.sample_metadata.tsv
secondary/magic_rnaseq.deseq2/tables/magic_rnaseq.size_factors.tsv
secondary/magic_rnaseq.deseq2/tables/magic_rnaseq.vst.tsv
secondary/magic_rnaseq.pathway/custom/tables/magic_rnaseq.RAP1_IAA_30M_vs_WT.custom.gsea.tsv
secondary/magic_rnaseq.pathway/custom/tables/magic_rnaseq.RAP1_IAA_30M_vs_WT.custom.gsea_ranking.tsv
secondary/magic_rnaseq.pathway/custom/tables/magic_rnaseq.RAP1_IAA_30M_vs_WT.custom.ora.tsv
secondary/magic_rnaseq.pathway/custom/tables/magic_rnaseq.RAP1_UNINDUCED_vs_WT.custom.gsea.tsv
secondary/magic_rnaseq.pathway/custom/tables/magic_rnaseq.RAP1_UNINDUCED_vs_WT.custom.gsea_ranking.tsv
secondary/magic_rnaseq.pathway/custom/tables/magic_rnaseq.RAP1_UNINDUCED_vs_WT.custom.ora.tsv
secondary/magic_rnaseq.pathway/manifest.json
secondary/notebooks/00_summary.params.yml
secondary/notebooks/00_summary.qmd
secondary/notebooks/10_exploratory.params.yml
secondary/notebooks/10_exploratory.qmd
secondary/notebooks/20_differential_expression.params.yml
secondary/notebooks/20_differential_expression.qmd
secondary/notebooks/30_pathway.params.yml
secondary/notebooks/30_pathway.qmd
secondary/notebooks/_quarto.yml
secondary/notebooks/index.qmd
secondary/notebooks/jupytext.toml
secondary/notebooks/magic_conventions.yml
secondary/notebooks/magic_de_plots.R
secondary/notebooks/magic_notebook.R
secondary/notebooks/magic_pathway_plots.R
secondary/report/00_summary.html
secondary/report/10_exploratory.html
secondary/report/20_differential_expression.html
secondary/report/30_pathway.html
secondary/report/index.html
secondary/notebooks/_freeze/<stage>/...        (one folder per rendered stage)
secondary/notebooks/_magic_theme/...
```

A DEG is a gene with `padj < --de_alpha` (default 0.05) and a non-zero (unshrunk) log2 fold
change, up or down by its sign; `--de_lfc` (default 0, no cut-off) adds `|log2FC| >= --de_lfc`.
The DEG counts of the DE summary and `magic_summary.json`, the volcano plot, the STRING network
and the ORA lists all use this rule.

File names inside a bundle keep the `<analysis_id>.` prefix. `manifest.json` (schema version
`1.0`) records the module, its `status` (`ok`; `empty`: ran, nothing to report; `skipped`: a
guard was not met, such as WGCNA with fewer than `--wgcna_min_samples` samples), a
`status_reason`, the parameters used (among them the module's random seed, `seed`, 42), every
artifact (`id`, `type`, `format`, `path` relative to the bundle, `section`, `kind`,
`contrast_id`, `title`, `caption`), metrics (for DESeq2 the tested, up and down counts per
contrast and the replicate correlation per group) and the warnings, as `code` or `code:<id>`
strings.

`<analysis_id>.deseq2/tables/<analysis_id>.samples_removed.tsv` (one column, `sample`) lists the
metadata samples that had no expression data because they were dropped earlier in the run.

`<analysis_id>.de_plots/<analysis_id>.requested_genes.tsv` (with `--genes_of_interest`) has the
columns `requested`, `gene_id`, `gene_name`, `status` (`found` / `not_found` in the VST matrix),
`expression_status` and `max_count` (the largest rounded count of the gene over the samples).
`expression_status` is `expressed` (the gene was tested: it passed the DESeq2 expression
filter), `low_expression` (in the annotation and the count matrix, but below the filter) or
`not_in_annotation`.

### Report

`report/` is the report of the run: open `index.html`. Every page is one self-contained HTML file
(every image, table, script and font embedded; it opens without a network connection, also when
copied on its own), with the MaGIC logo and typeface, a light and a dark theme (it follows the
reader's system setting at first and has a toggle), a navigation bar to the other pages and a
site map in the footer. Figures are interactive (plotly) with the static figure folded under
them, or static images on a light card; tables are interactive (sorting, search), at most the
first 1000 rows (200 for enrichment tables); the full tables are in the bundles. Each page draws
its figures from the bundles' files, and the code of every output is folded above it.

| Page | File | Shows | Rendered when |
|---|---|---|---|
| Run summary | `index.html`, `00_summary.html` | the warnings (below), an introduction, the DE summary per contrast, the analysis modules with their status (a row opens the module's parameters and warnings), the values fixed by the run (among them the seed), the presentation settings, and every file of the bundles | any bundle exists |
| Exploratory analysis | `10_exploratory.html` | an interactive PCA (group outlines, sample labels, with `--batch_col` the VST or the batch-corrected VST), the sample-distance heatmap, the expression tables and the requested genes with their expression status | DESeq2 and DE plots bundles exist |
| Differential expression | `20_differential_expression.html` | per contrast (pills, a drop-down list above six) the volcano plot, the results table, the top-DEG heatmap and the box plots of the top and the requested genes; across contrasts the Venn or UpSet plot and the summary tables. A contrast that was not tested keeps its entry, with the reason | DESeq2 and DE plots bundles exist |
| Pathway enrichment | `30_pathway.html` | per contrast and gene-set database ("Pathways database") GSEA and ORA, each with its dot plot and table, and the GSEA running-enrichment curves of the most significant sets | DESeq2 and pathway bundles exist |
| GSVA | `40_gsva.html` | per database the heatmap and the table of the gene-set scores | DESeq2 and GSVA bundles exist (`--run_gsva`) |
| WGCNA | `50_wgcna.html` | the module-trait heatmap, and folded below it the network construction (summary table, soft-threshold figure and table) and the module tables | DESeq2 and WGCNA bundles exist (`--run_wgcna`) |
| STRING | `60_string_ppi.html` | per contrast the protein interaction network of the top DEGs and its tables | DESeq2 and STRING bundles exist (`--run_string_ppi`) |

Every page ends with the files of the bundles it read and a section for extending the
analysis. A bundle whose module ended `empty` or `skipped` still gives its page, with a note
giving the status and its reason. The contrast chosen on one page is carried to the others through the
links between them.

Every page reads the conventions file `notebooks/magic_conventions.yml`: the DEG rule, the
colours, the limits of tables and figures (rows per table, background genes of the interactive
volcano, gene sets per GSEA curve figure, resolution) and the shared wording. The values fixed by
the run (alpha, fold-change threshold, shrinkage, seed and others) are not in it: each page reads
them from the bundles' manifests. The run summary lists both.

The warning boxes of the run summary come first, one per condition, in this order:

- **Samples removed** (`samples_missing_from_matrix`): names the dropped samples.
- **Design could not be fitted** (`design_unfittable_after_drop`): the size factors and VST
  were computed under `~ 1`.
- **Contrasts not tested: too few replicates** (`contrast_skipped_low_replicates`) and
  **design could not be fitted** (`contrast_skipped_unfittable_design`): name the contrasts;
  when no contrast could be tested the box says so.
- **Low replication** (`low_replication`): contrasts tested with fewer than 3 samples in a
  group; fold changes and p-values are imprecise.
- **Size factors computed with the poscounts method** (`size_factors_poscounts_fallback`): every
  gene had a zero count in at least one sample, so the median-of-ratios size factors could not be
  computed and `poscounts` was used for every fit (`--de_sf_type`). Expected for sparse counts;
  on bulk RNA-seq it usually means that a sample has very few reads.
- **Dispersion trend could not be fitted** (`dispersion_fit_fallback`): gene-wise dispersions
  were used without trend shrinkage, so p-values are unreliable and typically anti-conservative
  (too many genes look significant).
- **Expression values are not variance-stabilised** (`vst_log2_fallback`): `log2(normalized +
  1)` was used, so PCA and heatmaps over-weight noisy low-count genes.

The two small-matrix fallbacks should not occur on a real transcriptome. The same eight
conditions are printed to the console as `DE warning: <warning>` lines.

### Notebooks

`notebooks/` holds what the report was rendered from, in the layout it was rendered in, so the
paths in it are valid in the published tree:

- `<stage>.qmd`: the notebook of each page (`00_summary`, `10_exploratory`, ...), as shipped in
  `assets/notebooks/`;
- `<stage>.params.yml`: its parameters, among them the relative paths of the bundles it reads
  (`../<analysis_id>.deseq2`, ...);
- `_freeze/<stage>/`: its frozen results, from which the report was assembled;
- `magic_conventions.yml`, `magic_notebook.R` and the figure code of the modules that ran
  (`magic_de_plots.R`, `magic_pathway_plots.R`, ...), which the notebooks read;
- `_quarto.yml`, `index.qmd`, `jupytext.toml` and `_magic_theme/` (the report theme and the
  script that rebuilds the report).

The notebooks can be opened after the run in JupyterLab on a kernel of the image they were
rendered in (`pipeline_info/magic_kernels.json` names the images of the release and the
notebook of each), run, extended in their last section, rendered again and the report rebuilt.
How to do this on a cluster is described in
[MaGIC-Workbench](https://github.com/MaGIC-Analytics/MaGIC-Workbench).

## Contaminant screen

Published whenever the screen ran (not with `--skip_kraken`):

- `krona/<sample>.krona.html`: an interactive Krona plot of the sample's Kraken2 report
  (converted with KrakenTools' `kreport2krona`, rendered with `ktImportText`). A sample without
  classified reads gets a plot with only "Unclassified".
- `krona/kraken2_krona.html`: one Krona plot holding every screened sample as a dataset, in
  sample-ID order (choose the sample in the plot's dataset list).

The Krona plots do not draw the reads Kraken2 classified only at `root` or at "cellular
organisms": KrakenTools' converter keeps the standard ranks only. A plot's total can therefore be
a few percent below the reads screened (0.9 % to 5.4 % in a mouse run); the unclassified wedge is
there. MultiQC and `magic_summary.json` are not affected: they read the Kraken2 and Bracken
reports themselves.

With `--save_qc_files` also:

- `kraken2/<sample>.kraken2.report.txt`: the Kraken2 report of every screened sample.
- `bracken/<sample>.tsv`, `bracken/<sample>.kraken2.report_bracken.txt`: Bracken's abundance
  re-estimate at `--bracken_level`, only for samples where Kraken2 classified reads at that
  rank.

The Kraken section, the screening table and the screening columns of the General Statistics are
in the MultiQC report in every case.

How to read the figures: the screen runs on the reads STAR did not align (`--kraken_input
unmapped`, the default) or on a subsample of the trimmed reads (`trimmed`). The MultiQC Kraken
section shows shares of the **screened** reads, and for samples where Bracken ran, shares of the
classified screened reads only. The **Kraken screening table** (its own MultiQC section) and the
General Statistics give the top taxa also as a **share of the library**: `pct_library =
pct_screened x screened pool / library reads`. For `unmapped` the pool is the number of reads
screened (every read in STAR's unmapped output is screened; that output also holds pairs with
one mate aligned, so STAR's input minus its uniquely and multi-mapped reads would be slightly
too small), and the library is all reads entering STAR, so `pct_library` is the taxon's reads
over STAR's input; with BBSplit that input is what BBSplit kept, and the titles say "after
BBSplit". For `trimmed` both are the reads fastp kept (so the two shares are equal; the
subsample is taken before BBSplit). The unclassified share always comes from the Kraken2
report, also when Bracken ran.

## magic_summary.json

A sanitized summary for downstream tools. Its contract is `assets/summary.schema.json`; every
object is closed and every key always present.

- Top level: `schema_version` (`"1.0"`), `pipeline` (`magic-rnaseq`), `pipeline_version`,
  `analysis_id`, `sample_count`, `qc`, `samples`, `de`, `optional_modules`, `omitted`.
- `qc`: `n_pass`, `n_warn`, `n_fail`, `n_na` (summing to `sample_count`), `n_dropped`, and
  `thresholds` with the six threshold values of the run.
- `samples[]`: `id`, `pipeline_status` (`ok` or `dropped_no_reads`), `qc_status` (the worst flag),
  `flags` (`alignment`, `read_depth`: `pass`, `warn`, `fail` or `na`), `uniquely_mapped_pct`,
  `aligned_reads` (STAR uniquely mapped plus multi-mapped reads; read pairs for paired-end data),
  `duplication_pct` (Picard), `bbsplit` and `kraken`.
  - `bbsplit`: `status` (`ok` when the sample has BBSplit figures, `no_data` when BBSplit ran
    but no figures were found for the sample, e.g. a sample dropped at trimming, `not_run` when
    BBSplit did not run in this run), `unit` (`pairs` for paired-end samples, `reads` for
    single-end samples: all counts of the block are in this unit, the unit of `aligned_reads`),
    `reads_in` (the reads given to BBSplit), `reads_kept` (kept for the primary genome,
    ambiguous reads included: what STAR receives), `pct_kept` (`reads_kept / reads_in x 100`),
    `reads_ambiguous` (the kept reads that BBSplit also wrote to another genome; part of
    `reads_kept`), `reads_other_only` (reads written only to other genomes: removed),
    `reads_unassigned` (reads that mapped to no genome: dropped) with `pct_unassigned` (share of
    `reads_in`), and `other_genomes[]` (at most 20, in the index's order) of `name`,
    `reads_assigned` (ambiguous reads included) and `pct_assigned` (share of `reads_in`).
    Every read given to BBSplit is counted once in `reads_kept`, `reads_other_only` or
    `reads_unassigned`, so `reads_in = reads_kept + reads_other_only + reads_unassigned` holds
    exactly for any number of genomes. The per-genome `reads_assigned` overlap (an ambiguous read
    counts for every genome it maps to), so `reads_in - reads_kept - sum(reads_assigned)` is not
    the dropped count; `reads_unassigned` is. These counts come from BBSplit's refstats file and
    log: `reads_ambiguous` is the primary genome's `ambiguousReads`; BBSplit adds every read it
    assigns to the `assignedReads` of exactly one genome, so their sum minus `reads_kept` is
    `reads_other_only`, and "Reads Used" minus that sum is `reads_unassigned`. The BBSplit table
    in MultiQC shows the same four counts. Every other key is null or empty unless `status` is
    `ok`. With BBSplit, `aligned_reads`, `uniquely_mapped_pct` and
    the Kraken shares of the library are counted after BBSplit. No QC flag is derived from this
    block.
  - `kraken`: `status` (`ok`, `no_data` when the sample has no classified reads or no screen
    result, `not_run` when no screen ran), `reads_screened`, `unclassified_pct`, and at most 5
    `top_hits` of `name`, `rank`, `pct_screened`, `pct_library`. With BBSplit and
    `--kraken_input unmapped`, `pct_library` is a share of the reads BBSplit kept (counted after
    BBSplit).

  A dropped sample has `qc_status` `fail`, both flags `na`, null metrics, and still its Kraken
  and BBSplit blocks when it was screened or reached BBSplit.
- `de`: `status` (`ok`, `empty` or `not_run`), `status_reason` (when `empty`: the DESeq2 reason,
  `no_genes_pass_filter` or `no_contrasts_testable`, or `no_samples_quantified` when differential
  analysis was requested and no sample reached quantification; otherwise null), `contrasts[]` of tested contrasts (`contrast_id`, `n_up`, `n_down`, `alpha`,
  `lfc_threshold`, at most 5 `top_pathways` of `db`, `name`, `method`, `direction`, `nes`,
  `padj`), `skipped_contrasts`, `warnings` (`code` or `code:<id>`), and `replicate_correlation`
  (`min_spearman`, the lowest group value; `flag`; `groups[]` of `group`, `n`, `min_spearman`).
- `optional_modules`: `gsva`, `wgcna`, `string_ppi`, each `ok`, `empty`, `skipped` or `not_run`.
- `omitted`: counts of `sample_ids`, `contrast_ids` and `names_replaced` that failed the
  sanitization rules.

The summary is written in every run, also when no sample reached quantification: every
sample is then listed with `pipeline_status` `dropped_no_reads`, and with differential analysis
requested `de` is `empty` with `status_reason` `no_samples_quantified` (`secondary/` is not
written).

Sanitization: numbers are finite or null; IDs match `^[A-Za-z0-9_.-]{1,64}$`; taxon, gene-set
and genome names match `^[A-Za-z0-9 _.:()\[\]/+-]{1,120}$` and are otherwise replaced by `name_<n>`; the file
holds no file paths, metadata values, free text or timestamps.
