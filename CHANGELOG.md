# magic/rnaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.1.0dev - [unreleased]

The single-page report is replaced by stage notebooks: one notebook per analysis step,
rendered in the image of that step and assembled into a report of self-contained pages, which
can be reopened as notebooks after the run. Everything upstream of the differential analysis
and `pipeline_info/magic_summary.json` are unchanged.

**What breaks when moving from 1.0.0:**

- The bundles under `secondary/` have the folder names they are written with,
  `<analysis_id>.<module>` (`magic_rnaseq.deseq2`, `magic_rnaseq.de_plots`,
  `magic_rnaseq.pathway`, `magic_rnaseq.gsva`, `magic_rnaseq.wgcna`, `magic_rnaseq.string_ppi`
  with the default `--analysis_id`), instead of `de/`, `plots/`, `pathway/`, `gsva/`, `wgcna/`
  and `string_ppi/`. The files inside them keep their names.
- `secondary/magic_rnaseq_report.html` is gone; the report is `secondary/report/` (open
  `index.html`).
- `--report_template` and `--publish_manifests` are removed. A run that still passes either
  stops at start-up with Nextflow's message for an undeclared parameter. Every bundle is
  published with its `manifest.json`.
- The PCA figures of the DE plots bundle outline each group of samples, so these PNG and PDF
  files differ from 1.0.0.
- The pathway bundle holds two more files per contrast and database in `<db>/tables/`:
  `<analysis_id>.<contrast_id>.<db>.gsea_ranking.tsv` (the ranking given to GSEA) and, when the
  contrast has a significant GSEA set there, `<analysis_id>.<contrast_id>.<db>.gsea_members.tsv`
  (the genes of each set of the GSEA dot plot). Every other table keeps its name and columns.
- Every random step has a defined seed of 42: the two read subsamples (strandedness check and
  contaminant screen on trimmed reads) used seed 1 and now use 42, so the strandedness fractions
  and the screen of a subsample differ from 1.0.0. The analysis modules record their seed (42)
  in their manifests; GSEA p-values, and the label placement and jitter of the figures, differ
  from 1.0.0. STAR keeps `--runRNGseed 0`.
- `pipeline_info/software_versions.yml` and its copy `rnaseq_software_mqc_versions.yml` keep
  a version that looks like a number as text: it is written in quotes (`r-knitr: '1.52'`) and
  keeps its trailing zeros, so a version such as `1.20` is no longer written as `1.2`. A script
  that reads these files with a YAML parser gets text for these versions, not a number. The
  MultiQC software versions table is unchanged.
- `pipeline_info/params_<time>.json` leaves out the parameters that have no value (in 1.0.0
  they were listed as `null`). A script that reads a parameter from this file must treat a
  missing key as "not set".

### `Added`

- Seven stage notebooks in `assets/notebooks/` (run summary, exploratory analysis,
  differential expression, pathway enrichment, GSVA, WGCNA, STRING), with the conventions file
  `magic_conventions.yml` and the helpers `magic_notebook.R` they share. Each is rendered by the
  `magic` module `quarto/stage` in the image of the step it follows (`magic-r-de` for the first
  three, `magic-r-enrich` for the others); a page is rendered when every bundle it reads exists,
  and a bundle whose module ended `empty` or `skipped` gives a page with a status note.
- `secondary/report/`, assembled by the `magic` module `quarto/assemble`: `index.html` (the run
  summary) and one page per rendered notebook, each self-contained (it opens without a network
  connection), with interactive figures and tables beside the static figures, light and dark
  themes, and a site map in the footer.
- `secondary/notebooks/`: the notebooks with their parameter files and frozen results, the
  shared files and the figure code of the analysis modules, so the notebooks can be reopened,
  run and re-rendered in JupyterLab on kernels of the same images (see MaGIC-Workbench).
- `assets/magic_kernels.json`, the images of this release for notebooks (tiers `magic-r-de` and
  `magic-r-enrich` 1.0.2, assembly image `magic-quarto-assemble` 1.0.0) and the tier of every
  notebook, copied unchanged to `pipeline_info/magic_kernels.json` in every run. CI validates it
  and checks that the images the pipeline runs agree with it.

### `Changed`

- Differential-expression steps in the images `magic-r-de` and `magic-r-enrich` 1.0.2 (a
  Jupyter kernel, Quarto and the interactive-widget packages added; every R, Bioconductor and
  numerical package as in 1.0.1). `magic` modules `tximport`, `deseq2`, `de/plots`, `pathway`,
  `gsva`, `wgcna`, `string/ppi` and the subworkflow `differential_analysis` updated; the figures
  of each module are drawn by a figure-code file that the stage notebooks source too; figure
  labels are placed without a time limit, so a figure is the same from run to run.
- Plugin nf-schema 3.0.0 (was 2.7.3) and the nf-core subworkflows `utils_nfschema_plugin`,
  `utils_nextflow_pipeline` and `utils_nfcore_pipeline` updated. Parameters, sample sheets and
  start-up messages are checked as before. The `--help` text has one more blank line at its
  start and end, and `--help input` lists the sample sheet columns in a different order.

### `Removed`

- `--report_template`, `--publish_manifests`, the `magic` module `quarto/report` and the local
  module `bundle_without_manifest`.

## v1.0.0 - [2026-12-15]

Initial release of magic/rnaseq, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Samplesheet, metadata and contrasts validated with nf-schema, and start-up checks that stop a
  run before any task starts: references resolved from `--genome` entries or explicit parameters
  (an explicit parameter wins), every used local reference path present, samplesheet and
  metadata naming the same samples, design columns and levels valid, the inputs of every
  requested toggle given. Boolean, integer and number parameters given as command-line text are
  converted to their type; a value that cannot be converted stops the run.
- Reference preparation: decompression, transcript FASTA and gene BED derived from the genome and
  GTF, STAR, Salmon 2.x (only when a sample has strandedness `auto`) and Kraken2 databases, and
  on request the BBSplit and SortMeRNA indices; pre-built files are used when given.
- Read preprocessing: merging of multi-run FASTQs, FastQC before and after fastp, optional BBSplit
  (`--run_bbsplit`) and SortMeRNA (`--run_sortmerna`), and a zero-read guard that drops a sample
  with no reads left, lists it in `pipeline_info/failed_samples.tsv` and lets the run continue.
- Strandedness inference for `auto` samples from Salmon on a read subsample, recorded with the
  declared value in `pipeline_info/strandedness_summary.tsv`.
- STAR two-pass alignment and Salmon quantification in alignment mode; % rRNA, % Mt rRNA and
  insert size for MultiQC (local module `salmon_qc`).
- Quantification merge in every run: `custom/tx2gene` and the `magic` module `tximport`, with
  nf-core/rnaseq's `salmon.merged.*` table names in `primary/`.
- BAM QC (Picard duplicate marking, samtools, seven RSeQC tools, Qualimap, dupRadar) and bigWig
  tracks with `--save_bigwig`.
- Kraken2 and Bracken contaminant screen on the reads STAR did not align (default) or on a
  subsample of the trimmed reads, reported as shares of the screened reads and of the library
  (local module `kraken_screen_table`; with `--kraken_input unmapped` the reads actually screened
  are the pool), and as Krona plots in `krona/` (`krakentools/kreport2krona`,
  `krona/ktimporttext`): one per screened sample and one combined.
- BBSplit figures in STAR's unit (local module `bbsplit_table`): % kept by BBSplit, reads kept
  and reads assigned per other genome in MultiQC's General Statistics and a `bbsplit` block per
  sample in `magic_summary.json`, with the read balance `reads_in = reads_kept +
  reads_other_only + reads_unassigned` (ambiguous and unassigned reads counted explicitly); with
  BBSplit the STAR and share-of-library titles say "after BBSplit".
- MultiQC report with MaGIC branding (title, logo for the light and the dark mode, favicon and
  colours, `assets/multiqc_branding/`; `--multiqc_logo` replaces the logo in both modes), the
  General Statistics columns in a fixed order for runs without and with BBSplit (every other
  column hidden, not removed; titles such as "Reads after filtering", "% Duplication" and
  "% PF reads"), the sections in the order of the analysis, a "Failed samples" section when a
  sample was dropped, repeated subsections left out, and no work-directory path or AI buttons.
- A "Methods and tool citations" section in the MultiQC report, before the software versions:
  the pipeline and Nextflow versions, the command line, and the references of the tools and
  data sources the run used (a step that the run's parameters switch off is not cited);
  `CITATIONS.md` lists every reference with its source.
- Differential expression through the `magic` subworkflow `differential_analysis` when both
  `--metadata` and `--contrasts` are given, published to `secondary/`: DESeq2; DE plots, with
  the whole-analysis figures at the top of `plots/` and one folder per contrast, PCA coordinate
  tables and requested genes with their expression status; pathway enrichment (GSEA and ORA)
  with one folder per database in `pathway/` and `--pathway_ora_min_degs` (default 25); optional
  GSVA, WGCNA and STRING modules; a DEG is `padj < --de_alpha` with any non-zero fold change,
  and `--de_lfc` (default 0) adds a fold-change cut-off; DESeq2 data-quality warnings printed as
  `DE warning:` console lines.
- Quarto report `secondary/magic_rnaseq_report.html` with MaGIC branding and light and dark
  themes: warnings, an introduction, an overview with the DE summary and the module table,
  exploratory analysis led by an interactive PCA, the requested genes, one synchronised contrast
  navigation for differential expression, pathway enrichment and STRING, Venn and UpSet plots
  of the DEG sets, and the GSVA and WGCNA results.
- `pipeline_info/magic_summary.json` from the local module `summary_json`, after MultiQC, in every
  run, also when no sample reached quantification (`de.status` `empty`, `status_reason`
  `no_samples_quantified`, when differential analysis was requested); format in
  `assets/summary.schema.json`.
- Publish switches `--save_reference`, `--save_bam`, `--save_qc_files` (among others `kraken2/`
  and `bracken/`) and `--save_bigwig`; `--publish_manifests false` publishes the bundles under
  `secondary/` without their `manifest.json` (local module `bundle_without_manifest`).
- Pipeline diagram in the metro-map style (`docs/images/metro_map.svg` and `.png`, source
  `assets/metro_map.mmd`, rendered with nf-metro), shown in the README and set as
  `manifest.diagram`.
