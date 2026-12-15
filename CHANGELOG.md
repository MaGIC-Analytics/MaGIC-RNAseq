# magic/rnaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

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
