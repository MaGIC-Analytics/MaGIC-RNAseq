# magic/rnaseq: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v1.0.0dev - [unreleased<!-- TODO nf-core: replace with date on release -->]

Initial release of magic/rnaseq, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Reference preparation (STAR, Salmon 2.x, Kraken2, optional BBSplit and SortMeRNA indices).
- Read preprocessing: merging, FastQC, fastp, optional BBSplit and SortMeRNA, a zero-read guard
  that drops a sample and lists it in `pipeline_info/failed_samples.tsv`, and strandedness
  inference for `auto` samples.
- STAR alignment and Salmon quantification in alignment mode; % rRNA, % Mt rRNA and insert size
  for MultiQC.
- BAM QC (Picard, samtools, RSeQC, Qualimap, dupRadar), optional bigWig tracks, and the Kraken2
  and Bracken contaminant screen reported as shares of the library.
- MultiQC report with reordered General Statistics and a Failed samples section.
- Quantification merge in every run: `custom/tx2gene` and the `magic` module `tximport`, with
  nf-core/rnaseq's `salmon.merged.*` table names in `primary/`.
- Differential expression through the `magic` subworkflow `differential_analysis` (DESeq2, DE
  plots, pathway enrichment, optional GSVA, WGCNA and STRING, Quarto report) when both
  `--metadata` and `--contrasts` are given, published to `secondary/`; DESeq2 data-quality
  warnings printed as `DE warning:` console lines.
- `pipeline_info/magic_summary.json` from the local module `summary_json`, after MultiQC.
- Parameter `--pathway_ora_min_degs` (default 25): minimum DEG-list genes per database for ORA.
- Publish switches `--save_reference`, `--save_bam`, `--save_qc_files`, `--save_bigwig`.
- BBSplit figures in STAR's unit (local module `bbsplit_table`): % kept by BBSplit, reads kept
  and reads assigned per other genome in MultiQC's General Statistics and a `bbsplit` block per
  sample in `magic_summary.json`, with the read balance `reads_in = reads_kept +
  reads_other_only + reads_unassigned` (ambiguous and unassigned reads counted explicitly); with
  BBSplit the STAR and share-of-library titles say "after BBSplit".
- Krona plots of the contaminant screen in `krona/` (`krakentools/kreport2krona`,
  `krona/ktimporttext`): one per screened sample and one combined.
- `secondary/plots/`: the PCA coordinate tables (`<analysis_id>.pca.scores.tsv`,
  `.pca.variance.tsv`, and the batch-corrected pair with `--batch_col`), and the columns
  `expression_status` and `max_count` in `<analysis_id>.requested_genes.tsv`.

### `Changed`

- `kraken2/` and `bracken/` are published only with `--save_qc_files`.
- The Kraken share of the library uses the reads actually screened as the pool for
  `--kraken_input unmapped`.
- `magic_summary.json` is written also when no sample reached quantification (`de.status`
  `empty`, `status_reason` `no_samples_quantified`, when differential analysis was requested).
- MultiQC titles "Reads after filtering", "% Duplication" and "% PF reads".
- MultiQC report: MaGIC branding (title, logo for the light and the dark mode, favicon and
  colours, `assets/multiqc_branding/`), the General Statistics columns of the user's list in a
  fixed order for runs without and with BBSplit (every other column hidden, not removed), the
  sections in the order of the analysis, repeated subsections left out, and no work-directory
  path or AI buttons. `--multiqc_logo` replaces the logo in both colour modes.
- Quarto report (`magic` modules at 23beeff: `quarto/report`, `de/plots`, `differential_analysis`):
  MaGIC branding with light and dark themes; descriptive texts for every section; warnings, then
  an introduction; an overview with the DE summary above a clickable module table (check, warning
  sign, dash) with folded details; exploratory analysis led by an interactive PCA (VST or
  batch-corrected, labels on hover or all, group outlines), then the sample-distance heatmap and
  the expression tables under pills; the requested genes with an expression status; one
  synchronised contrast navigation for differential expression, pathway enrichment and STRING,
  with database pills; a Venn diagram for up to four DEG sets and an UpSet plot above; GSVA,
  WGCNA and further results.
- The name of the core is written MaGIC (Molecular and Genomics Informatics Core) in the docs,
  reports and metadata.
- `magic` components updated to magic-modules 91f238e: `secondary/plots/` holds the
  whole-analysis figures at the top and one folder per contrast; `secondary/pathway/` one folder
  per database with `tables/` and `plots/`; gene-expression plots are box-and-whisker plots.
- `--de_lfc` defaults to 0: a DEG is `padj < --de_alpha` with any non-zero fold change; a
  positive value adds a fold-change cut-off.
- New parameter `--publish_manifests` (default `true`): with `false` the bundles under
  `secondary/` are published without their `manifest.json` (local module
  `bundle_without_manifest`).

### `Fixed`

### `Dependencies`

### `Deprecated`
