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

### `Changed`

- `kraken2/` and `bracken/` are published only with `--save_qc_files`.
- The Kraken share of the library uses the reads actually screened as the pool for
  `--kraken_input unmapped`.
- `magic_summary.json` is written also when no sample reached quantification (`de.status`
  `empty`, `status_reason` `no_samples_quantified`, when differential analysis was requested).
- MultiQC titles "Reads after filtering", "% Duplication" and "% PF reads".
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
