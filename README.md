# magic/rnaseq

## Introduction

**magic/rnaseq** is a lean bulk RNA-seq pipeline (Nextflow DSL2, built on nf-core components and
the MaGIC module library). It takes a samplesheet of FASTQ files (single- or paired-end, with
declared or inferred strandedness), quality-checks and trims the reads, aligns them with STAR,
quantifies them with Salmon in alignment mode, merges the per-sample results into gene and
transcript tables, and gathers the QC of every step into one MultiQC report. Given a sample
metadata table **and** an explicit contrasts table, it also runs DESeq2 differential expression,
plots, pathway enrichment, optional GSVA, WGCNA and STRING network modules, and renders a report
of stage notebooks that can be reopened in JupyterLab after the run. Every run ends with a
sanitized machine-readable summary, `magic_summary.json`.

![MaGIC-RNAseq metro map: read pre-processing, reference preparation, alignment, quantification, BAM QC, contaminant screen, differential analysis and reporting](docs/images/metro_map.svg)

The map's source is `assets/metro_map.mmd`; it is rendered with [nf-metro](https://seqeralabs.github.io/nf-metro/latest/)
3.3.0 from its BioContainers image (`quay.io/biocontainers/nf-metro:3.3.0--pyhdfd78af_0`) in the
`nyc-subway` theme with numbered sections (`assets/metro_map_nyc.yaml`, named in the map's
`%%metro theme:` line):

```bash
nf-metro render assets/metro_map.mmd --theme assets/metro_map_nyc.yaml -o docs/images/metro_map.svg
nf-metro render assets/metro_map.mmd --theme assets/metro_map_nyc.yaml -o docs/images/metro_map.png --mode light
```

`--theme assets/metro_map_magic.yaml` renders the same map in the MaGIC line colours on nf-metro's
default theme. Optional steps are drawn as open squares.

## What the pipeline does, in order

1. **Reference preparation**: decompresses the genome and GTF, derives the transcript FASTA and
   the gene BED, and builds the STAR index, the Salmon index (only when a sample has
   strandedness `auto`), the Kraken2 database and, on request, the BBSplit and SortMeRNA indices.
   Pre-built files are used when given.
2. **Read preprocessing**: merges the FASTQ files of one sample, runs FastQC on the raw reads,
   trims with fastp, runs FastQC on the trimmed reads, and optionally removes reads of other
   genomes (BBSplit, `--run_bbsplit`) and rRNA reads (SortMeRNA, `--run_sortmerna`). A sample
   with no reads left after trimming or filtering is dropped, listed in
   `pipeline_info/failed_samples.tsv`, and the run continues without it.
3. **Strandedness**: samples declared `auto` are classified from a Salmon run on a read
   subsample; `pipeline_info/strandedness_summary.tsv` records the declared and the resolved
   value of every sample.
4. **Alignment and quantification**: STAR two-pass alignment to the genome with a
   transcriptome BAM, then Salmon in alignment mode on that BAM, with the library type taken
   from the resolved strandedness.
5. **Quantification merge**: `custom/tx2gene` and tximport write nf-core/rnaseq's merged
   tables (`salmon.merged.*`) and the tximport object. This runs in every run.
6. **BAM QC**: coordinate sort, Picard duplicate marking (duplicates are flagged, never
   removed), samtools statistics, seven RSeQC tools, Qualimap and dupRadar; bigWig coverage
   tracks only with `--save_bigwig`.
7. **Contaminant screen**: Kraken2 and Bracken on the reads STAR did not align (default) or on
   a subsample of the trimmed reads, reported as shares of the library and as Krona plots.
8. **MultiQC**: one report with the QC of every step, the strandedness table, a "Failed
   samples" section when a sample was dropped, the screening table and, with BBSplit, what
   BBSplit kept (every figure from STAR onward is then counted after BBSplit).
9. **Differential expression** (only with `--metadata` and `--contrasts`): DESeq2, DE plots,
   pathway enrichment (GSEA and ORA) and the optional GSVA, WGCNA and STRING modules.
   Data-quality warnings of DESeq2 are also printed to the console as `DE warning: <code>`
   lines.
10. **Stage notebooks and report** (with differential expression): one notebook per report page,
    rendered in the image of the step it follows, then assembled into `secondary/report/`:
    the run summary, exploratory analysis, differential expression, pathway enrichment, and
    the GSVA, WGCNA and STRING pages when those modules ran.
11. **Summary**: `pipeline_info/magic_summary.json`, written after MultiQC from the MultiQC data,
    the analysis bundles and the dropped-sample table.

## Quick start

```bash
nextflow run MaGIC-Analytics/MaGIC-RNAseq \
   -r 1.1.0 \
   -profile docker \
   -c /path/to/magic-configs/nextflow.config \
   --genome GRCh38 \
   --input samplesheet.csv \
   --metadata metadata.csv \
   --contrasts contrasts.csv \
   --kraken_db /path/to/kraken2_db \
   --outdir results
```

Leave out `--metadata` and `--contrasts` for a QC and quantification run. Use `--skip_kraken`
when no Kraken2 database is available: `--kraken_db` is required otherwise.

`-r 1.1.0` runs this release; leave it out to run the latest commit of the default branch.

## Requirements and tested environments

- Nextflow 26.10.5 or later (`manifest.nextflowVersion` is `!>=26.10.5`: an older Nextflow
  stops at launch).
- The Nextflow plugin nf-schema 3.0.0 (`plugins` in `nextflow.config`). Nextflow downloads it at
  launch; on a launch host without network access, install it there beforehand.
- A container engine: every step runs in a container. Docker and Apptainer are the engines
  tested (below).
- Tested with 1.1.0: the complete test suite with Docker (Nextflow 26.10.5), and a full human
  dataset (12 samples, every optional module) with Docker on a workstation.
- Tested for 1.0.0, whose steps up to the quantification and the QC are those of 1.1.0 apart
  from the seed of two read subsamples: two full datasets, human and mouse (the second with
  BBSplit), both with Docker on a workstation and under Apptainer 1.5.5 with the SLURM executor
  (Nextflow 26.10.7, an institutional configuration profile); the results agreed. The
  pipeline's own `-profile apptainer` has not been run as such.

## Inputs

All IDs must be opaque and de-identified (for example `PRJ042_S01`); they become file names
and appear in the reports.

**Samplesheet (`--input`)**, columns `sample, fastq_1, fastq_2, strandedness`. Several rows of one
sample (lanes) are merged; an empty `fastq_2` makes the sample single-end; `strandedness` is
`auto`, `forward`, `reverse` or `unstranded`.

```csv
sample,fastq_1,fastq_2,strandedness
PRJ042_S01,PRJ042_S01_L001_R1.fastq.gz,PRJ042_S01_L001_R2.fastq.gz,auto
PRJ042_S02,PRJ042_S02_L001_R1.fastq.gz,,reverse
```

**Metadata (`--metadata`)**, columns `sample, condition` and any covariates. It must name exactly
the samplesheet's samples.

```csv
sample,condition,batch
PRJ042_S01,control,b1
PRJ042_S02,treated,b1
```

**Contrasts (`--contrasts`)**, columns `contrast_id, variable, reference, target, formula,
comparison` (the last two optional).

```csv
contrast_id,variable,reference,target,formula,comparison
treated_vs_control,condition,control,treated,,
```

Differential expression runs only when **both** `--metadata` and `--contrasts` are given.
Contrasts are never generated automatically, and every design variable is categorical (a batch
coded `1, 2, 3` is three groups); continuous covariates are not supported. Without the two
tables the run is a QC and quantification run: no DESeq2, no report, and
`magic_summary.json` records the differential expression as `not_run`.

A contrast whose reference or target group has fewer than `--de_min_replicates` samples (default
2) is skipped: it is named in a warning box of the report, in `de.skipped_contrasts` of the
summary, and in a `DE warning: contrast_skipped_low_replicates:<contrast>` console line. When
samples are dropped and a design can no longer be fitted, its contrasts are skipped
(`contrast_skipped_unfittable_design`) and the exploratory figures are computed under `~ 1`
(`design_unfittable_after_drop`). DESeq2 uses median-of-ratios size factors (`--de_sf_type
ratio`, the default); when every gene has a zero count in some sample they cannot be computed,
and the run falls back to `poscounts` with the warning `size_factors_poscounts_fallback`.

## References

References come from `--genome` with the genome definitions of `magic-configs` loaded through
`-c` (no HPC path lives in this repository), or from explicit `--fasta`, `--gtf` and the other
reference parameters, which win over the `--genome` entry. Every local reference path the run
uses is checked at start-up; a missing one stops the run with a message that names the
parameter and, for a value from the `--genome` entry, the genome key (URLs are left to
Nextflow). **Salmon indices must be built with
Salmon 2.x**: a Salmon 1.x index does not work with the Salmon 2.11.0 this pipeline uses.

## Optional modules and gene sets

GSVA (`--run_gsva`), WGCNA (`--run_wgcna`) and the STRING network (`--run_string_ppi`) are off by
default. `--pathway_dbs` and `--gsva_dbs` take any comma list of database keys (each
`^[a-z0-9_]{1,64}$`), including the `db_key`s of a custom gene-set directory
(`--pathway_geneset_db`); the seven bundled MSigDB keys are only the default, and `--gsva_dbs`
falls back to `--pathway_dbs`. With `--species other` there are no bundled gene sets or STRING
tables: pathway analysis needs `--pathway_gmt` or `--pathway_geneset_db`, GSVA runs only with one
of them, and STRING only with `--string_db_dir`; a requested module that cannot run is skipped
with a start-up warning and reported as `not_run`. ORA is run only for DEG lists with at least
`--pathway_ora_min_degs` (default 25) genes in a database's gene sets. A DEG is a gene with
`padj < --de_alpha` (default 0.05) and a non-zero fold change, up or down by its sign;
`--de_lfc` (default 0) adds a fold-change cut-off.

## Outputs

```text
<outdir>/
  multiqc/          MultiQC report and data
  pipeline_info/    execution reports, software versions, strandedness and failed-sample tables, magic_summary.json
  krona/            contaminant screen as Krona plots (one per screened sample and one combined)
  primary/          Salmon directories per sample, salmon.merged.* tables, salmon.merged.txi.rds, tx2gene.tsv
  secondary/        only with differential expression: the bundles <analysis_id>.deseq2/, .de_plots/,
                    .pathway/ (and .gsva/, .wgcna/, .string_ppi/ when enabled), notebooks/ and report/
```

Everything else stays in the work directory unless asked for with `--save_reference`,
`--save_bam`, `--save_qc_files` or `--save_bigwig`. In `secondary/`, the DE plots bundle has one
folder per contrast and the pathway bundle one folder per gene-set database; every bundle
carries a `manifest.json`. `pipeline_info/magic_kernels.json` names the images of this release.
See [docs/output.md](docs/output.md).

## Report and notebooks

With differential expression the report is `secondary/report/`: open `index.html`, the run
summary, and reach the other pages from the navigation bar. Each page is one self-contained HTML
file that opens without a network connection. The pages are:

| Page | What it shows |
|---|---|
| Run summary | warnings, an introduction, the DE summary, the analysis modules with their status, the conventions of the report |
| Exploratory analysis | PCA, sample similarity, the expression tables and the requested genes |
| Differential expression | per contrast the volcano plot, the results table and the top genes; the overlap across contrasts |
| Pathway enrichment | GSEA and ORA per contrast and gene-set database, with running-enrichment curves |
| GSVA | gene-set scores per sample (with `--run_gsva`) |
| WGCNA | co-expression modules and their relation to the sample traits (with `--run_wgcna`) |
| STRING | the protein interaction network of the top DEGs (with `--run_string_ppi`) |

A page is written when the bundles it reads exist; a module that ran without a result gets its
page with a note. `secondary/notebooks/` holds the notebook of every page with its parameters
and frozen results, so after the run each notebook can be opened in JupyterLab on a kernel of
the image it was rendered in, extended, rendered again and the report rebuilt. How to start
such a session on a cluster is described in
[MaGIC-Workbench](https://github.com/MaGIC-Analytics/MaGIC-Workbench); it reads
`pipeline_info/magic_kernels.json` of the run.

## Documentation

- [docs/usage.md](docs/usage.md): inputs, parameters in detail, QC thresholds, running.
- [docs/output.md](docs/output.md): every output directory and file, the report, the notebooks and the summary.
- [docs/parameters.md](docs/parameters.md): all parameters, generated from `nextflow_schema.json`.

## Tests

Nextflow, nf-test and nf-core are run through the `nfx` wrapper of magic-containers
(`containers/magic-devtools/nfx`, which runs them in the magic-devtools image); the commands
below assume a magic-containers checkout beside this repository:

```bash
NFX=../magic-containers/containers/magic-devtools/nfx
$NFX nf-test test tests/ --profile +docker       # pipeline tests (the + keeps the test profile)
$NFX nf-test test modules/local/ --profile +docker
$NFX nf-core pipelines lint
$NFX nextflow lint .
```

The test profile (`-profile test`) uses yeast chromosome I and five public samples from
`magic-testdata`.

## Credits

magic/rnaseq was originally written by the Molecular and Genomics Informatics Core (MaGIC).

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

magic/rnaseq has no DOI for version 1.1.0: cite it by name, version and repository. The tools and
data sources it uses, with their references, are listed in [CITATIONS.md](CITATIONS.md); the
"Methods and tool citations" section of each MultiQC report lists the ones that run used.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
