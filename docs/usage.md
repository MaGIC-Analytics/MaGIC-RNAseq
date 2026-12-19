# magic/rnaseq: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

This page describes the inputs, the parameters that need explanation, and how to run the
pipeline. The full parameter list is in [parameters.md](parameters.md), generated from
`nextflow_schema.json`. Sample and project IDs must be opaque and de-identified (for example
`PRJ042_S01`).

> [!NOTE]
> The minimum Nextflow version and the environments the pipeline has been tested in are listed
> in the [README](../README.md#requirements-and-tested-environments).

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. It is a comma-separated (`.csv`) or tab-separated (`.tsv`) file with a header row.

```bash
--input '[path to samplesheet file]'
```

| Column | Rule | Use |
| --- | --- | --- |
| `sample` | required, matches `^[A-Za-z0-9_.-]{1,64}$` | sample ID (`meta.id`) |
| `fastq_1` | required, existing file (local path or URL), `.fastq.gz` or `.fq.gz` | read 1 |
| `fastq_2` | optional, same rule | read 2; its absence makes the sample single-end |
| `strandedness` | required, `auto`, `forward`, `reverse` or `unstranded` | `auto` infers the strandedness with Salmon on a read subsample |

Several rows with the same `sample` (for example several lanes) are merged before analysis. They must agree on `strandedness` and on single-end or paired-end layout.

```csv title="samplesheet.csv"
sample,fastq_1,fastq_2,strandedness
PRJ042_S01,PRJ042_S01_L001_R1.fastq.gz,PRJ042_S01_L001_R2.fastq.gz,auto
PRJ042_S01,PRJ042_S01_L002_R1.fastq.gz,PRJ042_S01_L002_R2.fastq.gz,auto
PRJ042_S02,PRJ042_S02_L001_R1.fastq.gz,,reverse
```

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

## Differential expression: metadata and contrasts

Differential expression (DESeq2, plots, pathway analysis and the report) runs only when **both** `--metadata` and `--contrasts` are given. Contrasts are never generated automatically: `--metadata` alone gives a QC and quantification run, and `--contrasts` without `--metadata` is an error.

### Metadata (`--metadata`)

| Column | Rule |
| --- | --- |
| `sample` | required, same pattern as the samplesheet, unique (a repeated sample ID stops the run, even when the rows are identical); the metadata must name exactly the samplesheet's samples |
| `condition` | required |
| any further column | allowed (covariates such as `batch` or `donor`) |

Column names must match `^[A-Za-z][A-Za-z0-9_]*$`. Values in columns used by a design (a contrast's `variable`, a name in its `formula`, or `--batch_col`) must match `^[A-Za-z0-9_.-]+$`.

Every design variable is treated as a categorical factor, whatever its values look like: a batch coded `1`, `2`, `3` is three groups, not a numeric slope. Continuous covariates are not supported in this version.

### Contrasts (`--contrasts`)

| Column | Required | Meaning |
| --- | --- | --- |
| `contrast_id` | yes | unique, `^[A-Za-z0-9_.-]{1,64}$` |
| `variable` | yes | metadata column being compared |
| `reference` | yes | reference level |
| `target` | yes | target level; log2 fold change is target over reference |
| `formula` | no | full design override; must start with `~` and contain only metadata column names, spaces and `~ + * :`. Every word must be a metadata column, so numeric terms such as `~ 0 + condition` are rejected |
| `comparison` | no | a `resultsNames()` coefficient or a limma-style contrast string, used instead of `variable/reference/target` (for interaction terms); only coefficient or model-matrix column names, numbers, spaces and `+ - * / ( )`. Requires `formula` |

Without `formula`, the design is `~ <variable>`, or `~ <batch_col> + <variable>` with `--batch_col`. `reference` and `target` must be levels of the `variable` column.

```csv title="contrasts.csv"
contrast_id,variable,reference,target,formula,comparison
treated_vs_control,condition,control,treated,,
```

A contrast with a `formula` and a `comparison` instead of `variable/reference/target` (an
interaction term, for example):

```csv
contrast_id,variable,reference,target,formula,comparison
interaction,condition,control,treated,~ batch + condition + batch:condition,batchb2.conditiontreated
```

### Batch column (`--batch_col`)

`--batch_col <column>` adds a metadata column to the default design (`~ <batch_col> +
<variable>`) of every contrast without a `formula`, and DESeq2 then also writes a
batch-corrected VST matrix (limma `removeBatchEffect`) that the plots use for a second PCA. The
column is a categorical factor. If it is confounded with a contrast's variable, the correction is
skipped with a warning.

### Genes of interest (`--genes_of_interest`)

Either a comma-separated list (`--genes_of_interest 'GENE1,GENE2'`) or the path of a file with one
gene per line. Each entry is matched against `gene_id`, the unversioned `gene_id` and
`gene_name`; every match is plotted per tested contrast, and an entry that matches nothing in
the VST matrix is listed as `not_found` in the plots bundle (warning
`requested_genes_not_found:<n>`). The table and the report also give each entry an expression
status: `expressed` (tested), `low_expression` (in the count matrix, below the DESeq2 expression
filter) or `not_in_annotation`.

### Minimum replicates (`--de_min_replicates`)

A contrast is tested only when its reference and target groups each have at least
`--de_min_replicates` samples (default 2). Otherwise it is skipped: no results table,
`resolved_as = skipped` in the resolved contrasts table, the warning
`contrast_skipped_low_replicates:<contrast>` in the `deseq2` manifest, a warning box in the
report, `de.skipped_contrasts` in `magic_summary.json`, and a console line. A tested contrast with
a group of fewer than 3 samples gets `low_replication:<contrast>`. Rows that use `comparison` are
not group-checked. If no contrast can be tested, DESeq2 ends `empty` with the reason
`no_contrasts_testable`; the exploratory plots are still drawn.

### Size factors (`--de_sf_type`)

`--de_sf_type ratio` (the default) uses DESeq2's median-of-ratios size factors, the standard for
bulk RNA-seq. They cannot be computed when every gene that passes the filter has a zero count in
at least one sample (sparse counts, such as pseudobulk from single-cell or spatial data). The
pipeline then falls back automatically to `poscounts` (geometric means over each gene's positive
counts) for every fit, the normalized counts and the VST, and reports the warning
`size_factors_poscounts_fallback` in the `deseq2` manifest, a warning box in the report,
`de.warnings` in `magic_summary.json` and a console line. On bulk RNA-seq the fallback usually
means that a sample has very few reads. `--de_sf_type poscounts` uses `poscounts` always, without
a warning. The `deseq2` manifest records the requested type (`params.sf_type`) and the type used
(`metrics.sf_type_used`).

### Dropped samples

A sample with no reads left after fastp (stage `trimming`) or after BBSplit / SortMeRNA (stage
`filtering`) is dropped, listed in `pipeline_info/failed_samples.tsv` and in a "Failed samples"
section at the top of the MultiQC report, and the run continues. Its metadata row is removed
from the DESeq2 analysis (warning `samples_missing_from_matrix:<n>`, the table
`<analysis_id>.deseq2/tables/<analysis_id>.samples_removed.tsv`, and a report box naming the samples). If a whole
group is lost, or the design can no longer be fitted, the contrasts of that design are skipped
(`contrast_skipped_unfittable_design`) and size factors, normalized counts and the VST are
computed under `~ 1` (`design_unfittable_after_drop`), so the exploratory figures are still drawn.

### Console warnings

After the differential analysis the pipeline prints one line `DE warning: <warning>` for each
warning of the `deseq2` manifest whose code is `samples_missing_from_matrix`,
`contrast_skipped_low_replicates`, `contrast_skipped_unfittable_design`,
`design_unfittable_after_drop`, `low_replication`, `size_factors_poscounts_fallback`,
`dispersion_fit_fallback` or `vst_log2_fallback`, in manifest order, for example
`DE warning: low_replication:treated_vs_control`. The same conditions have warning boxes in the
report. Other codes are recorded in the manifest only.

## Species, gene sets and optional modules

`--species` is `human`, `mouse` or `other` (or comes from the `--genome` entry) and is required
when differential expression runs. Human and mouse use the MSigDB gene sets and STRING tables
bundled in the images. For `other` nothing is bundled: pathway analysis needs `--pathway_gmt` (a
GMT file, or a comma list of GMT files; identifiers of type `--pathway_gmt_id_type`) or
`--pathway_geneset_db` (a directory holding `genesets.tsv.gz`), GSVA runs only when one of them is
set, and STRING only with `--string_db_dir`. A requested module that cannot run is skipped with
a start-up warning (`STRING_PPI will not run: ...`) and is `not_run` in the summary.

`--pathway_dbs` and `--gsva_dbs` take any comma list of database keys, each matching
`^[a-z0-9_]{1,64}$`, so the `db_key`s of a custom gene-set directory can be selected. The seven
bundled keys `hallmark,c2,kegg,reactome,go_bp,go_mf,go_cc` are the default. A requested key the
gene-set table lacks is the manifest warning `db_not_found:<key>`, not an error. `--gsva_dbs`
falls back to `--pathway_dbs` when not set. GMT sets always form the database `custom`.

GSVA (`--run_gsva`), WGCNA (`--run_wgcna`, skipped below `--wgcna_min_samples`, default 12) and
the STRING network (`--run_string_ppi`) are off by default.

### Which genes count as differentially expressed (`--de_alpha`, `--de_lfc`)

A gene is a DEG when its adjusted p-value is below `--de_alpha` (default 0.05) and its
(unshrunk) log2 fold change is not 0; it is up or down by the sign of the fold change. By
default (`--de_lfc 0`) there is no fold-change cut-off. A positive `--de_lfc` adds one:
`|log2FC| >= --de_lfc`. The same rule gives the DEG counts of the DE summary and
`magic_summary.json`, the volcano plot, the STRING network and the ORA lists (all = every DEG,
up and down by sign).

### ORA minimum (`--pathway_ora_min_degs`)

Over-representation analysis is run per contrast, database and direction (up, down, all) only
when at least `--pathway_ora_min_degs` genes (default 25; `0` disables the rule) of the DEG list
are annotated in that database's gene sets within the tested universe: the number the ORA table
reports as `n_query`. The count is per database on purpose, so that the genes are both in the
list and in the database, which keeps a short effective query from skewing the ORA statistics. A
combination below the minimum has no ORA rows and no dot-plot panel, cannot enter
`top_pathways`, and is reported as the `pathway` manifest warning
`ora_skipped_few_degs:<contrast>:<database>:<direction>`. GSEA is unaffected; it ranks genes by
the Wald statistic by default (`--gsea_rank stat`).

## QC thresholds

`magic_summary.json` flags every sample against two-tier thresholds: a flag is `pass` at or above
the pass value, `warn` at or above the warn value, `fail` below it, and `na` when the metric is
missing. A sample's `qc_status` is its worst flag (`fail > warn > na > pass`).

| Flag | Metric | Parameters (pass / warn) |
| --- | --- | --- |
| `alignment` | STAR uniquely mapped reads, % of input reads | `--qc_pass_uniquely_mapped_pct` 80 / `--qc_warn_uniquely_mapped_pct` 50 |
| `read_depth` | `aligned_reads`: STAR uniquely mapped plus multi-mapped reads (read pairs for paired-end data) | `--qc_pass_aligned_reads` 30000000 / `--qc_warn_aligned_reads` 5000000 |
| replicate correlation (`de.replicate_correlation.flag`) | lowest pairwise Spearman correlation between replicates of a group | `--qc_pass_replicate_spearman` 0.9 / `--qc_warn_replicate_spearman` 0.8 |

Read depth is measured after STAR, as ENCODE does, not on the trimmed reads. The 30 million
depth bar and the 0.9 correlation bar follow ENCODE4; ENCODE sets no mapping-rate threshold. A
warn value above its pass value stops the summary step with an error.

## Contaminant screen

`--kraken_db` (a Kraken2 database directory or `.tar.gz` holding the Bracken files for
`--bracken_read_length`) is required unless `--skip_kraken` is set. `--kraken_input unmapped`
(default) screens the reads STAR did not align; `--kraken_input trimmed` screens a subsample of
`--kraken_subsample_n` trimmed reads taken before BBSplit and SortMeRNA (a sample dropped at stage
`filtering` is still screened then). Bracken runs for a sample only when Kraken2 classified some
of its reads at `--bracken_level`.

With `--run_bbsplit`, STAR receives only the reads BBSplit kept for the primary genome, so every
figure from STAR onward, and with `--kraken_input unmapped` the screened reads and the library
of the screen, are counted after BBSplit; MultiQC and `magic_summary.json` show what BBSplit kept
(see [output.md](output.md)).

## References

References come from `--genome` with the genome definitions of `magic-configs` loaded through
`-c /path/to/magic-configs/nextflow.config`, or from explicit parameters (`--fasta`, `--gtf`,
`--transcript_fasta`, `--star_index`, `--salmon_index`, `--gene_bed`, `--kraken_db`, ...); an
explicit parameter wins over the `--genome` entry. No HPC path is kept in this repository.

**Salmon 2.x index rule:** a Salmon index made with Salmon 1.x does not work with Salmon 2.11.0.
Give `--salmon_index` only for an index built with Salmon 2.x; without one, the pipeline builds
it when a sample has strandedness `auto`.

## Published outputs

A default run publishes `multiqc/`, `pipeline_info/`, `primary/`, `secondary/` (with differential
expression) and, when the contaminant screen ran, `krona/` (see [output.md](output.md)).
`--save_reference`, `--save_bam`, `--save_qc_files` and `--save_bigwig` add the reference files,
the BAMs and STAR logs, the per-tool QC files (with the Kraken2 and Bracken reports in
`kraken2/` and `bracken/`), and the bigWig tracks (which are computed only with this switch).
`pipeline_info/magic_summary.json` and `pipeline_info/magic_kernels.json` are written in every
run, also when no sample reached quantification. With differential expression, `secondary/`
holds every bundle with its `manifest.json`, the stage notebooks (`secondary/notebooks/`) and
the report (`secondary/report/`); the report is rendered whenever the differential analysis
runs and has no switch of its own.

## Running the tests

Nextflow, nf-test and nf-core are run through the `nfx` wrapper of magic-containers
(`containers/magic-devtools/nfx`); the commands below assume a magic-containers checkout beside
this repository:

```bash
NFX=../magic-containers/containers/magic-devtools/nfx
$NFX nf-test test tests/ --profile +docker
$NFX nf-test test modules/local/ --profile +docker
$NFX nextflow run . -profile test,docker -stub-run --outdir <OUTDIR>
```

The `+` in `--profile +docker` adds `docker` to the `test` profile that `nf-test.config` sets.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run MaGIC-Analytics/MaGIC-RNAseq -r 1.1.0 --input ./samplesheet.csv --outdir ./results -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

> [!NOTE]
> To switch a flag off on the command line, give it the value `false`, for example
> `--skip_kraken false` or `--run_gsva false`; a bare `--skip_kraken` means `true`.
> Boolean, integer and number parameters are converted to their type at start-up (they are
> declared in the `params` block of `main.nf`), so `--de_top_n 30` is the integer 30. A value that
> cannot be converted, such as `--skip_kraken maybe` or `--de_alpha abc`, stops the run before
> any task starts, with a message that names the parameter.

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run MaGIC-Analytics/MaGIC-RNAseq -r 1.1.0 -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull MaGIC-Analytics/MaGIC-RNAseq
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [magic/rnaseq releases page](https://github.com/MaGIC-Analytics/MaGIC-RNAseq/releases) and find the latest pipeline version - numeric only (eg. `1.1.0`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.1.0`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time (`conf/base.config`). If a job exits with one of the error codes listed in the `errorStrategy` of [`conf/base.config`](../conf/base.config) (130 to 145, 104 and 175 to 177), it is resubmitted once with twice the original request. If it fails again, or fails with any other code, the pipeline lets the running tasks finish and then stops.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline step for a particular tool. The nf-core modules of this pipeline use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects and Seqera containers; the `magic` modules use the MaGIC images on GitHub Container Registry (`ghcr.io/magic-analytics/`).

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
