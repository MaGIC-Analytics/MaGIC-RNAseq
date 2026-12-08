# magic/rnaseq: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

<!-- TODO nf-core: Add documentation about anything specific to running your pipeline. For general topics, please point to (and add to) the main nf-core website. -->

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

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run magic/rnaseq --input ./samplesheet.csv --outdir ./results  -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run magic/rnaseq -profile docker -params-file params.yaml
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
nextflow pull magic/rnaseq
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [magic/rnaseq releases page](https://github.com/magic/rnaseq/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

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

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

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
