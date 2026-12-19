---
title: Contributing
markdownPlugin: checklist
---

# `magic/rnaseq`: Contributing guidelines

Hi there!
Thanks for taking an interest in improving magic/rnaseq.

This page describes the recommended nf-core way to contribute to both magic/rnaseq and nf-core pipelines in general, including:

- [General contribution guidelines](#general-contribution-guidelines): common procedures or guides across all nf-core pipelines.
- [Pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines): procedures or guides specific to the development conventions of magic/rnaseq.

## General contribution guidelines

### Contribution quick start

To contribute code to any nf-core pipeline:

- [ ] Ensure you have Nextflow, nf-core tools, and nf-test installed. See the [nf-core/tools repository](https://github.com/nf-core/tools) for instructions.
- [ ] Check whether a GitHub [issue](https://github.com/MaGIC-Analytics/MaGIC-RNAseq/issues) about your idea already exists. If an issue does not exist, create one so that others are aware you are working on it.
- [ ] [Fork](https://help.github.com/en/github/getting-started-with-github/fork-a-repo) the [magic/rnaseq repository](https://github.com/MaGIC-Analytics/MaGIC-RNAseq) to your GitHub account.
- [ ] Create a branch on your forked repository and make your changes following [pipeline conventions](#pipeline-contribution-conventions) (if applicable).
- [ ] To fix major bugs, name your branch `patch` and follow the [patch release](#patch-release) process.
- [ ] Update relevant documentation within the `docs/` folder, use nf-core/tools to update `nextflow_schema.json`, and update `CITATIONS.md`.
- [ ] Run and/or update tests. See [Testing](#testing) for more information.
- [ ] [Lint](#lint-tests) your code with nf-core/tools.
- [ ] Submit a pull request (PR) against the `main` branch and request a review.

If you are not used to this workflow with Git, see the [GitHub documentation](https://help.github.com/en/github/collaborating-with-issues-and-pull-requests) or [Git resources](https://try.github.io/) for more information.

### Testing

Once you have made your changes, run the pipeline with nf-test to test them locally.
For additional information, use the `--verbose` flag to view the Nextflow console log output.

```bash
nf-test test --profile +docker --verbose
```

If you have added new functionality, ensure you update the test assertions in the `.nf.test` files in the `tests/` directory.
Update the snapshots with the following command:

```bash
nf-test test --profile +docker --verbose --update-snapshot
```

When you open a pull request, or push to `main`, the GitHub Actions workflow `.github/workflows/ci.yml` runs.
Pull requests are typically reviewed when it passes.
It has three jobs: `lint` (`nf-core pipelines lint` and `nextflow lint .`), `parity` (`assets/magic_kernels.json` is valid, and the images of the modules and of the stage notebooks agree with it) and `nf-test` (the whole suite with `--profile +docker`, split into shards that run in parallel).
It uses the same tool versions as the `magic-devtools` image of magic-containers: Nextflow 26.10.5, nf-test 0.9.5 and nf-core/tools 4.2.2.

Two types of tests are typically run:

#### Lint tests

nf-core has a [set of guidelines](https://nf-co.re/docs/specifications/overview) which all pipelines must follow.
To enforce these, run linting with nf-core/tools:

```bash
nf-core pipelines lint <pipeline_directory>
```

If you encounter failures or warnings, follow the linked documentation printed to screen.
For more information about linting tests, see [nf-core/tools API documentation](https://nf-co.re/docs/nf-core-tools/api_reference/latest/pipeline_lint_tests/actions_awsfulltest).

#### Pipeline tests

Each nf-core pipeline should be set up with a minimal set of test data.
The `nf-test` job of `ci.yml` runs the pipeline tests on this data, with the fixtures of `MaGIC-Analytics/MaGIC-TestData` checked out beside the repository.
If there are any failures then the automated tests fail.
These tests are run with Nextflow 26.10.5, the version the pipeline is developed and validated with.

### Patch release

> [!WARNING]
> Only in the unlikely event of a release that contains a critical bug.

- [ ] Create a new branch `patch` on your fork based on `upstream/main`.
- [ ] Fix the bug and use nf-core/tools to bump the version to the next semantic version, for example, `1.2.3` → `1.2.4`.
- [ ] Open a Pull Request from `patch` directly to `main` with the changes.

### Pipeline contribution conventions

nf-core semi-standardises how you write code and other contributions to make the magic/rnaseq code and processing logic more understandable for new contributors and to ensure quality.

#### Add a new pipeline step

To contribute a new step to the pipeline, follow the general nf-core coding procedure.
Please also refer to the [pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines):

- [ ] Define the corresponding [input channel](#channel-naming-schemes) into your new process from the expected previous process channel.
- [ ] Install a module with nf-core/tools, or write a local module (see [default processes resource requirements](#default-processes-resource-requirements)), and add it to the target `<workflow>.nf`.
- [ ] Define the output channel if needed. Mix the version output channel into `ch_versions` and relevant files into `ch_multiqc`.
- [ ] Add new or updated parameters to `nextflow.config` with a [default value](#default-parameter-values).
- [ ] Add new or updated parameters and relevant help text to `nextflow_schema.json` with [nf-core/tools](#default-parameter-values).
- [ ] Add validation for relevant parameters to the start-up checks (`validateStartup`) of the `subworkflows/local/utils_nfcore_rnaseq_pipeline/main.nf` subworkflow.
- [ ] Perform local tests to validate that the new code works as expected.
  - [ ] If applicable, add a new test in the `tests` directory.
- [ ] Update `usage.md`, `output.md`, and `citation.md` as appropriate.
- [ ] [Lint](#lint-tests) the code with nf-core/tools.
- [ ] Update any diagrams or pipeline images as necessary.
- [ ] Update MultiQC config `assets/multiqc_config.yml` so relevant suffixes, file name cleanup, and module plots are in the appropriate order.
- [ ] If applicable, create a [MultiQC](https://seqera.io/multiqc/) module.
- [ ] Add a description of the output files and, if relevant, images from the MultiQC report to `docs/output.md`.

To update the minimum required Nextflow version, see the [Nextflow version bumping](#nextflow-version-bumping) section below. For more information about pipeline contributions, see [pipeline-specific contribution guidelines](#pipeline-specific-contribution-guidelines).

#### Channel naming schemes

Use the following naming schemes for channels to make the channel flow easier to understand:

- Initial process channel: `ch_output_from_<process>`
- Intermediate and terminal channels: `ch_<previousprocess>_for_<nextprocess>`

#### Default parameter values

Parameters should be initialised and defined with default values within the `params` scope in `nextflow.config`.
They should also be documented in the pipeline JSON schema.

To update `nextflow_schema.json`, run:

```bash
nf-core pipelines schema build
```

The schema builder interface that loads in your browser should automatically update the defaults in the parameter documentation.

#### Default processes resource requirements

If you write a local module, specify a default set of resource requirements for the process.

Sensible defaults for process resource requirements (CPUs, memory, time) should be defined in `conf/base.config`.
Specify these with generic `withLabel:` selectors, so they can be shared across multiple processes and steps of the pipeline.

nf-core provides a set of standard labels that you should follow where possible, as seen in the [nf-core pipeline template](https://github.com/nf-core/tools/blob/main/nf_core/pipeline-template/conf/base.config).
These labels define resource defaults for single-core processes, modules that require a GPU, and different levels of multi-core configurations with increasing memory requirements.

Values assigned within these labels can be dynamically passed to a tool using the `${task.cpus}` and `${task.memory}` Nextflow variables in the `script:` block of a module (see an example in the [modules repository](https://github.com/nf-core/modules/blob/bd1b6a40f55933d94b8c9ca94ec8c1ea0eaf4b82/modules/nf-core/samtools/bam2fq/main.nf#L30)).

#### Nextflow version bumping

If you use a new feature from core Nextflow, bump the minimum required Nextflow version in the pipeline with:

```bash
nf-core pipelines bump-version --nextflow . <min_nf_version>
```

#### Images and figures guidelines

If you update images or graphics, follow the nf-core [style guidelines](https://nf-co.re/docs/community/brand/workflow-schematics).

## Pipeline specific contribution guidelines

- **Components.** nf-core modules and subworkflows come from nf-core/modules; the `magic`
  modules and the `differential_analysis` subworkflow come from
  [MaGIC-Modules](https://github.com/MaGIC-Analytics/MaGIC-Modules) and are installed or updated
  with `nf-core modules --git-remote https://github.com/MaGIC-Analytics/MaGIC-Modules.git install|update <name>`
  (`nf-core subworkflows ...` for the subworkflow). Never edit files under `modules/nf-core/`,
  `modules/magic/`, `subworkflows/nf-core/` or `subworkflows/magic/`, or `modules.json`, by hand:
  change the component in its own repository and update it here.
- **Tool options** go into `ext.args` in `conf/modules.config`, never into a module's `script:`
  block. Resources come from the standard nf-core labels in `conf/base.config`; a module sets no
  `cpus`, `memory` or `time` of its own.
- **Software versions.** Local modules write `versions.yml` and emit it on the `versions` topic. A
  process downstream of MultiQC (`SUMMARY_JSON`) emits its `versions.yml` without the topic:
  MultiQC waits for the topic to close, so a topic emitter after it deadlocks the run.
- **No site-specific settings.** Cluster paths, queues and reference genome paths belong in a
  separate configuration loaded with `-c` (the README's quick start), not in this repository.
- **De-identified IDs.** Sample and project IDs in code, tests and documentation are opaque, for
  example `PRJ042_S01`.
- **Checks before a pull request**, all through the `nfx` wrapper of magic-containers (see the
  README): `nfx nf-core pipelines lint`, `nfx nextflow lint .` and
  `nfx nf-test test --profile +docker`.
