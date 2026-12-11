process KRAKEN_SCREEN_TABLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/13/1340bf9bd68b2760272dfa0f7d62b3d6703505fd6899fd98407f2225e3917213/data'
        : 'community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41'}"

    input:
    tuple val(meta), val(samples), path(kraken_reports, stageAs: 'kraken2/*'), path(bracken_reports, stageAs: 'bracken/*'), path(star_logs, stageAs: 'star/*'), path(fastp_jsons, stageAs: 'fastp/*')
    val kraken_input
    val rank

    output:
    tuple val(meta), path("${prefix}_screening_mqc.json"), path("${prefix}_library_mqc.json"), emit: mqc
    path "versions.yml"                                                                     , emit: versions, topic: versions

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    args = task.ext.args ?: ''
    template 'kraken_screen_table.py'

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    args = task.ext.args ?: ''
    """
    touch ${prefix}_screening_mqc.json
    touch ${prefix}_library_mqc.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 -c 'import platform; print(platform.python_version())')
    END_VERSIONS
    """
}
