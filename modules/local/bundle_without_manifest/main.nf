process BUNDLE_WITHOUT_MANIFEST {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/13/1340bf9bd68b2760272dfa0f7d62b3d6703505fd6899fd98407f2225e3917213/data'
        : 'community.wave.seqera.io/library/python:3.14.5--de7566bbce1bfa41'}"

    input:
    tuple val(meta), path(bundle, stageAs: 'bundle_in/*')

    output:
    tuple val(meta), path("${meta.id}"), emit: bundle
    path "versions.yml"                , emit: versions, topic: versions

    script:
    """
    if [ -e "${meta.id}" ]; then
        echo "BUNDLE_WITHOUT_MANIFEST: the output name ${meta.id} is taken" >&2
        exit 1
    fi
    cp -RL "${bundle}" "${meta.id}"
    rm -f "${meta.id}/manifest.json"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coreutils: \$(cp --version | head -n 1 | sed 's/^.* //')
    END_VERSIONS
    """

    stub:
    """
    mkdir -p "${meta.id}"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        coreutils: \$(cp --version | head -n 1 | sed 's/^.* //')
    END_VERSIONS
    """
}
