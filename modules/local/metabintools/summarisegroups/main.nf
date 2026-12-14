process METABINTOOLS_SUMMARISEGROUPS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c2/c2d767e930aedaaf065b58474ccac0e15b862207f53e8764cd8bf2572b5fc5a6/data'
        : 'community.wave.seqera.io/library/metabintools:0.6.0--3d63a7403f2d3367'}"

    input:
    tuple val(meta), path(binsfile)

    output:
    tuple val(meta), path("*.tsv"), emit: tsv
    tuple val("${task.process}"), val('metabintools'), eval('metabintools --version | sed "s/metabintools, version //"'), emit: versions_metabintools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ""
    """
    metabintools summarise groups \\
        ${args} \\
        -o ${prefix}.groups_summary.tsv \\
        ${binsfile}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.groups_summary.tsv
    """
}
