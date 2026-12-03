process METABINTOOLS_EXPORTCONTIG2BIN {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/da/da1699455eaace4471fc61a10075aac731a7a14e1f68c9a9be7e4a4057b1f6f2/data'
        : 'community.wave.seqera.io/library/metabintools:0.5.0--f25c7ed1c272b191'}"

    input:
    tuple val(meta), path(binsfile)

    output:
    tuple val(meta), path("*.contig2bin"), emit: contig2bin
    tuple val("${task.process}"), val('metabintools'), eval('metabintools --version | sed "s/metabintools, version //"'), emit: versions_metabintools, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ""
    """
    metabintools export contig2bin \\
        ${args} \\
        -o ${prefix}.contig2bin \\
        ${binsfile}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.contig2bin
    """
}
