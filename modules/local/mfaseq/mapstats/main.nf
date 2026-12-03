process MFASEQ_MAPSTATS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/mfaseq-pipeline:1.1--pyhdfd78af_0'
        : 'biocontainers/mfaseq-pipeline:1.1--pyhdfd78af_0'}"

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("*.stats"), emit: stats
    tuple val("${task.process}"), val('mfaseq-pipeline'), eval("python3 -c 'from importlib.metadata import version; print(version(\"mfaseq-pipeline\"))'"), emit: versions_mfaseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mfaseq_mapstats \\
        ${bam} \\
        ${prefix}.stats
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.stats
    """
}
