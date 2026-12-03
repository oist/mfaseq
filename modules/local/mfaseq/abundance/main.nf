process MFASEQ_ABUNDANCE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/mfaseq-pipeline:1.1--pyhdfd78af_0'
        : 'biocontainers/mfaseq-pipeline:1.1--pyhdfd78af_0'}"

    input:
    tuple val(meta), path(bam), path(bai), path(mappability), path(reference_bam, stageAs: 'reference/*'), path(reference_bai, stageAs: 'reference/*'), path(reference_mappability, stageAs: 'reference/*')
    val mapping_quality
    val windowsize

    output:
    tuple val(meta), path("*.abd.w*bp.gz"), emit: abundance
    tuple val("${task.process}"), val('mfaseq-pipeline'), eval("python3 -c 'from importlib.metadata import version; print(version(\"mfaseq-pipeline\"))'"), emit: versions_mfaseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def paired = meta.single_end ? '' : '--paired'
    def reference_args = reference_bam ? "--reference-bam ${reference_bam} --reference-mappability ${reference_mappability}" : ''
    """
    mfaseq_abundance \\
        --sample-bam ${bam} \\
        --sample-mappability ${mappability} \\
        ${reference_args} \\
        ${paired} \\
        --mapping-quality ${mapping_quality} \\
        --windowsize ${windowsize} \\
        ${args} \\
        --output ${prefix}.abd.w${windowsize}bp.gz
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo | gzip > ${prefix}.abd.w${windowsize}bp.gz
    """
}
