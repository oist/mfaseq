process MFASEQ_MAPPABILITY {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/mfaseq-pipeline:1.1--pyhdfd78af_0'
        : 'biocontainers/mfaseq-pipeline:1.1--pyhdfd78af_0'}"

    input:
    tuple val(meta), path(stats)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(index)
    path regions
    val mapping_quality

    output:
    tuple val(meta), path("*.mappability.bed"), emit: mappability
    tuple val("${task.process}"), val('mfaseq-pipeline'), eval("python3 -c 'from importlib.metadata import version; print(version(\"mfaseq-pipeline\"))'"), emit: versions_mfaseq, topic: versions
    tuple val("${task.process}"), val('bwa'), eval('bwa 2>&1 | sed -n "s/^Version: //p"'), emit: versions_bwa, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // args: options of mfaseq_mappability (e.g. --circular, --exclude-regions); args2: options of bwa mem
    def args = task.ext.args ?: ''
    def args2 = task.ext.args2 ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def paired = meta.single_end ? '' : '--paired --fragment-length "\$INSERT_SIZE"'
    def regions_arg = regions ? "--regions ${regions}" : ''
    """
    INDEX=`find -L ./ -name "*.amb" | sed 's/\\.amb\$//'`
    READ_LENGTH=`awk -F '\\t' '\$1 == "read_length" { print \$2 }' ${stats}`
    INSERT_SIZE=`awk -F '\\t' '\$1 == "insert_size" { print \$2 }' ${stats}`

    mfaseq_mappability \\
        --genome ${fasta} \\
        --genome-index "\$INDEX" \\
        ${paired} \\
        --read-length "\$READ_LENGTH" \\
        --mapping-quality ${mapping_quality} \\
        ${regions_arg} \\
        ${args} \\
        --output ${prefix}.mappability.bed \\
        -- \\
        -t ${task.cpus} \\
        ${args2}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.mappability.bed
    """
}
