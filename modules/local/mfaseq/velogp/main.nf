process MFASEQ_VELOGP {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/mfaseq-pipeline:1.1--pyhdfd78af_0'
        : 'biocontainers/mfaseq-pipeline:1.1--pyhdfd78af_0'}"

    input:
    tuple val(meta), path(abundance), val(growthrate)
    tuple val(meta2), path(fasta)
    path gff
    path origin_bed
    val origins

    output:
    tuple val(meta), path("*.velogp.abd.gz"), emit: abundance
    tuple val(meta), path("*.velogp.vt.gz"), emit: trajectories
    tuple val(meta), path("*.velogp.vx.gz"), emit: vx_feature_delays, optional: true
    tuple val(meta), path("*.velogp.pkl"), emit: objects
    tuple val(meta), path("*.velogp.{abd,vt}.pdf"), emit: plots
    tuple val("${task.process}"), val('mfaseq-pipeline'), eval("python3 -c 'from importlib.metadata import version; print(version(\"mfaseq-pipeline\"))'"), emit: versions_mfaseq, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // args: options of VeloGP, e.g. --columns, --vx-feature-types, --vt-timescale, --seed
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def gff_arg = gff ? "--gff ${gff}" : ''
    def bed_arg = origin_bed ? "--bed ${origin_bed}" : ''
    """
    mfaseq_velogp \\
        --cores ${task.cpus} \\
        --genome ${fasta} \\
        ${gff_arg} \\
        ${bed_arg} \\
        --origins '${origins}' \\
        --growthrate ${growthrate} \\
        --out-abundance ${prefix}.velogp.abd.gz \\
        --out-trajectories ${prefix}.velogp.vt.gz \\
        --out-vx-feature-delays ${prefix}.velogp.vx.gz \\
        --out-objects ${prefix}.velogp.pkl \\
        --plot-abundance ${prefix}.velogp.abd.pdf \\
        --plot-vt ${prefix}.velogp.vt.pdf \\
        ${args} \\
        ${abundance}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo | gzip > ${prefix}.velogp.abd.gz
    echo | gzip > ${prefix}.velogp.vt.gz
    echo | gzip > ${prefix}.velogp.vx.gz
    touch ${prefix}.velogp.pkl ${prefix}.velogp.abd.pdf ${prefix}.velogp.vt.pdf
    """
}
