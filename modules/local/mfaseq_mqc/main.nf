process MFASEQ_MQC {
    label 'process_single'

    // Runs in the MultiQC environment, which provides Python and PyYAML
    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/c8/c8e346f4f6080eadf1253505e6ff09ef004454fc18e8d672006fd7b222cc412e/data'
        : 'community.wave.seqera.io/library/multiqc:1.35--c17fb751507e9dfc'}"

    input:
    path stats, stageAs: 'stats/*'
    path abundance, stageAs: 'abundance/*'
    path velogp_abd, stageAs: 'velogp/*'
    path velogp_vt, stageAs: 'velogp/*'
    path velogp_vx, stageAs: 'velogp/*'

    output:
    path "*_mqc.yaml", emit: mqc, optional: true
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), emit: versions_python, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    """
    mfaseq_mqc.py \\
        --stats ${stats} \\
        --abundance ${abundance} \\
        --velogp-abd ${velogp_abd} \\
        --velogp-vt ${velogp_vt} \\
        --velogp-vx ${velogp_vx}
    """

    stub:
    """
    touch mfaseq_mapstats_mqc.yaml
    """
}
