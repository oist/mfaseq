/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { CAT_FASTQ              } from '../modules/nf-core/cat/fastq/main'
include { FASTQC                 } from '../modules/nf-core/fastqc/main'
include { MULTIQC                } from '../modules/nf-core/multiqc/main'
include { FASTQ_ALIGN_BWA        } from '../subworkflows/nf-core/fastq_align_bwa/main'
include { PREPARE_GENOME         } from '../subworkflows/local/prepare_genome/main'
include { MFASEQ_MAPSTATS        } from '../modules/local/mfaseq/mapstats/main'
include { MFASEQ_MAPPABILITY     } from '../modules/local/mfaseq/mappability/main'
include { MFASEQ_ABUNDANCE       } from '../modules/local/mfaseq/abundance/main'
include { MFASEQ_VELOGP          } from '../modules/local/mfaseq/velogp/main'
include { MFASEQ_MQC             } from '../modules/local/mfaseq_mqc/main'
include { paramsSummaryMap       } from 'plugin/nf-schema'
include { paramsSummaryMultiqc   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText } from '../subworkflows/local/utils_nfcore_mfaseq_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow MFASEQ {

    take:
    ch_samplesheet // channel: samplesheet read in from --input
    fasta          //  string: path to the genome FASTA file
    bwa_index      //  string: path to a BWA index of the genome, or null
    gff            //  string: path to the genome annotation (GFF3), or null
    origin_bed     //  string: path to a BED file of origins and other features, or null
    regions_bed    //  string: path to a BED file of named regions, or null
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()

    //
    // SUBWORKFLOW: Uncompress the genome and build its BWA index if necessary
    //
    PREPARE_GENOME(fasta, bwa_index)

    //
    // MODULE: Run FastQC
    //
    FASTQC(ch_samplesheet)
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map{ _meta, file -> file })

    //
    // MODULE: Concatenate the FastQ files of samples with multiple runs
    //
    def ch_fastq = ch_samplesheet.branch { meta, fastqs ->
        single  : fastqs.size() == (meta.single_end ? 1 : 2)
        multiple: true
    }
    CAT_FASTQ(ch_fastq.multiple)
    def ch_reads = ch_fastq.single.mix(CAT_FASTQ.out.reads)

    //
    // SUBWORKFLOW: Map reads with BWA, then sort, index and compute statistics with samtools
    //
    FASTQ_ALIGN_BWA(
        ch_reads,
        PREPARE_GENOME.out.bwa_index,
        false,
        PREPARE_GENOME.out.fasta.map { meta, genome -> [ meta, genome, [] ] }
    )
    ch_multiqc_files = ch_multiqc_files
        .mix(FASTQ_ALIGN_BWA.out.stats.map { _meta, file -> file })
        .mix(FASTQ_ALIGN_BWA.out.flagstat.map { _meta, file -> file })
        .mix(FASTQ_ALIGN_BWA.out.idxstats.map { _meta, file -> file })
    def ch_bam_bai = FASTQ_ALIGN_BWA.out.bam.join(FASTQ_ALIGN_BWA.out.index, failOnMismatch: true)

    //
    // MODULE: Read length and insert size of each sample
    //
    MFASEQ_MAPSTATS(FASTQ_ALIGN_BWA.out.bam)

    //
    // MODULE: Regions where reads of each sample cannot be mapped reliably
    //
    MFASEQ_MAPPABILITY(
        MFASEQ_MAPSTATS.out.stats,
        PREPARE_GENOME.out.fasta,
        PREPARE_GENOME.out.bwa_index,
        regions_bed ? file(regions_bed, checkIfExists: true) : [],
        params.mapping_quality
    )
    def ch_mapped = ch_bam_bai.join(MFASEQ_MAPPABILITY.out.mappability, failOnMismatch: true)

    //
    // Pair each sample with its reference sample. Samples with a reference, and
    // samples without one that have a growth rate, are analysed further; the
    // others are only mapped and serve as references.
    //
    def ch_mapped_by_id = ch_mapped.map { meta, bam, bai, mappability -> [ meta.id, bam, bai, mappability ] }
    def ch_with_reference = ch_mapped
        .filter { meta, _bam, _bai, _mappability -> meta.reference }
        .map { meta, bam, bai, mappability -> [ meta.reference, meta, bam, bai, mappability ] }
        .combine(ch_mapped_by_id, by: 0)
        .map { _reference, meta, bam, bai, mappability, reference_bam, reference_bai, reference_mappability ->
            [ meta, bam, bai, mappability, reference_bam, reference_bai, reference_mappability ]
        }
    def ch_without_reference = ch_mapped
        .filter { meta, _bam, _bai, _mappability -> !meta.reference && meta.growthrate_perhour }
        .map { meta, bam, bai, mappability -> [ meta, bam, bai, mappability, [], [], [] ] }

    //
    // MODULE: DNA abundance along the genome, relative to the reference sample if there is one
    //
    MFASEQ_ABUNDANCE(
        ch_with_reference.mix(ch_without_reference),
        params.mapping_quality,
        params.windowsize
    )

    //
    // MODULE: Replisome velocity of the samples with a growth rate
    //
    MFASEQ_VELOGP(
        MFASEQ_ABUNDANCE.out.abundance
            .filter { meta, _abundance -> meta.growthrate_perhour }
            .map { meta, abundance -> [ meta, abundance, meta.growthrate_perhour ] },
        PREPARE_GENOME.out.fasta,
        gff ? file(gff, checkIfExists: true) : [],
        origin_bed ? file(origin_bed, checkIfExists: true) : [],
        params.origins
    )

    //
    // MODULE: MultiQC sections with the read statistics, abundances, velocities and delays
    //
    MFASEQ_MQC(
        MFASEQ_MAPSTATS.out.stats.map { _meta, stats -> stats }.toList(),
        MFASEQ_ABUNDANCE.out.abundance.map { _meta, abundance -> abundance }.toList(),
        MFASEQ_VELOGP.out.abundance.map { _meta, abundance -> abundance }.toList(),
        MFASEQ_VELOGP.out.trajectories.map { _meta, trajectories -> trajectories }.toList(),
        MFASEQ_VELOGP.out.vx_feature_delays.map { _meta, delays -> delays }.toList()
    )
    ch_multiqc_files = ch_multiqc_files.mix(MFASEQ_MQC.out.mqc)

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'mfaseq_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'mfaseq'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:
    multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    abundance      = MFASEQ_ABUNDANCE.out.abundance // channel: [ val(meta), path(abundance) ]
    velogp         = MFASEQ_VELOGP.out.trajectories // channel: [ val(meta), path(trajectories) ]
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
