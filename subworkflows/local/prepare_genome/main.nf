//
// Uncompress the reference genome and build its BWA index, unless given
//

include { GUNZIP    } from '../../../modules/nf-core/gunzip/main'
include { BWA_INDEX } from '../../../modules/nf-core/bwa/index/main'

workflow PREPARE_GENOME {

    take:
    fasta     //  string: path to the genome FASTA file, optionally gzip-compressed
    bwa_index //  string: path to a directory with a BWA index of the genome, or null

    main:

    def fasta_file = file(fasta, checkIfExists: true)
    def ch_fasta_input = channel.value([ [ id: fasta_file.simpleName ], fasta_file ])

    //
    // MODULE: Uncompress the genome if necessary
    //
    def ch_fasta
    if (fasta_file.name.endsWith('.gz')) {
        ch_fasta = GUNZIP(ch_fasta_input).gunzip.first()
    } else {
        ch_fasta = ch_fasta_input
    }

    //
    // MODULE: Build the BWA index if none was given
    //
    def ch_bwa_index
    if (bwa_index) {
        ch_bwa_index = channel.value([ [ id: fasta_file.simpleName ], file(bwa_index, checkIfExists: true) ])
    } else {
        ch_bwa_index = BWA_INDEX(ch_fasta, 'bwa').index.first()
    }

    emit:
    fasta     = ch_fasta     // channel: [ val(meta), path(fasta) ]
    bwa_index = ch_bwa_index // channel: [ val(meta), path(index_dir) ]
}
