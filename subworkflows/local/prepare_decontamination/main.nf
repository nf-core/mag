//
// Prepare Deacon indexes and Hostile references for host and PhiX read removal
//

include { DEACON_INDEX                             } from '../../../modules/nf-core/deacon/index/main'
include { DEACON_INDEXUNION                        } from '../../../modules/nf-core/deacon/indexunion/main'
include { HOSTILE_FETCH                            } from '../../../modules/nf-core/hostile/fetch/main'
include { BOWTIE2_BUILD as BOWTIE2_HOSTILE_BUILD   } from '../../../modules/nf-core/bowtie2/build/main'
include { MINIMAP2_INDEX as MINIMAP2_HOSTILE_INDEX } from '../../../modules/nf-core/minimap2/index/main'

workflow PREPARE_DECONTAMINATION {
    take:
    ch_short_reads  // [val(meta), [path(fastq1), path(fastq2)]]
    ch_long_reads   // [val(meta), path(fastq)]
    val_host_tool   // val(string): 'deacon', 'hostile' or null
    val_remove_phix // val(boolean)

    main:
    def host_fasta = params.host_genome ? file(params.genomes[params.host_genome].fasta, checkIfExists: true) : params.host_fasta

    ch_fasta_for_deacon = channel.empty()
    if (val_host_tool == 'deacon' && host_fasta) {
        ch_fasta_for_deacon = ch_fasta_for_deacon.mix(channel.of([[id: 'host'], host_fasta]))
    }
    if (val_remove_phix) {
        def phix_fasta = params.phix_reference ?: file("${projectDir}/assets/data/GCA_002596845.1_ASM259684v1_genomic.fna.gz", checkIfExists: true)
        // only index PhiX when short reads are present
        ch_fasta_for_deacon = ch_fasta_for_deacon.mix(
            ch_short_reads.first().map { _meta, _reads -> [[id: 'phix'], phix_fasta] }
        )
    }
    DEACON_INDEX(ch_fasta_for_deacon)
    ch_deacon_index = DEACON_INDEX.out.index.branch { meta, _index ->
        host: meta.id == 'host'
        phix: meta.id == 'phix'
    }

    ch_host_deacon_index = params.host_deacon_index
        ? channel.value([[id: 'host'], params.host_deacon_index])
        : ch_deacon_index.host.first()

    // Deacon removes host and PhiX short reads in a single pass with a combined index
    if (val_host_tool == 'deacon' && val_remove_phix) {
        DEACON_INDEXUNION(
            ch_host_deacon_index.combine(ch_deacon_index.phix).map { _host_meta, host_index, _phix_meta, phix_index ->
                [[id: 'host_phix'], [host_index, phix_index]]
            }
        )
        ch_shortread_deacon_index = DEACON_INDEXUNION.out.index.first()
    }
    else if (val_host_tool == 'deacon') {
        ch_shortread_deacon_index = ch_host_deacon_index
    }
    else {
        ch_shortread_deacon_index = ch_deacon_index.phix.first()
    }

    // Hostile references are [index name or path, directory or file], as expected by HOSTILE_CLEAN
    if (val_host_tool == 'hostile' && params.host_hostile_index) {
        if (params.host_hostile_reference_dir) {
            ch_shortread_hostile_reference = channel.value([params.host_hostile_index, params.host_hostile_reference_dir])
        }
        else {
            HOSTILE_FETCH(params.host_hostile_index)
            ch_shortread_hostile_reference = HOSTILE_FETCH.out.reference.first()
        }
        ch_longread_hostile_reference = ch_shortread_hostile_reference

        // Without a .mmi, every long-read HOSTILE_CLEAN task would build it concurrently inside the user's directory
        if (params.host_hostile_reference_dir && !file("${params.host_hostile_reference_dir}/${params.host_hostile_index}.mmi").exists()) {
            MINIMAP2_HOSTILE_INDEX(
                ch_long_reads.first().map { _meta, _reads ->
                    [[id: 'host'], file("${params.host_hostile_reference_dir}/${params.host_hostile_index}.fa.gz", checkIfExists: true)]
                }
            )
            ch_longread_hostile_reference = MINIMAP2_HOSTILE_INDEX.out.index
                .map { _meta, index -> [index.name, index] }
                .first()
        }
    }
    else if (val_host_tool == 'hostile') {
        // only build the index for the read types that are present
        BOWTIE2_HOSTILE_BUILD(ch_short_reads.first().map { _meta, _reads -> [[id: 'host'], host_fasta] })
        ch_shortread_hostile_reference = BOWTIE2_HOSTILE_BUILD.out.index
            .map { _meta, index_dir -> ["bowtie2/${host_fasta.baseName}", index_dir] }
            .first()

        MINIMAP2_HOSTILE_INDEX(ch_long_reads.first().map { _meta, _reads -> [[id: 'host'], host_fasta] })
        ch_longread_hostile_reference = MINIMAP2_HOSTILE_INDEX.out.index
            .map { _meta, index -> [index.name, index] }
            .first()
    }
    else {
        ch_shortread_hostile_reference = channel.empty()
        ch_longread_hostile_reference = channel.empty()
    }

    emit:
    shortread_deacon_index      = ch_shortread_deacon_index      // [val(meta), path(index)]
    longread_deacon_index       = ch_host_deacon_index           // [val(meta), path(index)]
    shortread_hostile_reference = ch_shortread_hostile_reference // [val(index_name), path(reference)]
    longread_hostile_reference  = ch_longread_hostile_reference  // [val(index_name), path(reference)]
}
