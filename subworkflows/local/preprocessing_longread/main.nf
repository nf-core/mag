/*
 * LONGREAD_PREPROCESSING: Preprocessing and QC for long reads
 */

include { NANOPLOT as NANOPLOT_RAW         } from '../../../modules/nf-core/nanoplot/main'
include { NANOPLOT as NANOPLOT_FILTERED    } from '../../../modules/nf-core/nanoplot/main'
include { NANOLYSE                         } from '../../../modules/nf-core/nanolyse/main'
include { PORECHOP_PORECHOP                } from '../../../modules/nf-core/porechop/porechop/main'
include { PORECHOP_ABI                     } from '../../../modules/nf-core/porechop/abi/main'
include { FILTLONG                         } from '../../../modules/nf-core/filtlong'
include { CHOPPER                          } from '../../../modules/nf-core/chopper'
include { NANOQ                            } from '../../../modules/nf-core/nanoq'
include { CAT_FASTQ as CAT_FASTQ_LONGREADS } from '../../../modules/nf-core/cat/fastq/main'

// include other subworkflows here
include { FASTQ_DECONTAMINATE_DEACON_HOSTILE } from '../../nf-core/fastq_decontaminate_deacon_hostile/main'

workflow LONGREAD_PREPROCESSING {
    take:
    ch_raw_long_reads // [val(meta), path(fastq)]                (mandatory)
    ch_short_reads    // [val(meta), path(fastq1), path(fastq2)]
    ch_lambda_db      // [val(meta), path(fasta)]
    ch_deacon_index      // [val(meta), path(index)]
    ch_hostile_reference // [val(index_name), path(reference_dir)]
    val_host_tool        // val(string): 'deacon', 'hostile' or null
    val_skip_qc       // val(boolean)

    main:
    ch_versions = channel.empty()
    ch_multiqc_files = channel.empty()
    ch_publish_adaptertrimming = channel.empty()
    ch_publish_filtering = channel.empty()
    ch_publish_nanolyse = channel.empty()
    ch_publish_nanolyse_reads = channel.empty()
    ch_publish_filtering_reads = channel.empty()
    ch_publish_hostremoval = channel.empty()
    ch_publish_hostremoval_reads = channel.empty()

    NANOPLOT_RAW(
        ch_raw_long_reads
    )
    ch_versions = ch_versions.mix(NANOPLOT_RAW.out.versions)
    ch_publish_nanoplot = NANOPLOT_RAW.out.html.mix(NANOPLOT_RAW.out.png, NANOPLOT_RAW.out.txt)

    if (!params.assembly_input) {
        if (!(params.skip_longread_adapter_trimming || params.skip_adapter_trimming) && !val_skip_qc) {
            ch_long_reads_by_platform = ch_raw_long_reads.branch { meta, _reads ->
                ont: meta.lr_platform in ['OXFORD_NANOPORE', 'OXFORD_NANOPORE_HQ']
                pb: meta.lr_platform in ['PACBIO_CLR', 'PACBIO_HIFI']
            }
            ch_long_reads = channel.empty()

            // PacBio reads bypass adapter trimming for now, as there is no tool for that.
            ch_long_reads = ch_long_reads.mix(ch_long_reads_by_platform.pb)

            if (params.longread_adaptertrimming_tool && params.longread_adaptertrimming_tool == 'porechop_abi') {
                PORECHOP_ABI(
                    ch_long_reads_by_platform.ont,
                    [],
                )
                ch_versions = ch_versions.mix(PORECHOP_ABI.out.versions)
                ch_long_reads = ch_long_reads.mix(PORECHOP_ABI.out.reads)
                ch_multiqc_files = ch_multiqc_files.mix(PORECHOP_ABI.out.log)
                ch_publish_adaptertrimming = PORECHOP_ABI.out.reads
            }
            else if (params.longread_adaptertrimming_tool == 'porechop') {
                PORECHOP_PORECHOP(
                    ch_long_reads_by_platform.ont
                )
                ch_versions = ch_versions.mix(PORECHOP_PORECHOP.out.versions)
                ch_long_reads = ch_long_reads.mix(PORECHOP_PORECHOP.out.reads)
                ch_multiqc_files = ch_multiqc_files.mix(PORECHOP_PORECHOP.out.log)
                ch_publish_adaptertrimming = PORECHOP_PORECHOP.out.reads
            }
        }
        else {
            ch_long_reads = ch_raw_long_reads
        }

        if (!params.keep_lambda && params.longread_filtering_tool != 'chopper' && !val_skip_qc) {
            NANOLYSE(
                ch_long_reads,
                ch_lambda_db,
            )
            ch_versions = ch_versions.mix(NANOLYSE.out.versions)
            ch_long_reads = NANOLYSE.out.fastq
            ch_publish_nanolyse = NANOLYSE.out.log
            ch_publish_nanolyse_reads = NANOLYSE.out.fastq
        }
        if (!params.skip_longread_filtering && !val_skip_qc) {
            if (params.longread_filtering_tool == 'filtlong') {
                if (params.filtlong_filtering_by_shortreads) {
                    // join long and short reads by sample name
                    ch_short_reads_tmp = ch_short_reads.map { meta, sr -> [meta.id, sr] }

                    ch_short_and_long_reads = ch_long_reads
                        .map { meta, lr -> [meta.id, meta, lr] }
                        .join(ch_short_reads_tmp, by: 0, remainder: true)
                        .filter { row -> row[1] != null } // filter out samples with no long reads
                        .map { _id, meta_lr, lr, sr -> [meta_lr, sr ? sr : [], lr] }
                    // should not occur for single-end, since SPAdes (hybrid) does not support single-end
                }
                else {
                    // filter long reads on their own Phred scores, ignoring short reads
                    ch_short_and_long_reads = ch_long_reads.map { meta, lr -> [meta, [], lr] }
                }

                FILTLONG(
                    ch_short_and_long_reads
                )
                ch_versions = ch_versions.mix(FILTLONG.out.versions)
                ch_long_reads = FILTLONG.out.reads
                ch_multiqc_files = ch_multiqc_files.mix(FILTLONG.out.log)
                ch_publish_filtering_reads = FILTLONG.out.reads
            }
            else if (params.longread_filtering_tool == 'nanoq') {
                NANOQ(
                    ch_long_reads,
                    'fastq.gz',
                )
                ch_versions = ch_versions.mix(NANOQ.out.versions)
                ch_long_reads = NANOQ.out.reads
                ch_multiqc_files = ch_multiqc_files.mix(NANOQ.out.stats)
                ch_publish_filtering = NANOQ.out.stats
                ch_publish_filtering_reads = NANOQ.out.reads
            }
            else if (params.longread_filtering_tool == 'chopper') {
                CHOPPER(
                    ch_long_reads,
                    ch_lambda_db,
                )
                ch_versions = ch_versions.mix(CHOPPER.out.versions)
                ch_long_reads = CHOPPER.out.fastq
                ch_publish_filtering_reads = CHOPPER.out.fastq
            }
        }

        // host removal long reads
        if (val_host_tool) {
            // single_end is only set for long reads when runs are merged, but Deacon and Hostile need it now
            ch_long_reads = ch_long_reads.map { meta, reads -> [meta + [single_end: true], reads] }
            FASTQ_DECONTAMINATE_DEACON_HOSTILE(
                ch_long_reads,
                ch_long_reads.combine(ch_deacon_index).map { meta, _reads, _index_meta, index -> [meta, index] },
                val_host_tool == 'hostile' ? ch_hostile_reference : [],
                null,
                val_host_tool,
            )
            ch_long_reads = FASTQ_DECONTAMINATE_DEACON_HOSTILE.out.fastq_filtered
            ch_host_logs = FASTQ_DECONTAMINATE_DEACON_HOSTILE.out.summary.mix(FASTQ_DECONTAMINATE_DEACON_HOSTILE.out.json)
            ch_multiqc_files = ch_multiqc_files.mix(ch_host_logs)
            ch_publish_hostremoval = ch_host_logs
            ch_publish_hostremoval_reads = ch_long_reads
        }

        /**
         * Conditions for *not* running NANOPLOT_FILTERED:
         * - No host removal and skip_qc (params.skip_longread_qc)
         * - No host removal and *all* --keep_lambda, --skip_longread_adapter_trimming, --skip_longread_filtering
         */
        if (!(val_skip_qc && !val_host_tool)) {
            if (!((params.skip_longread_adapter_trimming || params.skip_adapter_trimming) && params.skip_longread_filtering && params.keep_lambda && !val_host_tool)) {
                NANOPLOT_FILTERED(ch_long_reads)
                ch_versions = ch_versions.mix(NANOPLOT_FILTERED.out.versions)
                ch_publish_nanoplot = ch_publish_nanoplot.mix(NANOPLOT_FILTERED.out.html, NANOPLOT_FILTERED.out.png, NANOPLOT_FILTERED.out.txt)
            }
        }

        ch_long_reads_for_merge = ch_long_reads
    }
    else {
        ch_long_reads_for_merge = ch_raw_long_reads
    }

    // Run merging
    ch_long_reads_forcat = ch_long_reads_for_merge
        .map { meta, reads ->
            def meta_new = meta - meta.subMap('run')
            meta_new.single_end = true
            [meta_new, reads]
        }
        .groupTuple()
        .branch { _meta, reads ->
            cat: reads.size() >= 2
            skip_cat: true
        }
    // Sort runs by file name, so they are concatenated in the same order in every execution
    CAT_FASTQ_LONGREADS(ch_long_reads_forcat.cat.map { meta, reads -> [meta, reads.toSorted { files -> [files].flatten()[0].getName() }.flatten()] })
    ch_versions = ch_versions.mix(CAT_FASTQ_LONGREADS.out.versions)

    ch_long_reads = CAT_FASTQ_LONGREADS.out.reads.mix(ch_long_reads_forcat.skip_cat.map { meta, reads -> [meta, reads[0]] })

    emit:
    long_reads                = ch_long_reads
    versions                  = ch_versions
    multiqc_files             = ch_multiqc_files
    publish                   = ch_publish_adaptertrimming.map { meta, f -> [meta, [adaptertrimming: f]] }
        .mix(
            ch_publish_filtering.map { meta, f -> [meta, [filtering: f]] },
            ch_publish_filtering_reads.map { meta, f -> [meta, [filtering_reads: f]] },
            ch_publish_nanolyse.map { f -> [[:], [nanolyse: f]] },
            ch_publish_nanolyse_reads.map { meta, f -> [meta, [nanolyse_reads: f]] },
            ch_publish_nanoplot.map { meta, f -> [meta, [nanoplot: f]] },
            ch_publish_hostremoval.map { meta, f -> [meta, [hostremoval: f]] },
            ch_publish_hostremoval_reads.map { meta, f -> [meta, [hostremoval_reads: f]] },
        ) // [val(meta), val(record)]
}
