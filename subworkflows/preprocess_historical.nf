#!/usr/bin/env nextflow

// ═══════════════════════════════════════════════════════════════════════════════
//                   SUBWORKFLOW: PREPROCESS_HISTORICAL
//
// Purpose: trim and collapse historical reads with AdapterRemoval, then remove
//          duplicates from the collapsed reads with fastp when
//          --deduplicate_reads is set. Only the collapsed reads are assembled.
// ═══════════════════════════════════════════════════════════════════════════════

include { adapterremoval } from '../modules/adapterremoval/adapterremoval'
include { fastp_dedup } from '../modules/fastp/trimming'

workflow PREPROCESS_HISTORICAL {
    take:
    ch_input_historical    // tuple: [sample_id, data_type, read_1, read_2]  (one per sample, lanes/libraries concatenated)

    main:
    adapterremoval(ch_input_historical)

    if (WorkflowUtils.parseBooleanParam(params.deduplicate_reads, 'deduplicate_reads')) {
        fastp_dedup(adapterremoval.out.trimmed_collapsed)
        clean_collapsed = fastp_dedup.out.reads
    } else {
        clean_collapsed = adapterremoval.out.trimmed_collapsed
    }

    emit:
    clean_collapsed = clean_collapsed   // tuple: [sample_id, data_type, collapsed]
}
