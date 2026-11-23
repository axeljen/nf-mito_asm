#!/usr/bin/env nextflow

// ═══════════════════════════════════════════════════════════════════════════════
//                   SUBWORKFLOW: PREPROCESS_MODERN
//
// Purpose: trim modern reads with fastp, removing duplicates in the same run
//          when --deduplicate_reads is set
// ═══════════════════════════════════════════════════════════════════════════════

include { fastp } from '../modules/fastp/trimming'

workflow PREPROCESS_MODERN {
    take:
    ch_input_modern        // tuple: [sample_id, data_type, read_1, read_2]  (one per sample, lanes/libraries concatenated)

    main:
    fastp(ch_input_modern)

    emit:
    clean_reads = fastp.out.reads   // tuple: [sample_id, data_type, read_1, read_2]
}
