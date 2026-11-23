#!/usr/bin/env nextflow

// ═══════════════════════════════════════════════════════════════════════════════
//                   SUBWORKFLOW: ASSEMBLE_MITO
//
// Purpose: optional subsampling → MitoFinder or
//          GetOrganelle assembly (--assembly_tool)
//          → circularization check → shift to the reference start position
//          → (optional) re-annotation of the shifted mitogenome
// ═══════════════════════════════════════════════════════════════════════════════

include { subsample_reads_paired; subsample_reads_single } from '../modules/seqtk/seqtk_sample'
include { mitofinder } from '../modules/mitofinder/mitofinder'
include { mitofinder_annotate } from '../modules/mitofinder/mitofinder'
include { getorganelle_prep_ref; getorganelle } from '../modules/getorganelle/getorganelle'
include { circularize; rotate_mito } from '../modules/mito_utils/mito_utils'
include { scaffold_mito } from '../modules/mito_utils/scaffold_mito'
include { summarize_mito; export_annotations } from '../modules/mito_utils/final_outputs'

workflow ASSEMBLE_MITO {
    take:
    ch_modern      // tuple: [sample_id, datatype, read_1, read_2]  (one per sample)
    ch_historical  // tuple: [sample_id, datatype, collapsed]       (one per sample)
    reference      // path: reference mitogenome(s), GenBank

    main:
    // ─────────────────────────────────────────────────────────────────────────────
    // Subsample to --max_reads reads / read pairs (skipped with --max_reads -1)
    // ─────────────────────────────────────────────────────────────────────────────
    if ((params.max_reads as long) > 0) {
        subsample_reads_paired(ch_modern)
        subsample_reads_single(ch_historical)
        modern_reads = subsample_reads_paired.out.reads
        historical_reads = subsample_reads_single.out.reads
    } else {
        modern_reads = ch_modern
        historical_reads = ch_historical
    }

    ch_asm_reads = modern_reads
        .map { s, dt, r1, r2 -> tuple(s, dt, [r1, r2]) }
        .mix(historical_reads.map { s, dt, se -> tuple(s, dt, [se]) })

    // ─────────────────────────────────────────────────────────────────────────────
    // Assembly (+ annotation, MitoFinder). Both give a folder with
    // <sample>_mtDNA_contig*.fasta + .infos.
    // ─────────────────────────────────────────────────────────────────────────────
    if (params.assembly_tool == 'getorganelle') {
        getorganelle_prep_ref(reference)
        go_config = params.getorganelle_db
            ? channel.value(file(params.getorganelle_db, checkIfExists: true))
            : channel.value([])
        getorganelle(ch_asm_reads, getorganelle_prep_ref.out.db, go_config)
        ch_assembly = getorganelle.out.results
    } else {
        mitofinder(ch_asm_reads, reference)
        ch_assembly = mitofinder.out.results
    }

    // ─────────────────────────────────────────────────────────────────────────────
    // Circularization check (trim terminal overlap) and start-position shift
    // ─────────────────────────────────────────────────────────────────────────────
    circularize(ch_assembly)

    rotate_mito(circularize.out.results, reference)

    ch_scaffolding = channel.empty()
    if (WorkflowUtils.parseBooleanParam(params.scaffold_incomplete, 'scaffold_incomplete')) {
        scaffold_mito(
            rotate_mito.out.fasta.join(rotate_mito.out.summary, by: [0, 1]),
            reference
        )
        ch_final = scaffold_mito.out.fasta
        ch_summary = scaffold_mito.out.summary
        ch_scaffolding = scaffold_mito.out.reports
    } else {
        ch_final = rotate_mito.out.fasta
        ch_summary = rotate_mito.out.summary
    }

    // ─────────────────────────────────────────────────────────────────────────────
    // Re-annotate the shifted genome so gene coordinates match the new start
    // ─────────────────────────────────────────────────────────────────────────────
    ch_annotation = channel.empty()
    ch_gff = channel.empty()
    ch_genes = channel.empty()
    ch_gb = channel.empty()
    if (!WorkflowUtils.parseBooleanParam(params.skip_reannotation, 'skip_reannotation')) {
        mitofinder_annotate(
            ch_final.filter { _s, _dt, fa -> fa.size() > 0 },
            reference
        )
        ch_annotation = mitofinder_annotate.out.results
        export_annotations(ch_final.join(ch_annotation, by: [0, 1]))
        ch_gff = export_annotations.out.gff
        ch_genes = export_annotations.out.genes
        ch_gb = export_annotations.out.gb
    }

    // ─────────────────────────────────────────────────────────────────────────────
    // Collected outputs
    // ─────────────────────────────────────────────────────────────────────────────
    summary_inputs = ch_final.join(ch_summary, by: [0, 1])
        .join(circularize.out.results.map { s, dt, _fa, tsv -> tuple(s, dt, tsv) }, by: [0, 1])
    if (WorkflowUtils.parseBooleanParam(params.scaffold_incomplete, 'scaffold_incomplete')) {
        summary_with_placements = summary_inputs.join(ch_scaffolding, by: [0, 1])
    } else {
        summary_with_placements = summary_inputs.map { s, dt, fa, detail, circ ->
            tuple(s, dt, fa, detail, circ, [])
        }
    }
    summarize_mito(summary_with_placements)

    summary = summarize_mito.out.summary
        .map { _s, _dt, tsv -> tsv }
        .collectFile(name: 'mito_summary.tsv', keepHeader: true, skip: 1, sort: { tsv -> tsv.name })

    emit:
    assembly       = ch_assembly
    circularized   = circularize.out.results
    final_fasta    = ch_final
    scaffolding    = ch_scaffolding
    annotation     = ch_annotation
    annotation_gff = ch_gff
    annotation_gb  = ch_gb
    genes          = ch_genes
    detailed_summary = ch_summary
    summary        = summary
}
