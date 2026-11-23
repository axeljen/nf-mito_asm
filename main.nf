#!/usr/bin/env nextflow

// ═══════════════════════════════════════════════════════════════════════════════
//
//  nf-mito_asm  —  mitogenome assembly from modern and historical short reads
//
//  raw reads ──► concatenate all lanes/libraries per sample
//            ──► modern: fastp (+ --dedup) / historical: AdapterRemoval --collapse (+ fastp --dedup)
//            ──► optional subsampling (--max_reads, -1 to skip)
//            ──► MitoFinder (--adjust-direction by default) or GetOrganelle
//            ──► circularization check / overlap trimming
//            ──► shift to the reference start position
//            ──► re-annotation of the shifted mitogenome
//
// ═══════════════════════════════════════════════════════════════════════════════

include { DOWNLOAD_READS } from './subworkflows/download_reads'
include { concat_sample_reads } from './modules/concat_libs/concat_libs'
include { PREPROCESS_MODERN } from './subworkflows/preprocess_modern'
include { PREPROCESS_HISTORICAL } from './subworkflows/preprocess_historical'
include { ASSEMBLE_MITO } from './subworkflows/assemble_mito'
include { MITO_PHYLOGENY } from './subworkflows/mito_phylogeny'

/*
 * Parse input sample sheet (copied from map_and_call)
 * Columns: sample_id, library, data_type, read_1, read_2
 * (semicolon, comma, tab, or whitespace separated)
 * read_1 may be an SRA run accession (SRR/ERR/DRR), with read_2 empty or 'null'.
 */
def parse_input(metadata_file) {
    def sheet = WorkflowUtils.prepareSampleSheet(metadata_file)
    return channel
        .fromPath(sheet.path)
        .splitCsv(header: true, sep: sheet.sep)
        .filter { row -> !row.sample_id.startsWith('#') }
        .map { row ->
            def data_type = row.data_type?.trim()
            def sample_id = row.sample_id
            def library = row.library

            if (!(data_type in ['1', '2'])) {
                error "data_type must be 1 (modern) or 2 (historical), got '${data_type}' for sample '${sample_id}'"
            }

            def read_1_value = row.read_1?.trim()
            def read_2_value = row.read_2?.trim()
            def is_sra = read_1_value ==~ /(?:SRR|ERR|DRR)\d+/
            if (is_sra && read_2_value && !read_2_value.equalsIgnoreCase('null')) {
                error "SRA accession '${read_1_value}' requires an empty read_2 for sample '${sample_id}'"
            }
            if (!is_sra && (!read_2_value || read_2_value.equalsIgnoreCase('null'))) {
                error "Local reads require both read_1 and read_2 for sample '${sample_id}'"
            }
            def read_1_path = params.reads_dir ? "${params.reads_dir}/${read_1_value}" : read_1_value
            def read_2_path = params.reads_dir ? "${params.reads_dir}/${read_2_value}" : read_2_value

            def read_1 = is_sra ? read_1_value : file(read_1_path, checkIfExists: true)
            def read_2 = is_sra ? null : file(read_2_path, checkIfExists: true)
            return [sample_id, data_type, library, read_1, read_2]
        }
        // add lane information if multiple entries per sample_id
        .groupTuple(by: 0)
        .flatMap { sample_id, data_type, library, reads_1, reads_2 ->
            // one assembly per sample, so all rows of a sample must share a data type
            if (data_type.unique(false).size() > 1) {
                error "Sample '${sample_id}' has rows with different data_type values; one assembly is made per sample, so use one data_type per sample_id"
            }
            if (data_type.size() == 1) {
                return [[sample_id, 'single_lane', data_type[0], library[0], reads_1[0], reads_2[0]]]
            } else {
                return (0..<data_type.size()).collect { idx ->
                    [sample_id, "${idx + 1}", data_type[idx], library[idx], reads_1[idx], reads_2[idx]]
                }
            }
        }
}

workflow {
    main:

    if (!params.input) {
        error "Please provide a sample sheet with --input"
    }
    if (!params.reference_mito) {
        error "Please provide a reference mitogenome in GenBank format with --reference_mito"
    }
    if (params.containsKey('rotation_reference') || params.containsKey('rotation_ref_record')) {
        error "--rotation_reference and --rotation_ref_record have been removed. Use --reference_mito throughout; the first record defines the scaffold backbone and start position."
    }
    // Params are write-once: validate here, and parse at each use rather than reassigning.
    [
        'scaffold_incomplete', 'delete_scaffolding_bam', 'output_gb',
        'output_alignment', 'output_tree', 'skip_reannotation', 'store_cleanreads',
        'deduplicate_reads', 'force_shift_startpos', 'adjust_direction',
        'keep_mitofinder_workdir', 'keep_getorganelle_workdir'
    ].each { name -> WorkflowUtils.parseBooleanParam(params[name], name) }
    def output_gb = WorkflowUtils.parseBooleanParam(params.output_gb, 'output_gb')
    def output_alignment = WorkflowUtils.parseBooleanParam(params.output_alignment, 'output_alignment')
    def output_tree = WorkflowUtils.parseBooleanParam(params.output_tree, 'output_tree')
    def skip_reannotation = WorkflowUtils.parseBooleanParam(params.skip_reannotation, 'skip_reannotation')
    if (output_gb && skip_reannotation) {
        error "--output_gb requires final re-annotation; remove --skip_reannotation"
    }
    if (output_tree && (!(params.iqtree_bootstrap.toString() ==~ /[1-9]\d*/) ||
            params.iqtree_bootstrap.toString().toLong() < 1000)) {
        error "--iqtree_bootstrap must be an integer >= 1000 for ultrafast bootstrap"
    }
    if (!(params.iqtree_seed.toString() ==~ /[1-9]\d*/)) {
        error "--iqtree_seed must be a positive integer"
    }
    if (!(params.scaffold_conflicts in ['N', 'iupac'])) {
        error "--scaffold_conflicts must be 'N' or 'iupac'"
    }
    def scaffold_identity = params.scaffold_min_identity.toString()
    if (!(scaffold_identity ==~ /(?:0(?:\.\d+)?|1(?:\.0+)?)/) || scaffold_identity.toBigDecimal() <= 0) {
        error "--scaffold_min_identity must be > 0 and <= 1"
    }
    if (!(params.scaffold_min_aligned_length.toString() ==~ /[1-9]\d*/)) {
        error "--scaffold_min_aligned_length must be a positive integer"
    }
    if (!(params.assembly_tool in ['mitofinder', 'getorganelle'])) {
        error "--assembly_tool must be 'mitofinder' or 'getorganelle', got '${params.assembly_tool}'"
    }
    if (!((params.max_reads as String) ==~ /-1|[1-9]\d*/)) {
        error "--max_reads must be a positive number of reads / read pairs, or -1 to skip subsampling, got '${params.max_reads}'"
    }
    def ref_file = file(params.reference_mito, checkIfExists: true)
    def first_line = ref_file.withReader { r -> r.readLine() }
    // MitoFinder (assembly or re-annotation) needs GenBank, and so does GetOrganelle
    // unless a GetOrganelle database is given (the label genes come from the GenBank features)
    def needs_genbank = params.assembly_tool == 'mitofinder' || !skip_reannotation || !params.getorganelle_db
    if (needs_genbank && !first_line?.startsWith('LOCUS')) {
        error "--reference_mito must be a GenBank (.gb) file (needed by MitoFinder, and by GetOrganelle without --getorganelle_db): ${params.reference_mito}"
    }
    if (!first_line?.startsWith('LOCUS') && !first_line?.startsWith('>')) {
        error "--reference_mito must be a GenBank or FASTA file: ${params.reference_mito}"
    }
    ch_reference = channel.value(ref_file)

    // ─────────────────────────────────────────────────────────────────────────────
    // Input: local reads + SRA downloads
    // ─────────────────────────────────────────────────────────────────────────────
    sources = parse_input(params.input)
        .branch { _sample_id, _lane, _data_type, _library, _read_1, read_2 ->
            sra: read_2 == null
            local: true
        }
    DOWNLOAD_READS(sources.sra.map { sample_id, lane, data_type, library, sra_id, _read_2 ->
        tuple(sample_id, lane, data_type, library, sra_id)
    })

    // ─────────────────────────────────────────────────────────────────────────────
    // 1) Concatenate all lanes and libraries of a sample into one R1/R2 pair
    //    (samples with a single read pair are passed on as they are)
    // ─────────────────────────────────────────────────────────────────────────────
    ch_sample_reads = sources.local
        .mix(DOWNLOAD_READS.out.fastq_files)
        .map { sample_id, _lane, data_type, _library, r1, r2 -> tuple(sample_id, data_type, r1, r2) }
        .groupTuple(by: 0)
        .map { sample_id, data_types, r1s, r2s ->
            // keep R1/R2 in matching order
            def pairs = [r1s, r2s].transpose().sort { a, b -> a[0].name <=> b[0].name }
            tuple(sample_id, data_types[0], pairs.collect { p -> p[0] }, pairs.collect { p -> p[1] })
        }
        .branch { _sample_id, _data_type, r1s, _r2s ->
            single: r1s.size() == 1
            multi: true
        }
    concat_sample_reads(ch_sample_reads.multi)

    ch_input = concat_sample_reads.out.reads
        .mix(ch_sample_reads.single.map { sample_id, data_type, r1s, r2s -> tuple(sample_id, data_type, r1s[0], r2s[0]) })
        .branch { _sample_id, data_type, _r1, _r2 ->
            modern: data_type == '1'
            historical: data_type == '2'
        }

    // ─────────────────────────────────────────────────────────────────────────────
    // 2) Trimming (+ optional deduplication, --deduplicate_reads)
    //    modern: fastp; historical: AdapterRemoval --collapse, then fastp --dedup.
    //    Only the collapsed historical reads are assembled (MitoFinder -s / GetOrganelle -u).
    // ─────────────────────────────────────────────────────────────────────────────
    PREPROCESS_MODERN(ch_input.modern)
    PREPROCESS_HISTORICAL(ch_input.historical)

    // ─────────────────────────────────────────────────────────────────────────────
    // 3) Subsampling, 4) assembly, circularization, start shift, re-annotation
    // ─────────────────────────────────────────────────────────────────────────────
    ASSEMBLE_MITO(PREPROCESS_MODERN.out.clean_reads, PREPROCESS_HISTORICAL.out.clean_collapsed, ch_reference)

    ch_alignment = channel.empty()
    ch_tree = channel.empty()
    ch_analysis_working = channel.empty()
    if (output_alignment || output_tree) {
        MITO_PHYLOGENY(ASSEMBLE_MITO.out.final_fasta)
        ch_alignment = MITO_PHYLOGENY.out.alignment
        ch_tree = MITO_PHYLOGENY.out.tree.mix(MITO_PHYLOGENY.out.consensus)
        ch_analysis_working = MITO_PHYLOGENY.out.eligibility
            .mix(MITO_PHYLOGENY.out.alignment_input)
            .mix(MITO_PHYLOGENY.out.mafft_log)
            .mix(MITO_PHYLOGENY.out.raw_alignment)
            .mix(MITO_PHYLOGENY.out.tree_working)
    }

    clean_reads = PREPROCESS_MODERN.out.clean_reads
        .mix(PREPROCESS_HISTORICAL.out.clean_collapsed)

    publish:
    clean_reads = clean_reads
    assembly_results = ASSEMBLE_MITO.out.assembly
    circularized = ASSEMBLE_MITO.out.circularized
    scaffolding = ASSEMBLE_MITO.out.scaffolding
    final_fasta = ASSEMBLE_MITO.out.final_fasta
    annotation_working = ASSEMBLE_MITO.out.annotation
    annotation_gff = ASSEMBLE_MITO.out.annotation_gff
    annotation_gb = ASSEMBLE_MITO.out.annotation_gb
    genes = ASSEMBLE_MITO.out.genes
    detailed_summary = ASSEMBLE_MITO.out.detailed_summary
    alignment = ch_alignment
    internal_alignment = ch_alignment
    tree = ch_tree
    analysis_working = ch_analysis_working
    summary = ASSEMBLE_MITO.out.summary
}

// ═══════════════════════════════════════════════════════════════════════════════
//                             OUTPUT DEFINITIONS
// ═══════════════════════════════════════════════════════════════════════════════

output {
    clean_reads {
        enabled WorkflowUtils.parseBooleanParam(params.store_cleanreads, 'store_cleanreads')
        path "working_files/clean_reads"
    }
    assembly_results {
        path "working_files/${params.assembly_tool}"
    }
    circularized {
        path "working_files/circularized"
    }
    scaffolding {
        path "working_files/scaffolding"
    }
    final_fasta {
        path "00_mitogenomes"
    }
    annotation_working {
        path "working_files/annotation"
    }
    annotation_gff {
        path "01_annotations"
    }
    annotation_gb {
        enabled WorkflowUtils.parseBooleanParam(params.output_gb, 'output_gb')
        path "01_annotations"
    }
    genes {
        path "02_mt_genes"
    }
    detailed_summary {
        path "working_files/detailed_summary"
    }
    alignment {
        enabled WorkflowUtils.parseBooleanParam(params.output_alignment, 'output_alignment')
        path "03_aligned_mitogenomes"
    }
    internal_alignment {
        enabled !WorkflowUtils.parseBooleanParam(params.output_alignment, 'output_alignment')
        path "working_files/alignment"
    }
    tree {
        path "04_tree"
    }
    analysis_working {
        path "working_files/phylogeny"
    }
    summary {
        path "."
    }
}
