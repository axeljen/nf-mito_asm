include { prepare_mito_alignment; mafft_mito; validate_mito_alignment; iqtree_mito } from '../modules/mito_utils/phylogeny'

workflow MITO_PHYLOGENY {
    take:
    final_fasta

    main:
    // A queue batch lets downstream filters close cleanly when no analysis can run.
    prepare_mito_alignment(final_fasta.map { _s, _dt, fa -> fa }.collect().flatMap { files -> [files] })
    eligible = prepare_mito_alignment.out.results.map { fasta, report ->
        def rows = report.splitCsv(header: true, sep: '\t')
        rows.findAll { it.status != 'included' }.each { row ->
            log.warn "Sample '${row.sample}' excluded from alignment/tree: ${row.status}"
        }
        def n = rows.count { it.status == 'included' }
        if (n < 2) {
            log.warn "Skipping MAFFT: at least two eligible samples are required (found ${n})"
        }
        if (WorkflowUtils.parseBooleanParam(params.output_tree, 'output_tree') && n < 4) {
            log.warn "Skipping IQ-TREE ultrafast bootstrap: at least four eligible samples are required (found ${n})"
        }
        tuple(n, fasta)
    }
    mafft_mito(eligible.filter { n, _fa -> n >= 2 })
    validate_mito_alignment(mafft_mito.out.alignment)
    tree = channel.empty()
    consensus = channel.empty()
    tree_working = channel.empty()
    if (WorkflowUtils.parseBooleanParam(params.output_tree, 'output_tree')) {
        iqtree_mito(validate_mito_alignment.out.alignment
            .filter { n, _fa -> n >= 4 }
            .map { _n, fa -> fa })
        tree = iqtree_mito.out.tree
        consensus = iqtree_mito.out.consensus
        tree_working = iqtree_mito.out.working
    }

    emit:
    alignment = validate_mito_alignment.out.alignment.map { _n, fa -> fa }
    tree = tree
    consensus = consensus
    eligibility = prepare_mito_alignment.out.results.map { _fa, report -> report }
    alignment_input = prepare_mito_alignment.out.results.map { fa, _report -> fa }
    mafft_log = mafft_mito.out.log
    raw_alignment = mafft_mito.out.alignment.map { _n, fa, _input -> fa }
    tree_working = tree_working
}
