/*
 * Post-assembly helpers: circularization check and start-position shift.
 * Both scripts live in bin/ and only need a plain python3 (standard library).
 * They are fast, so the stub blocks run the real scripts too.
 */

process circularize {
    tag "$sample_id"
    label 'thin_short'

    input:
    tuple val(sample_id), val(datatype), path(mitofinder_dir)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}.circ.fasta"), path("${sample_id}.circ.tsv"), emit: results

    script:
    """
    circularize.py \\
        --sample ${sample_id} \\
        --mitofinder_dir ${mitofinder_dir} \\
        --min_overlap ${params.circ_min_overlap} \\
        --max_overlap ${params.circ_max_overlap} \\
        --out_fasta ${sample_id}.circ.fasta \\
        --out_tsv ${sample_id}.circ.tsv
    """

    stub:
    """
    circularize.py \\
        --sample ${sample_id} \\
        --mitofinder_dir ${mitofinder_dir} \\
        --min_overlap ${params.circ_min_overlap} \\
        --max_overlap ${params.circ_max_overlap} \\
        --out_fasta ${sample_id}.circ.fasta \\
        --out_tsv ${sample_id}.circ.tsv
    """
}

process rotate_mito {
    tag "$sample_id"
    label 'thin_short'

    input:
    tuple val(sample_id), val(datatype), path(circ_fasta), path(circ_tsv)
    path(reference)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}.fasta"), emit: fasta
    tuple val(sample_id), val(datatype), path("${sample_id}.summary.tsv"), emit: summary

    script:
    def force = WorkflowUtils.parseBooleanParam(params.force_shift_startpos, 'force_shift_startpos') ? '--force' : ''
    def defer = WorkflowUtils.parseBooleanParam(params.scaffold_incomplete, 'scaffold_incomplete') ? '--defer_linear' : ''
    def dtype = datatype == '1' ? 'modern' : (datatype == '2' ? 'historical' : datatype)
    """
    rotate_mito.py \\
        --sample ${sample_id} \\
        --data_type ${dtype} \\
        --fasta ${circ_fasta} \\
        --circ_tsv ${circ_tsv} \\
        --reference ${reference} \\
        ${defer} \\
        --anchor_len ${params.rotation_anchor_len} \\
        --min_score ${params.rotation_min_score} \\
        ${force} \\
        --out_fasta ${sample_id}.fasta \\
        --out_tsv ${sample_id}.summary.tsv
    """

    stub:
    def force = WorkflowUtils.parseBooleanParam(params.force_shift_startpos, 'force_shift_startpos') ? '--force' : ''
    def defer = WorkflowUtils.parseBooleanParam(params.scaffold_incomplete, 'scaffold_incomplete') ? '--defer_linear' : ''
    def dtype = datatype == '1' ? 'modern' : (datatype == '2' ? 'historical' : datatype)
    """
    rotate_mito.py \\
        --sample ${sample_id} \\
        --data_type ${dtype} \\
        --fasta ${circ_fasta} \\
        --circ_tsv ${circ_tsv} \\
        --reference ${reference} \\
        ${defer} \\
        --anchor_len ${params.rotation_anchor_len} \\
        --min_score ${params.rotation_min_score} \\
        ${force} \\
        --out_fasta ${sample_id}.fasta \\
        --out_tsv ${sample_id}.summary.tsv
    """
}
