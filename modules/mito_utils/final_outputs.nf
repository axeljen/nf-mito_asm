process summarize_mito {
    tag "$sample_id"
    label 'thin_short'

    input:
    tuple val(sample_id), val(datatype), path(fasta), path(details, stageAs: 'details.tsv'), path(circ_tsv), path(scaffolding)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}.summary.tsv"), emit: summary

    script:
    def placements = scaffolding ? "--placements '${scaffolding}/placements.tsv'" : ''
    """
    summarize_mito.py --sample '${sample_id}' --fasta '${fasta}' \\
        --details '${details}' --circularization '${circ_tsv}' \\
        ${placements} --output '${sample_id}.summary.tsv'
    """

    stub:
    """
    summarize_mito.py --sample '${sample_id}' --fasta '${fasta}' \\
        --details '${details}' --circularization '${circ_tsv}' \\
        --output '${sample_id}.summary.tsv'
    """
}

process export_annotations {
    tag "$sample_id"
    label 'thin_short'

    input:
    tuple val(sample_id), val(datatype), path(fasta), path(annotations)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}.gff"), emit: gff
    tuple val(sample_id), val(datatype), path("${sample_id}.genes.fasta"), emit: genes
    tuple val(sample_id), val(datatype), path("${sample_id}.gb"), optional: true, emit: gb

    script:
    def gb = WorkflowUtils.parseBooleanParam(params.output_gb, 'output_gb') ? '--output_gb' : ''
    """
    export_annotations.py --sample '${sample_id}' --fasta '${fasta}' \\
        --annotation_dir '${annotations}' --output_dir . ${gb}
    """

    stub:
    def gb = WorkflowUtils.parseBooleanParam(params.output_gb, 'output_gb') ? "touch '${sample_id}.gb'" : ''
    """
    printf '##gff-version 3\\n' > '${sample_id}.gff'
    touch '${sample_id}.genes.fasta'
    ${gb}
    """
}
