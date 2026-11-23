process scaffold_mito {
    tag "$sample_id"
    label 'thin_short'

    input:
    tuple val(sample_id), val(datatype), path(fasta, stageAs: 'input.fasta'), path(summary, stageAs: 'input.summary.tsv')
    path(reference)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}.fasta"), emit: fasta
    tuple val(sample_id), val(datatype), path("${sample_id}.summary.tsv"), emit: summary
    tuple val(sample_id), val(datatype), path("${sample_id}_scaffolding"), emit: reports

    script:
    def cleanup = WorkflowUtils.parseBooleanParam(params.delete_scaffolding_bam, 'delete_scaffolding_bam') ? '--delete_bam' : ''
    """
    scaffold_mito.py \\
        --sample '${sample_id}' \\
        --fasta '${fasta}' \\
        --summary '${summary}' \\
        --reference '${reference}' \\
        --conflicts '${params.scaffold_conflicts}' \\
        --min_identity ${params.scaffold_min_identity} \\
        --min_aligned_length ${params.scaffold_min_aligned_length} \\
        --threads ${task.cpus} \\
        ${cleanup} \\
        --out_fasta '${sample_id}.fasta' \\
        --out_summary '${sample_id}.summary.tsv' \\
        --reports '${sample_id}_scaffolding'
    """

    stub:
    """
    mkdir -p '${sample_id}_scaffolding'
    cp '${fasta}' '${sample_id}.fasta'
    cp '${summary}' '${sample_id}.summary.tsv'
    printf 'sample\\tscaffold_status\\n${sample_id}\\tstub_not_scaffolded\\n' > '${sample_id}_scaffolding/status.tsv'
    """
}
