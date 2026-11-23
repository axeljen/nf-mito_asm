/*
 * Fastp - adapter trimming and quality filtering of paired (modern) reads,
 * with duplicate removal in the same run when params.deduplicate_reads is set.
 */

process fastp {
    tag "$sample_id"

    input:
    tuple val(sample_id), val(datatype), path(read1), path(read2)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}_trimmed_R1.fastq.gz"), path("${sample_id}_trimmed_R2.fastq.gz"), emit: reads
    tuple val(sample_id), val(datatype), path("${sample_id}.fastp.json"), emit: json
    tuple val(sample_id), val(datatype), path("${sample_id}.fastp.html"), emit: html

    script:
    def dedup = WorkflowUtils.parseBooleanParam(params.deduplicate_reads, 'deduplicate_reads') ? '--dedup' : ''
    """
    fastp \\
        --in1 ${read1} \\
        --in2 ${read2} \\
        --out1 ${sample_id}_trimmed_R1.fastq.gz \\
        --out2 ${sample_id}_trimmed_R2.fastq.gz \\
        --json ${sample_id}.fastp.json \\
        --html ${sample_id}.fastp.html \\
        --trim_front1 ${params.trim_front} \\
        --trim_front2 ${params.trim_front} \\
        --trim_tail1 ${params.trim_tail} \\
        --trim_tail2 ${params.trim_tail} \\
        --length_required ${params.min_readlength} \\
        --detect_adapter_for_pe \\
        ${dedup} \\
        --thread ${task.cpus}
    """

    stub:
    """
    touch ${sample_id}_trimmed_R1.fastq.gz ${sample_id}_trimmed_R2.fastq.gz
    touch ${sample_id}.fastp.json ${sample_id}.fastp.html
    """
}

/*
 * Fastp - duplicate removal only, for single-end reads (the collapsed
 * historical reads, already trimmed by AdapterRemoval). All of fastp's own
 * trimming and filtering is switched off.
 */

process fastp_dedup {
    tag "$sample_id"

    input:
    tuple val(sample_id), val(datatype), path(reads)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}_collapsed_dedup.fastq.gz"), emit: reads
    tuple val(sample_id), val(datatype), path("${sample_id}.fastp_dedup.json"), emit: json
    tuple val(sample_id), val(datatype), path("${sample_id}.fastp_dedup.html"), emit: html

    script:
    """
    fastp \\
        --in1 ${reads} \\
        --out1 ${sample_id}_collapsed_dedup.fastq.gz \\
        --json ${sample_id}.fastp_dedup.json \\
        --html ${sample_id}.fastp_dedup.html \\
        --dedup \\
        --disable_adapter_trimming \\
        --disable_quality_filtering \\
        --disable_length_filtering \\
        --disable_trim_poly_g \\
        --thread ${task.cpus}
    """

    stub:
    """
    touch ${sample_id}_collapsed_dedup.fastq.gz
    touch ${sample_id}.fastp_dedup.json ${sample_id}.fastp_dedup.html
    """
}
