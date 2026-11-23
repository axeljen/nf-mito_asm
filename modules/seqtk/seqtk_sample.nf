/*
 * Subsample the read set used for assembly to params.max_reads reads
 * (historical, single-end) or read pairs (modern). Only run when
 * params.max_reads > 0; with -1 the reads are passed on unchanged.
 *
 * R1 and R2 are subsampled with the same seed, which keeps the pairs in sync
 * (seqtk sampling is deterministic given seed + read order).
 */

process subsample_reads_paired {
    tag "$sample_id"
    label 'medium_short'

    input:
    tuple val(sample_id), val(datatype), path(reads1), path(reads2)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}_sub_R1.fastq.gz"), path("${sample_id}_sub_R2.fastq.gz"), emit: reads

    script:
    """
    set -euo pipefail
    seqtk sample -s${params.subsample_seed} ${reads1} ${params.max_reads} | gzip -c > ${sample_id}_sub_R1.fastq.gz
    seqtk sample -s${params.subsample_seed} ${reads2} ${params.max_reads} | gzip -c > ${sample_id}_sub_R2.fastq.gz
    """

    stub:
    """
    touch ${sample_id}_sub_R1.fastq.gz ${sample_id}_sub_R2.fastq.gz
    """
}

process subsample_reads_single {
    tag "$sample_id"
    label 'medium_short'

    input:
    tuple val(sample_id), val(datatype), path(reads)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}_sub_SE.fastq.gz"), emit: reads

    script:
    """
    set -euo pipefail
    seqtk sample -s${params.subsample_seed} ${reads} ${params.max_reads} | gzip -c > ${sample_id}_sub_SE.fastq.gz
    """

    stub:
    """
    touch ${sample_id}_sub_SE.fastq.gz
    """
}
