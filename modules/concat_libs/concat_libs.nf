/*
 * Concatenate all read files (lanes and libraries) of one sample into a
 * single R1/R2 pair, before trimming.
 *
 * Gzipped files are concatenated as they are (multi-member gzip); plain FASTQ
 * files are compressed on the fly, so gzipped and plain inputs can be mixed.
 * Inputs are staged in numbered folders, so files with the same name from
 * different lanes do not collide.
 */

process concat_sample_reads {
    tag "$sample_id"
    label 'thin_short'

    input:
    tuple val(sample_id), val(datatype), path(reads1, stageAs: 'r1_?/*'), path(reads2, stageAs: 'r2_?/*')

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}_concat_R1.fastq.gz"), path("${sample_id}_concat_R2.fastq.gz"), emit: reads

    script:
    """
    set -euo pipefail
    as_gz() {
        for f in "\$@"; do
            if [[ \$(head -c2 "\$f" | od -An -tx1 | tr -d ' \\n') == 1f8b ]]; then
                cat "\$f"
            else
                gzip -c "\$f"
            fi
        done
    }
    as_gz ${reads1} > ${sample_id}_concat_R1.fastq.gz
    as_gz ${reads2} > ${sample_id}_concat_R2.fastq.gz
    """

    stub:
    """
    touch ${sample_id}_concat_R1.fastq.gz ${sample_id}_concat_R2.fastq.gz
    """
}
