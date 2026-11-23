process adapterremoval {
    tag "$sample_id"
    label "wide"

    //publishDir "results/adapterremoval", mode: 'copy'

    input:
    tuple val(sample_id), val(datatype), path(reads_1), path(reads_2)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}_trimmed_R1.fastq.gz"), path("${sample_id}_trimmed_R2.fastq.gz"), emit: trimmed_pairs
    tuple val(sample_id), val(datatype), path("${sample_id}_collapsed.fastq.gz"), emit: trimmed_collapsed
    tuple val(sample_id), val(datatype), path("${sample_id}_singletons.fastq.gz"), emit: trimmed_singletons

    script:
    """
    source task_tmp.sh ${params.use_scratch} "\${TASK_SCRATCH_ROOT:-${params.use_scratch ? params.scratch_dir ?: '' : ''}}"
    # Adapter trimming and read merging with adapterremoval
    AdapterRemoval --file1 ${reads_1} --file2 ${reads_2} \
        --threads 8 \
        --basename "\$TMPDIR/${sample_id}" \
        --trimns --trimqualities --collapse \
        --output1 ${sample_id}_trimmed_R1.fastq.gz \
        --output2 ${sample_id}_trimmed_R2.fastq.gz \
        --outputcollapsed ${sample_id}_collapsed.fastq.gz \
        --singleton ${sample_id}_singletons.fastq.gz \
        --minlength ${params.min_readlength} \
        --gzip


    """
    stub:
    """
    touch ${sample_id}_trimmed_R1.fastq.gz
    touch ${sample_id}_trimmed_R2.fastq.gz
    touch ${sample_id}_collapsed.fastq.gz
    touch ${sample_id}_singletons.fastq.gz
    """

}