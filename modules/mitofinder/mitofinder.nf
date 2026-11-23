/*
 * MitoFinder - de novo assembly + identification/annotation of mitochondrial contigs
 *
 * Modern samples:     -1 R1 -2 R2
 * Historical samples: -s collapsed reads
 *
 * MitoFinder writes everything to ./<sample_id>/. The Final_Results folder is
 * copied to <sample_id>_mitofinder/ (always created, empty if MitoFinder found
 * no mitochondrial contig) so that downstream steps can report the sample
 * rather than the pipeline failing.
 */

process mitofinder {
    tag "$sample_id"
    label 'mitofinder'

    input:
    tuple val(sample_id), val(datatype), path(reads)
    path(reference)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}_mitofinder"), emit: results

    script:
    def rl = reads instanceof List ? reads : [reads]
    def read_args = rl.size() == 2 ? "-1 ${rl[0]} -2 ${rl[1]}" : "-s ${rl[0]}"
    def mem = Math.max(1, (task.memory ? (task.memory.toGiga() * 0.9) : 4) as int)
    def adjust = WorkflowUtils.parseBooleanParam(params.adjust_direction, 'adjust_direction') ? '--adjust-direction' : ''
    def cleanup = WorkflowUtils.parseBooleanParam(params.keep_mitofinder_workdir, 'keep_mitofinder_workdir') ? '' : "rm -rf ${sample_id}"
    """
    run_mitofinder.sh ${params.mitofinder_cmd} \\
        -j ${sample_id} \\
        ${read_args} \\
        -r ${reference} \\
        -o ${params.genetic_code} \\
        --${params.assembler} \\
        -t ${params.trna_annotator} \\
        -p ${task.cpus} \\
        -m ${mem} \\
        ${adjust} \\
        --override \\
        ${params.mitofinder_args}

    # MitoFinder exits 0 even when it aborts, so check its log and output explicitly.
    # (The Final_Results folder is created before assembly, so it exists even when
    # no mitochondrial contig was found; a missing folder means MitoFinder failed.)
    if grep -q -E 'ERROR|Aborting' ${sample_id}_MitoFinder.log 2>/dev/null; then
        echo "MitoFinder failed for ${sample_id}:" >&2
        cat ${sample_id}_MitoFinder.log >&2
        exit 1
    fi
    shopt -s nullglob
    final_dirs=( ${sample_id}/${sample_id}_MitoFinder*_Final_Results )
    if [[ \${#final_dirs[@]} -eq 0 ]]; then
        echo "MitoFinder produced no Final_Results folder for ${sample_id}" >&2
        exit 1
    fi
    mkdir -p ${sample_id}_mitofinder
    cp -r "\${final_dirs[0]}"/. ${sample_id}_mitofinder/
    cp ${sample_id}_MitoFinder.log ${sample_id}_mitofinder/
    ${cleanup}
    """

    stub:
    """
    mkdir -p ${sample_id}_mitofinder
    printf '>${sample_id}.1\\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\\n' > ${sample_id}_mitofinder/${sample_id}_mtDNA_contig.fasta
    echo 'Circularization: Not found' > ${sample_id}_mitofinder/${sample_id}.infos
    touch ${sample_id}_mitofinder/${sample_id}_MitoFinder.log
    """
}

/*
 * Re-annotate the rotated mitogenome (MitoFinder -a mode), so that gene
 * coordinates match the shifted sequence.
 */
process mitofinder_annotate {
    tag "$sample_id"
    label 'mitofinder_annotate'

    input:
    tuple val(sample_id), val(datatype), path(fasta)
    path(reference)

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}_annotation"), emit: results

    script:
    def cleanup = WorkflowUtils.parseBooleanParam(params.keep_mitofinder_workdir, 'keep_mitofinder_workdir') ? '' : "rm -rf ${sample_id}"
    """
    run_mitofinder.sh ${params.mitofinder_cmd} \\
        -j ${sample_id} \\
        -a ${fasta} \\
        -r ${reference} \\
        -o ${params.genetic_code} \\
        -t ${params.trna_annotator} \\
        -p ${task.cpus} \\
        --override \\
        ${params.mitofinder_args}

    if grep -q -E 'ERROR|Aborting' ${sample_id}_MitoFinder.log 2>/dev/null; then
        echo "MitoFinder re-annotation failed for ${sample_id}:" >&2
        cat ${sample_id}_MitoFinder.log >&2
        exit 1
    fi
    shopt -s nullglob
    final_dirs=( ${sample_id}/${sample_id}_MitoFinder*_Final_Results )
    if [[ \${#final_dirs[@]} -eq 0 ]]; then
        echo "MitoFinder re-annotation produced no Final_Results folder for ${sample_id}" >&2
        exit 1
    fi
    mkdir -p ${sample_id}_annotation
    cp -r "\${final_dirs[0]}"/. ${sample_id}_annotation/
    cp ${sample_id}_MitoFinder.log ${sample_id}_annotation/
    ${cleanup}
    """

    stub:
    """
    mkdir -p ${sample_id}_annotation
    touch ${sample_id}_annotation/${sample_id}_mtDNA_contig.gb
    """
}
