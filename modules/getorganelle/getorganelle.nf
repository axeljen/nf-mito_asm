/*
 * GetOrganelle - seed-and-extend mitogenome assembly (alternative to MitoFinder)
 *
 * Modern samples:     -1 R1 -2 R2
 * Historical samples: -u collapsed reads
 *
 * Seed and label databases:
 *   - default: built from --reference_mito (getorganelle_prep_ref), passed as
 *     -s seed.fasta --genes genes.fasta
 *   - --getorganelle_db <dir>: a GetOrganelle config dir made with
 *     `get_organelle_config.py -a animal_mt --config-dir <dir>`, used instead
 *
 * The result is written to <sample_id>_getorganelle/ in the same layout as the
 * MitoFinder Final_Results folder (<sample>_mtDNA_contig*.fasta + .infos), so
 * circularize/rotate_mito work unchanged. The folder is always created; it has
 * no contig if GetOrganelle found no path.
 */

process getorganelle_prep_ref {
    label 'thin_short'

    input:
    path(reference)

    output:
    tuple path("go_seed.fasta"), path("go_genes.fasta"), emit: db

    script:
    """
    getorganelle_prep_ref.py \\
        --reference ${reference} \\
        --out_seed go_seed.fasta \\
        --out_genes go_genes.fasta
    """

    stub:
    """
    getorganelle_prep_ref.py \\
        --reference ${reference} \\
        --out_seed go_seed.fasta \\
        --out_genes go_genes.fasta
    """
}

process getorganelle {
    tag "$sample_id"
    label 'getorganelle'

    input:
    tuple val(sample_id), val(datatype), path(reads)
    tuple path(seed), path(genes)
    path(config_dir)   // [] when --getorganelle_db is not set

    output:
    tuple val(sample_id), val(datatype), path("${sample_id}_getorganelle"), emit: results

    script:
    def rl = reads instanceof List ? reads : [reads]
    def read_args = rl.size() == 2 ? "-1 ${rl[0]} -2 ${rl[1]}" : "-u ${rl[0]}"
    def kmers = datatype == '2' ? params.getorganelle_kmers_historical : params.getorganelle_kmers_modern
    def db_args = config_dir ? "--config-dir ${config_dir}" : "-s ${seed} --genes ${genes}"
    def cleanup = WorkflowUtils.parseBooleanParam(params.keep_getorganelle_workdir, 'keep_getorganelle_workdir') ? '' : "rm -rf go_out"
    """
    get_organelle_from_reads.py \\
        ${read_args} \\
        -o go_out \\
        -F ${params.getorganelle_type} \\
        ${db_args} \\
        -R ${params.getorganelle_rounds} \\
        -k ${kmers} \\
        -t ${task.cpus} \\
        --overwrite \\
        ${params.getorganelle_args}

    getorganelle_collect.py \\
        --sample ${sample_id} \\
        --go_dir go_out \\
        --out_dir ${sample_id}_getorganelle
    ${cleanup}
    """

    stub:
    """
    mkdir -p ${sample_id}_getorganelle
    printf '>${sample_id}_graph1.1_1\\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\\n' > ${sample_id}_getorganelle/${sample_id}_mtDNA_contig.fasta
    echo 'Circularization: Not found' > ${sample_id}_getorganelle/${sample_id}.infos
    """
}
