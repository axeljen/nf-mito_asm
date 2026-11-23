process prepare_mito_alignment {
    label 'thin_short'

    input:
    path(fastas)

    output:
    tuple path('alignment_input.fasta'), path('alignment_eligibility.tsv'), emit: results

    script:
    def files = (fastas instanceof List ? fastas : [fastas]).collect { "'${it}'" }.join(' ')
    """
    prepare_alignment.py prepare --output alignment_input.fasta \\
        --report alignment_eligibility.tsv ${files}
    """

    stub:
    def files = (fastas instanceof List ? fastas : [fastas]).collect { "'${it}'" }.join(' ')
    """
    prepare_alignment.py prepare --output alignment_input.fasta \\
        --report alignment_eligibility.tsv ${files}
    """
}

process mafft_mito {
    label 'mito_alignment'

    input:
    tuple val(n_samples), path(fasta)

    output:
    tuple val(n_samples), path('mitogenomes.mafft.fasta'), path(fasta), emit: alignment
    path('mafft.log'), emit: log

    script:
    """
    mafft --auto --adjustdirectionaccurately --thread ${task.cpus} \\
        '${fasta}' > mitogenomes.mafft.fasta 2> mafft.log || { cat mafft.log >&2; exit 1; }
    """

    stub:
    """
    cp '${fasta}' mitogenomes.mafft.fasta
    echo 'stub: MAFFT not executed' > mafft.log
    """
}

process validate_mito_alignment {
    label 'thin_short'

    input:
    tuple val(n_samples), path(alignment), path(input_fasta)

    output:
    tuple val(n_samples), path('mitogenomes.aligned.fasta'), emit: alignment

    script:
    """
    prepare_alignment.py validate --alignment '${alignment}' \\
        --input '${input_fasta}' --output mitogenomes.aligned.fasta
    """

    stub:
    """
    prepare_alignment.py validate --alignment '${alignment}' \\
        --input '${input_fasta}' --output mitogenomes.aligned.fasta
    """
}

process iqtree_mito {
    label 'mito_tree'

    input:
    path(alignment)

    output:
    path('mitogenomes.treefile'), emit: tree
    path('mitogenomes.contree'), emit: consensus
    path('iqtree_work'), emit: working

    script:
    """
    mkdir -p iqtree_work
    ${params.iqtree_cmd} -s '${alignment}' -st DNA -m '${params.iqtree_model}' \\
        -B ${params.iqtree_bootstrap} -seed ${params.iqtree_seed} \\
        -nt ${task.cpus} -pre iqtree_work/mitogenomes
    test -s iqtree_work/mitogenomes.treefile
    test -s iqtree_work/mitogenomes.contree
    cp iqtree_work/mitogenomes.treefile iqtree_work/mitogenomes.contree .
    """

    stub:
    """
    mkdir -p iqtree_work
    echo 'stub: IQ-TREE not executed' > iqtree_work/stub.txt
    touch mitogenomes.treefile mitogenomes.contree
    """
}
