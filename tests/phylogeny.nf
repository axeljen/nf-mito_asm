include { MITO_PHYLOGENY } from '../subworkflows/mito_phylogeny'

workflow {
    main:
    genomes = channel.fromPath(params.genomes).map { fa -> tuple(fa.baseName, '1', fa) }
    MITO_PHYLOGENY(genomes)

    publish:
    alignment = MITO_PHYLOGENY.out.alignment
    tree = MITO_PHYLOGENY.out.tree.mix(MITO_PHYLOGENY.out.consensus)
    eligibility = MITO_PHYLOGENY.out.eligibility
}

output {
    alignment { path '03_aligned_mitogenomes' }
    tree { path '04_tree' }
    eligibility { path 'working_files' }
}
