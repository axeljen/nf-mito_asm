I would like to add an option to scaffold incomplete/non-circularized mitogenomes against the reference genome, to output a single, as-complete-as-possible mitogenome for all samples if wanted. My idea is:
- for samples with more than a single mitochondrial contig, map these to the reference mitochondriont (either blast o minimap2 or something alike) -> sam/bam
- overlapping contigs be merged, using iupac (or N, depending on user settings), so that coverage is never higher than 1x across the reference mt
- gaps between the contigs are filled with N's, and the contigs are merged into one, contigous, scaffold.

Please review my plan, give alternative suggestions and ask questions if needed. then make a plan for implementation.