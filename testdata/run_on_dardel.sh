#!/bin/bash -l

#SBATCH -A <NAISS_COMPUTE_PROJECT>
#SBATCH -p shared
#SBATCH -c 12
#SBATCH -t 1-00:00:00
#SBATCH -J nf-mito_asm
#SBATCH --mail-type=FAIL
#SBATCH -o ./logs/%x-%j.out
#SBATCH -e ./logs/%x-%j.error

ml PDC nextflow singularity

# Sample sheet (same format as map_and_call): sample_id, library, data_type, read_1, read_2
INPUT_CSV='sample_sheet.tsv'

# Reference mitogenome(s) in GenBank format. The first record also defines the
# start position that assembled mitogenomes are shifted to.
REFERENCE_MITO='a_fab_mt.gb'

# Directory holding the reads (remove --reads_dir below if the sheet has full paths)
# READS_DIR='/path/to/reads_directory'

OUTDIR='test_output_getorganelle'

nextflow run ../main.nf \
    -profile dardel \
    -resume \
    --input "$INPUT_CSV" \
    --max_reads 30000000 \
    --assembly_tool getorganelle \
    --reference_mito "$REFERENCE_MITO" \
    --outdir "$OUTDIR" \
    --output_tree \
    --output_alignment \
    --slurm_account "$SLURM_JOB_ACCOUNT" \
    --scaffold_incomplete

##### Some potentially useful flags:
# --genetic_code 5            NCBI genetic code (default 2, vertebrate mitochondrial)
# --max_reads -1              skip subsampling (default 3000000 reads / read pairs)
# --force_shift_startpos      also shift the start position of non-circularized contigs
# --circ_min_overlap 12       minimum terminal overlap (bp) to call a contig circular
# --deduplicate_reads         remove duplicate reads with fastp (off by default)
# --mitofinder_args '--max-contig-size 30000'   extra MitoFinder options
# --assembly_tool getorganelle  assemble with GetOrganelle instead of MitoFinder
# --getorganelle_db /path/to/go_db   GetOrganelle animal_mt database (default: seed/labels from --reference_mito)
