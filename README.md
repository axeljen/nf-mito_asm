# nf-mito_asm

Nextflow pipeline that assembles mitogenomes from modern and historical
short-read data:

1. **Concatenation**: all lanes and libraries of a sample are concatenated
   into one R1/R2 pair (gzipped and plain FASTQ inputs can be mixed).
2. **Trimming and optional deduplication** (`--deduplicate_reads`, off by default):
   - modern (`data_type` 1): fastp, with `--dedup` in the same run if enabled
   - historical (`data_type` 2): AdapterRemoval `--collapse`, then fastp
     `--dedup` (no further trimming or filtering) on the collapsed reads if
     enabled. Only the collapsed reads are assembled (MitoFinder `-s`).
3. **Subsampling**: reads are subsampled to `--max_reads` (default 3,000,000)
   reads (historical) or read pairs (modern) with seqtk; `--max_reads -1` skips this.
4. **Assembly**: MitoFinder (MEGAHIT by default) with `--adjust-direction`, or
   GetOrganelle with `--assembly_tool getorganelle` (see below).
5. **Circularization**: a contig is called circular if MitoFinder reports it,
   or if its end is an exact copy of its start for at least `--circ_min_overlap`
   bp (default 12). The duplicated overlap is trimmed.
6. **Start position**: circular contigs are shifted to start where the
   reference sequence starts. The first `--rotation_anchor_len` bp of the
   reference are aligned to the contig on both strands, and the alignment
   wraps across the contig's ends. `--force_shift_startpos` also shifts
   non-circularized contigs.
7. **Optional scaffolding** (`--scaffold_incomplete`): non-circular contigs
   are ordered and merged against the reference, with missing intervals filled
   with Ns (see below). Linear contigs are not rotated, even with
   `--force_shift_startpos`, when scaffolding is enabled.
8. **Re-annotation**: the final genome is re-annotated with MitoFinder `-a`,
   so gene coordinates match the new start (`--skip_reannotation` to skip).
9. **Optional alignment** (`--output_alignment`): eligible single-record genomes
   are aligned with MAFFT.
10. **Optional phylogeny** (`--output_tree`): IQ-TREE runs ModelFinder and
    1,000 ultrafast bootstrap replicates, aligning genomes automatically.

Boolean options accept bare flags (for example `--output_gb`) or explicit
`true`/`false` values (for example `--output_gb false`). Boolean and string
values in parameter files are both supported; other values are rejected.

## Running on Arrhenius

Select the Arrhenius SLURM profile and supply your account:

```bash
nextflow run main.nf -profile arrhenius --slurm_account YOUR_SLURM_ACCOUNT \
    --input sheet.csv --reference_mito ref.gb
```

## Reference-guided scaffolding

Enable with:

```bash
nextflow run main.nf --input sheet.csv --reference_mito ref.gb \
    --scaffold_incomplete --delete_scaffolding_bam
```

This makes **at most one scaffold per eligible sample**, using assembled
contigs as sequence evidence, never copying reference bases into gaps.
Both single incomplete contigs and sets of non-circular contigs are eligible.
A single circular assembly follows the existing rotation workflow unchanged.
Mixed circular/non-circular or multiple circular results are preserved as
contigs and flagged `needs_review`, rather than automatically merged.

- Contigs are aligned with minimap2 against two copies of the reference's first
  record, so alignments can cross the circular origin. Equivalent placements
  on the two copies are counted once. Output follows one reference traversal,
  starting at its origin, including leading and trailing Ns where necessary.
- Matching overlaps are represented once. Substitution disagreements become
  **N** by default; `--scaffold_conflicts iupac` uses ambiguity codes instead.
  Unknown input Ns do not override informative sequence from another contig.
  Conflicts are assembly disagreement, not evidence of heteroplasmy.
- Uncontested insertions/deletions relative to the reference are preserved,
  so scaffold length can differ from reference length. Conflicting insertion
  alleles (including insertion versus no insertion) are replaced with Ns of
  the longest allele's length. Base-versus-deletion conflicts become one N
  per affected reference position. Both kinds are reported as indel conflicts,
  regardless of substitution-conflict mode.
- Gaps receive the number of Ns estimated from the reference interval.
  This is an estimate, not a measured sample gap length. Insertions are
  reported at the reference position immediately **after** the insertion;
  an insertion at the circular origin precedes reference base 1.
- Defaults are `--scaffold_min_identity 0.8` and
  `--scaffold_min_aligned_length 200` aligned query bases, applied per
  alignment. They are starting points, not universally validated biological
  cutoffs. Short/divergent contigs may need adjusted thresholds; minimap2's
  seeding still limits sensitivity.
- Alternate placements within 5% of the best alignment score are treated as
  ambiguous after duplicate folding. Inconsistent split alignments are
  excluded rather than forced into reference order. Their candidate regions
  are conservatively masked, even if another contig supports them.
  Unmapped/filtered contigs and unaligned contig ends are excluded and reported;
  originals remain in the assembly/circularization outputs.
- With no confident placement, no scaffold FASTA record is emitted. The sample
  remains in the summary as `no_confident_alignment` or
  `no_mitochondrial_contig`. Other statuses are `scaffolded`, `partial`,
  `circular_passthrough`, and `needs_review`. `partial` includes gaps,
  conflicts, exclusions, or clipped sequence.

**A scaffold is not a circularized or proven complete genome.** Scaffolded
records always carry `circular=no`, even when reference coverage is complete.
Inspect placement/conflict reports before downstream analyses, especially
with repeats, possible NUMTs, rearrangements, or a distant reference.

Reports are written under `working_files/scaffolding/<sample>_scaffolding/`:

- `placements.tsv`: placement status, strand, reference span, alignment identity,
  aligned and unaligned base counts per input contig. Filter-passing candidate
  placements are retained as `strand:start:span:identity:score`, separated by
  semicolons, including alternatives for excluded contigs.
- `conflicts.tsv`: substitution/deletion positions and insertion boundaries,
  competing alleles, source contigs, and emitted block lengths.
- `gaps.tsv`: uncovered or ambiguously placed intervals; coordinates are
  1-based inclusive, relative to the single-copy reference.
- `status.tsv`: sample-level counts and status.
- `alignments.bam` and `.bam.bai`, `backbone_doubled.fasta`, and `minimap2.log`.
  BAM coordinates refer to the **doubled** reference, not the folded scaffold.

`--delete_scaffolding_bam` deletes the BAM and index from the task directory
after successful scaffolding/report generation, so they are not published or
retained as intermediates. Reports and the doubled reference remain. Changing
this setting requires rerunning the scaffolding task (including with `-resume`);
it does not delete BAMs from previous output directories. Temporary SAM files
are removed after BAM conversion in either mode.

The scaffolding container includes Python, minimap2, and samtools; override it
with `--scaffold_container` if needed. No scaffolding tools are required when
the feature is disabled.

## GetOrganelle

`--assembly_tool getorganelle` replaces the MitoFinder assembly step with
`get_organelle_from_reads.py -F animal_mt` (`-1/-2` for modern reads, `-u`
for collapsed historical reads). The other steps are the same, and
re-annotation still uses MitoFinder `-a`.

- **Seed and label databases**: by default, they are built from
  `--reference_mito`. The seed is the full reference sequence and the labels
  are its CDS and rRNA genes (tRNAs are left out; genes annotated only as
  `gene` features are also used). To use GetOrganelle's own database instead,
  download it once with `get_organelle_config.py -a animal_mt --config-dir
  <dir>` and pass `--getorganelle_db <dir>`.
- **Result used**: the first path of a `complete` result (circular), otherwise
  the `scaffolds` result, where each scaffold becomes one contig. All
  `*path_sequence.fasta` files, the selected graph and the log are kept in
  `working_files/getorganelle/<sample>_getorganelle/getorganelle/`.
- **Options**: `--getorganelle_rounds` (`-R`, default 10),
  `--getorganelle_kmers_modern` (default `21,45,65,85,105`),
  `--getorganelle_kmers_historical` (default `21,25,31,35,41`, for short
  collapsed reads), `--getorganelle_args` (extra options passed as is),
  `--getorganelle_container`.
- In the detailed summaries under `working_files/detailed_summary/`, the
  `mitofinder_id`/`mitofinder_circular` columns then hold the GetOrganelle path
  name and whether GetOrganelle found the sequence circular.

## Input

The sample sheet is the same as for map_and_call: `sample_id`, `library`,
`data_type`, `read_1`, `read_2`.
- Paths are relative to `--reads_dir` if it is given.
- SRA run accessions are allowed in `read_1`, with `read_2` left empty.
- Because one assembly is made per sample, all rows of a sample must have the
  same `data_type`.

`--reference_mito` is a GenBank file as used by MitoFinder `-r`. It may contain
several records: assembly/annotation use the reference file, and its **first
record** defines the scaffolding backbone and start position. Put the desired
backbone first, or provide a single-record file. `--reference_mito` is the only
pipeline reference argument; the former `--rotation_reference` and
`--rotation_ref_record` overrides have been removed and now produce an error.

## Containers

Everything runs in containers. The default engine is Singularity; use
`--container_engine apptainer|docker` to change it. MitoFinder (1.4.1) uses
`oras://community.wave.seqera.io/library/mitofinder_findutils_gzip:c7a90475de5becd4`.
Any other image or local `.sif` can be given with `--mitofinder_container`.

## Output

```text
<outdir>/
├── 00_mitogenomes/<sample>.fasta
├── 01_annotations/<sample>.gff
│                  <sample>.gb                (only with --output_gb)
├── 02_mt_genes/<sample>.genes.fasta
├── 03_aligned_mitogenomes/mitogenomes.aligned.fasta  (with --output_alignment)
├── 04_tree/mitogenomes.treefile               (with --output_tree)
│           mitogenomes.contree
├── mito_summary.tsv
└── working_files/
    ├── mitofinder/ or getorganelle/
    ├── circularized/
    ├── scaffolding/
    ├── annotation/
    ├── detailed_summary/
    ├── clean_reads/                          (with --store_cleanreads)
    ├── phylogeny/
    ├── alignment/                            (tree-only alignment)
    └── pipeline_info/
```

Final FASTAs contain the final circularization-trimmed, start-adjusted and,
when enabled, scaffolded sequences. If contigs remain, they are separate
records in a **single FASTA per sample**; no unsupported joins are introduced.
Samples without a recovered genome retain an empty FASTA and a summary row.

GFF exports are combined per sample, with sequence IDs matching the final
FASTA. `--output_gb` additionally exports a multi-record GenBank file per
sample. The nucleotide gene FASTA contains separate records for **all annotated
CDS, rRNA and tRNA features**, in their annotated orientation, across all final
contigs; it is not a supergene sequence. Gene IDs identify the source contig
and gene, with suffixes to distinguish repeated features.

With `--skip_reannotation`, no curated annotations or gene FASTAs are exported;
`--output_gb` cannot be combined with that option. Raw annotation products,
including intermediate GenBank files, remain under `working_files/annotation/`.
Optional/empty stages do not create their output directories. Existing output
directories are not automatically cleaned: use a fresh `--outdir` to avoid
retaining obsolete files from earlier runs.

There is no published aggregate genome FASTA. All raw assembler products,
detailed statistics, scaffolding evidence, analysis intermediates and execution
reports are confined to `working_files/`.

### Summary

`mito_summary.tsv` has exactly one row per sample and these columns:

| Column | Meaning |
|---|---|
| `sample` | Sample ID |
| `data_type` | `modern` or `historical` |
| `n_contigs` | Original mitochondrial contig count before scaffolding |
| `n_scaffolds` | Number of final FASTA records, including unmerged contigs; zero without sequence |
| `ungapped_length` | Sum of final sequence lengths excluding Ns, `-` and `.`; other IUPAC bases count |
| `total_length` | Sum of all final sequence positions, including Ns/gaps |
| `circularized` | `yes` if all final records were called circular; otherwise `no` |
| `strand` | Applied input orientations (`+`, `-`, `mixed`, or `NA` without sequence); for scaffolds, from accepted placements |
| `reference` | Reference backbone record ID |
| `completeness` | `complete` only for one circularized record without Ns/gaps; otherwise `partial` |

These are operational assembly criteria, not proof of biological completeness.
A fully covered, non-circular scaffold remains `partial`. Original per-contig
and scaffolding statistics remain in `working_files/`.

## Alignment and phylogeny

```bash
nextflow run main.nf --input sheet.csv --reference_mito ref.gb \
    --scaffold_incomplete --output_gb --output_alignment --output_tree
```

Only samples with exactly **one final sequence** and at least one A/C/G/T base
are included. Multi-contig, empty and all-unknown samples are excluded with
warnings and recorded in `working_files/phylogeny/alignment_eligibility.tsv`.
They remain in the final-genome outputs and summary. Contigs are never treated
as separate taxa.

MAFFT uses `--auto --adjustdirectionaccurately`. Reverse-complemented alignment
IDs are restored to the sample names, and output is checked for equal sequence
lengths, sample membership and preservation of the input nucleotide sequences
(allowing reverse complementation and inserted alignment gaps). The final
unaligned FASTAs are not modified.

`--output_tree` runs alignment automatically. Without `--output_alignment`,
the validated alignment goes under `working_files/alignment/`, not a public
alignment folder. IQ-TREE defaults are:

- `--iqtree_model MFP`: nucleotide ModelFinder.
- `--iqtree_bootstrap 1000`: ultrafast bootstrap (`-B`), minimum 1,000.
- `--iqtree_seed 42`: reproducible random seed.

The public tree folder contains the maximum-likelihood `.treefile` and
bootstrap-consensus `.contree`; logs, bootstrap trees, checkpoints and model
reports are under `working_files/phylogeny/iqtree_work/`. Trees are unrooted.
No automatic alignment trimming or gene partitioning is applied.

Fewer than two eligible samples skips alignment with a warning. Fewer than
four skips the bootstrapped phylogeny with a warning. Other MAFFT/IQ-TREE
errors fail the task rather than producing a placeholder result.

Container overrides are `--mafft_container` and `--iqtree_container`;
`--iqtree_cmd` defaults to `iqtree2`.

## Tests

    nextflow run main.nf -stub-run --container_engine none --input sheet.csv --reference_mito ref.gb
    python3 -m pytest tests/

Real alignment integration tests run when minimap2 and samtools are on `PATH`;
otherwise those tests are explicitly skipped. Unit tests use only Python and
pytest. The MAFFT integration test also runs when MAFFT is on `PATH`.
The insufficient-samples workflow regression test runs when Nextflow and
Java 17+ are available.
