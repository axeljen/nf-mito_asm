"""Tests for compact summaries, curated annotations and alignment eligibility."""

import csv
import json
import os
import random
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bin"))

import export_annotations
import prepare_alignment
import summarize_mito
from circularize import read_fasta
from rotate_mito import revcomp


def write_provenance(tmp_path, records, n_contigs=3, placements=None):
    fasta, details, circ = tmp_path / "S.fasta", tmp_path / "details.tsv", tmp_path / "circ.tsv"
    fasta.write_text("".join(">{} circular={}\n{}\n".format(name, circular, seq)
                             for name, seq, circular in records))
    details.write_text("sample\tdata_type\treference\tstrand\nS\thistorical\tref\t+\n")
    circ.write_text("sample\tn_contigs\nS\t{}\n".format(n_contigs))
    placement_path = None
    if placements:
        placement_path = tmp_path / "placements.tsv"
        placement_path.write_text("status\tstrand\n" + "".join(
            "{}\t{}\n".format(status, strand) for status, strand in placements))
    return fasta, details, circ, placement_path


@pytest.mark.parametrize("records,count,ungapped,total,circular,complete", [
    ([("a", "ACGR", "yes")], 1, 4, 4, "yes", "complete"),
    ([("a", "ACN-.", "yes")], 1, 2, 5, "yes", "partial"),
    ([("a", "ACGT", "no")], 1, 4, 4, "no", "partial"),
    ([("a", "AC", "yes"), ("b", "GT", "no")], 2, 4, 4, "no", "partial"),
    ([], 0, 0, 0, "no", "partial"),
])
def test_summary_exact_schema_and_sequence_metrics(tmp_path, records, count, ungapped, total, circular, complete):
    inputs = write_provenance(tmp_path, records)
    row = summarize_mito.summarize("S", *inputs)
    assert list(row) == [
        "sample", "data_type", "n_contigs", "n_scaffolds", "ungapped_length",
        "total_length", "circularized", "strand", "reference", "completeness",
    ]
    assert row == dict(zip(summarize_mito.COLUMNS, [
        "S", "historical", 3, count, ungapped, total, circular,
        "+" if count else "NA", "ref", complete,
    ]))


def test_summary_reports_mixed_placed_orientations(tmp_path):
    inputs = write_provenance(tmp_path, [("S", "ACGT", "no")],
                              placements=[("placed", "+"), ("placed", "-"), ("unmapped", "+")])
    assert summarize_mito.summarize("S", *inputs)["strand"] == "mixed"


def annotation_fixture(tmp_path, names=("S_contig1", "S_contig2")):
    annotations = tmp_path / "annotations"
    annotations.mkdir()
    seq = "ACGTTGCAAGTC"
    final = tmp_path / "S.fasta"
    final.write_text("".join(">{}\n{}\n".format(name, seq) for name in names))
    for i, name in enumerate(names, 1):
        prefix = annotations / "S_mtDNA_contig_{}".format(i)
        prefix.with_suffix(".fasta").write_text(">{}\n{}\n".format(name, seq))
        prefix.with_suffix(".gb").write_text(
            "LOCUS       duplicate_draft 12 bp DNA UNK 01-JAN-1980\n"
            "ACCESSION   duplicate_draft\nVERSION     duplicate_draft\n"
            "FEATURES             Location/Qualifiers\n"
            "     gene            1..3\n                     /gene=\"cox1\"\n"
            "     CDS             1..3\n                     /gene=\"cox1\"\n"
            "     rRNA            complement(4..6)\n                     /product=\"rrnS\"\n"
            "     tRNA            join(10..12,1..2)\n                     /product=\"tRNA-Leu\"\n"
            "ORIGIN\n        1 " + seq.lower() + "\n//\n")
        prefix.with_suffix(".gff").write_text(
            "{0}\tmitofinder\tCDS\t1\t3\t.\t+\t0\tID=gene1;Name=cox1 gene\n"
            "{0}\tmitofinder\trRNA\t4\t6\t.\t-\t.\tID=rna1;Parent=gene1\n".format(name))
    return final, annotations, seq


@pytest.mark.parametrize("output_gb", [False, True])
def test_annotation_export_includes_all_gene_types_and_unique_ids(tmp_path, output_gb):
    final, annotations, seq = annotation_fixture(tmp_path)
    out = tmp_path / "out"
    export_annotations.export("S", str(final), annotations, out, output_gb)
    assert {p.name for p in out.iterdir()} == (
        {"S.gff", "S.genes.fasta", "S.gb"} if output_gb else {"S.gff", "S.genes.fasta"})
    gff = (out / "S.gff").read_text()
    assert gff.count("##gff-version 3") == 1
    assert "ID=S_contig1:gene1;Name=cox1%20gene" in gff
    assert "ID=S_contig2:rna1;Parent=S_contig2:gene1" in gff
    genes = read_fasta(str(out / "S.genes.fasta"))
    assert len(genes) == 6 and len({name for name, _, _ in genes}) == 6
    assert [s for _, _, s in genes] == [seq[:3], revcomp(seq[3:6]), seq[9:] + seq[:2]] * 2
    assert [desc.split()[0] for _, desc, _ in genes] == ["type=CDS", "type=rRNA", "type=tRNA"] * 2
    if output_gb:
        gb = (out / "S.gb").read_text()
        assert "ACCESSION   S_contig1" in gb and "ACCESSION   S_contig2" in gb


def test_annotation_export_rejects_stale_coordinates_or_sequence(tmp_path):
    final, annotations, seq = annotation_fixture(tmp_path, ("S",))
    final.write_text(">S\n" + revcomp(seq) + "\n")
    with pytest.raises(ValueError, match="does not match final contig"):
        export_annotations.export("S", str(final), annotations, tmp_path / "out")


def test_alignment_selection_warns_and_does_not_make_contigs_taxa(tmp_path, capsys):
    files = []
    for sample, text in [
        ("one", ">arbitrary_header\nACGTRN\n"),
        ("multi", ">contig1\nACGT\n>contig2\nACGT\n"),
        ("empty", ""), ("unknown", ">N\nNNNN\n"),
    ]:
        path = tmp_path / (sample + ".fasta")
        path.write_text(text)
        files.append(str(path))
    out, report = tmp_path / "input.fasta", tmp_path / "eligibility.tsv"
    prepare_alignment.prepare(files, str(out), str(report))
    assert read_fasta(str(out)) == [("one", "", "ACGTRN")]
    with report.open() as fh:
        statuses = {row["sample"]: row["status"] for row in csv.DictReader(fh, delimiter="\t")}
    assert statuses == {"one": "included", "multi": "multiple_contigs",
                        "empty": "no_sequence", "unknown": "no_informative_bases"}
    assert "multi excluded from alignment/tree: multiple_contigs" in capsys.readouterr().err


def test_alignment_validation_restores_reverse_ids_and_preserves_ns(tmp_path):
    input_fasta, raw, out = tmp_path / "input.fa", tmp_path / "raw.fa", tmp_path / "out.fa"
    input_fasta.write_text(">S\nACGTRN\n>T\nACGTTN\n")
    raw.write_text(">_R_S\nN-YACGT\n>T\nACGTTN-\n")
    prepare_alignment.validate(str(raw), str(input_fasta), str(out))
    assert read_fasta(str(out)) == [("S", "", "N-YACGT"), ("T", "", "ACGTTN-")]


def test_alignment_reverse_prefix_does_not_collide_with_sample_name(tmp_path):
    source, raw, out = tmp_path / "input.fa", tmp_path / "raw.fa", tmp_path / "out.fa"
    source.write_text(">S\nACGTAA\n>_R_S\nTTGGAA\n")
    raw.write_text(">_R_S\nTTACGT\n>_R_S\nTTGGAA\n")
    prepare_alignment.validate(str(raw), str(source), str(out))
    assert read_fasta(str(out)) == [("S", "", "TTACGT"), ("_R_S", "", "TTGGAA")]


@pytest.mark.parametrize("text", [
    ">S\nACGT\n", ">S\nACGT\n>T\nACGTA\n",
    ">S\nACGA\n>T\nACGT\n", ">S\nACGT\n>S\nACGT\n",
])
def test_alignment_validation_rejects_changed_or_missing_sequences(tmp_path, text):
    source, raw, out = tmp_path / "source.fa", tmp_path / "raw.fa", tmp_path / "out.fa"
    source.write_text(">S\nACGT\n>T\nACGT\n")
    raw.write_text(text)
    with pytest.raises(ValueError):
        prepare_alignment.validate(str(raw), str(source), str(out))


@pytest.mark.skipif(not shutil.which("mafft"), reason="MAFFT required")
def test_real_mafft_preserves_sample_ids_sequence_and_alignment_width(tmp_path):
    rnd = random.Random(12)
    seq = "".join(rnd.choice("ACGT") for _ in range(500))
    source, raw, out = tmp_path / "input.fa", tmp_path / "mafft.fa", tmp_path / "out.fa"
    source.write_text(">S\n" + seq + "\n>T\n" + revcomp(seq[:250] + "ACG" + seq[250:]) + "\n")
    with raw.open("w") as fh:
        subprocess.run(["mafft", "--auto", "--adjustdirectionaccurately", "--thread", "1",
                        str(source)], stdout=fh, stderr=subprocess.PIPE, check=True)
    prepare_alignment.validate(str(raw), str(source), str(out))
    records = read_fasta(str(out))
    assert {name for name, _, _ in records} == {"S", "T"}
    assert {len(s) for _, _, s in records} == {503}


@pytest.mark.skipif(not shutil.which("nextflow") or not shutil.which("java"),
                    reason="Nextflow and Java required")
def test_nextflow_single_sample_skips_optional_analyses(tmp_path):
    java = subprocess.run(["java", "-version"], stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True, check=True)
    version = re.search(r'version "(\d+)', java.stderr)
    if not version or int(version.group(1)) < 17:
        pytest.skip("Nextflow requires Java 17+")
    root = Path(__file__).resolve().parents[1]
    source = tmp_path / "S.fasta"
    source.write_text(">S\nACGTACGTACGTACGTACGTACGTACGTACGT\n")
    env = dict(os.environ, PATH=str(root / "bin") + os.pathsep + os.environ["PATH"])
    result = subprocess.run([
        "nextflow", "-log", str(tmp_path / "nextflow.log"),
        "run", str(root / "tests" / "phylogeny.nf"), "-c", str(root / "nextflow.config"),
        "-lib", str(root / "lib"),
        "-stub-run", "-ansi-log", "false", "-work-dir", str(tmp_path / "work"),
        "--genomes", str(source), "--output_tree", "true", "--container_engine", "none",
        "--outdir", str(tmp_path / "out"),
    ], cwd=str(tmp_path), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
       universal_newlines=True, timeout=120)
    assert result.returncode == 0, result.stdout + result.stderr
    assert "Skipping MAFFT" in result.stdout + result.stderr
    assert "Skipping IQ-TREE" in result.stdout + result.stderr
    assert (tmp_path / "out/working_files/alignment_eligibility.tsv").is_file()
    assert not (tmp_path / "out/03_aligned_mitogenomes").exists()
    assert not (tmp_path / "out/04_tree").exists()


@pytest.mark.skipif(not shutil.which("nextflow") or not shutil.which("java"),
                    reason="Nextflow and Java required")
@pytest.mark.parametrize("flags,expected_error", [
    ({}, None),
    ({"output_gb": "true", "output_alignment": "true",
      "scaffold_incomplete": "true"}, None),
    ({"output_gb": "true", "skip_reannotation": "true"},
     "--output_gb requires final re-annotation"),
    ({"output_alignment": "invalid"}, "--output_alignment must be true or false"),
])
def test_nextflow_string_boolean_flags(tmp_path, flags, expected_error):
    java = subprocess.run(["java", "-version"], stdout=subprocess.PIPE,
                          stderr=subprocess.PIPE, universal_newlines=True, check=True)
    version = re.search(r'version "(\d+)', java.stderr)
    if not version or int(version.group(1)) < 17:
        pytest.skip("Nextflow requires Java 17+")
    root = Path(__file__).resolve().parents[1]
    reads1, reads2 = tmp_path / "R1.fastq", tmp_path / "R2.fastq"
    for reads in (reads1, reads2):
        reads.write_text("@read\nACGT\n+\nIIII\n")
    sheet = tmp_path / "samples.csv"
    sheet.write_text("sample_id,library,data_type,read_1,read_2\n"
                     "S,L,1,{},{}\n".format(reads1, reads2))
    boolean_flags = dict.fromkeys([
        "output_gb", "output_alignment", "output_tree", "skip_reannotation",
        "scaffold_incomplete", "delete_scaffolding_bam", "store_cleanreads",
        "deduplicate_reads", "force_shift_startpos", "adjust_direction",
        "keep_mitofinder_workdir", "keep_getorganelle_workdir",
    ], "false")
    boolean_flags.update(flags)
    params_file = tmp_path / "params.json"
    params_file.write_text(json.dumps(boolean_flags))
    env = dict(os.environ, PATH=str(root / "bin") + os.pathsep + os.environ["PATH"])
    result = subprocess.run([
        "nextflow", "-log", str(tmp_path / "nextflow.log"),
        "run", str(root / "main.nf"), "-params-file", str(params_file),
        "-stub-run", "-ansi-log", "false", "-work-dir", str(tmp_path / "work"),
        "--input", str(sheet), "--reference_mito", str(root / "testdata/a_fab_mt.gb"),
        "--container_engine", "none", "--max_reads", "-1",
        "--outdir", str(tmp_path / "out"),
    ], cwd=str(tmp_path), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
       universal_newlines=True, timeout=120)
    output = result.stdout + result.stderr
    if expected_error:
        assert result.returncode != 0
        assert expected_error in output
        return
    assert result.returncode == 0, output
    out = tmp_path / "out"
    assert (out / "00_mitogenomes/S.fasta").is_file()
    assert (out / "01_annotations/S.gff").is_file()
    assert (out / "01_annotations/S.gb").exists() == (boolean_flags["output_gb"] == "true")
    assert (out / "working_files/clean_reads").exists() is False
    assert (out / "working_files/scaffolding").exists() == (
        boolean_flags["scaffold_incomplete"] == "true")
    assert (out / "working_files/phylogeny/alignment_eligibility.tsv").exists() == (
        boolean_flags["output_alignment"] == "true")
    assert "Skipping IQ-TREE" not in output
