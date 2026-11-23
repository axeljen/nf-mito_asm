"""Synthetic placement, consensus and real minimap2/samtools integration tests."""

import csv
import os
import random
import shutil
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bin"))

import scaffold_mito
import rotate_mito


RNG = random.Random(31)
REF = "".join(RNG.choice("ACGT") for _ in range(12000))
HAS_ALIGNERS = shutil.which("minimap2") and shutil.which("samtools")
alignment_test = pytest.mark.skipif(not HAS_ALIGNERS, reason="minimap2 and samtools required")


def sam(name, start, cigar, nm=0, score=1000, flag=0):
    return "\t".join(map(str, [
        name, flag, "backbone_doubled", start + 1, 0, cigar, "*", 0, 0, "*", "*",
        "NM:i:" + str(nm), "AS:i:" + str(score),
    ])) + "\n"


def place(lines, sequences, length=20, min_length=1):
    return scaffold_mito.select_placements(lines, sequences, length, 0.8, min_length)


def table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def run_scaffold(tmp_path, contigs, *extra, reference=REF):
    fasta, summary, ref = tmp_path / "input.fa", tmp_path / "input.tsv", tmp_path / "ref.fa"
    with fasta.open("w") as fh:
        for name, seq, circular in contigs:
            fh.write(">{} circular={}\n{}\n".format(name, circular, seq))
    summary.write_text(
        "sample\tcontig\tdata_type\tn_contigs\tlength\tcircular\trotated\tstrand\tshift"
        "\tanchor_score\treference\tnote\n" +
        "".join("S\t{}\tmodern\t{}\t{}\t{}\tno\t+\t0\tNA\tref\toriginal\n".format(
            name, len(contigs), len(seq), circular) for name, seq, circular in contigs))
    ref.write_text(">ref\n" + reference + "\n")
    out, stats, reports = tmp_path / "out.fa", tmp_path / "out.tsv", tmp_path / "reports"
    scaffold_mito.main([
        "--sample", "S", "--fasta", str(fasta), "--summary", str(summary),
        "--reference", str(ref), "--out_fasta", str(out), "--out_summary", str(stats),
        "--reports", str(reports),
    ] + list(extra))
    return rotate_mito.read_fasta(str(out)), table(stats), reports


def test_fold_duplicates_and_reverse_origin_overlap():
    seq = "ACGTTGCA"
    lines = [sam("a", 16, "8M"), sam("a", 36, "8M"),
             sam("b", 16, "8M", flag=16)]
    hits, rows, masked = place(lines, {"a": seq, "b": rotate_mito.revcomp(seq)})
    output, conflicts, _gaps, covered, *_ = scaffold_mito.consensus(hits, 20)
    assert output == seq[4:] + "N" * 12 + seq[:4]
    assert covered == 8 and not conflicts and not masked
    assert [row["status"] for row in rows] == ["placed", "placed"]


@pytest.mark.parametrize("mode,expected", [("N", "ANC"), ("iupac", "ARC")])
def test_substitution_conflicts_and_contained_contig(mode, expected):
    hits, _rows, _masked = place(
        [sam("a", 0, "3M"), sam("b", 1, "1M")], {"a": "AAC", "b": "G"})
    seq, conflicts, *_ = scaffold_mito.consensus(hits, 3, mode)
    assert seq == expected
    assert conflicts == [{
        "reference_position": 2, "kind": "substitution",
        "alleles": "A,G", "contigs": "a,b", "output_length": 1,
    }]


@pytest.mark.parametrize("overlap,expected", [(False, "ATTCG"), (True, "ANNCG")])
def test_preserve_insertion_or_mask_conflict(overlap, expected):
    sequences = {"a": "ATTCG"}
    lines = [sam("a", 0, "1M2I2M", nm=2)]
    if overlap:
        sequences["b"] = "ACG"
        lines.append(sam("b", 0, "3M"))
    hits, _, _ = scaffold_mito.select_placements(lines, sequences, 3, 0.5, 1)
    seq, conflicts, *_ = scaffold_mito.consensus(hits, 3, "iupac")
    assert seq == expected
    assert [c["kind"] for c in conflicts] == (["insertion"] if overlap else [])


@pytest.mark.parametrize("overlap,expected", [(False, "AG"), (True, "ANG")])
def test_preserve_deletion_or_mask_conflict(overlap, expected):
    sequences = {"a": "AG"}
    lines = [sam("a", 0, "1M1D1M", nm=1)]
    if overlap:
        sequences["b"] = "ACG"
        lines.append(sam("b", 0, "3M"))
    hits, _, _ = scaffold_mito.select_placements(lines, sequences, 3, 0.5, 1)
    seq, conflicts, *_ = scaffold_mito.consensus(hits, 3)
    assert seq == expected
    assert [c["kind"] for c in conflicts] == (["deletion"] if overlap else [])


def test_ambiguous_and_split_placements_are_excluded_and_masked():
    hits, rows, masked = place([
        sam("repeat", 0, "4M"), sam("repeat", 10, "4M", score=990),
        sam("split", 4, "3M3S"), sam("split", 14, "3S3M", score=800),
        sam("good", 7, "3M"),
    ], {"repeat": "ACGT", "split": "AACCGG", "good": "TTT"}, min_length=2)
    assert [row["status"] for row in rows] == [
        "ambiguous_placement", "inconsistent_split_alignment", "placed"]
    seq, _, gaps, *_ = scaffold_mito.consensus(hits, 20, masked=masked)
    assert seq == "N" * 7 + "TTT" + "N" * 10
    assert any(gap["reason"] == "ambiguous_placement" for gap in gaps)


def test_reverse_split_uses_original_query_coordinates():
    hits, rows, _ = place([
        sam("split", 0, "3M3S"), sam("split", 10, "3M3S", score=800, flag=16),
    ], {"split": "AACCGG"}, min_length=2)
    assert not hits
    assert rows[0]["status"] == "inconsistent_split_alignment"


def test_clipped_sequence_reported_and_length_identity_filters():
    hits, rows, _ = place([sam("a", 0, "2S4M2S"), sam("b", 5, "4M", nm=2)],
                          {"a": "TTACGTGG", "b": "ACGT"}, min_length=3)
    assert len(hits) == 1
    assert rows[0]["unaligned_bases"] == 4
    assert rows[1]["status"] == "unmapped_or_filtered"
    assert not place([sam("a", 0, "8M")], {"a": "ACGTACGT"}, min_length=9)[0]


def test_alignment_thresholds_are_inclusive():
    hits, rows, _ = scaffold_mito.select_placements(
        [sam("boundary", 0, "5M", nm=1), sam("below", 5, "5M", nm=2)],
        {"boundary": "ACGTA", "below": "ACGTA"}, 20, 0.8, 5)
    assert len(hits) == 1 and hits[0]["name"] == "boundary"
    assert rows[1]["status"] == "unmapped_or_filtered"


@alignment_test
@pytest.mark.parametrize("delete", [False, True])
def test_real_disjoint_contigs_and_bam_cleanup(tmp_path, delete):
    contigs = [("a", REF[500:2500], "no"),
               ("b", rotate_mito.revcomp(REF[4000:6500]), "no")]
    records, rows, reports = run_scaffold(tmp_path, contigs, *(["--delete_bam"] if delete else []))
    assert records[0][2] == "N" * 500 + REF[500:2500] + "N" * 1500 + REF[4000:6500] + "N" * 5500
    assert len(records) == 1 and rows[0]["circular"] == "no"
    assert rows[0]["n_contigs"] == "1" and rows[0]["input_contigs"] == "2"
    assert rows[0]["placed_contigs"] == "2" and rows[0]["gap_bases"] == "7500"
    assert (reports / "alignments.bam").exists() is not delete
    assert (reports / "alignments.bam.bai").exists() is not delete
    assert (reports / "conflicts.tsv").exists()
    assert not (reports / "alignments.sam").exists()
    assert table(reports / "placements.tsv")[1]["strand"] == "-"


@alignment_test
@pytest.mark.parametrize("mode", ["N", "iupac"])
def test_real_origin_overlap_and_substitution_conflict(tmp_path, mode):
    old = REF[1000]
    new = next(base for base in "ACGT" if base != old)
    altered = REF[500:1000] + new + REF[1001:3500]
    records, rows, reports = run_scaffold(tmp_path, [
        ("cross", REF[10000:] + REF[:2000], "no"), ("overlap", altered, "no"),
    ], "--conflicts", mode)
    code = "N" if mode == "N" else scaffold_mito.ENCODE[frozenset([old, new])]
    expected = REF[:1000] + code + REF[1001:3500] + "N" * 6500 + REF[10000:]
    assert records[0][2] == expected
    assert rows[0]["placed_contigs"] == "2"
    assert rows[0]["substitution_conflicts"] == "1"
    assert len(table(reports / "conflicts.tsv")) == 1


@alignment_test
def test_real_uncontested_indels_preserved(tmp_path):
    seq = REF[500:1500] + "TTA" + REF[1500:2500] + REF[2504:3500]
    records, rows, _ = run_scaffold(tmp_path, [("indels", seq, "no")])
    assert records[0][2] == "N" * 500 + seq + "N" * 8500
    assert rows[0]["indel_conflicts"] == "0"
    assert len(records[0][2]) == len(REF) - 1


@alignment_test
def test_real_repeat_placement_rejected(tmp_path):
    reference = REF[:4000] + REF[:2000] + REF[6000:]
    records, rows, reports = run_scaffold(tmp_path, [
        ("repeat", REF[200:1800], "no"), ("unique", REF[8000:10000], "no"),
    ], reference=reference)
    assert records[0][2] == "N" * 8000 + REF[8000:10000] + "N" * 2000
    assert rows[0]["excluded_contigs"] == "1"
    assert table(reports / "placements.tsv")[0]["status"] == "ambiguous_placement"


@alignment_test
def test_real_no_alignment_emits_no_sequence(tmp_path):
    records, rows, reports = run_scaffold(tmp_path, [("bad", "A" * 1000, "no")])
    assert not records
    assert rows[0]["scaffold_status"] == "no_confident_alignment"
    assert rows[0]["n_contigs"] == "0" and rows[0]["input_contigs"] == "1"
    assert table(reports / "placements.tsv")[0]["status"] == "unmapped_or_filtered"


@alignment_test
def test_real_all_confident_sequence_masked_emits_no_record(tmp_path):
    duplicate = list(REF[500:3500])
    for pos in [40, 70, 100, 130, 160]:
        duplicate[pos] = next(base for base in "ACGT" if base != duplicate[pos])
    reference = REF[:6000] + "".join(duplicate) + REF[9000:]
    records, rows, reports = run_scaffold(tmp_path, [
        ("ambiguous", REF[500:3500], "no"), ("short_unique", REF[500:800], "no"),
    ], reference=reference)
    assert not records
    assert rows[0]["scaffold_status"] == "no_confident_alignment"
    assert rows[0]["reference_covered"] == "0"
    assert table(reports / "placements.tsv")[1]["status"] == "placed"


@pytest.mark.parametrize("contigs,status", [
    ([], "no_mitochondrial_contig"),
    ([("a", REF, "yes")], "circular_passthrough"),
    ([("a", REF, "yes"), ("b", REF[:1000], "no")], "needs_review"),
    ([("a", REF, "yes"), ("b", REF, "yes")], "needs_review"),
])
def test_empty_and_circular_results_do_not_invoke_aligners(tmp_path, monkeypatch, contigs, status):
    def forbidden(*args, **kwargs):
        raise AssertionError("Alignment must not run")
    monkeypatch.setattr(scaffold_mito, "align_contigs", forbidden)
    records, rows, reports = run_scaffold(tmp_path, contigs)
    assert [record[2] for record in records] == [seq for _name, seq, _circ in contigs]
    assert rows[0]["scaffold_status"] == status
    assert not (reports / "alignments.bam").exists()


def test_defer_linear_overrides_forced_rotation(tmp_path):
    fasta, ref, out = tmp_path / "input.fa", tmp_path / "ref.fa", tmp_path / "out.fa"
    seq = REF[8000:] + REF[:6000]
    fasta.write_text(">a circular=no\n" + seq + "\n")
    ref.write_text(">ref\n" + REF + "\n")
    rotate_mito.main([
        "--sample", "S", "--fasta", str(fasta), "--reference", str(ref),
        "--out_fasta", str(out), "--out_tsv", str(tmp_path / "out.tsv"),
        "--force", "--defer_linear",
    ])
    assert rotate_mito.read_fasta(str(out))[0][2] == seq
