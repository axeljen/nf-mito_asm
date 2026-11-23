"""
Tests for bin/circularize.py and bin/rotate_mito.py on synthetic sequences.
Run with:  python3 -m pytest tests/
"""

import os
import random
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "bin"))

import circularize  # noqa: E402
import rotate_mito  # noqa: E402

random.seed(7)
REF = "".join(random.choice("ACGT") for _ in range(16000))


def mutate(seq, rate):
    rnd = random.Random(3)
    return "".join(rnd.choice("ACGT") if rnd.random() < rate else c for c in seq)


def write(path, text):
    with open(path, "w") as fh:
        fh.write(text)


def read_tsv(path):
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh]


def run_circ(tmp_path, contigs, infos=None, sample="S"):
    mf = tmp_path / "mf"
    mf.mkdir()
    if len(contigs) == 1:
        write(mf / "{}_mtDNA_contig.fasta".format(sample), ">{}.1\n{}\n".format(sample, contigs[0]))
        if infos:
            write(mf / "{}.infos".format(sample), "Circularization: {}\n".format(infos))
    else:
        for i, c in enumerate(contigs, 1):
            write(mf / "{}_mtDNA_contig_{}.fasta".format(sample, i), ">{}.{}\n{}\n".format(sample, i, c))
    fa, tsv = tmp_path / "c.fa", tmp_path / "c.tsv"
    circularize.main(["--sample", sample, "--mitofinder_dir", str(mf),
                      "--out_fasta", str(fa), "--out_tsv", str(tsv)])
    return fa, tsv


def run_rot(tmp_path, fa, circ_tsv, *extra):
    ref = tmp_path / "ref.fa"
    write(ref, ">ref\n" + REF + "\n")
    out_fa, out_tsv = tmp_path / "r.fa", tmp_path / "r.tsv"
    rotate_mito.main(["--sample", "S", "--fasta", str(fa), "--circ_tsv", str(circ_tsv),
                      "--reference", str(ref), "--out_fasta", str(out_fa),
                      "--out_tsv", str(out_tsv)] + list(extra))
    return rotate_mito.read_fasta(str(out_fa)), read_tsv(str(out_tsv))


# ── circularize ──────────────────────────────────────────────────────────────

def test_overlap_detection():
    s = REF[:5000]
    assert circularize.terminal_overlap(s + s[:12], 12, 5000) == 12
    assert circularize.terminal_overlap(s + s[:300], 12, 5000) == 300
    assert circularize.terminal_overlap(s + s[:11], 12, 5000) == 0


def test_circular_trimmed(tmp_path):
    fa, tsv = run_circ(tmp_path, [REF + REF[:40]])
    row = read_tsv(str(tsv))[0]
    assert row["circular"] == "yes" and row["overlap_trimmed"] == "40"
    assert rotate_mito.read_fasta(str(fa))[0][2] == REF


def test_mitofinder_circular_trusted(tmp_path):
    _fa, tsv = run_circ(tmp_path, [REF], infos="Yes")
    row = read_tsv(str(tsv))[0]
    assert row["circular"] == "yes" and row["overlap_trimmed"] == "0"


def test_no_contigs(tmp_path):
    (tmp_path / "mf").mkdir()
    fa, tsv = tmp_path / "c.fa", tmp_path / "c.tsv"
    circularize.main(["--sample", "S", "--mitofinder_dir", str(tmp_path / "mf"),
                      "--out_fasta", str(fa), "--out_tsv", str(tsv)])
    assert read_tsv(str(tsv))[0]["n_contigs"] == "0"
    _seqs, rows = run_rot(tmp_path, fa, tsv)
    assert rows[0]["note"] == "no_mitochondrial_contig"


# ── rotate ───────────────────────────────────────────────────────────────────

def test_rotate_circular_reverse_strand(tmp_path):
    contig = mutate(REF[7000:] + REF[:7000], 0.05)
    fa, tsv = run_circ(tmp_path, [rotate_mito.revcomp(contig + contig[:25])])
    seqs, rows = run_rot(tmp_path, fa, tsv)
    assert rows[0]["rotated"] == "yes" and rows[0]["strand"] == "-"
    assert seqs[0][2] == mutate(REF[7000:] + REF[:7000], 0.05)[9000:] + \
        mutate(REF[7000:] + REF[:7000], 0.05)[:9000]


def test_anchor_across_junction(tmp_path):
    # contig starts 30 bp into the reference: the anchor spans the end/start junction
    contig = REF[30:] + REF[:30]
    fa, tsv = run_circ(tmp_path, [contig + contig[:20]])
    seqs, rows = run_rot(tmp_path, fa, tsv)
    assert rows[0]["rotated"] == "yes"
    assert seqs[0][2] == REF


def test_linear_not_shifted_by_default(tmp_path):
    contig = REF[8000:] + REF[:6000]  # linear contig containing the reference start
    fa, tsv = run_circ(tmp_path, [contig])
    seqs, rows = run_rot(tmp_path, fa, tsv)
    assert rows[0]["circular"] == "no" and rows[0]["rotated"] == "no"
    assert rows[0]["note"] == "linear_not_shifted"
    assert seqs[0][2] == contig


def test_linear_force_shift(tmp_path):
    contig = REF[8000:] + REF[:6000]
    fa, tsv = run_circ(tmp_path, [contig])
    seqs, rows = run_rot(tmp_path, fa, tsv, "--force")
    assert rows[0]["rotated"] == "yes" and rows[0]["note"] == "linear_force_shifted"
    assert seqs[0][2] == REF[:6000] + REF[8000:]


def test_multi_contig_only_best_rotated(tmp_path):
    a = REF[8000:] + REF[:3000]
    b = REF[3500:7500]
    fa, tsv = run_circ(tmp_path, [b, a])
    seqs, rows = run_rot(tmp_path, fa, tsv, "--force")
    by_name = {r["contig"]: r for r in rows}
    assert by_name["S_contig2"]["rotated"] == "yes"
    assert by_name["S_contig1"]["rotated"] == "no"
    assert by_name["S_contig1"]["note"] == "not_best_anchor_hit"


def test_unrelated_contig_not_rotated(tmp_path):
    rnd = random.Random(11)
    other = "".join(rnd.choice("ACGT") for _ in range(5000))
    fa, tsv = run_circ(tmp_path, [other + other[:20]])
    _seqs, rows = run_rot(tmp_path, fa, tsv)
    assert rows[0]["rotated"] == "no" and rows[0]["note"] == "anchor_not_found"
