#!/usr/bin/env python3
"""Build an evidence-only mitochondrial scaffold on one circular reference traversal."""

import argparse
import csv
import os
import re
import subprocess
import sys
from collections import defaultdict

from circularize import read_fasta, write_fasta
from rotate_mito import parse_desc, read_reference, revcomp


IUPAC = dict(zip("ACGTRYSWKMBDHV", (
    "A", "C", "G", "T", "AG", "CT", "CG", "AT", "GT", "AC",
    "CGT", "AGT", "ACT", "ACG")))
ENCODE = {frozenset(v): k for k, v in IUPAC.items()}
EXTRA_COLUMNS = [
    "scaffold_status", "input_contigs", "placed_contigs", "excluded_contigs",
    "reference_length", "reference_covered", "gap_bases", "conflict_bases",
    "substitution_conflicts", "indel_conflicts", "unaligned_bases",
]


def write_table(path, columns, rows):
    with open(path, "w") as fh:
        writer = csv.DictWriter(fh, columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def decode_alignment(fields, sequences, reference_length):
    """Decode SAM against original contigs, including secondary records with SEQ=*."""
    name, flag, target, start, _mapq, cigar = fields[:6]
    flag, start = int(flag), int(start) - 1
    if flag & 4:
        return None
    if target != "backbone_doubled":
        raise ValueError("Unexpected alignment target: " + target)
    if name not in sequences:
        raise ValueError("Alignment for unknown contig: " + name)
    seq = sequences[name]
    strand = "-" if flag & 16 else "+"
    if strand == "-":
        seq = revcomp(seq)
    ops = [(int(n), op) for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar)]
    if "".join("{}{}".format(n, op) for n, op in ops) != cigar:
        raise ValueError("Invalid CIGAR: " + cigar)
    tags = dict(item.split(":", 2)[::2] for item in fields[11:])
    if "NM" not in tags:
        raise ValueError("Alignment lacks NM tag for " + name)
    q, r, columns, aligned = 0, start, 0, 0
    cells, insertions, query_positions = {}, {}, []
    for size, op in ops:
        if op in "M=X":
            for offset in range(size):
                cells[(r + offset) % reference_length] = seq[q + offset]
            query_positions.extend(range(q, q + size))
            q, r = q + size, r + size
            columns, aligned = columns + size, aligned + size
        elif op == "I":
            insertions[r % reference_length] = seq[q:q + size]
            query_positions.extend(range(q, q + size))
            q, columns, aligned = q + size, columns + size, aligned + size
        elif op == "D":
            for offset in range(size):
                cells[(r + offset) % reference_length] = ""
            r, columns = r + size, columns + size
        elif op in "SH":
            q += size
        else:
            raise ValueError("Unsupported scaffolding CIGAR operation: " + op)
    if q != len(seq):
        raise ValueError("CIGAR length does not match contig " + name)
    if not cells or r - start > reference_length:
        return None
    identity = 1 - int(tags["NM"]) / float(columns)
    return {
        "name": name, "strand": strand, "start": start % reference_length,
        "span": r - start, "aligned": aligned, "identity": identity,
        "score": int(tags.get("AS", columns - 2 * int(tags["NM"]))),
        "cells": cells, "insertions": insertions,
        "query_positions": {len(seq) - 1 - p for p in query_positions}
        if strand == "-" else set(query_positions),
    }


def select_placements(lines, sequences, reference_length, min_identity, min_length):
    candidates = defaultdict(dict)
    for line in lines:
        if not line.strip() or line.startswith("@"):
            continue
        hit = decode_alignment(line.rstrip("\n").split("\t"), sequences, reference_length)
        if hit is None or hit["identity"] < min_identity or hit["aligned"] < min_length:
            continue
        key = (hit["strand"], tuple(sorted(hit["cells"].items())),
               tuple(sorted(hit["insertions"].items())))
        old = candidates[hit["name"]].get(key)
        if old is None or hit["score"] > old["score"]:
            candidates[hit["name"]][key] = hit

    placed, rows, masked = [], [], set()
    for name, seq in sequences.items():
        hits = sorted(candidates[name].values(),
                      key=lambda h: (-h["score"], -h["aligned"], h["start"], h["strand"]))
        status, best = "unmapped_or_filtered", hits[0] if hits else None
        if best:
            status = "placed"
            for other in hits[1:]:
                overlap = best["query_positions"] & other["query_positions"]
                same_region = overlap and all(
                    best["cells"].get(p) == b for p, b in other["cells"].items()
                ) and other["insertions"] == {
                    p: b for p, b in best["insertions"].items()
                    if p in other["insertions"]
                }
                if same_region and other["strand"] == best["strand"]:
                    continue
                if other["score"] >= best["score"] - max(1, abs(best["score"]) * 0.05):
                    status = "ambiguous_placement"
                    break
                if len(other["query_positions"] - best["query_positions"]) >= min_length:
                    status = "inconsistent_split_alignment"
                    break
            if status == "placed":
                placed.append(best)
            else:
                for hit in hits:
                    masked.update(hit["cells"])
        rows.append({
            "contig": name, "status": status, "length": len(seq),
            "strand": best["strand"] if best else "NA",
            "reference_start": best["start"] + 1 if best else "NA",
            "reference_span": best["span"] if best else 0,
            "aligned_bases": best["aligned"] if best else 0,
            "identity": "{:.4f}".format(best["identity"]) if best else "NA",
            "unaligned_bases": len(seq) - best["aligned"] if best else len(seq),
            "candidate_placements": ";".join(
                "{}:{}:{}:{:.4f}:{}".format(
                    hit["strand"], hit["start"] + 1, hit["span"], hit["identity"], hit["score"])
                for hit in hits),
        })
    return placed, rows, masked


def consensus(placements, reference_length, mode="N", masked=None):
    """Preserve uncontested indels; mask indel conflicts to the longest allele."""
    masked = masked or set()
    bases, insertions = defaultdict(list), defaultdict(list)
    for hit in placements:
        for pos, base in hit["cells"].items():
            bases[pos].append((hit["name"], base))
        for pos in hit["insertions"]:
            insertions[pos].append(hit)
    conflicts, gaps, parts = [], [], []
    covered, gap_bases, conflict_bases = 0, 0, 0
    gap_start, gap_reason = None, None
    for pos in range(reference_length):
        if pos in insertions and pos not in masked and (pos - 1) % reference_length not in masked:
            observations = []
            for hit in placements:
                if pos in hit["insertions"] or (
                    pos in hit["cells"] and (pos - 1) % reference_length in hit["cells"]
                    and hit["span"] > 1
                    and pos != hit["start"]
                ):
                    observations.append((hit["name"], hit["insertions"].get(pos, "")))
            alleles = {s for _name, s in observations}
            if len(alleles) == 1:
                parts.append(next(iter(alleles)))
            else:
                size = max(map(len, alleles))
                parts.append("N" * size)
                conflict_bases += size
                conflicts.append(conflict_row(pos, "insertion", observations, size))

        observations = bases[pos]
        reason = "ambiguous_placement" if pos in masked else ("uncovered" if not observations else None)
        if reason:
            parts.append("N")
            gap_bases += 1
            if gap_start is not None and gap_reason != reason:
                gaps.append({"reference_start": gap_start + 1, "reference_end": pos,
                             "length": pos - gap_start, "reason": gap_reason})
                gap_start = None
            if gap_start is None:
                gap_start, gap_reason = pos, reason
            continue
        if gap_start is not None:
            gaps.append({"reference_start": gap_start + 1, "reference_end": pos,
                         "length": pos - gap_start, "reason": gap_reason})
            gap_start = None
        alleles = {s for _name, s in observations}
        covered += 1
        if alleles == {""}:
            continue
        if "" in alleles:
            parts.append("N")
            conflict_bases += 1
            conflicts.append(conflict_row(pos, "deletion", observations, 1))
            continue
        informative = alleles - {"N"}
        letters = frozenset().union(*(IUPAC[s] for s in informative))
        if len(informative) > 1:
            base = ENCODE.get(letters, "N") if mode == "iupac" else "N"
            conflicts.append(conflict_row(pos, "substitution", observations, 1))
            conflict_bases += 1
        else:
            base = next(iter(informative)) if informative else "N"
        parts.append(base)
    if gap_start is not None:
        gaps.append({"reference_start": gap_start + 1, "reference_end": reference_length,
                     "length": reference_length - gap_start, "reason": gap_reason})
    return "".join(parts), conflicts, gaps, covered, gap_bases, conflict_bases


def conflict_row(pos, kind, observations, mask_length):
    return {
        "reference_position": pos + 1, "kind": kind,
        "alleles": ",".join(sorted({s or "-" for _name, s in observations})),
        "contigs": ",".join(sorted(name for name, _s in observations)),
        "output_length": mask_length,
    }


def align_contigs(args, ref_seq):
    backbone = os.path.join(args.reports, "backbone_doubled.fasta")
    sam = os.path.join(args.reports, "alignments.sam")
    bam = os.path.join(args.reports, "alignments.bam")
    with open(backbone, "w") as fh:
        write_fasta(fh, "backbone_doubled", "", ref_seq * 2)
    # Keep alternate placements, including the equivalent hit on the second copy.
    with open(sam, "w") as fh, open(os.path.join(args.reports, "minimap2.log"), "w") as log:
        try:
            subprocess.run([
                "minimap2", "-a", "-x", "asm20", "-k", "15", "-w", "5", "-m", "40",
                "-s", "40", "-p", "0.5", "-N", "50", "-Y", "--eqx",
                "-t", str(args.threads), backbone, args.fasta,
            ], stdout=fh, stderr=log, check=True)
        except subprocess.CalledProcessError:
            log.flush()
            with open(log.name) as errors:
                print(errors.read(), file=sys.stderr)
            raise
    subprocess.run(["samtools", "sort", "-@", str(args.threads), "-o", bam, sam], check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    os.remove(sam)
    return bam


def run(args):
    ref_name, ref_seq = read_reference(args.reference)
    if not ref_seq or set(ref_seq) - set(IUPAC) - {"N"}:
        raise ValueError("Reference must contain nonempty IUPAC DNA sequence")
    records = read_fasta(args.fasta)
    sequences = {name: seq.upper() for name, _desc, seq in records}
    if len(sequences) != len(records):
        raise ValueError("Duplicate contig IDs in " + args.fasta)
    for name, seq in sequences.items():
        if not seq or set(seq) - set(IUPAC) - {"N"}:
            raise ValueError("Contig must contain nonempty IUPAC DNA sequence: " + name)
    with open(args.summary) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        columns, summary = reader.fieldnames, list(reader)
    os.makedirs(args.reports, exist_ok=True)
    circular = sum(parse_desc(desc).get("circular") == "yes" for _n, desc, _s in records)
    bam, placements, placement_rows, conflicts, gaps = None, [], [], [], []
    sequence, covered, gap_bases, conflict_bases = "", 0, 0, 0
    if not records:
        status = "no_mitochondrial_contig"
    elif circular:
        status = "circular_passthrough" if len(records) == 1 else "needs_review"
        if status == "needs_review":
            print("{}: mixed/multiple circular contigs; not scaffolded".format(args.sample),
                  file=sys.stderr)
    else:
        bam = align_contigs(args, ref_seq)
        view = subprocess.Popen(["samtools", "view", "-h", bam],
                                stdout=subprocess.PIPE, universal_newlines=True)
        try:
            placements, placement_rows, masked = select_placements(
                view.stdout, sequences, len(ref_seq), args.min_identity, args.min_aligned_length)
        finally:
            view.stdout.close()
            returncode = view.wait()
        if returncode:
            raise subprocess.CalledProcessError(returncode, ["samtools", "view", "-h", bam])
        if placements:
            sequence, conflicts, gaps, covered, gap_bases, conflict_bases = consensus(
                placements, len(ref_seq), args.conflicts, masked)
            status = "partial" if (
                gap_bases or conflicts or len(placements) < len(records)
                or any(row["unaligned_bases"] for row in placement_rows)
            ) else "scaffolded"
            if not covered:
                sequence, status = "", "no_confident_alignment"
        else:
            status = "no_confident_alignment"
        if status != "scaffolded":
            print("{}: scaffolding status={} ({} of {} contigs placed)".format(
                args.sample, status, len(placements), len(records)), file=sys.stderr)

    stats = dict.fromkeys(EXTRA_COLUMNS, "NA")
    stats.update(scaffold_status=status, input_contigs=len(records),
                 reference_length=len(ref_seq))
    if not circular:
        stats.update(
            placed_contigs=len(placements), excluded_contigs=len(records) - len(placements),
            reference_covered=covered, gap_bases=gap_bases, conflict_bases=conflict_bases,
            substitution_conflicts=sum(c["kind"] == "substitution" for c in conflicts),
            indel_conflicts=sum(c["kind"] != "substitution" for c in conflicts),
            unaligned_bases=sum(row["unaligned_bases"] for row in placement_rows),
        )
    with open(args.out_fasta, "w") as fh:
        if circular:
            for name, desc, seq in records:
                write_fasta(fh, name, desc + " scaffold_status=" + status, seq)
        elif sequence:
            write_fasta(fh, args.sample,
                        "circular=no scaffold=yes scaffold_status={} reference={}".format(
                            status, ref_name), sequence)
    if not circular:
        dtype = summary[0].get("data_type", "NA") if summary else "NA"
        row = dict.fromkeys(columns, "NA")
        row.update(sample=args.sample, contig=args.sample if sequence else "NA",
                   data_type=dtype, n_contigs=1 if sequence else 0, length=len(sequence),
                   circular="no", rotated="no", strand="+" if sequence else "NA",
                   shift=0 if sequence else "NA", reference=ref_name, note=status)
        summary = [row]
    for row in summary:
        row.update(stats)
    write_table(args.out_summary, columns + EXTRA_COLUMNS, summary)
    write_table(os.path.join(args.reports, "placements.tsv"), [
        "contig", "status", "length", "strand", "reference_start", "reference_span",
        "aligned_bases", "identity", "unaligned_bases",
        "candidate_placements",
    ], placement_rows)
    write_table(os.path.join(args.reports, "conflicts.tsv"), [
        "reference_position", "kind", "alleles", "contigs", "output_length",
    ], conflicts)
    write_table(os.path.join(args.reports, "gaps.tsv"), [
        "reference_start", "reference_end", "length", "reason",
    ], gaps)
    write_table(os.path.join(args.reports, "status.tsv"), ["sample"] + EXTRA_COLUMNS,
                [dict(stats, sample=args.sample)])
    if bam and args.delete_bam:
        os.remove(bam + ".bai")
        os.remove(bam)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--out_fasta", required=True)
    ap.add_argument("--out_summary", required=True)
    ap.add_argument("--reports", required=True)
    ap.add_argument("--conflicts", choices=["N", "iupac"], default="N")
    ap.add_argument("--min_identity", type=float, default=0.8)
    ap.add_argument("--min_aligned_length", type=int, default=200)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--delete_bam", action="store_true")
    args = ap.parse_args(argv)
    if not 0 < args.min_identity <= 1:
        ap.error("--min_identity must be > 0 and <= 1")
    if args.min_aligned_length < 1 or args.threads < 1:
        ap.error("--min_aligned_length and --threads must be positive integers")
    run(args)


if __name__ == "__main__":
    main()
