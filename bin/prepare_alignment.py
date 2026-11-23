#!/usr/bin/env python3
"""Select one sequence per eligible sample and validate MAFFT's final alignment."""

import argparse
import csv
import re
import sys
from pathlib import Path

from circularize import read_fasta, write_fasta
from rotate_mito import revcomp


def prepare(fastas, output, report):
    seen, rows = set(), []
    with open(output, "w") as fh:
        for path in sorted(fastas, key=lambda p: Path(p).name):
            sample = Path(path).stem
            if sample in seen or not re.fullmatch(r"[A-Za-z0-9_.-]+", sample):
                raise ValueError("Duplicate or unsupported alignment sample ID: " + sample)
            seen.add(sample)
            records = read_fasta(path)
            if len(records) != 1:
                status = "multiple_contigs" if records else "no_sequence"
            else:
                seq = records[0][2].upper()
                if set(seq) - set("ACGTRYSWKMBDHVN"):
                    raise ValueError("Invalid nucleotide sequence for sample " + sample)
                status = "included" if set(seq) & set("ACGT") else "no_informative_bases"
            rows.append({"sample": sample, "n_records": len(records), "status": status})
            if status == "included":
                write_fasta(fh, sample, "", seq)
            else:
                print("WARNING: {} excluded from alignment/tree: {}".format(sample, status),
                      file=sys.stderr)
    with open(report, "w") as fh:
        writer = csv.DictWriter(fh, ["sample", "n_records", "status"],
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def validate(raw_alignment, input_fasta, output):
    inputs = {name: seq.upper() for name, _desc, seq in read_fasta(input_fasta)}
    records, seen, lengths = [], set(), set()
    for name, _desc, seq in read_fasta(raw_alignment):
        seq = seq.upper()
        if set(seq) - set("ACGTRYSWKMBDHVN-"):
            raise ValueError("Invalid MAFFT alignment characters for " + name)
        ungapped = seq.replace("-", "")
        candidates = [name, name[3:]] if name.startswith("_R_") else [name]
        matches = [candidate for candidate in candidates
                   if candidate in inputs and candidate not in seen
                   and ungapped in (inputs[candidate], revcomp(inputs[candidate]))]
        if not matches:
            raise ValueError("Unexpected/duplicate MAFFT sample ID or changed sequence: " + name)
        name = matches[0]
        seen.add(name)
        lengths.add(len(seq))
        records.append((name, seq))
    if seen != set(inputs) or len(lengths) != 1 or not records or 0 in lengths:
        raise ValueError("MAFFT alignment has missing samples or inconsistent/empty lengths")
    with open(output, "w") as fh:
        for name, seq in sorted(records):
            write_fasta(fh, name, "", seq)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    sub = ap.add_subparsers(dest="command")
    prep = sub.add_parser("prepare")
    prep.add_argument("--output", required=True)
    prep.add_argument("--report", required=True)
    prep.add_argument("fastas", nargs="+")
    check = sub.add_parser("validate")
    check.add_argument("--alignment", required=True)
    check.add_argument("--input", required=True)
    check.add_argument("--output", required=True)
    args = ap.parse_args(argv)
    if args.command == "prepare":
        prepare(args.fastas, args.output, args.report)
    elif args.command == "validate":
        validate(args.alignment, args.input, args.output)
    else:
        ap.error("Choose prepare or validate")


if __name__ == "__main__":
    main()
