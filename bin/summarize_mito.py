#!/usr/bin/env python3
"""Write one compact summary row per sample from final sequence and provenance."""

import argparse
import csv

from circularize import read_fasta
from rotate_mito import parse_desc


COLUMNS = [
    "sample", "data_type", "n_contigs", "n_scaffolds", "ungapped_length",
    "total_length", "circularized", "strand", "reference", "completeness",
]


def read_table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def summarize(sample, fasta, details, circularization, placements=None):
    records = read_fasta(fasta)
    rows = read_table(details)
    circ_rows = read_table(circularization)
    if not rows or not circ_rows:
        raise ValueError("Missing summary provenance for " + sample)
    counts = {int(row["n_contigs"]) for row in circ_rows}
    datatypes = {row["data_type"] for row in rows}
    references = {row["reference"] for row in rows}
    if len(counts) != 1 or len(datatypes) != 1 or len(references) != 1:
        raise ValueError("Inconsistent sample summary provenance for " + sample)
    strands = {row["strand"] for row in rows if row["strand"] in ("+", "-")}
    if placements:
        placed_strands = {
            row["strand"] for row in read_table(placements) if row["status"] == "placed"
        }
        if placed_strands:
            strands = placed_strands
    circular = bool(records) and all(
        parse_desc(desc).get("circular") == "yes" for _name, desc, _seq in records)
    total = sum(len(seq) for _name, _desc, seq in records)
    ungapped = sum(sum(base not in "N-." for base in seq.upper())
                   for _name, _desc, seq in records)
    return dict(zip(COLUMNS, [
        sample, next(iter(datatypes)), next(iter(counts)), len(records), ungapped, total,
        "yes" if circular else "no",
        ("mixed" if len(strands) > 1 else next(iter(strands), "NA")) if records else "NA",
        next(iter(references)),
        "complete" if len(records) == 1 and circular and total == ungapped else "partial",
    ]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--details", required=True)
    ap.add_argument("--circularization", required=True)
    ap.add_argument("--placements")
    ap.add_argument("--output", required=True)
    args = ap.parse_args(argv)
    row = summarize(args.sample, args.fasta, args.details, args.circularization, args.placements)
    with open(args.output, "w") as fh:
        writer = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)


if __name__ == "__main__":
    main()
