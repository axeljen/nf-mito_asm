#!/usr/bin/env python3
"""Export per-sample annotations and nucleotide genes against the final FASTA."""

import argparse
import os
import re
import sys
from collections import Counter
from pathlib import Path
from urllib.parse import quote, unquote

from circularize import read_fasta, write_fasta
from getorganelle_prep_ref import extract, parse_genbank


def normalized_attributes(text, contig):
    if text == ".":
        return text
    fields = []
    for item in text.strip().split(";"):
        if not item:
            continue
        key, sep, value = item.partition("=")
        if not sep:
            raise ValueError("Invalid GFF attribute: " + item)
        if key in ("ID", "Parent"):
            value = ",".join(quote(contig + ":" + unquote(v), safe=":._-") for v in value.split(","))
        else:
            value = quote(unquote(value), safe=":._-,")
        fields.append(key + "=" + value)
    return ";".join(fields)


def export(sample, fasta, annotation_dir, output_dir, output_gb=False):
    records = read_fasta(fasta)
    sequences = {name: seq.upper() for name, _desc, seq in records}
    if len(sequences) != len(records) or not records:
        raise ValueError("Annotation export requires nonempty, uniquely named final contigs")
    paths = sorted(Path(annotation_dir).glob("*_mtDNA_contig*.gb"))
    if not paths:
        raise ValueError("No annotated GenBank contigs in " + str(annotation_dir))
    os.makedirs(output_dir, exist_ok=True)
    gff_lines = ["##gff-version 3\n"]
    gff_lines.extend("##sequence-region {} 1 {}\n".format(name, len(seq))
                     for name, _desc, seq in records)
    genes, genbanks, seen, gene_counts = [], [], set(), Counter()
    for path in paths:
        text = path.read_text()
        annotated = parse_genbank(text.splitlines())
        if len(annotated) != 1:
            raise ValueError("Expected one GenBank record in " + str(path))
        _locus, seq, features = annotated[0]
        siblings = read_fasta(str(path.with_suffix(".fasta")))
        if len(siblings) != 1:
            raise ValueError("Expected one companion FASTA record for " + str(path))
        name = siblings[0][0]
        if name not in sequences or sequences[name] != seq or siblings[0][2].upper() != seq:
            raise ValueError("Annotation sequence does not match final contig: " + name)
        if name in seen:
            raise ValueError("Duplicate annotation for contig: " + name)
        seen.add(name)
        gff = path.with_suffix(".gff")
        if not gff.is_file():
            raise ValueError("Missing GFF for " + str(path))
        for line in gff.read_text().splitlines():
            if line == "##FASTA":
                break
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 9 or fields[0] != name:
                raise ValueError("GFF sequence ID/columns do not match final contig: " + str(gff))
            if not 1 <= int(fields[3]) <= int(fields[4]) <= len(seq):
                raise ValueError("GFF coordinates outside final contig: " + str(gff))
            fields[8] = normalized_attributes(fields[8], name)
            gff_lines.append("\t".join(fields) + "\n")
        for kind, location, quals in features:
            if kind not in ("CDS", "rRNA", "tRNA"):
                continue
            coords = [int(n) for n in re.findall(r"\d+", location)]
            if not coords or any(n < 1 or n > len(seq) for n in coords):
                raise ValueError("Gene coordinates outside final contig: " + location)
            gene_seq = extract(seq, location)
            if not gene_seq:
                raise ValueError("Unsupported or empty gene location: " + location)
            gene = quals.get("gene") or quals.get("product") or quals.get("locus_tag") or kind
            gene = re.sub(r"[^A-Za-z0-9._-]+", "_", gene)
            gene_counts[(name, gene)] += 1
            label = "{}|{}|{}".format(name, gene, gene_counts[(name, gene)])
            genes.append((label, "type={} contig={} location={}".format(kind, name, location), gene_seq))
        if output_gb:
            lines = text.splitlines()
            # MitoFinder truncates LOCUS identifiers, producing duplicate IDs for multi-contig samples.
            parts = lines[0].split()
            parts[1] = name
            lines[0] = "LOCUS       " + " ".join(parts[1:])
            for idx, line in enumerate(lines):
                if line.startswith("ACCESSION") or line.startswith("VERSION"):
                    lines[idx] = "{:<12}{}".format(line.split()[0], name)
            genbanks.append("\n".join(lines) + "\n")
    if seen != set(sequences):
        raise ValueError("Final contigs missing annotations: " + ", ".join(sorted(set(sequences) - seen)))
    if not genes:
        print("{}: no CDS, rRNA or tRNA genes annotated".format(sample), file=sys.stderr)
    out = Path(output_dir)
    (out / (sample + ".gff")).write_text("".join(gff_lines))
    with (out / (sample + ".genes.fasta")).open("w") as fh:
        for name, desc, seq in genes:
            write_fasta(fh, name, desc, seq)
    if output_gb:
        (out / (sample + ".gb")).write_text("".join(genbanks))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--annotation_dir", required=True)
    ap.add_argument("--output_dir", required=True)
    ap.add_argument("--output_gb", action="store_true")
    args = ap.parse_args(argv)
    export(args.sample, args.fasta, args.annotation_dir, args.output_dir, args.output_gb)


if __name__ == "__main__":
    main()
