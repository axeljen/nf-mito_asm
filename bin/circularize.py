#!/usr/bin/env python3
"""
Check MitoFinder mitochondrial contigs for circularization and trim the
duplicated overlap.

A contig is considered circular if either
  * MitoFinder itself reported circularization (``Circularization: Yes`` in its
    .infos file; MitoFinder has then already trimmed the overlap), or
  * the contig ends with an exact copy of its own start (a direct terminal
    repeat) of at least ``--min_overlap`` bp. The longest such overlap (up to
    ``--max_overlap``) is removed from the 3' end.

Output:
  * FASTA with one record per contig. The header carries ``circular=yes|no``,
    which rotate_mito.py reads.
  * TSV with one row per contig (or one row with n_contigs=0 if MitoFinder
    produced no mitochondrial contig).

Only the Python standard library is used.
"""

import argparse
import glob
import os
import re
import sys

CONTIG_RE = re.compile(r"_mtDNA_contig(?:_(\d+))?\.fasta$")


def read_fasta(path):
    records = []
    name, desc, seq = None, "", []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, desc, "".join(seq)))
                header = line[1:].split(None, 1)
                name = header[0]
                desc = header[1] if len(header) > 1 else ""
                seq = []
            else:
                seq.append(line.strip())
    if name is not None:
        records.append((name, desc, "".join(seq)))
    return records


def write_fasta(fh, name, desc, seq, width=80):
    fh.write(">{}{}\n".format(name, (" " + desc) if desc else ""))
    for i in range(0, len(seq), width):
        fh.write(seq[i:i + width] + "\n")


def terminal_overlap(seq, min_overlap, max_overlap):
    """Length of the longest exact suffix == prefix overlap, or 0."""
    seq = seq.upper()
    upper = min(max_overlap, len(seq) // 2)
    best = 0
    for k in range(min_overlap, upper + 1):
        if seq[-k:] == seq[:k]:
            best = k
    return best


def mitofinder_circular(infos_path):
    if not infos_path or not os.path.isfile(infos_path):
        return "NA"
    with open(infos_path) as fh:
        for line in fh:
            if line.startswith("Circularization:"):
                value = line.split(":", 1)[1].strip().lower()
                if value.startswith("yes"):
                    return "yes"
                if value.startswith("not found"):
                    return "no"
                return "NA"
    return "NA"


def find_contigs(mitofinder_dir):
    """Return [(contig_index_or_None, fasta_path, infos_path)] sorted by index."""
    found = []
    for path in glob.glob(os.path.join(mitofinder_dir, "*_mtDNA_contig*.fasta")):
        m = CONTIG_RE.search(os.path.basename(path))
        if not m:
            continue
        idx = int(m.group(1)) if m.group(1) else None
        infos = re.sub(r"\.fasta$", ".infos", path)
        if idx is None:
            # single contig: MitoFinder names the infos file after the sample
            prefix = os.path.basename(path)[: m.start()]
            infos = os.path.join(mitofinder_dir, prefix + ".infos")
        found.append((idx, path, infos))
    found.sort(key=lambda x: (x[0] is not None, x[0] or 0))
    return found


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--mitofinder_dir", required=True,
                    help="MitoFinder Final_Results directory")
    ap.add_argument("--min_overlap", type=int, default=12)
    ap.add_argument("--max_overlap", type=int, default=5000)
    ap.add_argument("--out_fasta", required=True)
    ap.add_argument("--out_tsv", required=True)
    args = ap.parse_args(argv)

    if args.min_overlap < 1:
        sys.exit("--min_overlap must be >= 1")

    contigs = find_contigs(args.mitofinder_dir)
    columns = ["sample", "n_contigs", "contig", "mitofinder_id", "length_raw",
               "mitofinder_circular", "overlap_trimmed", "length", "circular"]

    with open(args.out_fasta, "w") as fa, open(args.out_tsv, "w") as tsv:
        tsv.write("\t".join(columns) + "\n")
        if not contigs:
            tsv.write("\t".join([args.sample, "0", "NA", "NA", "0", "NA", "0", "0", "no"]) + "\n")
            print("No MitoFinder mtDNA contig found for {}".format(args.sample), file=sys.stderr)
            return 0

        n_contigs = sum(len(read_fasta(p)) for _, p, _ in contigs)
        counter = 0
        for _idx, fasta, infos in contigs:
            mf_circ = mitofinder_circular(infos)
            for mf_id, _desc, seq in read_fasta(fasta):
                counter += 1
                seq = seq.upper()
                overlap = terminal_overlap(seq, args.min_overlap, args.max_overlap)
                trimmed = seq[:-overlap] if overlap else seq
                circular = "yes" if (mf_circ == "yes" or overlap > 0) else "no"
                name = args.sample if n_contigs == 1 else "{}_contig{}".format(args.sample, counter)
                desc = "circular={} mitofinder_id={} overlap_trimmed={}".format(
                    circular, mf_id, overlap)
                write_fasta(fa, name, desc, trimmed)
                tsv.write("\t".join(map(str, [
                    args.sample, n_contigs, name, mf_id, len(seq), mf_circ,
                    overlap, len(trimmed), circular])) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
