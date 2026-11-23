#!/usr/bin/env python3
"""
Collect the GetOrganelle result into the same layout that circularize.py reads
from a MitoFinder Final_Results folder:

  <out_dir>/<sample>_mtDNA_contig.fasta    + <sample>.infos             (one sequence)
  <out_dir>/<sample>_mtDNA_contig_<i>.fasta + <sample>_mtDNA_contig_<i>.infos (several)

Each .infos file carries ``Circularization: Yes`` if GetOrganelle marked the
sequence ``(circular)``, else ``Circularization: Not found``. GetOrganelle
already removes the terminal overlap of circular sequences.

GetOrganelle writes one *.path_sequence.fasta per solved path (graph1.1,
graph1.2, ...; alternative arrangements of the same genome). The first path
of the best result is used: a 'complete' result if there is one, else
'scaffolds', else any path_sequence file. All path files are copied to
<out_dir>/getorganelle/ for inspection.

Only the Python standard library is used.
"""

import argparse
import glob
import os
import re
import shutil
import sys


def read_fasta(path):
    records, header, seq = [], None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq)))
                header, seq = line[1:], []
            else:
                seq.append(line)
    if header is not None:
        records.append((header, "".join(seq)))
    return records


def write_fasta(path, name, desc, seq, width=80):
    with open(path, "w") as fh:
        fh.write(">{}{}\n".format(name, (" " + desc) if desc else ""))
        for i in range(0, len(seq), width):
            fh.write(seq[i:i + width] + "\n")


def path_key(path):
    """Sort key: complete < scaffolds < other, then graph number and path number."""
    base = os.path.basename(path)
    kind = 0 if ".complete." in base else (1 if ".scaffolds." in base else 2)
    m = re.search(r"graph(\d+)\.(\d+)", base)
    nums = (int(m.group(1)), int(m.group(2))) if m else (10 ** 9, 10 ** 9)
    return (kind, nums, base)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--go_dir", required=True, help="GetOrganelle output directory")
    ap.add_argument("--out_dir", required=True)
    args = ap.parse_args(argv)

    os.makedirs(args.out_dir, exist_ok=True)
    keep = os.path.join(args.out_dir, "getorganelle")
    os.makedirs(keep, exist_ok=True)

    paths = sorted(glob.glob(os.path.join(args.go_dir, "*path_sequence.fasta")), key=path_key)
    for pattern in ("*path_sequence.fasta", "*.selected_graph.gfa", "*.fastg",
                    "get_org.log.txt"):
        for f in glob.glob(os.path.join(args.go_dir, pattern)):
            if os.path.isfile(f):
                shutil.copy(f, keep)

    if not paths:
        print("GetOrganelle produced no path sequence for {}".format(args.sample), file=sys.stderr)
        return 0

    chosen = paths[0]
    records = [(h, s.upper()) for h, s in read_fasta(chosen) if s]
    status = "complete" if ".complete." in os.path.basename(chosen) else \
        ("scaffolds" if ".scaffolds." in os.path.basename(chosen) else "other")
    tag = re.search(r"graph\d+\.\d+", os.path.basename(chosen))
    tag = tag.group(0) if tag else "path"
    print("Using {} ({}, {} sequence(s), {} path file(s) in total)".format(
        os.path.basename(chosen), status, len(records), len(paths)), file=sys.stderr)

    for i, (header, seq) in enumerate(records, start=1):
        circular = "(circular)" in header
        name = "{}_{}_{}".format(args.sample, tag, i)
        desc = "getorganelle_status={} getorganelle_path={}".format(
            status, re.sub(r"\s+", "_", header))
        if len(records) == 1:
            fasta = os.path.join(args.out_dir, "{}_mtDNA_contig.fasta".format(args.sample))
            infos = os.path.join(args.out_dir, "{}.infos".format(args.sample))
        else:
            fasta = os.path.join(args.out_dir, "{}_mtDNA_contig_{}.fasta".format(args.sample, i))
            infos = os.path.join(args.out_dir, "{}_mtDNA_contig_{}.infos".format(args.sample, i))
        write_fasta(fasta, name, desc, seq)
        with open(infos, "w") as fh:
            fh.write("Assembler: GetOrganelle\n")
            fh.write("Result: {}\n".format(status))
            fh.write("Length: {}\n".format(len(seq)))
            fh.write("Circularization: {}\n".format("Yes" if circular else "Not found"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
