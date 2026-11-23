#!/usr/bin/env python3
"""
Shift mitochondrial contigs so that they start at the same position as the
reference sequence.

The first ``--anchor_len`` bp of the reference is aligned to each contig (and
to its reverse complement) with a semi-global alignment: the whole anchor must
align, but it may start anywhere in the contig. The contig is then rotated so
that the base aligned to reference position 1 becomes position 1.

* Circular contigs (``circular=yes`` in the FASTA header written by
  circularize.py) are rotated by default. The search wraps across the junction,
  so an anchor spanning the contig's current start/end is still found.
* Linear contigs are left as they are unless ``--force`` is given. In that case
  the contig is cut at the anchor and the upstream piece is joined to its end.
  Nothing is inserted at the new junction, so treat it with care.
* If there are several contigs, only the one with the best anchor hit is rotated.
* If the best hit is on the reverse strand, the contig is reverse complemented
  before rotation.
* Contigs whose best anchor score is below ``--min_score`` (alignment score
  divided by the anchor length, scoring match=+1, mismatch=-1, gap=-2) are not
  rotated.

The reference can be GenBank (as given to MitoFinder) or FASTA. By default its
first record is used (``--ref_record`` selects another one by LOCUS/ID).

Only the Python standard library is used.
"""

import argparse
import sys

MATCH, MISMATCH, GAP = 1, -1, -2
COMP = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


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


def read_genbank(path):
    """Minimal GenBank parser: returns [(locus_name, sequence)]."""
    records = []
    name, seq, in_seq = None, [], False
    with open(path) as fh:
        for line in fh:
            if line.startswith("LOCUS"):
                parts = line.split()
                name = parts[1] if len(parts) > 1 else "record{}".format(len(records) + 1)
                seq, in_seq = [], False
            elif line.startswith("ORIGIN"):
                in_seq = True
            elif line.startswith("//"):
                if name is not None:
                    records.append((name, "".join(seq).upper()))
                name, seq, in_seq = None, [], False
            elif in_seq:
                seq.append("".join(c for c in line if c.isalpha()))
    if name is not None and seq:
        records.append((name, "".join(seq).upper()))
    return records


def read_reference(path, record=None):
    with open(path) as fh:
        first = ""
        for line in fh:
            if line.strip():
                first = line
                break
    if first.startswith("LOCUS"):
        recs = read_genbank(path)
    elif first.startswith(">"):
        recs = [(n, s.upper()) for n, _d, s in read_fasta(path)]
    else:
        sys.exit("Could not detect reference format (expected GenBank or FASTA): {}".format(path))
    if not recs:
        sys.exit("No sequences found in reference: {}".format(path))
    if record:
        for n, s in recs:
            if n == record:
                return n, s
        sys.exit("Reference record '{}' not found in {}".format(record, path))
    return recs[0]


def glocal(query, target):
    """
    Semi-global alignment of the full query against any part of the target.
    Returns (score, target_start) where target_start is the 0-based target
    position at which the alignment begins.
    """
    n = len(target)
    prev = [0] * (n + 1)
    prev_start = list(range(n + 1))
    for qi in query:
        cur = [0] * (n + 1)
        cur_start = [0] * (n + 1)
        cur[0] = prev[0] + GAP
        cur_start[0] = 0
        for j in range(1, n + 1):
            d = prev[j - 1] + (MATCH if target[j - 1] == qi else MISMATCH)
            u = prev[j] + GAP
            left = cur[j - 1] + GAP
            if d >= u and d >= left:
                cur[j] = d
                cur_start[j] = prev_start[j - 1]
            elif u >= left:
                cur[j] = u
                cur_start[j] = prev_start[j]
            else:
                cur[j] = left
                cur_start[j] = cur_start[j - 1]
        prev, prev_start = cur, cur_start
    best_j = max(range(n + 1), key=lambda j: prev[j])
    return prev[best_j], prev_start[best_j]


def locate_anchor(anchor, seq, circular):
    """Best anchor hit on either strand: (norm_score, strand, start_on_that_strand)."""
    best = None
    for strand, s in (("+", seq), ("-", revcomp(seq))):
        target = s + s[: len(anchor) - 1] if circular else s
        score, start = glocal(anchor, target)
        start = start % len(s)
        cand = (score / float(len(anchor)), strand, start)
        if best is None or cand[0] > best[0]:
            best = cand
    return best


def parse_desc(desc):
    fields = {}
    for tok in desc.split():
        if "=" in tok:
            k, v = tok.split("=", 1)
            fields[k] = v
    return fields


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--fasta", required=True, help="output of circularize.py")
    ap.add_argument("--reference", required=True, help="GenBank or FASTA")
    ap.add_argument("--ref_record", default=None)
    ap.add_argument("--anchor_len", type=int, default=100)
    ap.add_argument("--min_score", type=float, default=0.5)
    ap.add_argument("--force", action="store_true",
                    help="also shift the start position of non-circular contigs")
    ap.add_argument("--defer_linear", action="store_true",
                    help="leave linear contigs intact for reference-guided scaffolding, overriding --force")
    ap.add_argument("--circ_tsv", default=None,
                    help="TSV from circularize.py; its columns are merged into the output table")
    ap.add_argument("--data_type", default="NA")
    ap.add_argument("--out_fasta", required=True)
    ap.add_argument("--out_tsv", required=True)
    args = ap.parse_args(argv)

    circ_cols, circ_rows = [], {}
    if args.circ_tsv:
        with open(args.circ_tsv) as fh:
            circ_cols = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                vals = line.rstrip("\n").split("\t")
                circ_rows[vals[circ_cols.index("contig")]] = dict(zip(circ_cols, vals))
    extra_cols = [c for c in circ_cols if c not in ("sample", "contig", "circular")]

    ref_name, ref_seq = read_reference(args.reference, args.ref_record)
    anchor = ref_seq[: args.anchor_len]
    if len(anchor) < 20:
        sys.exit("Reference anchor is too short ({} bp)".format(len(anchor)))

    contigs = read_fasta(args.fasta)
    columns = ["sample", "contig", "circular", "rotated", "strand", "shift",
               "anchor_score", "reference", "note"]

    hits = []
    for name, desc, seq in contigs:
        fields = parse_desc(desc)
        circular = fields.get("circular", "no") == "yes"
        seq = seq.upper()
        if (args.defer_linear and not circular) or len(seq) < len(anchor):
            hits.append((name, desc, seq, circular, None))
            continue
        hits.append((name, desc, seq, circular, locate_anchor(anchor, seq, circular)))

    scored = [h for h in hits if h[4] is not None]
    best_name = max(scored, key=lambda h: h[4][0])[0] if scored else None

    columns = columns[:2] + ["data_type"] + extra_cols + columns[2:]

    def row(values):
        r = dict(circ_rows.get(values["contig"], {}))
        r.update(values)
        r["data_type"] = args.data_type
        return "\t".join(str(r.get(c, "NA")) for c in columns) + "\n"

    with open(args.out_fasta, "w") as fa, open(args.out_tsv, "w") as tsv:
        tsv.write("\t".join(columns) + "\n")
        if not hits:
            # no mitochondrial contig: keep the sample in the summary
            for contig in (circ_rows or {"NA": {}}):
                tsv.write(row({"sample": args.sample, "contig": contig, "circular": "no",
                               "rotated": "no", "strand": "NA", "shift": "NA",
                               "anchor_score": "NA", "reference": ref_name,
                               "note": "no_mitochondrial_contig"}))
        for name, desc, seq, circular, hit in hits:
            rotated, strand, shift, score, note = "no", "+", 0, "NA", ""
            out_seq = seq
            if args.defer_linear and not circular:
                note = "linear_deferred_to_scaffolding"
            elif hit is None:
                note = "contig_shorter_than_anchor"
            else:
                norm, strand, start = hit
                score = "{:.3f}".format(norm)
                if name != best_name:
                    note = "not_best_anchor_hit"
                    strand = "+"
                elif norm < args.min_score:
                    note = "anchor_not_found"
                    strand = "+"
                elif not circular and not args.force:
                    note = "linear_not_shifted"
                    strand = "+"
                else:
                    s = seq if strand == "+" else revcomp(seq)
                    out_seq = s[start:] + s[:start]
                    rotated, shift = "yes", start
                    note = "circular" if circular else "linear_force_shifted"
            new_desc = "{} rotated={} strand={} shift={}".format(desc, rotated, strand, shift).strip()
            fa.write(">{} {}\n".format(name, new_desc))
            for i in range(0, len(out_seq), 80):
                fa.write(out_seq[i:i + 80] + "\n")
            tsv.write(row({"sample": args.sample, "contig": name,
                           "circular": "yes" if circular else "no", "rotated": rotated,
                           "strand": strand, "shift": shift, "anchor_score": score,
                           "reference": ref_name, "note": note}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
