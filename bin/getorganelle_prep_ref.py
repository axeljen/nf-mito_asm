#!/usr/bin/env python3
"""
Build GetOrganelle seed and label databases from the reference mitogenome.

  * seed  (-s):      every reference record, as FASTA
  * genes (--genes): every CDS and rRNA feature of the GenBank records,
                     as FASTA named after /gene (or /product, /locus_tag)

The reference may be GenBank (as given to MitoFinder) or FASTA. A FASTA
reference has no features, so the genes file is left empty and the pipeline
then requires --getorganelle_db.

Only the Python standard library is used.
"""

import argparse
import re
import sys

COMP = str.maketrans("ACGTRYKMBDHVNacgtrykmbdhvn", "TGCAYRMKVHDBNtgcayrmkvhdbn")
# GetOrganelle expects protein-coding and rRNA genes as labels (no tRNAs)
FEATURE_TYPES = ("CDS", "rRNA")


def revcomp(seq):
    return seq.translate(COMP)[::-1]


def write_fasta(fh, name, seq, width=80):
    fh.write(">{}\n".format(name))
    for i in range(0, len(seq), width):
        fh.write(seq[i:i + width] + "\n")


def parse_fasta(lines):
    records, name, seq = [], None, []
    for line in lines:
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(seq), []))
            name, seq = line[1:].split(None, 1)[0], []
        else:
            seq.append(line)
    if name is not None:
        records.append((name, "".join(seq), []))
    return records


def parse_genbank(lines):
    """Return [(name, sequence, [(type, location, qualifiers)])]."""
    records = []
    name, feats, seq = None, [], []
    section = None
    cur = None          # [type, location, {qualifier: value}]
    cur_qual = None
    for raw in lines:
        line = raw.rstrip("\n")
        if line.startswith("LOCUS"):
            name, feats, seq, section, cur, cur_qual = line.split()[1], [], [], None, None, None
            continue
        if line.startswith("FEATURES"):
            section = "features"
            continue
        if line.startswith("ORIGIN"):
            if cur:
                feats.append(cur)
            cur = None
            section = "origin"
            continue
        if line.startswith("//"):
            if cur:
                feats.append(cur)
            records.append((name, "".join(seq).upper(), feats))
            name, feats, seq, section, cur, cur_qual = None, [], [], None, None, None
            continue
        if section == "origin":
            seq.append(re.sub(r"[^A-Za-z]", "", line))
        elif section == "features":
            if line[:21].strip() and not line.startswith(" " * 21):
                # new feature: type in columns 6-20, location from column 22
                if cur:
                    feats.append(cur)
                ftype = line[5:21].strip()
                cur = [ftype, line[21:].strip(), {}]
                cur_qual = None
            elif cur is not None:
                body = line[21:].strip()
                if body.startswith("/"):
                    key, _, val = body[1:].partition("=")
                    cur[2][key] = val.strip('"')
                    cur_qual = key
                elif cur_qual is None:
                    cur[1] += body  # continued location
                else:
                    cur[2][cur_qual] = (cur[2][cur_qual] + " " + body).strip('"')
            elif not line.strip():
                continue
            else:
                # first line of the FEATURES block is a non-indented section header
                section = None
    return records


def extract(seq, location):
    """Extract a feature sequence for a GenBank location (join/order/complement)."""
    loc = location.replace(" ", "")
    strand = 1
    if loc.startswith("complement(") and loc.endswith(")"):
        inner = loc[len("complement("):-1]
        if not (inner.startswith("join(") or inner.startswith("order(")):
            return revcomp(extract(seq, inner))
        loc, strand = inner, -1
    if loc.startswith(("join(", "order(")) and loc.endswith(")"):
        parts = loc[loc.index("(") + 1:-1].split(",")
        out = "".join(extract(seq, p) for p in parts)
        return revcomp(out) if strand == -1 else out
    m = re.fullmatch(r"<?(\d+)(?:\.\.>?(\d+))?", loc)
    if not m:
        return ""
    start = int(m.group(1))
    end = int(m.group(2)) if m.group(2) else start
    if end < start:
        # feature spanning the origin of a circular record
        return seq[start - 1:] + seq[:end]
    return seq[start - 1:end]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reference", required=True, help="GenBank or FASTA")
    ap.add_argument("--out_seed", required=True)
    ap.add_argument("--out_genes", required=True)
    args = ap.parse_args(argv)

    with open(args.reference) as fh:
        lines = fh.readlines()
    first = next((l for l in lines if l.strip()), "")
    if first.startswith("LOCUS"):
        records = parse_genbank(lines)
    elif first.startswith(">"):
        records = parse_fasta(lines)
    else:
        sys.exit("Reference is neither GenBank nor FASTA: {}".format(args.reference))
    if not records:
        sys.exit("No records found in {}".format(args.reference))

    n_genes = 0
    seen = {}
    with open(args.out_seed, "w") as seed, open(args.out_genes, "w") as genes:
        for name, seq, feats in records:
            if not seq:
                sys.exit("Reference record {} has no sequence".format(name))
            write_fasta(seed, name, seq)
            # 'gene' features are used only for genes without a CDS/rRNA feature
            # (e.g. a COI annotated as misc_feature); tRNA genes are skipped.
            typed = {quals.get("gene") for ftype, _l, quals in feats if ftype in FEATURE_TYPES}
            for ftype, location, quals in feats:
                gene = quals.get("gene") or quals.get("product") or quals.get("locus_tag")
                if not gene:
                    continue
                if ftype == "gene":
                    if gene in typed or re.match(r"(?i)^(trn|tRNA)", gene):
                        continue
                    typed.add(gene)
                elif ftype not in FEATURE_TYPES:
                    continue
                gseq = extract(seq, location)
                if len(gseq) < 20:
                    continue
                gene = re.sub(r"[^A-Za-z0-9._]+", "_", gene)
                seen[gene] = seen.get(gene, 0) + 1
                label = gene if seen[gene] == 1 else "{}_{}".format(gene, seen[gene])
                write_fasta(genes, label, gseq)
                n_genes += 1
    print("Wrote {} seed record(s) and {} gene sequence(s)".format(len(records), n_genes),
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
