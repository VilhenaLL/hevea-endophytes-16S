# -*- coding: utf-8 -*-
"""
genome_16S_consensus.py
=======================
Majority-rule consensus of the copies of the 16S rRNA gene extracted from a
complete genome (case of isolate 204B16R-AC, PacBio HiFi genome assembled with
hifiasm).

Previous steps (programs, not this script):
    1) barrnap 0.9 locates the rRNA genes in the genome:
         barrnap --kingdom bac bac204_hifiasm.fasta > bac204_rrna.gff
    2) the 16S copies are extracted with the coordinates in the GFF (lines
       "Name=16S_rRNA"), in the gene orientation, into a FASTA file with one
       copy per record (e.g. 204_16S_genoma_9copias.fasta).

What this script does:
    - checks that all copies have the same length (no indels between them; in
      isolate 204 there are 9 copies of 1,548 bp);
    - at each position keeps the most frequent base among the copies
      (majority-rule consensus) and lists the variable sites with the count of
      each base;
    - writes two versions: the majority-rule one (no ambiguities, used in the
      phylogeny) and one with IUPAC codes at the variable sites (for the record).

Usage:
    python genome_16S_consensus.py 204_16S_genoma_9copias.fasta \
        --name 204_204B16R_AC --output 204_16S_genome_consensus.fasta

Requires Python 3 and Biopython.
"""

import argparse
from collections import Counter

from Bio import SeqIO

IUPAC = {frozenset("AG"): "R", frozenset("CT"): "Y", frozenset("GC"): "S", frozenset("AT"): "W",
         frozenset("GT"): "K", frozenset("AC"): "M", frozenset("CGT"): "B", frozenset("AGT"): "D",
         frozenset("ACT"): "H", frozenset("ACG"): "V", frozenset("ACGT"): "N"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("copies", help="FASTA file with the 16S copies extracted from the genome")
    ap.add_argument("--name", default="16S_genome_consensus", help="name of the output record")
    ap.add_argument("--output", default="16S_genome_consensus.fasta", help="output FASTA (majority-rule consensus)")
    args = ap.parse_args()

    copies = [str(r.seq).upper() for r in SeqIO.parse(args.copies, "fasta")]
    lengths = {len(c) for c in copies}
    if len(lengths) != 1:
        raise SystemExit("the copies have different lengths (%s); align them first" % sorted(lengths))
    print("%d copies of %d bp" % (len(copies), lengths.pop()))

    majority, iupac, variable = [], [], []
    for i, column in enumerate(zip(*copies), start=1):
        count = Counter(column)
        base, _ = count.most_common(1)[0]
        majority.append(base)
        if len(count) > 1:
            variable.append((i, count))
            iupac.append(IUPAC.get(frozenset(count), "N"))
        else:
            iupac.append(base)

    print("%d variable sites:" % len(variable))
    for pos, count in variable:
        print("  position %5d  %s" % (pos, " / ".join("%s %d" % (b, n) for b, n in count.most_common())))
    seq = "".join(majority)
    print("the majority-rule consensus is identical to %d of the copies" % sum(c == seq for c in copies))

    with open(args.output, "w") as fh:
        fh.write(">%s\n%s\n" % (args.name, seq))
    iupac_file = args.output.rsplit(".", 1)[0] + "_IUPAC.fasta"
    with open(iupac_file, "w") as fh:
        fh.write(">%s_IUPAC\n%s\n" % (args.name, "".join(iupac)))
    print("written:", args.output, "and", iupac_file)


if __name__ == "__main__":
    main()
