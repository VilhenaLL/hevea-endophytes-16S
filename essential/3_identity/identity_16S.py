# -*- coding: utf-8 -*-
"""
identity_16S.py
===============
16S rRNA gene identity of each isolate with the type strains in the alignment,
and the alignment statistics reported in the paper (Supplementary Table S1 and
section 3.1).

What the script does
--------------------
1. Reads the trimmed alignment (MAFFT L-INS-i + trimAl) and counts the
   variable and parsimony-informative positions.
2. For each isolate, calculates the identity with every type strain:
       identity (%) = identical positions / compared positions x 100
   Only positions where BOTH sequences have A, C, G or T are compared
   (gaps, N and other ambiguous bases are ignored).
3. Lists the type strain(s) with the highest identity (all of them, in case of
   a tie) and the number of compared positions.
4. Assigns the genus of each isolate by the smallest clade of the
   maximum-likelihood tree that contains all the type strains of that genus.
5. Summarises the range of identities and how many isolates are above the
   98.65% species threshold (Kim et al., 2014).

Expected sequence names
-----------------------
    isolates:      ISO_<number>_<code, with _ instead of ->   (e.g. ISO_7_7B6C_AM)
    type strains:  Genus_species_<strain>_T_<accession>        (e.g. Bacillus_subtilis_IAM_12118_T_NR_112116.2)
    outgroup:      given with --outgroup (not used in the calculation)

Usage
-----
    python identity_16S.py trimmed_alignment.fasta tree.treefile \
        --outgroup Thermotoga_maritima_MSB8_T_M21774.1 --output isolate_identity_16S.csv

Requires Python 3 and Biopython.
"""

import argparse
import csv
from collections import Counter

from Bio import Phylo, SeqIO

SPECIES_THRESHOLD = 98.65      # Kim et al. (2014)
BASES = set("ACGT")


def alignment_stats(seqs):
    """Variable and parsimony-informative positions (A, C, G, T only)."""
    var = pi = 0
    for column in zip(*seqs.values()):
        count = Counter(b for b in column if b in BASES)
        if len(count) > 1:
            var += 1
        if sum(1 for v in count.values() if v >= 2) >= 2:
            pi += 1
    return var, pi


def identity(a, b):
    """Identity (%) between two aligned sequences, on unambiguous positions only."""
    same = compared = 0
    for x, y in zip(a, b):
        if x in BASES and y in BASES:
            compared += 1
            same += x == y
    return 100.0 * same / compared, compared


def short_name(ref):
    """Bacillus_subtilis_IAM_12118_T_NR_112116.2 -> 'Bacillus subtilis IAM 12118'."""
    return ref.split("_T_")[0].replace("_", " ")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("alignment", help="trimmed alignment in FASTA format")
    ap.add_argument("tree", help="ML tree in Newick format (e.g. the IQ-TREE .treefile)")
    ap.add_argument("--outgroup", default="Thermotoga_maritima_MSB8_T_M21774.1", help="name of the outgroup")
    ap.add_argument("--output", default="isolate_identity_16S.csv", help="output table (semicolon-separated CSV)")
    args = ap.parse_args()

    seqs = {r.id: str(r.seq).upper() for r in SeqIO.parse(args.alignment, "fasta")}
    lengths = {len(s) for s in seqs.values()}
    assert len(lengths) == 1, "the sequences in the alignment do not all have the same length"
    var, pi = alignment_stats(seqs)
    print("Alignment: %d sequences, %d positions, %d variable, %d parsimony-informative"
          % (len(seqs), lengths.pop(), var, pi))

    isolates = [n for n in seqs if n.startswith("ISO_")]
    refs = [n for n in seqs if not n.startswith("ISO_") and n != args.outgroup]
    print("Isolates: %d | type strains: %d" % (len(isolates), len(refs)))

    # genus of each isolate: smallest clade containing all type strains of the genus
    tree = Phylo.read(args.tree, "newick")
    tree.root_with_outgroup(args.outgroup)
    tips = tree.get_terminals()
    clades = []
    for g in sorted({r.split("_")[0] for r in refs}):
        members = [p for p in tips if p.name.startswith(g + "_") and not p.name.startswith("ISO_")]
        ca = tree.common_ancestor(members) if len(members) > 1 else members[0]
        names = {p.name for p in (ca.get_terminals() if not ca.is_terminal() else [ca])}
        clades.append((len(names), g, names))
    clades.sort()                      # the smallest clade wins (nested genera)
    genus = {i: next((g for _, g, names in clades if i in names), "") for i in isolates}

    rows = []
    for i in isolates:
        values = sorted(((*identity(seqs[i], seqs[r]), r) for r in refs), reverse=True)
        best = values[0][0]
        tied = [(v, n, r) for v, n, r in values if abs(v - best) < 1e-9]
        parts = i.split("_", 2)                        # ISO, number, code
        code = parts[2].replace("_", "-")
        rows.append({
            "isolate": code,
            "number": int(parts[1]),
            "genus": genus[i],
            "closest_type_strains": "; ".join(short_name(r) for _, _, r in tied),
            "identity_pct": "%.2f" % best,
            "compared_positions": tied[0][1],
        })
    rows.sort(key=lambda d: (d["genus"], d["number"]))

    with open(args.output, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter=";")
        w.writeheader()
        w.writerows(rows)

    ids = [float(d["identity_pct"]) for d in rows]
    print("Identity with the closest type strain: %.2f–%.2f%%" % (min(ids), max(ids)))
    print("Isolates above %.2f%%: %d of %d" % (SPECIES_THRESHOLD, sum(v > SPECIES_THRESHOLD for v in ids), len(ids)))
    for d in rows:
        if float(d["identity_pct"]) <= SPECIES_THRESHOLD:
            print("  below the threshold: %s (%s%%, %s)" % (d["isolate"], d["identity_pct"], d["closest_type_strains"]))
    print("By genus:", dict(sorted(Counter(d["genus"] for d in rows).items())))
    print("Table written to", args.output)


if __name__ == "__main__":
    main()
