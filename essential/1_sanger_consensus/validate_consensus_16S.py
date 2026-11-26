# -*- coding: utf-8 -*-
"""
validate_consensus_16S.py
=========================
Checks the consensus sequences built by build_consensus_16S.py in two ways:

  1. High-quality bases (Phred >= 30) of the reads that were used: how many
     agree with the consensus. Disagreement is expected here only where the two
     strands conflicted and the other strand had much higher quality.

  2. Independent run: for isolates sequenced in more than one run, compares the
     consensus with the reads of the run that was NOT used (only reads with
     >= 300 bp after trimming), also on Q >= 30 bases.

USAGE
    python validate_consensus_16S.py <used_reads_folder> <all_runs_folder> <consensus_folder>

    <used_reads_folder>   one subfolder per isolate with the two reads used for
                          the consensus (the input of build_consensus_16S.py)
    <all_runs_folder>     one subfolder per isolate (same names) with the reads
                          of every sequencing run
    <consensus_folder>    output folder of build_consensus_16S.py

Writes <consensus_folder>/_validation.csv. Requires Biopython and
build_consensus_16S.py in the same folder as this script.
"""

import csv
import glob
import os
import sys

from Bio import SeqIO
from Bio.Align import PairwiseAligner

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_consensus_16S import prepare_strand, IUPAC  # noqa: E402

HIGH_Q = 30
CODES = {v: ''.join(sorted(k)) for k, v in IUPAC.items()}

ALIGNER = PairwiseAligner()
ALIGNER.mode = 'local'
ALIGNER.match_score, ALIGNER.mismatch_score = 2, -3
ALIGNER.open_gap_score, ALIGNER.extend_gap_score = -6, -2


def compare(consensus, strand):
    """Counts the Q >= 30 bases of the read that agree / disagree with the consensus."""
    aln = ALIGNER.align(strand['bases'], consensus)[0]
    agree, disagree, positions = 0, 0, []
    for (qi, qf), (ci, _) in zip(*aln.aligned):
        for k in range(qf - qi):
            b, q, c = strand['bases'][qi + k], strand['quals'][qi + k], consensus[ci + k]
            if q < HIGH_Q or c == 'N':
                continue
            if b == c or b in CODES.get(c, ''):
                agree += 1
            else:
                disagree += 1
                positions.append(ci + k + 1)
    return agree, disagree, positions


def main(used_folder, all_runs_folder, cons_folder):
    rows = []
    for fa in sorted(glob.glob(os.path.join(cons_folder, '*_16S_consensus.fasta'))):
        iso = os.path.basename(fa).replace('_16S_consensus.fasta', '')
        consensus = str(SeqIO.read(fa, 'fasta').seq)
        used = glob.glob(os.path.join(used_folder, iso, '*.ab1'))
        used_names = {os.path.basename(x) for x in used}
        others = [x for x in glob.glob(os.path.join(all_runs_folder, iso, '*.ab1'))
                  if os.path.basename(x) not in used_names]
        for kind, reads in (('read used', used), ('other run', others)):
            for ab1 in sorted(reads):
                strand = prepare_strand(ab1)
                if strand['trim'][1] - strand['trim'][0] < 300:
                    continue
                agree, disagree, pos = compare(consensus, strand)
                rows.append(dict(isolate=iso, type=kind, read=os.path.basename(ab1),
                                 Q30_agree=agree, Q30_disagree=disagree,
                                 agreement_pct=round(100 * agree / max(1, agree + disagree), 3),
                                 disagreeing_positions=' '.join(map(str, pos))))
    with open(os.path.join(cons_folder, '_validation.csv'), 'w', newline='', encoding='utf-8-sig') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter=';')
        w.writeheader()
        w.writerows(rows)
    for kind in ('read used', 'other run'):
        sel = [r for r in rows if r['type'] == kind]
        a = sum(r['Q30_agree'] for r in sel)
        d = sum(r['Q30_disagree'] for r in sel)
        print('%-14s %3d reads: %d Q30 bases agree, %d disagree (%.3f%%)'
              % (kind, len(sel), a, d, 100 * a / max(1, a + d)))


if __name__ == '__main__':
    if len(sys.argv) != 4:
        print(__doc__)
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], sys.argv[3])
