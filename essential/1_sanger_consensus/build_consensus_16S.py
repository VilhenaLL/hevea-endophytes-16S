# -*- coding: utf-8 -*-
"""
build_consensus_16S.py
======================
Builds the 16S rRNA consensus sequence (strand F + strand R) of each isolate
from the original Sanger chromatograms (.ab1), with no manual editing.

Written on 1 October 2026 for the paper on endophytic bacteria from rubber tree.
Requires Python 3 and Biopython (>= 1.80); matplotlib only for the review figures.

USAGE
    python build_consensus_16S.py <reads_folder> <output_folder> [--genome-suffix SUFFIX]

    <reads_folder> has one subfolder per isolate (name starting with a digit,
    e.g. 007_7B6C_AM), each with exactly two reads: strand F (primer 27F) and
    strand R (primer 1492R; file name containing "_1492").

WHAT THE SCRIPT DOES, FOR EACH ISOLATE
    1. Reads the base calls and the Phred quality of each base directly from
       the .ab1 file.
    2. Trims low-quality ends with the modified Mott algorithm, error
       probability limit 0.05 (the same default as Geneious, and the same one
       used to decide which isolates are included).
    3. Reverse-complements strand R (gene orientation).
    4. Aligns the two strands (global alignment with free end gaps, i.e. an
       overlap alignment).
    5. Decides base by base:
         - Region covered by both strands:
             * strands agree -> the base is used;
             * strands disagree -> the base of the strand with the higher
               quality is kept if the difference is at least 10 Phred and the
               winning base has Q >= 20; otherwise the IUPAC code of the two
               bases is used and the position goes to the review list;
             * exception: if BOTH bases are clean (Q >= 30 and no secondary
               peak, ratio < 0.25) and disagree, quality cannot break the tie:
               this means the strands came from different templates. The IUPAC
               code is always used, and the position is counted in the report
               as a "clean conflict";
             * one strand has a base and the other a gap (indel, almost always
               in a homopolymer) -> the strand with the higher quality at that
               point wins (for the gap, the mean quality of the two neighbouring
               bases is used), with the same 10-Phred rule; if there is no clear
               difference, N is used and the position goes to the review list;
             * one strand has N -> the base of the other strand is kept if
               Q >= 20; otherwise N.
         - Ends covered by a single strand: only bases with Q >= 20 are used;
           the others become N, and the ends are shortened until no N is left
           near the end.
    6. Measures double peaks: for each base, the height of the second highest
       signal in the chromatogram divided by the height of the called base. If
       both strands show the same secondary peak (ratio >= 0.30) at the same
       position, the position is recorded in the report as a "double peak on
       both strands" (probably a real difference between the copies of the
       rRNA operon). The consensus keeps the base of the main peak, consistent
       with the majority-rule consensus used for isolate 204 (genome).

OUTPUT (in the output folder)
    <isolate>_16S_consensus.fasta      one per isolate
    _consensus_16S.fasta               all of them, ready for the alignment.
                                       If an isolate folder contains a file
                                       *<SUFFIX> (default
                                       _16S_genome_consensus.fasta; case of
                                       isolate 204, whose 16S came from the
                                       PacBio genome), that sequence is used
                                       for it.
    _consensus_report.csv              one row per isolate
    _positions_to_review.csv           unresolved conflicts and double peaks
    review/<isolate>_pos<N>.png        chromatogram of both strands at each
                                       position of the review list
"""

import argparse
import csv
import os

from Bio import SeqIO
from Bio.Align import PairwiseAligner

# ---------------------------------------------------------------- parameters
MOTT_ERROR_LIMIT = 0.05   # error probability for trimming (Geneious default)
MIN_Q = 20                # minimum quality to accept a single-strand base
Q_DIFF_DECISION = 10      # Phred difference for one strand to "win" over the other
DOUBLE_PEAK_RATIO = 0.30  # height of the secondary peak / main peak
CLEAN_Q = 30              # "clean" base: Q >= 30 ...
CLEAN_RATIO = 0.25        # ... and secondary peak < 25% of the main one

IUPAC = {frozenset('AG'): 'R', frozenset('CT'): 'Y', frozenset('GC'): 'S',
         frozenset('AT'): 'W', frozenset('GT'): 'K', frozenset('AC'): 'M'}
COMPL = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N', '-': '-'}
GENOME_SUFFIX = '_16S_genome_consensus.fasta'


# ------------------------------------------------------------- reading the ab1
def is_reverse(file_name):
    """Strand R = primer 1492R (names '..._1492R.ab1' or '..._1492.ab1')."""
    return '_1492' in file_name


def read_ab1(path):
    """Returns the bases, the qualities and, for each base, (secondary base,
    secondary peak ratio). Everything in the direction the strand was read."""
    rec = SeqIO.read(path, 'abi')
    raw = rec.annotations['abif_raw']
    bases = str(rec.seq).upper()
    quals = list(rec.letter_annotations['phred_quality'])

    order = raw['FWO_1'].decode()                       # e.g. 'GATC'
    channels = {order[i]: raw['DATA%d' % (9 + i)] for i in range(4)}
    peaks = raw['PLOC2']
    secondary = []
    for b, p in zip(bases, peaks):
        heights = {nt: channels[nt][p] for nt in 'ACGT'}
        if b not in heights or heights[b] <= 0:
            secondary.append(('N', 0.0))
            continue
        other = max((nt for nt in 'ACGT' if nt != b), key=lambda nt: heights[nt])
        secondary.append((other, heights[other] / heights[b]))
    return bases, quals, secondary, peaks, channels


def mott_trim(quals, limit=MOTT_ERROR_LIMIT):
    """Modified Mott algorithm: takes the continuous stretch with the largest sum
    of (limit - error probability). Returns (start, end) as Python indices."""
    best, best_start, best_end = 0.0, 0, 0
    total, start = 0.0, 0
    for i, q in enumerate(quals):
        total += limit - 10 ** (-q / 10)
        if total <= 0:
            total, start = 0.0, i + 1
        elif total > best:
            best, best_start, best_end = total, start, i + 1
    return best_start, best_end


def prepare_strand(path):
    """Reads, trims and orients the strand in the gene direction."""
    bases, quals, secondary, peaks, channels = read_ab1(path)
    i, f = mott_trim(quals)
    reverse = is_reverse(os.path.basename(path))
    strand = {'file': os.path.basename(path), 'reverse': reverse,
              'raw': len(bases), 'trim': (i, f),
              'peaks': peaks, 'channels': channels}
    b, q, s = bases[i:f], quals[i:f], secondary[i:f]
    idx = list(range(i, f))                 # original position in the chromatogram
    if reverse:
        b = ''.join(COMPL.get(x, 'N') for x in reversed(b))
        q, idx = q[::-1], idx[::-1]
        s = [(COMPL.get(x, 'N'), r) for x, r in reversed(s)]
    strand.update(bases=b, quals=q, secondary=s, idx=idx)
    return strand


# ---------------------------------------------------------------- consensus
def align(a, b):
    al = PairwiseAligner()
    al.mode = 'global'
    al.match_score, al.mismatch_score = 2, -3
    al.open_gap_score, al.extend_gap_score = -6, -2
    al.end_gap_score = 0                    # free end gaps = overlap alignment
    return al.align(a, b)[0]


def columns(aln, fa, fb):
    """Yields the alignment columns as (iA, iB); None = gap."""
    sa, sb = aln[0], aln[1]
    ia = ib = 0
    for ca, cb in zip(sa, sb):
        pa = pb = None
        if ca != '-':
            pa, ia = ia, ia + 1
        if cb != '-':
            pb, ib = ib, ib + 1
        yield pa, pb


def gap_quality(quals, pos_before, pos_after):
    nb = [quals[p] for p in (pos_before, pos_after) if p is not None and 0 <= p < len(quals)]
    return sum(nb) / len(nb) if nb else 0


def build(iso, sF, sR):
    aln = align(sF['bases'], sR['bases'])
    cols = list(columns(aln, sF, sR))
    # extent of the overlap: from the first to the last column with both strands
    both = [k for k, (a, b) in enumerate(cols) if a is not None and b is not None]
    if not both:
        return None
    k0, k1 = both[0], both[-1]

    cons, review = [], []
    n = {'agree': 0, 'resolved_q': 0, 'iupac': 0, 'indel_resolved': 0,
         'indel_N': 0, 'double_peak': 0, 'clean_conflict': 0}
    last_a = last_b = None
    for k, (a, b) in enumerate(cols):
        inside = k0 <= k <= k1
        if a is not None:
            last_a = a
        if b is not None:
            last_b = b
        if not inside:                                   # single-strand end
            s, p = (sF, a) if a is not None else (sR, b)
            base, q = s['bases'][p], s['quals'][p]
            cons.append((base if (q >= MIN_Q and base in 'ACGT') else 'N', 'single'))
            continue

        if a is not None and b is not None:              # both strands have a base
            ba, qa = sF['bases'][a], sF['quals'][a]
            bb, qb = sR['bases'][b], sR['quals'][b]
            if ba == bb and ba in 'ACGT':
                n['agree'] += 1
                sa, ra = sF['secondary'][a]
                sb, rb = sR['secondary'][b]
                if sa == sb and ra >= DOUBLE_PEAK_RATIO and rb >= DOUBLE_PEAK_RATIO:
                    n['double_peak'] += 1
                    review.append(dict(type='double peak on both strands', iF=a, iR=b,
                                       F='%s(Q%d, 2nd %s %.2f)' % (ba, qa, sa, ra),
                                       R='%s(Q%d, 2nd %s %.2f)' % (bb, qb, sb, rb),
                                       decision=ba + ' (main peak)'))
                cons.append((ba, 'double'))
            elif ba == 'N' or bb == 'N':
                base, q = (bb, qb) if ba == 'N' else (ba, qa)
                cons.append((base if (q >= MIN_Q and base in 'ACGT') else 'N', 'double'))
                n['resolved_q'] += 1
            elif (qa >= CLEAN_Q and qb >= CLEAN_Q and sF['secondary'][a][1] < CLEAN_RATIO
                  and sR['secondary'][b][1] < CLEAN_RATIO):
                cod = IUPAC.get(frozenset((ba, bb)), 'N')
                cons.append((cod, 'double'))
                n['clean_conflict'] += 1
                review.append(dict(type='clean conflict (strands from different templates?)', iF=a, iR=b,
                                   F='%s(Q%d)' % (ba, qa), R='%s(Q%d)' % (bb, qb),
                                   decision=cod))
            elif abs(qa - qb) >= Q_DIFF_DECISION and max(qa, qb) >= MIN_Q:
                cons.append((ba if qa > qb else bb, 'double'))
                n['resolved_q'] += 1
            else:
                cod = IUPAC.get(frozenset((ba, bb)), 'N')
                cons.append((cod, 'double'))
                n['iupac'] += 1
                review.append(dict(type='unresolved conflict (IUPAC)', iF=a, iR=b,
                                   F='%s(Q%d)' % (ba, qa), R='%s(Q%d)' % (bb, qb),
                                   decision=cod))
        else:                                            # indel inside the overlap
            if a is not None:
                base, qbase = sF['bases'][a], sF['quals'][a]
                qgap = gap_quality(sR['quals'], last_b, last_b + 1 if last_b is not None else 0)
                side = ('F', 'R')
            else:
                base, qbase = sR['bases'][b], sR['quals'][b]
                qgap = gap_quality(sF['quals'], last_a, last_a + 1 if last_a is not None else 0)
                side = ('R', 'F')
            if qbase - qgap >= Q_DIFF_DECISION and qbase >= MIN_Q:
                cons.append((base, 'double'))
                n['indel_resolved'] += 1
            elif qgap - qbase >= Q_DIFF_DECISION:
                n['indel_resolved'] += 1                # the base is discarded
            else:
                cons.append(('N', 'double'))
                n['indel_N'] += 1
                review.append(dict(type='unresolved indel (N)', iF=a, iR=b,
                                   F='%s' % (('%s(Q%d)' % (base, qbase)) if side[0] == 'F' else 'gap(Q~%d)' % qgap),
                                   R='%s' % (('%s(Q%d)' % (base, qbase)) if side[0] == 'R' else 'gap(Q~%d)' % qgap),
                                   decision='N'))
        # store the consensus position for the report
        if review and 'pos' not in review[-1]:
            review[-1]['pos'] = len(cons)

    # trim the single-strand ends until no N is left at the end
    seq = [c for c, _ in cons]
    ori = [o for _, o in cons]
    start, end = 0, len(seq)
    while start < end and ori[start] == 'single' and 'N' in seq[start:start + 10]:
        start += 1
    while end > start and ori[end - 1] == 'single' and 'N' in seq[max(start, end - 10):end]:
        end -= 1
    seq, ori = seq[start:end], ori[start:end]
    for r in review:
        r['pos'] = r['pos'] - start
    seqstr = ''.join(seq)

    overlap = sum(1 for o in ori if o == 'double')
    ident = n['agree'] / max(1, len(both))
    rep = dict(isolate=iso, source='Sanger F+R', F=sF['file'], R=sR['file'],
               F_raw=sF['raw'], F_trimmed=len(sF['bases']),
               R_raw=sR['raw'], R_trimmed=len(sR['bases']),
               consensus_bp=len(seqstr), overlap_bp=overlap,
               single_strand_bp=len(seqstr) - overlap,
               identity_F_R=round(100 * ident, 2),
               mismatches_resolved_by_quality=n['resolved_q'],
               indels_resolved_by_quality=n['indel_resolved'],
               IUPAC=n['iupac'] + n['clean_conflict'], N_indel=n['indel_N'],
               N_total=seqstr.count('N'),
               N_pct=round(100 * seqstr.count('N') / max(1, len(seqstr)), 1),
               double_peaks_both_strands=n['double_peak'],
               clean_conflicts=n['clean_conflict'])
    return seqstr, rep, review


# ------------------------------------------------------------ figures
def figure(png_path, iso, r, sF, sR):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    colours = {'A': '#1a9850', 'C': '#2166ac', 'G': '#111111', 'T': '#d73027'}
    fig, axes = plt.subplots(2, 1, figsize=(8, 4.2))
    for ax, s, i, lab in ((axes[0], sF, r['iF'], 'F'), (axes[1], sR, r['iR'], 'R (reverse compl.)')):
        if i is None:
            ax.text(0.5, 0.5, 'gap in this strand', ha='center', va='center'); ax.axis('off'); continue
        p_ori = s['idx'][i]
        centre = s['peaks'][p_ori]
        x0, x1 = max(0, centre - 70), centre + 70
        for nt in 'ACGT':
            yv = s['channels'][nt][x0:x1]
            xs = list(range(x0, x0 + len(yv)))
            if s['reverse']:
                xs = [2 * centre - xv for xv in xs]
                nt_plot = COMPL[nt]
            else:
                nt_plot = nt
            ax.plot(xs, yv, color=colours[nt_plot], lw=1, label=nt_plot)
        ax.axvline(centre, color='orange', lw=6, alpha=0.25)
        # called bases around the position
        for d in range(-6, 7):
            j = i + d
            if 0 <= j < len(s['bases']):
                pj = s['peaks'][s['idx'][j]]
                xj = 2 * centre - pj if s['reverse'] else pj
                ax.text(xj, 1.02, s['bases'][j], transform=ax.get_xaxis_transform(),
                        ha='center', fontsize=9, color=colours.get(s['bases'][j], 'gray'))
        ax.set_xlim(centre - 70, centre + 70)
        ax.set_yticks([]); ax.set_xticks([])
        ax.set_ylabel(lab, fontsize=8)
    if axes[0].get_legend_handles_labels()[0]:
        axes[0].legend(ncol=4, fontsize=7, loc='upper right', frameon=False)
    fig.suptitle('%s — consensus position %d — %s\nF: %s   R: %s   -> %s' %
                 (iso, r['pos'], r['type'], r['F'], r['R'], r['decision']), fontsize=9)
    fig.tight_layout()
    fig.savefig(png_path, dpi=110)
    plt.close(fig)


# ------------------------------------------------------------ main
def main(reads_folder, out, genome_suffix=GENOME_SUFFIX):
    os.makedirs(os.path.join(out, 'review'), exist_ok=True)
    report, all_review, all_fasta = [], [], []
    for iso in sorted(os.listdir(reads_folder)):
        d = os.path.join(reads_folder, iso)
        if not os.path.isdir(d) or not iso[0].isdigit():
            continue
        genome = [x for x in os.listdir(d) if x.endswith(genome_suffix)]
        if genome:                       # 16S taken from the genome (isolate 204)
            seq = str(SeqIO.read(os.path.join(d, genome[0]), 'fasta').seq)
            all_fasta.append((iso, seq))
            report.append(dict(isolate=iso, source='genome (%s)' % genome[0],
                               consensus_bp=len(seq), N_total=seq.count('N')))
            print('%-18s %4d bp  16S from the genome (%s)' % (iso, len(seq), genome[0]))
            continue
        ab1 = sorted(x for x in os.listdir(d) if x.lower().endswith('.ab1'))
        rev = [x for x in ab1 if is_reverse(x)]
        fwd = [x for x in ab1 if not is_reverse(x)]
        if len(rev) != 1 or len(fwd) != 1:
            print('%-18s skipped (%d F strand, %d R strand)' % (iso, len(fwd), len(rev)))
            continue
        sF = prepare_strand(os.path.join(d, fwd[0]))
        sR = prepare_strand(os.path.join(d, rev[0]))
        res = build(iso, sF, sR)
        if res is None:
            print('%-18s NO OVERLAP between the strands' % iso)
            continue
        seq, rep, review = res
        header = '%s_16S_consensus len=%d F=%s R=%s' % (iso, len(seq), sF['file'], sR['file'])
        with open(os.path.join(out, '%s_16S_consensus.fasta' % iso), 'w', newline='\n') as fh:
            fh.write('>' + header + '\n' + '\n'.join(seq[i:i + 70] for i in range(0, len(seq), 70)) + '\n')
        all_fasta.append((iso, seq))
        report.append(rep)
        for r in review:
            png = '%s_pos%d.png' % (iso, r['pos'])
            figure(os.path.join(out, 'review', png), iso, r, sF, sR)
            all_review.append(dict(isolate=iso, consensus_position=r['pos'], type=r['type'],
                                   strand_F=r['F'], strand_R=r['R'], decision=r['decision'],
                                   figure='review/' + png))
        print('%-18s %4d bp  overlap %4d  IUPAC %2d  clean conflicts %d  N %3d  double peaks %d' %
              (iso, rep['consensus_bp'], rep['overlap_bp'], rep['IUPAC'],
               rep['clean_conflicts'], rep['N_total'], rep['double_peaks_both_strands']))

    with open(os.path.join(out, '_consensus_16S.fasta'), 'w', newline='\n') as fh:
        for iso, seq in all_fasta:
            fh.write('>%s\n%s\n' % (iso, '\n'.join(seq[i:i + 70] for i in range(0, len(seq), 70))))
    for name, rows in (('_consensus_report.csv', report),
                       ('_positions_to_review.csv', all_review)):
        if not rows:
            continue
        with open(os.path.join(out, name), 'w', newline='', encoding='utf-8-sig') as fh:
            fields = []
            for row in rows:
                fields += [k for k in row if k not in fields]
            w = csv.DictWriter(fh, fieldnames=fields, delimiter=';', restval='')
            w.writeheader(); w.writerows(rows)
    print('\n%d consensus sequences built; %d positions to review.' % (len(all_fasta), len(all_review)))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('reads_folder', help='folder with one subfolder per isolate (F and R .ab1 reads)')
    ap.add_argument('output_folder', help='folder for the consensus sequences and reports')
    ap.add_argument('--genome-suffix', default=GENOME_SUFFIX,
                    help='file ending of a 16S sequence taken from a genome (default: %(default)s)')
    args = ap.parse_args()
    main(args.reads_folder, args.output_folder, args.genome_suffix)
