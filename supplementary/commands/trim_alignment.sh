#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# trim_alignment.sh
# Trims the 16S rRNA alignment before the tree, in two steps:
#   1) cuts the ends: keeps from the first to the last column in which at
#      least 95% of the sequences have a base (not a gap). Outside this range,
#      the columns are almost only "start/end of read" gaps, not real
#      insertions.
#   2) removes gap-rich internal columns with trimAl -gappyout, which chooses
#      the threshold automatically from the gap distribution of the alignment
#      itself.
# Requires: trimAl v1.5 (https://github.com/inab/trimal) and Python 3 (standard
# library only).
# Usage:    bash trim_alignment.sh alinhamento_16S_143_mafft.fasta
# ---------------------------------------------------------------------------
set -euo pipefail
INPUT="${1:-alinhamento_16S_143_mafft.fasta}"
COVERAGE="${COVERAGE:-0.95}"            # minimum fraction of sequences with a base
BASE="${INPUT%.fasta}"

# --- Step 1: limits of the ends (columns numbered from 0, as in trimAl)
read START END TOTAL < <(python3 - "$INPUT" "$COVERAGE" << 'PY'
import sys
path, cov = sys.argv[1], float(sys.argv[2])
seqs, s = [], []
for line in open(path):
    line = line.strip()
    if line.startswith('>'):
        if s: seqs.append(''.join(s)); s = []
    elif line: s.append(line)
if s: seqs.append(''.join(s))
L, n = len(seqs[0]), len(seqs)
ok = [sum(x[j] != '-' for x in seqs) / n >= cov for j in range(L)]
start = ok.index(True); end = L - 1 - ok[::-1].index(True)
print(start, end, L)
PY
)
echo "Alignment: $TOTAL columns. Ends with >= ${COVERAGE} coverage: columns $((START+1)) to $((END+1)) (counting from 1)."

# remove the columns before START and after END
SEL=""
[ "$START" -gt 0 ] && SEL="0-$((START-1))"
[ "$END" -lt $((TOTAL-1)) ] && SEL="${SEL:+$SEL,}$((END+1))-$((TOTAL-1))"
trimal -in "$INPUT" -out "${BASE}_ends.fasta" -selectcols { $SEL }

# --- Step 2: gap-rich internal columns
trimal -in "${BASE}_ends.fasta" -out "${BASE}_trimmed.fasta" -gappyout -colnumbering > "${BASE}_kept_columns.txt"

# --- Summary
python3 - "${BASE}_ends.fasta" "${BASE}_trimmed.fasta" << 'PY'
import sys
def read(path):
    d, name = {}, None
    for l in open(path):
        l = l.strip()
        if l.startswith('>'): name = l[1:].split()[0]; d[name] = []
        elif l: d[name].append(l)
    return {k: ''.join(v) for k, v in d.items()}
e, f = read(sys.argv[1]), read(sys.argv[2])
print('After cutting the ends:    %d columns' % len(next(iter(e.values()))))
print('After -gappyout:           %d columns' % len(next(iter(f.values()))))
PY
echo "Final file: ${BASE}_trimmed.fasta"
