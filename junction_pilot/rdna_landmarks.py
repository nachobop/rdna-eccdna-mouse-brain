#!/usr/bin/env python3
"""Locate candidate functional landmarks on canonical BK000964.3 for breakpoint-clustering analysis.
Sal-box / TTF-I terminator motif: core 'GGTCGACCAG' (mouse Sal box AGGTCGACCAGA/TTNTCCG; Grummt et al. 1986).
In mouse, the TTF-I-bound Sal boxes downstream of the 3'ETS (T1-T10) act as the replication fork barrier
(Gerber et al. 1997; Lopez-estrano et al. 1998) -- the RFB assignment is LITERATURE-BASED [I]; positions [V motif scan].
T0 = Sal box just upstream of the gene promoter. Promoter/UCE from GenBank features [V].
Writes validation/rdna_landmarks.tsv"""
import os, re
HERE = os.path.dirname(os.path.abspath(__file__))
bk = ''.join(l.strip() for l in open(os.path.join(HERE, '..', 'insilico', 'BK000964.3.fa')) if not l.startswith('>')).upper()
L = len(bk)
rc = lambda s: s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
rows = []
for motif, name in (('GGTCGACCAG', 'SalBox_core'),):
    for strand, m in (('+', motif), ('-', rc(motif))):
        for x in re.finditer(m, bk + bk[:len(m) - 1]):
            p = x.start() + 1
            if p <= L:
                rows.append((p, p + len(m) - 1, strand, name))
rows.sort()
lab = []
for s, e, st, n in rows:
    if 13404 <= s <= 15500:
        tag = 'Sal box T1-Tn cluster (3\' terminator / RFB) [I]'
    elif 44500 <= s <= 45306:
        tag = 'T0 upstream terminator [I]'
    elif 43000 <= s < 44500:
        tag = 'Sal box ~1.9 kb upstream of TSS: candidate spacer-promoter terminator [I]'
    else:
        tag = 'other Sal-box match'
    lab.append((s, e, st, n, tag))
fixed = [(45165, 45194, '+', 'UCE', 'GenBank upstream promoter element [V]'),
         (45285, 45300, '+', 'core_promoter', 'GenBank core promoter [V]'),
         (1, 1, '+', 'TSS', 'GenBank transcription start [V]'),
         (12853, 13403, '+', "3'ETS", 'GenBank [V]')]
with open(os.path.join(HERE, 'validation', 'rdna_landmarks.tsv'), 'w') as f:
    f.write('start\tend\tstrand\tfeature\tnote\n')
    for r in sorted(lab + fixed):
        f.write('\t'.join(map(str, r)) + '\n')
        print(r)
