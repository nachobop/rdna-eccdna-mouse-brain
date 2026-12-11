#!/usr/bin/env python3
"""Per-position assignability of BK000964.3 under competitive mapping to each reference variant.
Error-free 150-bp reads tiled every 10 bp around the circular canonical unit, both strands, aligned
with the pass-1 settings (bowtie2 --local --very-sensitive-local). A position is 'observable' if
>=50% of reads covering it get MAPQ >= 20 on BK000964.3.
Output: validation/mappability_<variant>.tsv (canonical position bins of 100 bp) + printed summary."""
import os, subprocess, collections, sys

HERE = os.path.dirname(os.path.abspath(__file__))
from config import BOWTIE2 as BT, INDEX as IDX, SCRATCH, THREADS  # tool paths and scratch: see config.py
L, ROTATE, RL, STEP = 45306, 20000, 150, 10
bk = ''.join(l.strip() for l in open(os.path.join(HERE, '..', 'insilico', 'BK000964.3.fa')) if not l.startswith('>')).upper()
rc = lambda s: s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
canonical = lambda rot: ((rot - 1 + ROTATE - 1) % L) + 1
os.makedirs(os.path.join(SCRATCH, 'sim'), exist_ok=True)
fq = os.path.join(SCRATCH, 'sim', 'tiles.fq')
with open(fq, 'w') as f:
    for s in range(1, L + 1, STEP):
        r = ''.join(bk[(s - 1 + i) % L] for i in range(RL))
        f.write(f'@t{s}_+\n{r}\n+\n{"I"*RL}\n@t{s}_-\n{rc(r)}\n+\n{"I"*RL}\n')

REG = [(1, 4007, "5'ETS"), (4008, 5877, '18S'), (5878, 6877, 'ITS1'), (6878, 7034, '5.8S'), (7035, 8122, 'ITS2'),
       (8123, 12852, '28S'), (12853, 13403, "3'ETS"), (13404, 45164, 'IGS'), (45165, 45306, 'promoter')]
reg = lambda p: next(n for a, b, n in REG if a <= p <= b)
for v, idx in IDX.items():
    sam = fq.replace('.fq', f'_{v}.sam')
    subprocess.run([BT, '-x', idx, '-U', fq, '-S', sam, '--local', '--very-sensitive-local', '-p', THREADS, '--reorder'],
                   check=True, stderr=subprocess.DEVNULL)
    ok = collections.Counter(); tot = collections.Counter()
    for l in open(sam):
        if l[0] == '@': continue
        f = l.split('\t')
        s = int(f[0][1:].split('_')[0])
        good = f[2] == 'BK000964.3' and int(f[4]) >= 20 and abs(canonical(int(f[3])) - s) % L < 200
        for p in range(s, s + RL, STEP):
            b = ((p - 1) % L) // 100
            tot[b] += 1; ok[b] += good
    obs = {b: ok[b] / tot[b] >= 0.5 for b in tot}
    with open(os.path.join(HERE, 'validation', f'mappability_{v}.tsv'), 'w') as f:
        f.write('bin_start\tbin_end\tregion\tfrac_reads_MAPQ20_on_BK\tobservable\n')
        for b in sorted(tot):
            f.write(f'{b*100+1}\t{min(L,(b+1)*100)}\t{reg(b*100+1)}\t{ok[b]/tot[b]:.3f}\t{int(obs[b])}\n')
    nobs = sum(obs.values()) * 100
    print(f'\n[{v}] observable: {nobs} / {L} bp ({100*nobs/L:.1f}%)')
    byr = collections.defaultdict(lambda: [0, 0])
    for b in obs:
        byr[reg(b * 100 + 1)][0] += obs[b]; byr[reg(b * 100 + 1)][1] += 1
    print('   by region (observable 100-bp bins / bins):', {k: f'{a}/{n}' for k, (a, n) in byr.items()})
    # runs of observable sequence
    runs, cur = [], None
    for b in sorted(obs):
        if obs[b]:
            if cur and cur[1] == b - 1: cur[1] = b
            else: cur = [b, b]; runs.append(cur)
    print('   observable runs (canonical):', ', '.join(f'{a*100+1}-{(b+1)*100}' for a, b in runs if b - a >= 2))
    os.remove(sam)
