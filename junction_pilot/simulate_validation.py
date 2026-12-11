#!/usr/bin/env python3
"""Positive/negative-control simulation: synthetic PE150 reads (300 bp fragments, 0.3% substitutions)
with KNOWN junctions, run through run_sample.py on both reference variants, scored per class.
FASTQ in scratch; results in junction_pilot/validation/<variant>/."""
import random, gzip, os, sys, subprocess, json, collections

HERE = os.path.dirname(os.path.abspath(__file__))
random.seed(7)
L = 45306
bk = ''.join(l.strip() for l in open(os.path.join(HERE, '..', 'insilico', 'BK000964.3.fa')) if not l.startswith('>')).upper()
ref, name = {}, None
for l in open(os.path.join(HERE, 'ref_rebuild', 'combined_v2_unconverted.fasta')):
    l = l.strip()
    if l.startswith('>'): name = l[1:]; ref[name] = []
    else: ref[name].append(l)
ref = {k: ''.join(v) for k, v in ref.items()}
ctrls = [k for k in ref if k.startswith('ctrl2_')]
rc = lambda s: s.translate(str.maketrans('ACGT', 'TGCA'))[::-1]
circ = lambda a, n: ''.join(bk[(a - 1 + i) % L] for i in range(n))
circ_back = lambda a, n: rc(''.join(bk[(a - n + i) % L] for i in range(n)))
mut = lambda s, r=0.003: ''.join(random.choice('ACGT') if random.random() < r else c for c in s)
INS = 300
frags, truth = [], []


def add(lab, n, f):
    for _ in range(n):
        frags.append(f()); truth.append(lab)


def join(A, B, back=False):
    j = random.randint(40, INS - 40)
    return circ(A - j + 1, j) + (circ_back(B, INS - j) if back else circ(B, INS - j))


add('normal', 3000, lambda: circ(random.randint(1, L), INS))
add('rotbreak', 200, lambda: circ(random.randint(19999 - 260, 19999 - 40), INS))   # straddles canonical 19999|20000
add('nc_obs_44000_3000', 200, lambda: join(44000, 3000))
add('nc_obs_2000_9000', 200, lambda: join(2000, 9000))
add('nc_blind_5000_30000', 200, lambda: join(5000, 30000))
add('small_obs_3000_3300', 100, lambda: join(3000, 3300))
add('inv_obs_2000_8000', 100, lambda: join(2000, 8000, back=True))
add('inter_contig_obs', 100, lambda: (lambda c, j: circ(random.randint(1, 11000), j) +
                                       (lambda p: c[p:p + INS - j])(random.randint(0, len(c) - (INS - j))))(ref[random.choice(ctrls)], random.randint(40, INS - 40)))
add('control', 300, lambda: (lambda c: (lambda p: c[p:p + INS])(random.randint(0, len(c) - INS)))(ref[random.choice(ctrls)]))

from config import SCRATCH  # see config.py
scr = os.path.join(SCRATCH, 'sim')
os.makedirs(scr, exist_ok=True)
with gzip.open(os.path.join(scr, 'sim_1.fq.gz'), 'wt') as f1, gzip.open(os.path.join(scr, 'sim_2.fq.gz'), 'wt') as f2:
    for i, (fr, t) in enumerate(zip(frags, truth)):
        if random.random() < 0.5: fr = rc(fr)
        f1.write(f'@sim{i}_{t}/1\n{mut(fr[:150])}\n+\n{"I"*150}\n'); f2.write(f'@sim{i}_{t}/2\n{mut(rc(fr[-150:]))}\n+\n{"I"*150}\n')

EXPECT = {'nc_obs_44000_3000': (44000, 3000), 'nc_obs_2000_9000': (2000, 9000), 'nc_blind_5000_30000': (5000, 30000)}
n = collections.Counter(truth)
full = {}
for variant in ('frozen', 'noMU'):
    out = os.path.join(HERE, 'validation', variant)
    subprocess.run([sys.executable, os.path.join(HERE, 'run_sample.py'), 'SIM', os.path.join(scr, 'sim_1.fq.gz'),
                    os.path.join(scr, 'sim_2.fq.gz'), os.path.join(scr, 'work_' + variant), out, variant], check=True,
                   stdout=subprocess.DEVNULL)
    rows = []
    with gzip.open(os.path.join(out, 'junctions.tsv.gz'), 'rt') as fh:
        hdr = next(fh).rstrip('\n').split('\t')
        rows = [dict(zip(hdr, l.rstrip('\n').split('\t'))) for l in fh]
    rep = {}
    for t in n:
        rr = [r for r in rows if r['q'].split('_', 1)[1] == t]
        calls = collections.Counter(f"{r['kind']}:{r['cls']}" for r in rr)
        rep[t] = dict(simulated=n[t],
                      fragments_noncanonical_T1000=len({r['q'] for r in rr if r.get('nc1000') == '1'}),
                      fragments_inverted=len({r['q'] for r in rr if r['cls'] == 'inverted'}),
                      fragments_small_indel=len({r['q'] for r in rr if r['cls'] == 'small_indel'}),
                      fragments_rotation_break=len({r['q'] for r in rr if r['cls'] == 'canonical_rotation_break'}),
                      fragments_inter_contig=len({r['q'] for r in rr if r['cls'] == 'inter_contig'}),
                      calls=dict(calls))
        if t in EXPECT:
            A, B = EXPECT[t]
            sp = [r for r in rr if r['kind'] == 'split' and r['cls'] == 'noncanonical']
            rep[t]['split_breakpoints_within_5bp'] = f"{sum(abs(int(r['canA'])-A) <= 5 and abs(int(r['canB'])-B) <= 5 for r in sp)}/{len(sp)}"
    full[variant] = rep
json.dump(full, open(os.path.join(HERE, 'validation', 'validation_report.json'), 'w'), indent=1)
for v, rep in full.items():
    print(f'\n=== {v} ===')
    print(f"{'class':22s} {'sim':>5s} {'nc1000':>7s} {'inv':>5s} {'small':>6s} {'rotbrk':>7s} {'inter':>6s}  bp-accuracy")
    for t, r in rep.items():
        print(f"{t:22s} {r['simulated']:5d} {r['fragments_noncanonical_T1000']:7d} {r['fragments_inverted']:5d} "
              f"{r['fragments_small_indel']:6d} {r['fragments_rotation_break']:7d} {r['fragments_inter_contig']:6d}  {r.get('split_breakpoints_within_5bp','')}")
