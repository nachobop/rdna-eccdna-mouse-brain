#!/usr/bin/env python3
"""POST-HOC: 45S counterpart of the §8.6 IGS stratum analysis, plus a within/cross-region event census (noMU).
Run from junction_pilot/. Same event definition and subsampling as rarefaction.py.

Two region schemes, kept separate on purpose:
  STRATUM (has a fragment denominator; used for rates):
    F = frozen-observable bins (5'ETS-28S at 1-11,500 plus 43,301-45,400 spacer promoter/gene promoter)
        denominator = frozen rdna_fragments
    I = bins observable only under noMU (IGS 12,801-43,300 pieces, incl. 12,801-13,400 of the 3'ETS)
        denominator = noMU minus frozen rdna_fragments
  BIOLOGICAL (no fragment denominator; used for the structural census):
    T = transcribed 45S, canonical 1-13,403 (GenBank TSS to 3'ETS end)
    N = non-transcribed IGS, 13,404-45,306 (incl. Sal-box/RFB, spacer promoter, UCE/core promoter)
Event ends use exact canA/canB of the supporting split reads (event key = 10-bp rounding, as aggregate.py).
Outputs: results/rarefaction_45S_{summary.txt,events.tsv}
"""
import os, csv, gzip, collections, statistics as stt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results')
SAMPLES = [('SRR25905167', 'CbY1', 'young'), ('SRR25905189', 'CbY2', 'young'),
           ('SRR25905243', 'CbA1', 'aged'), ('SRR25905209', 'CbA5', 'aged')]
REPS = 100
T_END = 13403
pn = {r['sample']: r for r in csv.DictReader(open(os.path.join(RES, 'per_sample_noMU.tsv')), delimiter='\t')}
pz = {r['sample']: r for r in csv.DictReader(open(os.path.join(RES, 'per_sample_frozen.tsv')), delimiter='\t')}


def obs_bins(v):
    return {int(r['bin_start']) for r in csv.DictReader(open(os.path.join(HERE, 'validation', f'mappability_{v}.tsv')), delimiter='\t')
            if r['observable'] == '1'}
b_fz, b_nm = obs_bins('frozen'), obs_bins('noMU')
binof = lambda p: ((p - 1) // 100) * 100 + 1
stratum = lambda p: 'F' if binof(p) in b_fz else ('I' if binof(p) in b_nm else 'U')
bio = lambda p: 'T' if p <= T_END else 'N'


def load(run):
    frag = collections.defaultdict(list); ev = {}
    with gzip.open(os.path.join(HERE, 'samples', run, 'noMU', 'junctions.tsv.gz'), 'rt') as fh:
        hdr = next(fh).rstrip('\n').split('\t')
        for l in fh:
            r = dict(zip(hdr, l.rstrip('\n').split('\t')))
            if r['kind'] == 'split' and r.get('catA') == 'rdna' and r.get('catB') == 'rdna' and r.get('nc1000') == '1':
                a, b = int(r['canA']), int(r['canB'])
                k = (round(a / 10), round(b / 10))
                frag[r['q']].append(k)
                e = ev.setdefault(k, dict(A=[], B=[], mh=[], rep=[], subtype=r['subtype'], dc=int(r['dc'])))
                e['A'].append(a); e['B'].append(b); e['mh'].append(int(r['mh'])); e['rep'].append(int(r['rep']))
    for k, e in ev.items():
        A, B = int(stt.median(e['A'])), int(stt.median(e['B']))
        e.update(A=A, B=B, support=len(e['mh']), mh=stt.median(e['mh']), rep=max(e['rep']),
                 strat=''.join(sorted(stratum(A) + stratum(B))), bio=''.join(sorted(bio(A) + bio(B))))
    return list(frag.values()), ev


def count(frags, idx):
    c = set()
    for i in idx:
        c.update(frags[i])
    return len(c)


def reps(frags, N, n, seed0):
    K = len(frags)
    if n >= N:
        return np.array([count(frags, range(K))])
    out = []
    for s in range(REPS):
        rng = np.random.default_rng(seed0 + s)
        m = rng.hypergeometric(K, N - K, n)
        out.append(count(frags, rng.choice(K, m, replace=False)))
    return np.array(out)


L = []; P = lambda *x: L.append(' '.join(str(v) for v in x))
P(__doc__)
P('POST-HOC analysis of a POST-HOC metric; batch is confounded with age; n = 2 per group, descriptive only.\n')
D, evrows = {}, []
for run, s, a in SAMPLES:
    frags, ev = load(run)
    assert len(ev) == int(pn[s]['rdna_nc_events_split'])
    NF = int(pz[s]['rdna_fragments']); NI = int(pn[s]['rdna_fragments']) - NF
    D[s] = dict(age=a, frags=frags, ev=ev, NF=NF, NI=NI, NR=int(pn[s]['rdna_fragments']))
    for k, e in sorted(ev.items(), key=lambda x: -x[1]['support']):
        evrows.append(dict(sample=s, age=a, canA=e['A'], canB=e['B'], d_c=e['dc'], subtype=e['subtype'], split_support=e['support'],
                           mh_median=e['mh'], repeat_flag=e['rep'], stratum_pair=e['strat'], bio_pair=e['bio']))
with open(os.path.join(RES, 'rarefaction_45S_events.tsv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(evrows[0]), delimiter='\t'); w.writeheader(); w.writerows(evrows)

# ---- stratum rates, depth-matched (same approach as §8.6)
for code, lab, Nk in (('FF', 'F stratum (45S+promoter) events per 1e4 F fragments', 'NF'),
                      ('II', 'I stratum (IGS) events per 1e4 I fragments', 'NI')):
    nmin = min(d[Nk] for d in D.values())
    P(f'=== {lab}; depth-matched to {nmin} ===')
    P('  sample age   | events (num) | fragments (den) | rate full | subsampled events mean [min-max] | rate at matched depth')
    for s, d in D.items():
        fr = [[k for k in f if d['ev'][k]['strat'] == code] for f in d['frags']]; fr = [f for f in fr if f]
        full = count(fr, range(len(fr))); ev = reps(fr, d[Nk], nmin, 8000)
        P(f"  {s} {d['age']:5s} | {full:4d} | {d[Nk]:6d} | {1e4 * full / d[Nk]:6.2f} | {ev.mean():6.2f} [{ev.min()}-{ev.max()}] | {1e4 * ev.mean() / nmin:6.2f}")
    P('')

# ---- census
P('=== event census by region pair ===')
for scheme, key, labels in (('stratum', 'strat', {'FF': 'both F', 'II': 'both I', 'FI': 'F-I cross', 'FU': 'F-unobs', 'IU': 'I-unobs', 'UU': 'both unobs'}),
                            ('biological', 'bio', {'TT': 'both transcribed', 'NN': 'both IGS', 'NT': 'transcribed-IGS cross'})):
    P(f'-- {scheme} scheme --')
    grp = collections.defaultdict(collections.Counter)
    for s, d in D.items():
        c = collections.Counter(e[key] for e in d['ev'].values())
        grp[d['age']].update(c)
        P(f"  {s} {d['age']:5s} total {len(d['ev']):3d}: " + ', '.join(f'{v} {c.get(k, 0)}' for k, v in labels.items() if any(k in {e[key] for dd in D.values() for e in dd['ev'].values()} for _ in [0])))
    for a, c in grp.items():
        P(f"  {a:5s} pooled total {sum(c.values()):3d}: " + ', '.join(f'{v} {c.get(k, 0)}' for k, v in labels.items() if c.get(k, 0) or k in ('TT', 'NT', 'FF', 'FI')))

P('\n=== every event touching transcribed sequence (bio TT or NT), all samples ===')
P('  sample age | canA -> canB | d_c | subtype | split support | microhomology | repeat flag | stratum pair')
for r in evrows:
    if r['bio_pair'] != 'NN':
        P(f"  {r['sample']} {r['age']:5s} | {r['canA']:>5} -> {r['canB']:>5} | {r['d_c']:>5} | {r['subtype']:12s} | {r['split_support']:>3} | {r['mh_median']} | {r['repeat_flag']} | {r['stratum_pair']}")
txt = '\n'.join(L)
open(os.path.join(RES, 'rarefaction_45S_summary.txt'), 'w').write(txt + '\n')
print(txt)
