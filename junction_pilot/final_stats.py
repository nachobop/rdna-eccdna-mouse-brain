#!/usr/bin/env python3
"""Final descriptive statistics (post-hoc, n=2 v 2, no inference intended) -> results/final_stats.txt.
Run after aggregate.py from junction_pilot/."""
import os, csv, gzip, collections, statistics as st
from scipy.stats import binom

HERE = os.path.dirname(os.path.abspath(__file__))
SAMPLES = [('SRR25905167', 'CbY1', 'young'), ('SRR25905189', 'CbY2', 'young'),
           ('SRR25905243', 'CbA1', 'aged'), ('SRR25905209', 'CbA5', 'aged')]
L = 45306
out = []
P = lambda *a: out.append(' '.join(str(x) for x in a))
for variant in ('frozen', 'noMU'):
    P(f'\n######## {variant} ########')
    ps = {r['sample']: r for r in csv.DictReader(open(os.path.join(HERE, 'results', f'per_sample_{variant}.tsv')), delimiter='\t')}
    P('sample age | distinct nc events | per 1e6 read pairs | per 1e4 rDNA frags | singleton chimera /1e4 mapped | event ratio | top-event support')
    for _, s, a in SAMPLES:
        r = ps[s]
        P(f"{s} {a:5s} | {r['rdna_nc_events_split']:>4} | {1e6*int(r['rdna_nc_events_split'])/int(r['read_pairs_total']):.2f} | "
          f"{r['event_rate_rdna_per_1e4_rdna_frag']} | {r['singleton_chimera_rate_per_1e4_mapped']} | {r['event_ratio_posthoc']} | {r['rdna_nc_top_event_support']}")
    # observable positions
    obs = set()
    for r in csv.DictReader(open(os.path.join(HERE, 'validation', f'mappability_{variant}.tsv')), delimiter='\t'):
        if r['observable'] == '1':
            obs.update(range(int(r['bin_start']), int(r['bin_end']) + 1))
    # distinct events pooled with attributes
    ev = {}
    for run, s, a in SAMPLES:
        with gzip.open(os.path.join(HERE, 'samples', run, variant, 'junctions.tsv.gz'), 'rt') as fh:
            hdr = next(fh).rstrip('\n').split('\t')
            for l in fh:
                r = dict(zip(hdr, l.rstrip('\n').split('\t')))
                if r['kind'] == 'split' and r.get('catA') == 'rdna' and r.get('catB') == 'rdna' and r.get('nc1000') == '1':
                    k = (round(int(r['canA']) / 10), round(int(r['canB']) / 10))
                    e = ev.setdefault(k, dict(samples=collections.Counter(), mh=[], rep=[], subtype=r['subtype'], dc=int(r['dc'])))
                    e['samples'][s] += 1; e['mh'].append(int(r['mh'])); e['rep'].append(int(r['rep']))
    n = len(ev)
    P(f'distinct events pooled: {n}')
    rep = sum(1 for e in ev.values() if max(e['rep']) == 1)
    P(f'events with an end within 30 bp of an intra-unit repeated 31-mer: {rep}/{n}')
    mhs = [st.median(e['mh']) for e in ev.values()]
    P(f'median microhomology per event: median {st.median(mhs) if mhs else "NA"}; 0 bp {sum(m == 0 for m in mhs)}; 1-10 bp {sum(1 <= m <= 10 for m in mhs)}; >10 bp {sum(m > 10 for m in mhs)}')
    P('subtype:', dict(collections.Counter(e['subtype'] for e in ev.values())))
    shared = {k: e for k, e in ev.items() if len(e['samples']) >= 2}
    P(f'events in >=2 mice: {len(shared)}; in all 4: {sum(1 for e in shared.values() if len(e["samples"]) == 4)}')
    ages = collections.Counter(tuple(sorted({a for _, s, a in SAMPLES if s in e['samples']})) for e in shared.values())
    P('  shared events by age composition:', dict(ages))
    priv = {k: e for k, e in ev.items() if len(e['samples']) == 1}
    P('  private events per sample:', dict(collections.Counter(next(iter(e['samples'])) for e in priv.values())))
    sm = [st.median(e['mh']) for e in shared.values()]; pm = [st.median(e['mh']) for e in priv.values()]
    if sm and pm:
        P(f'  median microhomology: shared {st.median(sm)}, private {st.median(pm)}')
    for k, e in sorted(shared.items(), key=lambda x: -len(x[1]['samples']))[:10]:
        P(f"  shared {k[0]*10}->{k[1]*10} d_c~{e['dc']} {e['subtype']} mh~{st.median(e['mh'])} rep={max(e['rep'])} support {dict(e['samples'])}")
    # landmark tests on distinct ends, both tails
    ends = [p * 10 for k in ev for p in k]
    for name, wins in {'RFB Sal-box cluster 13,400-14,100': [(13400, 14100)],
                       'T0/promoter/TSS 45,100-45,306 + 1-200': [(45100, 45306), (1, 200)],
                       'spacer-promoter Sal box 43,250-43,500': [(43250, 43500)]}.items():
        w = set(p for a, b in wins for p in range(a, b + 1)); wo = len(w & obs)
        if not wo:
            P(f'  {name}: NOT observable'); continue
        pr = wo / len(obs); k = sum(e in w for e in ends)
        P(f'  {name}: {k} of {len(ends)} distinct ends, expected {pr*len(ends):.1f}; P(X<={k}) = {binom.cdf(k, len(ends), pr):.2g}; P(X>={k}) = {binom.sf(k-1, len(ends), pr):.2g}')
    # IGS hotspot
    w = set(range(15000, 27001)); wo = len(w & obs); pr = wo / len(obs); k = sum(e in w for e in ends)
    P(f'  IGS 15-27 kb: {k} of {len(ends)} distinct ends, observable {wo} bp, expected {pr*len(ends):.1f}; P(X>={k}) = {binom.sf(k-1, len(ends), pr):.2g}')
txt = '\n'.join(out)
open(os.path.join(HERE, 'results', 'final_stats.txt'), 'w').write(txt + '\n')
print(txt)
