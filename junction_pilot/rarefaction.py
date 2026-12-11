#!/usr/bin/env python3
"""POST-HOC rarefaction check of the POST-HOC distinct-event rate (noMU reference). Run from junction_pilot/.

Event definitions are copied from aggregate.py:
  rDNA event   = split read, rdna->rdna, nc1000 == 1, key (round(canA/10), round(canB/10))
  inter event  = split read, cls inter_contig, {catA, catB} != {rdna, decoy},
                 key (contigA, round(rotA/10), contigB, round(rotB/10))
  singleton    = event supported by exactly one split-read row
Sampling unit = deduplicated fragment (qname). Population sizes come from per_sample_noMU.tsv:
  rDNA events: N = rdna_fragments    inter events: N = mapped_fragments (MAPQ>=20)
junctions.tsv.gz lists only junction-bearing fragments; every other fragment in N is event-free. So a
subsample of n from N without replacement is drawn exactly as m ~ Hypergeometric(K, N-K, n) event-bearing
fragments, then m chosen uniformly from the K. Nothing is realigned.
Outputs: results/rarefaction_{depth_matched.tsv,curves.tsv,summary.txt,curves.png}
"""
import os, csv, gzip, collections
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results')
SAMPLES = [('SRR25905167', 'CbY1', 'young'), ('SRR25905189', 'CbY2', 'young'),
           ('SRR25905243', 'CbA1', 'aged'), ('SRR25905209', 'CbA5', 'aged')]
REPS = 100
ps = {r['sample']: r for r in csv.DictReader(open(os.path.join(RES, 'per_sample_noMU.tsv')), delimiter='\t')}


def load(run):
    rd = collections.defaultdict(list); it = collections.defaultdict(list)  # q -> list of event keys (one per row)
    with gzip.open(os.path.join(HERE, 'samples', run, 'noMU', 'junctions.tsv.gz'), 'rt') as fh:
        hdr = next(fh).rstrip('\n').split('\t')
        for l in fh:
            r = dict(zip(hdr, l.rstrip('\n').split('\t')))
            if r['kind'] != 'split':
                continue
            if r.get('catA') == 'rdna' and r.get('catB') == 'rdna' and r.get('nc1000') == '1':
                rd[r['q']].append((round(int(r['canA']) / 10), round(int(r['canB']) / 10)))
            elif r.get('cls') == 'inter_contig' and {r['catA'], r['catB']} != {'rdna', 'decoy'}:
                it[r['q']].append((r['contigA'], round(int(r['rotA']) / 10), r['contigB'], round(int(r['rotB']) / 10)))
    return list(rd.values()), list(it.values())


def count(frags, idx):
    c = collections.Counter()
    for i in idx:
        c.update(frags[i])
    return len(c), sum(1 for v in c.values() if v == 1)


def rarefy(frags, N, n, rng):
    K = len(frags)
    if n >= N:
        return count(frags, range(K))
    m = rng.hypergeometric(K, N - K, n)
    return count(frags, rng.choice(K, m, replace=False))


def reps(frags, N, n, seed0):
    out = [rarefy(frags, N, n, np.random.default_rng(seed0 + s)) for s in range(REPS)]
    return np.array([o[0] for o in out]), np.array([o[1] for o in out])


data = {}
for run, s, a in SAMPLES:
    rdf, itf = load(run)
    data[s] = dict(age=a, rd=rdf, it=itf, Nr=int(ps[s]['rdna_fragments']), Nm=int(ps[s]['mapped_fragments_mapq20']))
    # reproduce the published full-depth numbers
    fr, _ = count(rdf, range(len(rdf))); fi, fi1 = count(itf, range(len(itf)))
    assert fr == int(ps[s]['rdna_nc_events_split']), (s, fr)
    assert (fi, fi1) == (int(ps[s]['inter_events_split']), int(ps[s]['inter_singleton_events'])), (s, fi, fi1)

L = []
P = lambda *x: L.append(' '.join(str(v) for v in x))
P(__doc__)
P('POST-HOC analysis of a POST-HOC metric. Batch (library prep / sequencing run) is confounded with age in this dataset;')
P('depth matching removes a sampling artefact only. It cannot separate age from batch whatever the outcome. n = 2 per group, descriptive only.\n')

# ---- 1-2. depth matching
rows = []
Nr_all = sorted({d['Nr'] for d in data.values()})
Nm_min = min(d['Nm'] for d in data.values())
P('=== rDNA distinct events per 1e4 rDNA fragments, subsampled without replacement (100 seeds; mean [min-max]) ===')
targets = [('CbA1 depth', data['CbA1']['Nr']), ('CbA5 depth', data['CbA5']['Nr'])]
for s, d in data.items():
    line = [f"{s} {d['age']:5s} full ({d['Nr']}): {1e4 * count(d['rd'], range(len(d['rd'])))[0] / d['Nr']:.1f}"]
    for lab, n in targets:
        if n > d['Nr']:
            continue
        ev, ev1 = reps(d['rd'], d['Nr'], n, 1000)
        rate = 1e4 * ev / n
        rows.append(dict(event='rdna_nc', sample=s, age=d['age'], pop=d['Nr'], n=n, depth_label=lab,
                         events_mean=round(ev.mean(), 2), events_min=ev.min(), events_max=ev.max(),
                         rate_per1e4_mean=round(rate.mean(), 2), rate_min=round(rate.min(), 2), rate_max=round(rate.max(), 2),
                         singletons_mean=round(ev1.mean(), 2)))
        line.append(f"{lab} ({n}): {rate.mean():.1f} [{rate.min():.1f}-{rate.max():.1f}]")
    P('  ' + ' | '.join(line))

P(f'\n=== inter-contig chimeras per 1e4 mapped fragments, all samples subsampled to the smallest mapped depth ({Nm_min}) ===')
for s, d in data.items():
    ev, ev1 = reps(d['it'], d['Nm'], Nm_min, 2000)
    fi, fi1 = count(d['it'], range(len(d['it'])))
    P(f"  {s} {d['age']:5s} full ({d['Nm']}): distinct {1e4 * fi / d['Nm']:.1f}, singleton {1e4 * fi1 / d['Nm']:.1f} | "
      f"at {Nm_min}: distinct {1e4 * ev.mean() / Nm_min:.1f} [{1e4 * ev.min() / Nm_min:.1f}-{1e4 * ev.max() / Nm_min:.1f}], "
      f"singleton {1e4 * ev1.mean() / Nm_min:.1f} [{1e4 * ev1.min() / Nm_min:.1f}-{1e4 * ev1.max() / Nm_min:.1f}]")
    rows.append(dict(event='inter_contig', sample=s, age=d['age'], pop=d['Nm'], n=Nm_min, depth_label='min mapped depth',
                     events_mean=round(ev.mean(), 2), events_min=ev.min(), events_max=ev.max(),
                     rate_per1e4_mean=round(1e4 * ev.mean() / Nm_min, 2), rate_min=round(1e4 * ev.min() / Nm_min, 2),
                     rate_max=round(1e4 * ev.max() / Nm_min, 2), singletons_mean=round(ev1.mean(), 2)))
with open(os.path.join(RES, 'rarefaction_depth_matched.tsv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)

# ---- 3-4. curves
curve = []
grid_r = sorted(set(np.linspace(1000, max(d['Nr'] for d in data.values()), 40).astype(int)) | set(Nr_all))
grid_m = sorted(set(np.linspace(20000, max(d['Nm'] for d in data.values()), 40).astype(int)) | {d['Nm'] for d in data.values()})
for s, d in data.items():
    for ev_name, frags, N, grid, seed in (('rdna_nc', d['rd'], d['Nr'], grid_r, 3000), ('inter_contig', d['it'], d['Nm'], grid_m, 4000)):
        for n in grid:
            if n > N:
                continue
            ev, ev1 = reps(frags, N, n, seed) if n < N else (np.array([count(frags, range(len(frags)))[0]]), np.array([count(frags, range(len(frags)))[1]]))
            curve.append(dict(event=ev_name, sample=s, age=d['age'], n=n, events_mean=round(ev.mean(), 2),
                              events_min=ev.min(), events_max=ev.max(), singletons_mean=round(ev1.mean(), 2),
                              rate_per1e4=round(1e4 * ev.mean() / n, 2)))
with open(os.path.join(RES, 'rarefaction_curves.tsv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(curve[0]), delimiter='\t'); w.writeheader(); w.writerows(curve)

# common-depth read-off from the curves + curvature diagnostic
P('\n=== curves read at common depths (mean distinct events; rate per 1e4) ===')
for ev_name, xs in (('rdna_nc', [5000, 10000, 25690]), ('inter_contig', [100000, 200000, Nm_min])):
    for x in xs:
        cells = []
        for s, d in data.items():
            N = d['Nr'] if ev_name == 'rdna_nc' else d['Nm']
            frags = d['rd'] if ev_name == 'rdna_nc' else d['it']
            ev, _ = reps(frags, N, x, 5000)
            cells.append(f"{s} {ev.mean():.1f} ({1e4 * ev.mean() / x:.1f})")
        P(f'  {ev_name:12s} n={x:>7d}: ' + ' | '.join(cells))
P('\n=== curvature: events at full depth / events at half depth (1.00 = no saturation, i.e. rate independent of depth) ===')
for s, d in data.items():
    out = []
    for ev_name, frags, N in (('rdna_nc', d['rd'], d['Nr']), ('inter_contig', d['it'], d['Nm'])):
        full = count(frags, range(len(frags)))[0]; half, _ = reps(frags, N, N // 2, 6000)
        out.append(f'{ev_name} {full / half.mean():.2f}')
    P(f"  {s} {d['age']:5s} " + ' | '.join(out))
# ---- composition check: aged rDNA fragments are IGS-heavier (§8.5) and junctions concentrate in the IGS.
# Stratum sizes: 45S = frozen rdna_fragments; IGS = noMU minus frozen (same approximation as §8.5).
# Events assigned by where BOTH ends fall (45S = frozen-observable bins; IGS = bins observable only in noMU).
def obs_bins(v):
    return {int(r['bin_start']) for r in csv.DictReader(open(os.path.join(HERE, 'validation', f'mappability_{v}.tsv')), delimiter='\t')
            if r['observable'] == '1'}
b_fz, b_nm = obs_bins('frozen'), obs_bins('noMU')
binof = lambda p: ((p * 10 - 1) // 100) * 100 + 1
def region(key):
    rs = {('45S' if binof(p) in b_fz else 'IGS' if binof(p) in b_nm else 'other') for p in key}
    return rs.pop() if len(rs) == 1 else 'mixed'
pz = {r['sample']: r for r in csv.DictReader(open(os.path.join(RES, 'per_sample_frozen.tsv')), delimiter='\t')}
P('\n=== composition check: IGS-only events per 1e4 IGS fragments, depth-matched within the IGS stratum ===')
strat = {}
for s, d in data.items():
    n45 = int(pz[s]['rdna_fragments']); nI = d['Nr'] - n45
    fr = [[k for k in f if region(k) == 'IGS'] for f in d['rd']]; fr = [f for f in fr if f]
    allk = collections.Counter(region(k) for k in {k for f in d['rd'] for k in f})
    strat[s] = (fr, nI, n45, allk)
nI_min = min(v[1] for v in strat.values())
for s, (fr, nI, n45, allk) in strat.items():
    ev, _ = reps(fr, nI, nI_min, 7000)
    full = count(fr, range(len(fr)))[0]
    P(f"  {s} {data[s]['age']:5s} IGS share of rDNA frags {nI / data[s]['Nr']:.2f} | events by region {dict(allk)} | "
      f"IGS rate full ({nI}) {1e4 * full / nI:.1f}; at {nI_min}: {1e4 * ev.mean() / nI_min:.1f} [{1e4 * ev.min() / nI_min:.1f}-{1e4 * ev.max() / nI_min:.1f}]")
    rows.append(dict(event='rdna_nc_IGS_only', sample=s, age=data[s]['age'], pop=nI, n=nI_min, depth_label='min IGS depth',
                     events_mean=round(ev.mean(), 2), events_min=ev.min(), events_max=ev.max(),
                     rate_per1e4_mean=round(1e4 * ev.mean() / nI_min, 2), rate_min=round(1e4 * ev.min() / nI_min, 2),
                     rate_max=round(1e4 * ev.max() / nI_min, 2), singletons_mean=''))
with open(os.path.join(RES, 'rarefaction_depth_matched.tsv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)

txt = '\n'.join(L)
open(os.path.join(RES, 'rarefaction_summary.txt'), 'w').write(txt + '\n')
print(txt)

try:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    col = {'CbY1': '#1f77b4', 'CbY2': '#6baed6', 'CbA1': '#d62728', 'CbA5': '#fc9272'}
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for k, (ev_name, xl) in enumerate((('rdna_nc', 'rDNA fragments sampled'), ('inter_contig', 'mapped fragments sampled'))):
        for s in data:
            c = [r for r in curve if r['event'] == ev_name and r['sample'] == s]
            ax[k].plot([r['n'] for r in c], [r['events_mean'] for r in c], color=col[s], label=f"{s} ({data[s]['age']})")
            ax[k].fill_between([r['n'] for r in c], [r['events_min'] for r in c], [r['events_max'] for r in c], color=col[s], alpha=0.2, lw=0)
        ax[k].set_xlabel(xl); ax[k].set_ylabel('distinct events')
        ax[k].set_title('rDNA non-canonical (noMU, T=1 kb)' if k == 0 else 'inter-contig chimeras (excl. rDNA-decoy)')
        ax[k].spines[['top', 'right']].set_visible(False)
    ax[0].legend(frameon=False)
    fig.suptitle('Rarefaction, 100 subsamples per point (line = mean, band = min-max). POST-HOC; batch confounded with age.', fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(RES, 'rarefaction_curves.png'), dpi=150)
except ImportError:
    print('matplotlib not available; curves in rarefaction_curves.tsv only')
