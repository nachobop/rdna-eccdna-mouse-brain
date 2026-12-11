"""Exploratory aged-vs-young comparison of rDNA-derived circle counts from the PUBLISHED mm39 calls.
Not a reanalysis: these are the authors' Circle-Map calls on a reference with no competitive decoys.
Also checks mm10/mm39 calls in the chr17 window that holds the mm10 rDNA-like fragment.
Run from the 'Circle-seq atlas' folder."""
import csv, collections, statistics as st, re, glob, gzip
try:
    from scipy.stats import mannwhitneyu
except ImportError:
    mannwhitneyu = None

rows = list(csv.DictReader(open('insilico/rdna_circles_per_sample.tsv'), delimiter='\t'))
for r in rows:
    r['mouse'] = r['age'] + '_' + re.search(r'(\d+)$', r['sample']).group(1)


def summarize(label, key, sub):
    a = [float(r[key]) for r in sub if r['age'] == 'aged']
    y = [float(r[key]) for r in sub if r['age'] == 'young']
    p = mannwhitneyu(a, y).pvalue if mannwhitneyu and len(a) > 1 and len(y) > 1 else float('nan')
    print(f'{label:8s} {key:18s} aged median {st.median(a):7.3f} (n={len(a)})  young median {st.median(y):7.3f} (n={len(y)})  MWU p={p:.3g}')


print('== per sample, all structures pooled (NB: 6 structures per mouse -> not independent) ==')
for k in ('rDNA_ecc_mm39', 'rDNA_per_1000_ecc', 'rDNA_per_10M_pairs'):
    summarize('ALL', k, rows)
print('\n== per structure (n=7 v 7) ==')
for reg in sorted(set(r['region'] for r in rows)):
    summarize(reg, 'rDNA_per_1000_ecc', [r for r in rows if r['region'] == reg])

print('\n== per mouse (sum over 6 structures; ASSUMES trailing digit = same animal across structures) ==')
pm = collections.defaultdict(lambda: [0, 0, 0])
for r in rows:
    pm[r['mouse']][0] += int(r['rDNA_ecc_mm39']); pm[r['mouse']][1] += int(r['total_ecc_mm39']); pm[r['mouse']][2] += int(r['read_pairs'])
mrows = [{'age': m.split('_')[0], 'rdna': v[0], 'per1000': 1000 * v[0] / v[1], 'per10M': 1e7 * v[0] / v[2]} for m, v in pm.items()]
for k in ('rdna', 'per1000', 'per10M'):
    summarize('MOUSE', k, mrows)
for m in sorted(pm):
    print('  ', m, pm[m])

# excluding the single recurrent 15.4 kb call (MU 12584/12621-28043) which looks like a repeat-boundary artefact
print('\n== excluding recurrent MU:*-28043 calls ==')
circ = list(csv.DictReader(open('insilico/rdna_circles_mm39.tsv'), delimiter='\t'))
c2 = collections.Counter(c['sample'] for c in circ if c['MU_end'] != '28043')
for r in rows:
    r['rdna_noRec_per1000'] = 1000 * c2[r['sample']] / int(r['total_ecc_mm39'])
summarize('ALL', 'rdna_noRec_per1000', rows)

print('\n== size classes of rDNA circles by age ==')
for age in ('aged', 'young'):
    L = [int(c['length']) for c in circ if re.search(r'A\d$', c['sample']) if age == 'aged'] if age == 'aged' else \
        [int(c['length']) for c in circ if re.search(r'Y\d$', c['sample'])]
    print(f'{age}: n={len(L)}, median {st.median(L)}, <1kb {sum(x<1000 for x in L)}, 1-10kb {sum(1000<=x<10000 for x in L)}, >=10kb {sum(x>=10000 for x in L)}')

print('\n== genome-wide length distribution of ALL mm39 calls (context for size selection) ==')
allL = []
with gzip.open('figshare_eccDNA_calls/mm39.eccDNA.bed.gz', 'rt') as fh:
    next(fh)
    for l in fh:
        allL.append(int(l.rstrip().split('\t')[4]))
allL.sort()
q = lambda f: allL[int(f * (len(allL) - 1))]
print(f'n={len(allL)}  min {allL[0]}  p10 {q(.1)}  median {q(.5)}  p90 {q(.9)}  p99 {q(.99)}  max {allL[-1]}')
print(f'fraction >=10 kb {sum(x>=10000 for x in allL)/len(allL):.4f};  >=45 kb {sum(x>=45000 for x in allL)/len(allL):.5f} (n={sum(x>=45000 for x in allL)})')

print('\n== calls in chr17 window 39.80-39.90 Mb (mm10 rDNA-like fragment region) ==')
n10 = collections.Counter()
for f in sorted(glob.glob('figshare_eccDNA_calls/Annotation/*.eccDNA.txt')):  # sorted: same order on every filesystem
    for l in list(open(f))[1:]:
        p = l.split('\t')
        if p[1] == 'chr17' and 39_800_000 <= int(p[2]) <= 39_900_000:
            n10[p[0]] += 1
print('mm10 chr17:39.80-39.90Mb calls:', sum(n10.values()), 'in', len(n10), 'samples')
