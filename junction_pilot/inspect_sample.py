#!/usr/bin/env python3
"""Diagnostics on one sample's junctions.tsv.gz: (1) genomic relationship of decoy-decoy / control-decoy joins
(same chromosome & distance, from mm39 coordinates in contig names); (2) rDNA non-canonical breakpoint layout.
Usage: python inspect_sample.py <run> <variant>"""
import sys, gzip, os, re, collections

HERE = os.path.dirname(os.path.abspath(__file__))
run, variant = sys.argv[1], sys.argv[2]
rows = []
with gzip.open(os.path.join(HERE, 'samples', run, variant, 'junctions.tsv.gz'), 'rt') as fh:
    hdr = next(fh).rstrip('\n').split('\t')
    rows = [dict(zip(hdr, l.rstrip('\n').split('\t'))) for l in fh]


def loc(c):
    m = re.match(r'(?:decoy|ctrl2_gcwin)_(.+)_(\d+)_(\d+)$', c)
    return (m.group(1), int(m.group(2)), int(m.group(3))) if m else None


rel = collections.Counter(); pairs = collections.Counter()
for r in rows:
    if r.get('cls') != 'inter_contig' or 'rdna' in (r['catA'], r['catB']):
        continue
    a, b = loc(r['contigA']), loc(r['contigB'])
    if a[0] != b[0]:
        k = 'different chromosome'
    else:
        gap = max(0, max(a[1], b[1]) - min(a[2], b[2]))
        k = '<10 kb apart' if gap < 1e4 else '10 kb-1 Mb apart' if gap < 1e6 else '>1 Mb apart'
    rel[(r['catA'] + '-' + r['catB'], k)] += 1
    pairs[tuple(sorted((r['contigA'], r['contigB'])))] += 1
print('non-rDNA inter-contig joins by genomic relationship:')
for k, v in sorted(rel.items(), key=lambda x: -x[1]):
    print('  ', k, v)
print('top contig pairs:', pairs.most_common(6))
tot = sum(pairs.values())
print(f'top-10 contig pairs carry {sum(v for _, v in pairs.most_common(10))}/{tot} joins')

nc = [r for r in rows if r.get('catA') == 'rdna' and r.get('catB') == 'rdna' and r.get('nc1000') == '1']
sp = [r for r in nc if r['kind'] == 'split']
print(f'\nrDNA non-canonical: {len(nc)} records ({len(sp)} split)')
bp = collections.Counter((int(r['canA']), int(r['canB'])) for r in sp)
print('distinct split breakpoint pairs', len(bp), '; top', bp.most_common(8))
print('d_c distribution (split):', sorted(collections.Counter(int(r['dc']) // 500 * 500 for r in sp).items()))
print('subtype:', collections.Counter(r['subtype'] for r in sp))
print('A (kb):', sorted(collections.Counter(int(r['canA']) // 1000 for r in sp).items()))
print('B (kb):', sorted(collections.Counter(int(r['canB']) // 1000 for r in sp).items()))
pp = [r for r in nc if r['kind'] == 'pair']
print('pairs insert (kb):', sorted(collections.Counter(int(r['ins']) // 1000 for r in pp).items()))
