"""Parse BK000964.3 features and grep the paper full text for rDNA-related terms.
Run from the 'Circle-seq atlas' folder."""
import re

t = open('insilico/BK000964.3.gb').read()
feat = t.split('FEATURES')[1].split('ORIGIN')[0]
print('== BK000964.3 rRNA / misc_RNA features ==')
for m in re.finditer(r'\n     (\S+)\s+(\S+)\n((?:\s{21}.*\n)*)', feat):
    k, loc, q = m.groups()
    p = re.findall(r'/(?:product|note)="([^"]+)"', q)
    if k in ('rRNA', 'misc_RNA'):
        print(k, loc, p[:2])

x = open('metadata/paper_PMC10973517_fulltext.xml', encoding='utf8').read()
x = re.sub('<[^>]+>', ' ', x)
print('\n== term counts in paper full text (Europe PMC XML) ==')
terms = [r'rDNA', r'ribosom', r'45S', r'18S', r'28S', r'nucleol', r'\bNOR\b', r'satellite',
         r'rRNA', r'unplaced', r'chrUn', r'mitochondri', r'chrM', r'blacklist', r'C57',
         r'strain', r'depth', r'exonuclease', r'linear', r'size', r'length']
for k in terms:
    print(f'{k:14s}', len(re.findall(k, x, re.I)))
print('\n== contexts ==')
for k in [r'mitochondri', r'\bNOR\b', r'random', r'length', r'kb\b']:
    for mm in re.finditer(k, x):
        print(k, '::', ' '.join(x[max(0, mm.start() - 160):mm.end() + 120].split()))
