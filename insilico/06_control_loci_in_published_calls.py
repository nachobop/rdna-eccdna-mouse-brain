"""Pre-download power check for the junction-normalisation pilot.
How many of the authors' published mm39 eccDNA calls touch the 75 GC-matched single-copy control loci
(v1.2.0 / combined_v2), versus the rDNA scaffold MU069435.1? Calls are circle junctions with >=2 split reads,
so this approximates how many junction events the control denominator will contain.
Run from the 'Circle-seq atlas' folder."""
import gzip, re, collections

CTRL = 'control_loci/final_75_control_loci.tsv'  # copied from the companion bisulfite project (GSE89274 control-locus expansion v2)
ctrl = []
for l in list(open(CTRL))[1:]:
    m = re.match(r'gcwin_(chr\w+)_(\d+)_(\d+)', l.split('\t')[0])
    ctrl.append((m.group(1), int(m.group(2)), int(m.group(3))))
print('control loci parsed:', len(ctrl), ' total bp', sum(b - a + 1 for _, a, b in ctrl))
byc = collections.defaultdict(list)
for c, a, b in ctrl:
    byc[c].append((a, b))

PILOT = {'CbY1': 'young', 'CbY2': 'young', 'CbA1': 'aged', 'CbA5': 'aged'}
touch = collections.Counter(); inside = collections.Counter(); rd = collections.Counter(); tot = collections.Counter()
with gzip.open('figshare_eccDNA_calls/mm39.eccDNA.bed.gz', 'rt') as fh:
    next(fh)
    for l in fh:
        s, ch, a, b, L = l.rstrip('\n').split('\t'); a, b = int(a), int(b)
        tot[s] += 1
        if ch == 'MU069435.1':
            rd[s] += 1
        for x, y in byc.get(ch, ()):
            if a <= y and b >= x:
                touch[s] += 1
                # a junction (circle end) falls inside the 1-kb locus
                if x <= a <= y or x <= b <= y:
                    inside[s] += 1
print('\nall 84 samples: circles overlapping any control locus', sum(touch.values()),
      '; with a junction endpoint inside a control locus', sum(inside.values()),
      '; rDNA-scaffold circles', sum(rd.values()))
print('\npilot sample   age    total_ecc  rDNA_scaffold_circles  control_overlap  control_junction_inside')
for s in PILOT:
    print(f'{s:13s} {PILOT[s]:6s} {tot[s]:9d}  {rd[s]:21d}  {touch[s]:15d}  {inside[s]:23d}')
exp = 53e6 * 75000 / 2.7e9
print(f'\n[I] upper bound if read pairs were uniform over a 2.7 Gb genome (i.e. no exonuclease depletion): ~{exp:.0f} pairs per sample across all 75 controls')
