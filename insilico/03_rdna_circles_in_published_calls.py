"""Count rDNA-derived eccDNA in the authors' published Circle-Map calls (Figshare 24086121).
  - mm39 calls: circles on MU069435.1 (mm39 unplaced rDNA scaffold = BK000964.3 pos 12252-43380)
  - mm10 calls: circles overlapping any Rn45s / Rn18s / Rn28s1 / Rn5-8s / Rn4.5s gene in the Gene.txt annotations
Writes insilico/rdna_circles_mm39.tsv, insilico/rdna_circles_per_sample.tsv
Run from the 'Circle-seq atlas' folder."""
import gzip, glob, collections, csv, re, statistics as st

OFF = 12251  # BK = MU + OFF (single collinear diagonal, see script 02)
mu = ''.join(l.strip() for l in open('insilico/MU069435.1.fa') if not l.startswith('>')).upper()
bk = ''.join(l.strip() for l in open('insilico/BK000964.3.fa') if not l.startswith('>')).upper()
seg_mm = sum(mu[i] != bk[i + OFF] for i in range(len(mu)))
print(f'MU069435.1 vs BK000964.3[12252..43380], ungapped: {len(mu)-seg_mm}/{len(mu)} identical '
      f'({100*(len(mu)-seg_mm)/len(mu):.2f}%)')

REG = [(1, 4007, "5'ETS"), (4008, 5877, '18S'), (5878, 6877, 'ITS1'), (6878, 7034, '5.8S'),
       (7035, 8122, 'ITS2'), (8123, 12852, '28S'), (12853, 13403, "3'ETS"), (13404, 45306, 'IGS')]


def regions(a, b):
    return ','.join(n for s, e, n in REG if a <= e and b >= s)


meta = {r['isolate']: r for r in csv.DictReader(open('metadata/sample_metadata_PRJNA1012841.tsv', encoding='utf-8-sig'), delimiter='\t')}
norm = lambda s: s.replace('Cpu', 'Cpu')

tot39 = collections.Counter(); rd39 = collections.Counter(); rows = []
chrM39 = collections.Counter()
with gzip.open('figshare_eccDNA_calls/mm39.eccDNA.bed.gz', 'rt') as fh:
    next(fh)
    for l in fh:
        s, ch, a, b, L = l.rstrip('\n').split('\t')
        tot39[s] += 1
        if ch == 'chrM':
            chrM39[s] += 1
        if ch == 'MU069435.1':
            a, b = int(a), int(b)
            rd39[s] += 1
            rows.append((s, a, b, b - a, a + OFF + 1, b + OFF, regions(a + OFF + 1, b + OFF)))
with open('insilico/rdna_circles_mm39.tsv', 'w') as fh:
    fh.write('sample\tMU_start0\tMU_end\tlength\tBK_start\tBK_end\tBK_regions\n')
    for r in sorted(rows):
        fh.write('\t'.join(map(str, r)) + '\n')

lens = [r[3] for r in rows]
print(f'\nmm39: {len(rows)} rDNA circles in {len(rd39)}/{len(tot39)} samples; length median {st.median(lens)}, '
      f'min {min(lens)}, max {max(lens)}; >10kb: {sum(x>10000 for x in lens)}')
rc = collections.Counter(r[6] for r in rows)
print('BK region spanned:', rc.most_common())
starts = collections.Counter((r[4] // 1000) for r in rows)
print('start position (kb on BK000964.3) histogram:', sorted(starts.items()))

# recurrence: identical coordinates across samples
coord = collections.Counter((r[1], r[2]) for r in rows)
print('distinct coordinate pairs', len(coord), '; top recurrent', coord.most_common(8))

# ---- mm10 calls: Gene annotation overlaps with rRNA genes
rn = re.compile(r'^(Rn45s|Rn18s|Rn28s1|Rn5-8s|Rn4\.5s|Rn4\.5s\S*|Rn18s-rs\d+)$')
tot10 = collections.Counter(); rd10 = collections.Counter(); rn_names = collections.Counter(); rn_loc = collections.Counter()
for f in sorted(glob.glob('figshare_eccDNA_calls/Annotation/*.eccDNA.txt')):  # sorted: same order on every filesystem
    s = f.split('\\')[-1].split('/')[-1].split('.')[0]
    tot10[s] = sum(1 for _ in open(f)) - 1
for f in sorted(glob.glob('figshare_eccDNA_calls/Annotation/*.Gene.txt')):  # sorted: same order on every filesystem
    s = f.split('\\')[-1].split('/')[-1].split('.')[0]
    seen = set()
    for l in list(open(f))[1:]:
        p = l.rstrip('\n').split('\t')
        if len(p) > 4 and (rn.match(p[4]) or p[4].startswith('Rn45s')):
            rn_names[p[4]] += 1; rn_loc[(p[1], p[5], p[6], p[4])] += 1
            seen.add((p[1], p[2], p[3]))
    rd10[s] = len(seen)
print('\nmm10: rRNA-gene-overlapping circles total', sum(rd10.values()), 'in', sum(1 for v in rd10.values() if v), 'samples')
print('mm10 rRNA gene loci hit:', rn_loc.most_common())
chroms10 = collections.Counter()
for f in sorted(glob.glob('figshare_eccDNA_calls/Annotation/*.eccDNA.txt')):  # sorted: same order on every filesystem
    for l in list(open(f))[1:]:
        chroms10[l.split('\t')[1]] += 1
print('mm10 non-canonical contigs present:', [(k, v) for k, v in chroms10.items() if '_' in k or not k.startswith('chr')][:30])
print('mm10 chrM circles:', chroms10.get('chrM', 0))

with open('insilico/rdna_circles_per_sample.tsv', 'w') as fh:
    fh.write('sample\tregion\tage\tread_pairs\ttotal_ecc_mm39\trDNA_ecc_mm39\trDNA_per_1000_ecc\trDNA_per_10M_pairs\tchrM_ecc_mm39\ttotal_ecc_mm10\trRNAgene_ecc_mm10\n')
    for s in sorted(tot39):
        m = meta.get(s, {})
        rp = int(m.get('read_pairs', 0) or 0)
        fh.write(f"{s}\t{re.match(r'[A-Za-z]+?(?=[AY]\d)', s).group(0)}\t{'aged' if re.search(r'A\d$', s) else 'young'}\t{rp}\t{tot39[s]}\t{rd39[s]}\t"
                 f"{1000*rd39[s]/tot39[s]:.3f}\t{1e7*rd39[s]/rp if rp else 'NA'}\t{chrM39[s]}\t{tot10.get(s,'NA')}\t{rd10.get(s,'NA')}\n")
missing = [s for s in tot39 if s not in meta]
print('\nsamples in mm39 bed without metadata match:', missing)
