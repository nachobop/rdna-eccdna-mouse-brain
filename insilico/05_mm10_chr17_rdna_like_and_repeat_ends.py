"""(a) Is mm10 chr17:39.80-39.90 Mb rDNA-like? Fetch reference sequence from UCSC API and k-mer-map to BK000964.3.
    Then place mm10 circles in that window onto BK coordinates.
(b) Do mm39 rDNA-circle endpoints fall in BK internal repeats (k-mers occurring >1x within the unit)?
Run from the 'Circle-seq atlas' folder."""
import json, urllib.request, collections, glob, csv, os

bk = ''.join(l.strip() for l in open('insilico/BK000964.3.fa') if not l.startswith('>')).upper()
K = 31
idx = collections.defaultdict(list)
for i in range(len(bk) - K + 1):
    idx[bk[i:i + K]].append(i)

cache = 'insilico/mm10_chr17_39.80-39.90Mb.json'
if not os.path.exists(cache):
    u = 'https://api.genome.ucsc.edu/getData/sequence?genome=mm10;chrom=chr17;start=39800000;end=39900000'
    open(cache, 'w').write(urllib.request.urlopen(u).read().decode())
seq = json.load(open(cache))['dna'].upper()
S0 = 39_800_000  # 0-based start of fetched window


def rc(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


# per-position map chr17 -> BK via unique k-mers (+ strand and - strand)
g2b = {}
for strand, q in (('+', seq), ('-', rc(seq))):
    for i in range(len(q) - K + 1):
        h = idx.get(q[i:i + K])
        if h and len(h) == 1:
            gpos = S0 + i if strand == '+' else S0 + len(seq) - 1 - i
            g2b[gpos] = (h[0], strand)
hit = sorted(g2b)
print(f'mm10 chr17:39.80-39.90Mb: {len(hit)} positions start a unique BK 31-mer')
if hit:
    # summarise runs
    runs = []
    for p in hit:
        if runs and p - runs[-1][1] <= 50:
            runs[-1][1] = p
        else:
            runs.append([p, p])
    for a, b in runs:
        if b - a > 300:
            print(f'  chr17:{a:,}-{b+K:,} ({b-a+K} bp) -> BK {g2b[a][0]+1}..{g2b[b][0]+1} strand {g2b[a][1]}')

# mm10 calls in the window, placed on BK
calls = []
for f in sorted(glob.glob('figshare_eccDNA_calls/Annotation/*.eccDNA.txt')):  # sorted: same order on every filesystem
    for l in list(open(f))[1:]:
        p = l.rstrip('\n').split('\t')
        if p[1] == 'chr17' and 39_800_000 <= int(p[2]) <= 39_900_000:
            calls.append((p[0], int(p[2]), int(p[3]), int(p[4]), int(p[5])))


def near(g):
    for d in range(0, 200):
        for x in (g + d, g - d):
            if x in g2b:
                return g2b[x][0] + 1
    return None


inrd = [(c, near(c[1]), near(c[2])) for c in calls]
rdn = [x for x in inrd if x[1] and x[2]]
print(f'mm10 window calls: {len(calls)}; with both ends mapping onto BK000964.3: {len(rdn)}')
with open('insilico/rdna_circles_mm10_chr17.tsv', 'w') as fh:
    fh.write('sample\tchr17_start\tchr17_end\tlength\tsplit_reads\tBK_pos_start\tBK_pos_end\n')
    for c, a, b in inrd:
        fh.write('\t'.join(map(str, list(c) + [a, b])) + '\n')
bkpos = collections.Counter((min(a, b) // 1000) for c, a, b in rdn)
print('BK kb bins of mm10 rDNA-like circles:', sorted(bkpos.items()))
ag = collections.Counter('aged' if c[0][-2] == 'A' else 'young' for c, a, b in rdn)
print('by age:', dict(ag))

# (b) endpoint repeat status for mm39 circles
rep = [len(idx.get(bk[i:i + K], [])) > 1 for i in range(len(bk) - K + 1)]


def in_rep(p):  # p 1-based BK
    w = rep[max(0, p - 1 - 30):p - 1 + 1]
    return any(w)


circ = list(csv.DictReader(open('insilico/rdna_circles_mm39.tsv'), delimiter='\t'))
both = sum(in_rep(int(c['BK_start'])) and in_rep(min(len(bk) - K, int(c['BK_end']))) for c in circ)
one = sum(in_rep(int(c['BK_start'])) or in_rep(min(len(bk) - K, int(c['BK_end']))) for c in circ)
print(f'\nmm39 rDNA circles: {len(circ)}; >=1 endpoint within 30bp of an intra-unit repeated 31-mer: {one}; both endpoints: {both}')
print(f'fraction of BK000964.3 positions covered by intra-unit repeated 31-mers: {sum(rep)/len(rep):.3f}')
