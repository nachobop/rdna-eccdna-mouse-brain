"""Place mm39 scaffold MU069435.1 onto the canonical mouse rDNA unit BK000964.3
by exact k-mer anchoring (no external aligner needed). Both strands tested.
Output: insilico/MU069435_to_BK000964_blocks.tsv  (collinear blocks)
Run from the 'Circle-seq atlas' folder."""
import collections


def fa(p):
    return ''.join(l.strip() for l in open(p) if not l.startswith('>')).upper()


def rc(s):
    return s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))


mu = fa('insilico/MU069435.1.fa')
bk = fa('insilico/BK000964.3.fa')
print('MU069435.1 length', len(mu), ' BK000964.3 length', len(bk))
gc = lambda s: (s.count('G') + s.count('C')) / max(1, len(s))
print(f'GC  MU069435.1 {gc(mu):.3f}   BK000964.3 {gc(bk):.3f}')

K = 31
bk_idx = collections.defaultdict(list)
for i in range(len(bk) - K + 1):
    bk_idx[bk[i:i + K]].append(i)

best = None
for strand, q in (('+', mu), ('-', rc(mu))):
    hits = []  # (q_pos, bk_pos) for unique k-mers
    for i in range(len(q) - K + 1):
        h = bk_idx.get(q[i:i + K])
        if h and len(h) == 1:
            hits.append((i, h[0]))
    # chain into diagonal blocks
    blocks = []
    for qi, bi in hits:
        d = bi - qi
        if blocks and blocks[-1][4] == d and qi <= blocks[-1][1] + 1:
            blocks[-1][1] = qi + K - 1
            blocks[-1][3] = bi + K - 1
        else:
            blocks.append([qi, qi + K - 1, bi, bi + K - 1, d])
    cov = sum(b[1] - b[0] + 1 for b in blocks)
    print(f'strand {strand}: unique-kmer hits {len(hits)}, blocks {len(blocks)}, query bp in blocks {cov}')
    if best is None or cov > best[1]:
        best = (strand, cov, blocks, q)

strand, cov, blocks, q = best
big = [b for b in blocks if b[1] - b[0] + 1 >= 200]
with open('insilico/MU069435_to_BK000964_blocks.tsv', 'w') as fh:
    fh.write('strand\tMU_start_1based\tMU_end\tBK_start_1based\tBK_end\tlen\n')
    for b in big:
        # convert query coords back to + strand of MU if needed
        if strand == '+':
            ms, me = b[0] + 1, b[1] + 1
        else:
            ms, me = len(mu) - b[1], len(mu) - b[0]
        fh.write(f'{strand}\t{ms}\t{me}\t{b[2]+1}\t{b[3]+1}\t{b[1]-b[0]+1}\n')
        print(f'  MU {ms:>6}-{me:<6}  ->  BK {b[2]+1:>6}-{b[3]+1:<6}  ({b[1]-b[0]+1} bp)')

# identity over the largest block
b = max(big, key=lambda b: b[1] - b[0])
qs, bs = q[b[0]:b[1] + 1], bk[b[2]:b[3] + 1]
print('largest block exact identity', sum(x == y for x, y in zip(qs, bs)) / len(qs))
