#!/usr/bin/env python3
"""Non-canonical rDNA junction pilot on Circle-seq (PRJNA1012841) -- junction caller.

Aligner: bowtie2 2.5.5 (the lab's existing mingw build). Official minimap2 / bwa-mem2 releases are
Linux-only and this machine has no compiler or WSL, so split reads are recovered in two passes:
  pass 1  bowtie2 --local, paired, against the verified unconverted combined_v2 reference
  pass 2  every soft-clipped segment >= MIN_SEG bp is re-aligned end-to-end (bowtie2 -U)
A split read = primary segment + re-aligned clip segment, both MAPQ >= MIN_MAPQ.
No bisulfite steps (no in-silico conversion of reads or reference, no methylation calling).

Subcommands
  extract  <pass1.sam> <outdir>        -> primaries.tsv.gz, clips.fq
  classify <outdir> <clips.sam> <ref>  -> junctions.tsv.gz, summary.json
"""
import sys, os, re, gzip, json, collections

L = 45306                      # BK000964.3
ROTATE = 20000                 # combined_v2 rotate_offset (pipeline ROTATE)
RDNA = 'BK000964.3'
MIN_SEG = 30                   # min aligned bp for each split segment
MIN_MAPQ = 20
MAX_INSERT = 1000              # concordant-insert ceiling (library insert 259-306 bp)
THRESH = (500, 1000, 5000)     # non-canonical distance thresholds; 1000 = primary
CANON_TOL = 50                 # |d_c| <= 50 -> canonical / trivially adjacent
ADAPTERS = ('AAGTCGGAGGCCAAG', 'AAGTCGGATCGTAGC', 'AGATCGGAAGAGC', 'CTGTCTCTTATA')
CIG = re.compile(r'(\d+)([MIDNSHP=X])')


def canonical(rotpos):  # identical to GSE89274/pipeline/pilot_pipeline.py
    return ((rotpos - 1 + ROTATE - 1) % L) + 1


def revcomp(s):
    return s.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]


def rc_adapters():
    return ADAPTERS + tuple(revcomp(a) for a in ADAPTERS)


def parse_cigar(c):
    ops = [(int(n), o) for n, o in CIG.findall(c)]
    cl = ops[0][0] if ops and ops[0][1] == 'S' else 0
    cr = ops[-1][0] if len(ops) > 1 and ops[-1][1] == 'S' else 0
    reflen = sum(n for n, o in ops if o in 'MD=XN')
    alen = sum(n for n, o in ops if o in 'MI=X')
    return cl, cr, reflen, alen


def trim_adapter(seg, side):
    """Return the part of a clipped segment adjacent to the aligned block, cut at the first adapter hit."""
    best = None
    for a in rc_adapters():
        k = a[:12]
        i = seg.find(k) if side == 'R' else seg.rfind(k)
        if i >= 0:
            best = i if best is None else (min(best, i) if side == 'R' else max(best, i))
    if best is None:
        return seg, False
    return (seg[:best], True) if side == 'R' else (seg[best + 12:], True)


# ------------------------------------------------------------------ extract
def extract(sam, outdir):
    os.makedirs(outdir, exist_ok=True)
    prim = gzip.open(os.path.join(outdir, 'primaries.tsv.gz'), 'wt', compresslevel=3)
    prim.write('qname\tmate\tflag\tcontig\tstart\tend\tstrand\tmapq\tcigar\tclipL\tclipR\n')
    fq = open(os.path.join(outdir, 'clips.fq'), 'w')
    n = collections.Counter()
    with open(sam) as fh:
        for line in fh:
            if line[0] == '@':
                continue
            f = line.split('\t', 11)
            flag = int(f[1])
            if flag & 0x4 or flag & 0x900:
                continue
            mate = 1 if flag & 0x40 else (2 if flag & 0x80 else 0)
            cl, cr, reflen, alen = parse_cigar(f[5])
            start = int(f[3]); end = start + reflen - 1
            strand = '-' if flag & 0x10 else '+'
            prim.write(f'{f[0]}\t{mate}\t{flag}\t{f[2]}\t{start}\t{end}\t{strand}\t{f[4]}\t{f[5]}\t{cl}\t{cr}\n')
            n['primary'] += 1
            if int(f[4]) < MIN_MAPQ or alen < MIN_SEG:
                continue
            seq, qual = f[9], f[10]
            for side, clen in (('L', cl), ('R', cr)):
                if clen < MIN_SEG:
                    continue
                s = seq[:clen] if side == 'L' else seq[-clen:]
                q = qual[:clen] if side == 'L' else qual[-clen:]
                t, had = trim_adapter(s, side)
                if had:
                    n['clip_adapter_trimmed'] += 1
                    if side == 'R':
                        q = q[:len(t)]
                    else:
                        q = q[len(q) - len(t):]
                if len(t) < MIN_SEG:
                    n['clip_too_short_after_trim'] += 1
                    continue
                fq.write(f'@{f[0]}|{mate}|{side}|{len(t)}\n{t}\n+\n{q}\n')
                n['clips_written'] += 1
    prim.close(); fq.close()
    json.dump(n, open(os.path.join(outdir, 'extract_counts.json'), 'w'), indent=1)
    print(json.dumps(n))


# ------------------------------------------------------------------ classify
def load_ref(path):
    seqs, name = {}, None
    for l in open(path):
        l = l.strip()
        if l.startswith('>'):
            name = l[1:].split()[0]; seqs[name] = []
        else:
            seqs[name].append(l)
    return {k: ''.join(v) for k, v in seqs.items()}


def category(contig):
    if contig == RDNA:
        return 'rdna'
    return 'control' if contig.startswith('ctrl2_') else 'decoy'


def dist_class(d):
    """d = (B - A - 1) mod L for a same-orientation rDNA->rDNA join."""
    dc = min(d, L - d)
    if dc <= CANON_TOL:
        return 'adjacent', dc
    if dc <= 1000:
        return 'small_indel', dc
    return 'noncanonical', dc


def microhomology(ref, A, B):
    """A, B are 1-based canonical positions on the circular unit (A joined to B)."""
    g = lambda p: ref[(p - 1) % L]
    r = 0
    while r < 50 and g(A + 1 + r) == g(B + r):
        r += 1
    l = 0
    while l < 50 and g(A - l) == g(B - 1 - l):
        l += 1
    return l + r


def classify(outdir, clips_sam, refpath):
    ref = load_ref(refpath)
    canon_seq = ref[RDNA][L - ROTATE + 1:] + ref[RDNA][:L - ROTATE + 1]  # back to canonical order
    # repeat mask: canonical positions inside a 31-mer occurring >1x within the unit (both strands)
    K = 31
    circ = canon_seq + canon_seq[:K - 1]
    cnt = collections.Counter(circ[i:i + K] for i in range(L))
    cnt.update(revcomp(circ[i:i + K]) for i in range(L))
    rep = bytearray(L)
    for i in range(L):
        if cnt[circ[i:i + K]] > 1:
            for j in range(i, i + K):
                rep[j % L] = 1
    in_rep = lambda p: any(rep[(p - 1 + o) % L] for o in range(-30, 31))

    # primaries
    prim = {}
    frag = collections.defaultdict(dict)
    with gzip.open(os.path.join(outdir, 'primaries.tsv.gz'), 'rt') as fh:
        next(fh)
        for l in fh:
            q, mate, flag, ctg, s, e, st, mq, cig, cl, cr = l.rstrip('\n').split('\t')
            rec = (ctg, int(s), int(e), st, int(mq))
            frag[q][int(mate)] = rec
            prim[(q, int(mate))] = rec

    # fragment-level dedup key: both mates' contig/5'pos/strand
    def fkey(q):
        m = frag[q]
        parts = []
        for k in (1, 2):
            if k in m:
                c, s, e, st, mq = m[k]
                parts.append((c, s if st == '+' else e, st))
            else:
                parts.append(None)
        return tuple(sorted(parts, key=lambda x: str(x)))

    seen = set(); keep = set()
    for q in frag:
        k = fkey(q)
        if k not in seen:
            seen.add(k); keep.add(q)
    n_frag_raw = len(frag); n_frag_dedup = len(keep)

    def good(rec):
        return rec is not None and rec[4] >= MIN_MAPQ

    denom = collections.Counter()
    for q in keep:
        m = frag[q]
        cats = {category(r[0]) for r in m.values() if good(r)}
        if cats:
            denom['mapped_fragments'] += 1
        for c in cats:
            denom[f'{c}_fragments'] += 1

    J = []  # junction records

    # ---- split reads
    with open(clips_sam) as fh:
        for line in fh:
            if line[0] == '@':
                continue
            f = line.split('\t', 11)
            q, mate, side, seglen = f[0].split('|')
            mate = int(mate)
            if q not in keep:
                continue
            flag = int(f[1])
            P = prim.get((q, mate))
            if P is None:
                continue
            if flag & 0x4 or int(f[4]) < MIN_MAPQ:
                J.append(dict(q=q, kind='split', cls='unplaced_clip' if flag & 0x4 else 'lowmapq_clip',
                              catA=category(P[0]), catB='NA'))
                continue
            _, _, reflen, _ = parse_cigar(f[5])
            sc, ss, se = f[2], int(f[3]), int(f[3]) + reflen - 1
            sst = '-' if flag & 0x10 else '+'
            pc, ps, pe, pst, pmq = P
            same = (sst == '+')
            # donor A -> acceptor B in reference-forward orientation of the primary
            if side == 'R':
                A_c, A = pc, pe
                B_c, B = sc, (ss if same else se)
            else:
                A_c, A = sc, (se if same else ss)
                B_c, B = pc, ps
            rec = dict(q=q, kind='split', catA=category(A_c), catB=category(B_c), contigA=A_c, contigB=B_c,
                       rotA=A, rotB=B, same_orient=same, seglen=int(seglen))
            if A_c == RDNA and B_c == RDNA:
                cA, cB = canonical(A), canonical(B)
                rec.update(canA=cA, canB=cB)
                straddle = (A > L - 300 and B < 300) if (side == 'R' or side == 'L') else False
                if same:
                    d = (cB - cA - 1) % L
                    cls, dc = dist_class(d)
                    if cls == 'adjacent':
                        cls = 'canonical_rotation_break' if straddle else 'adjacent_trivial'
                    rec.update(d=d, dc=dc, cls=cls, mh=microhomology(canon_seq, cA, cB),
                               subtype=('deletion' if d <= L // 2 else 'duplication_or_backsplice'))
                else:
                    dc = min((cB - cA) % L, (cA - cB) % L)
                    rec.update(dc=dc, cls='inverted' if dc > CANON_TOL else 'inverted_foldback', mh='NA')
                rec['rep'] = int(in_rep(cA) or in_rep(cB))
            elif A_c == B_c:
                # within a non-rDNA contig: same class of event, for reference only
                d = abs(B - A) if same else abs(B - A)
                rec.update(cls=('intra_contig_adjacent' if d <= CANON_TOL + 1 else 'intra_contig_rearranged'))
            else:
                rec.update(cls='inter_contig')
            J.append(rec)

    # ---- discordant pairs (both mates MAPQ >= MIN_MAPQ)
    for q in keep:
        m = frag[q]
        if 1 not in m or 2 not in m or not (good(m[1]) and good(m[2])):
            continue
        a, b = m[1], m[2]
        if a[0] != b[0]:
            J.append(dict(q=q, kind='pair', cls='inter_contig', catA=category(a[0]), catB=category(b[0]),
                          contigA=a[0], contigB=b[0]))
            continue
        if a[0] != RDNA:
            continue
        if a[3] == b[3]:
            ca, cb = canonical(a[1]), canonical(b[1])
            dc = min((cb - ca) % L, (ca - cb) % L)
            J.append(dict(q=q, kind='pair', catA='rdna', catB='rdna', canA=ca, canB=cb, dc=dc,
                          cls='inverted' if dc > MAX_INSERT else 'inverted_close'))
            continue
        plus, minus = (a, b) if a[3] == '+' else (b, a)
        x, y = canonical(plus[1]), canonical(minus[2])
        ins = (y - x) % L + 1
        if ins <= MAX_INSERT:
            straddle = plus[1] > minus[2]  # concordant on the circle but crossing the contig end
            if straddle:
                J.append(dict(q=q, kind='pair', catA='rdna', catB='rdna', canA=x, canB=y, ins=ins,
                              cls='canonical_rotation_break'))
            continue
        rec = dict(q=q, kind='pair', catA='rdna', catB='rdna', canA=x, canB=y, ins=ins)
        for T in THRESH:
            rec[f'nc{T}'] = int(MAX_INSERT + T < ins < L - T)
        rec['cls'] = 'noncanonical' if rec['nc1000'] else 'small_indel'
        rec['rep'] = int(in_rep(x) or in_rep(y))
        J.append(rec)

    # ---- summarise
    for r in J:
        if r.get('cls') == 'noncanonical' and r['kind'] == 'split':
            for T in THRESH:
                r[f'nc{T}'] = int(r['dc'] > T)
    cols = sorted({k for r in J for k in r})
    with gzip.open(os.path.join(outdir, 'junctions.tsv.gz'), 'wt') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in J:
            fh.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')

    S = dict(fragments_raw=n_frag_raw, fragments_dedup=n_frag_dedup, **denom)
    cc = collections.Counter((r['kind'], r['cls']) for r in J)
    S['counts'] = {f'{k}:{c}': v for (k, c), v in sorted(cc.items())}
    # fragment-level unions
    def frags(pred):
        return len({r['q'] for r in J if pred(r)})
    rd = lambda r: r.get('catA') == 'rdna' and r.get('catB') == 'rdna'
    for T in THRESH:
        S[f'rdna_noncanonical_fragments_T{T}'] = frags(lambda r, T=T: rd(r) and r.get(f'nc{T}') == 1)
    S['rdna_noncanonical_fragments_T1000_norepeat'] = frags(lambda r: rd(r) and r.get('nc1000') == 1 and r.get('rep') == 0)
    S['rdna_inverted_fragments'] = frags(lambda r: rd(r) and r.get('cls') == 'inverted')
    S['rdna_inverted_foldback_fragments'] = frags(lambda r: rd(r) and r.get('cls') in ('inverted_foldback', 'inverted_close'))
    S['rdna_small_indel_fragments'] = frags(lambda r: rd(r) and r.get('cls') == 'small_indel')
    S['rdna_canonical_rotation_break_fragments'] = frags(lambda r: rd(r) and r.get('cls') == 'canonical_rotation_break')
    inter = [r for r in J if r.get('cls') == 'inter_contig']
    S['inter_contig_fragments'] = len({r['q'] for r in inter})
    pairs = collections.Counter(tuple(sorted((r['catA'], r['catB']))) for r in inter)
    S['inter_contig_by_category'] = {f'{a}-{b}': v for (a, b), v in sorted(pairs.items())}
    S['inter_contig_fragments_excl_rdna_decoy'] = len({r['q'] for r in inter if {r['catA'], r['catB']} != {'rdna', 'decoy'}})
    S['rdna_unplaced_clip_fragments'] = frags(lambda r: r.get('cls') == 'unplaced_clip' and r.get('catA') == 'rdna')
    nc = [r for r in J if rd(r) and r.get('nc1000') == 1]
    S['noncanonical_split_microhomology'] = collections.Counter(str(min(int(r['mh']), 10)) for r in nc if r['kind'] == 'split')
    json.dump(S, open(os.path.join(outdir, 'summary.json'), 'w'), indent=1)
    print(json.dumps(S, indent=1))


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'extract':
        extract(sys.argv[2], sys.argv[3])
    elif cmd == 'classify':
        classify(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        sys.exit(__doc__)
