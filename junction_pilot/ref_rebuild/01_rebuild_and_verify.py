"""Rebuild the UNCONVERTED combined_v2 reference (422 contigs) and prove identity with the frozen
bisulfite reference by applying the pipeline's C->T conversion and matching sha256 601dc233...04ed.
Nothing is accepted unless the checksum matches exactly.
Sources: contig list (control_loci/combined_v2_contigs.tsv, checksum-verified), BK000964.3 (insilico/BK000964.3.fa,
byte-identical to GSE89274/reference/BK000964.3.fasta, sha256 a59d6651...), mm39 sequence from the UCSC API
(mm39_cache/<contig>.json, one getData/sequence response per contig; NOT shipped in this repository).
The offline check junction_pilot/verify_reference.py re-proves the checksum match from the shipped FASTA.
Run from 'Circle-seq atlas/junction_pilot/ref_rebuild'."""
import csv, hashlib, json, itertools, sys

FROZEN_CT = '601dc233112591b9b956126421f89752d553227c25f1429d00008555cc9904ed'
FROZEN_GA = '3e11027508ee745451ae0c88fcd04daa58f67afd50d08b10a91b7d02141f8d95'
REPO = '../..'  # repository root; originally r'..\..\..\GSE89274' (companion bisulfite project)
contigs = list(csv.DictReader(open(REPO + '/control_loci/combined_v2_contigs.tsv'), delimiter='\t'))
bk = ''.join(l.strip() for l in open(REPO + '/insilico/BK000964.3.fa') if not l.startswith('>'))

raw = {}
for c in contigs:
    if c['category'] == 'rdna':
        s = bk.upper(); off = int(c['rotate_offset'])
        raw[c['contig']] = s[off - 1:] + s[:off - 1]
    else:
        raw[c['contig']] = json.load(open(f"mm39_cache/{c['contig']}.json"))['dna']
    assert len(raw[c['contig']]) == int(c['length']), (c['contig'], len(raw[c['contig']]), c['length'])
print('all 422 contig lengths match the manifest')

# cross-check controls against the archived control_loci_v2.fasta
arch, name = {}, None
for l in open(REPO + '/control_loci/control_loci_v2.fasta'):
    l = l.strip()
    if l.startswith('>'): name = l[1:]; arch[name] = ''
    else: arch[name] += l
same = sum(arch[k] == raw[k] for k in arch); same_ci = sum(arch[k].upper() == raw[k].upper() for k in arch)
print(f'controls identical to archived control_loci_v2.fasta: exact {same}/75, case-insensitive {same_ci}/75')


def render(seqs, width, nl, trailing=True):
    out = []
    for c in contigs:
        s = seqs[c['contig']]
        out.append('>' + c['contig'])
        out.extend(s[i:i + width] for i in range(0, len(s), width))
    return (nl.join(out) + (nl if trailing else '')).encode()


hit = None
for case, width, nl in itertools.product(['upper', 'asis'], [80, 60, 70], ['\r\n', '\n']):
    base = {k: (v.upper() if case == 'upper' else v) for k, v in raw.items()}
    for conv in ['C>T', 'Cc>Tt']:
        ct = {k: (v.replace('C', 'T') if conv == 'C>T' else v.replace('C', 'T').replace('c', 't')) for k, v in base.items()}
        h = hashlib.sha256(render(ct, width, nl)).hexdigest()
        if h == FROZEN_CT:
            hit = (case, width, nl, conv, base)
            print(f'MATCH combined_CT: case={case} width={width} newline={nl!r} conversion={conv}')
            break
    if hit: break

if not hit:
    print('NO MATCH: rebuilt reference is NOT proven identical to frozen combined_v2. STOP.')
    sys.exit(1)

case, width, nl, conv, base = hit
ga = {k: (v.replace('G', 'A') if conv == 'C>T' else v.replace('G', 'A').replace('g', 'a')) for k, v in base.items()}
hga = hashlib.sha256(render(ga, width, nl)).hexdigest()
print('combined_GA check:', 'MATCH' if hga == FROZEN_GA else f'mismatch {hga}')

# write the unconverted reference, uppercase (aligner input), LF, 80 col
unconv = {k: v.upper() for k, v in raw.items()}
b = render(unconv, 80, '\n')
open('combined_v2_unconverted.fasta', 'wb').write(b)
h = hashlib.sha256(b).hexdigest()
open('combined_v2_unconverted.fasta.sha256', 'w').write(f'{h}  combined_v2_unconverted.fasta\n')
with open('VERIFICATION.txt', 'w') as f:
    f.write(f'combined_v2 rebuilt {len(contigs)} contigs: ' +
            ', '.join(f"{k}={v}" for k, v in sorted(__import__('collections').Counter(c['category'] for c in contigs).items())) + '\n')
    f.write(f'C->T of rebuild ({case}, width {width}, newline {nl!r}, {conv}) sha256 == frozen combined_CT {FROZEN_CT}: True\n')
    f.write(f'G->A of rebuild sha256 == frozen combined_GA {FROZEN_GA}: {hga == FROZEN_GA}\n')
    f.write(f'unconverted aligner reference sha256 {h} (uppercased; sequence content unmodified)\n')
print('wrote combined_v2_unconverted.fasta', h)
