#!/usr/bin/env python3
"""Offline proof that the shipped aligner reference is the frozen combined_v2 reference.

ref_rebuild/01_rebuild_and_verify.py rebuilt combined_v2 from public sequence (needs the UCSC mm39
cache, not shipped). This script needs only files in this repository. It checks that
  1. the contigs, order and lengths match control_loci/combined_v2_contigs.tsv;
  2. the rDNA contig is BK000964.3 (insilico/BK000964.3.fa) rotated at position 20,000;
  3. the 75 control contigs equal control_loci/control_loci_v2.fasta (case-insensitive);
  4. C->T and G->A conversions, rendered as the original pipeline wrote FASTA (80 columns, CRLF),
     hash to the sha256 of the frozen bisulfite references used in the companion project;
  5. both shipped FASTAs match their .sha256 files, and noMU = frozen minus decoy_chrUn_MU069435v1.
Exits non-zero on any failure."""
import csv
import hashlib
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RR = os.path.join(HERE, 'ref_rebuild')
FROZEN_CT = '601dc233112591b9b956126421f89752d553227c25f1429d00008555cc9904ed'
FROZEN_GA = '3e11027508ee745451ae0c88fcd04daa58f67afd50d08b10a91b7d02141f8d95'
DROP = 'decoy_chrUn_MU069435v1_1_31429'


def read_fasta(path):
    recs, order, name = {}, [], None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:]; order.append(name); recs[name] = []
        elif line:
            recs[name].append(line)
    return order, {k: ''.join(v) for k, v in recs.items()}


def render(order, seqs, width=80, nl='\r\n'):
    out = []
    for k in order:
        out.append('>' + k)
        out.extend(seqs[k][i:i + width] for i in range(0, len(seqs[k]), width))
    return (nl.join(out) + nl).encode()


def sha(b):
    return hashlib.sha256(b).hexdigest()


checks = []


def check(label, ok):
    checks.append(ok)
    print(('PASS ' if ok else 'FAIL ') + label)


unconv = os.path.join(RR, 'combined_v2_unconverted.fasta')
nomu = os.path.join(RR, 'combined_v2_noMU_SENSITIVITY.fasta')
for path in (unconv, nomu):
    want = open(path + '.sha256').read().split()[0]
    check(f'{os.path.basename(path)} sha256 matches its .sha256 file', sha(open(path, 'rb').read()) == want)

order, seq = read_fasta(unconv)
contigs = list(csv.DictReader(open(os.path.join(ROOT, 'control_loci', 'combined_v2_contigs.tsv')), delimiter='\t'))
check(f'{len(order)} contigs, same order as combined_v2_contigs.tsv', [c['contig'] for c in contigs] == order)
check('every contig length matches the manifest', all(len(seq[c['contig']]) == int(c['length']) for c in contigs))

bk = ''.join(l.strip() for l in open(os.path.join(ROOT, 'insilico', 'BK000964.3.fa')) if not l.startswith('>')).upper()
check('rDNA contig == BK000964.3 rotated at 20,000', seq['BK000964.3'] == bk[19999:] + bk[:19999])

_, ctrl = read_fasta(os.path.join(ROOT, 'control_loci', 'control_loci_v2.fasta'))
same = sum(ctrl[k].upper() == seq[k] for k in ctrl)
check(f'control contigs identical to control_loci_v2.fasta: {same}/{len(ctrl)}', same == len(ctrl) == 75)

ct = {k: v.replace('C', 'T') for k, v in seq.items()}
ga = {k: v.replace('G', 'A') for k, v in seq.items()}
check('C->T conversion hashes to frozen combined_CT ' + FROZEN_CT[:12] + '...', sha(render(order, ct)) == FROZEN_CT)
check('G->A conversion hashes to frozen combined_GA ' + FROZEN_GA[:12] + '...', sha(render(order, ga)) == FROZEN_GA)

order2, seq2 = read_fasta(nomu)
check('noMU = frozen minus ' + DROP, order2 == [k for k in order if k != DROP] and all(seq2[k] == seq[k] for k in order2))

print(f'\n{sum(checks)}/{len(checks)} checks passed')
sys.exit(0 if all(checks) else 1)
