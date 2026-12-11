"""Calibrate byte conventions of the original pipeline's FASTA output by checking files whose
sha256 is recorded in GSE89274/results/pilot16/*/manifest.json.
Run from 'Circle-seq atlas/junction_pilot/ref_rebuild'."""
import hashlib, os

# Needs the companion bisulfite project (GSE89274 folder; not part of this repository): set GSE89274_DIR.
G = os.environ.get('GSE89274_DIR', r'..\..\..\GSE89274')
known = {
    r'reference\BK000964.3.fasta': 'a59d66510db81eb85faf41c0fe7f3a9baad12c20b3a969db9fbf88c6b84ee6e7',
    r'reference\bisulfite_index\BK000964.3.CT.fasta': 'de446c6062b312b975df5794e0d10da193a4f0b71bb208cc88366412a257de61',
    r'reference\bisulfite_index\BK000964.3.GA.fasta': '740d0c84367c4df7a48d2a0af863e9d0b3b73a2ff8b45ebd08c1d4ee816c4fbd',
    r'results\pilot\feasibility\dynamic_range\control_locus_expansion_v2\combined_v2_contigs.tsv': 'd7e66bac44c87872394cda164e39a990ea391ef9479f4776e12349deb488930a',
}
for rel, h in known.items():
    p = os.path.join(G, *rel.split('\\'))
    b = open(p, 'rb').read()
    got = hashlib.sha256(b).hexdigest()
    lines = b.split(b'\n')
    print(f'{rel}\n   sha256 match: {got == h}   CRLF: {b"\r\n" in b}   first line: {lines[0][:60]!r}   '
          f'line2 width: {len(lines[1].rstrip(b"\r"))}   ends with newline: {b.endswith(b"\n")}   has lowercase seq: {any(c in b for c in [b"a", b"c", b"g", b"t"]) if not rel.endswith("tsv") else "-"}')

c = open(os.path.join(G, 'results', 'pilot', 'feasibility', 'dynamic_range', 'control_locus_expansion_v2', 'control_loci_v2.fasta'), 'rb').read()
L = c.split(b'\n')
print('control_loci_v2.fasta: CRLF', b'\r\n' in c, 'header', L[0][:70], 'width', len(L[1].rstrip(b'\r')),
      'lowercase present', any(ch in b''.join(x for x in L if not x.startswith(b'>')) for ch in b'acgt'),
      'n records', c.count(b'>'))
