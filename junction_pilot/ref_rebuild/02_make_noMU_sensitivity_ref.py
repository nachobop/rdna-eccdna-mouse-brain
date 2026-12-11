"""SENSITIVITY reference only (not the frozen reference): combined_v2 minus the single contig
decoy_chrUn_MU069435v1_1_31429, which is 100% identical to BK000964.3 12,252-43,380 and therefore makes
69% of the rDNA unit unassignable (MAPQ ~0) under competitive mapping. All other 421 contigs byte-identical.
Run from junction_pilot/ref_rebuild."""
import hashlib
DROP = 'decoy_chrUn_MU069435v1_1_31429'
recs, cur = [], None
for l in open('combined_v2_unconverted.fasta'):
    if l.startswith('>'):
        cur = [l]; recs.append(cur)
    else:
        cur.append(l)
keep = [r for r in recs if r[0][1:].strip() != DROP]
assert len(recs) == 422 and len(keep) == 421
b = ''.join(''.join(r) for r in keep).encode()
open('combined_v2_noMU_SENSITIVITY.fasta', 'wb').write(b)
h = hashlib.sha256(b).hexdigest()
open('combined_v2_noMU_SENSITIVITY.fasta.sha256', 'w').write(f'{h}  combined_v2_noMU_SENSITIVITY.fasta\n')
print('421 contigs written', h)
