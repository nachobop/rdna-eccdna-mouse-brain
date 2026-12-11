"""Post-hoc: is rDNA signal enriched above linear carryover?

Uses only existing tables (results/per_sample_*.tsv, validation/mappability_*.tsv, the rebuilt
reference). Per sample:
  rDNA density    = rDNA fragments / effective observable rDNA length (kb)
  control density = control fragments / 75 kb
  E = rDNA density / control density  -> compare with rDNA copy number per haploid genome (100-300 [U])
If E <= CN, the rDNA reads are explainable by linear array DNA surviving digestion at the same rate
as single-copy linear DNA. Linear share of rDNA signal ~= min(1, CN / E).

Effective rDNA length: primary = sum over 100-bp bins of the fraction of tiled 150-bp reads that reach
MAPQ>=20 on BK000964.3 (read-level mappability). Bounds: the 'observable' bins only (lower length ->
higher E) and the full 45,306-bp unit (upper length -> lower E).
Control catchment: primary 75 kb; bound 75 x 1.22 kb (a fragment is counted if either mate
overlaps a 1-kb window by ~30 bp, insert ~280 bp), which lowers control density -> raises E.
"""
import csv, math, os

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results')
L = 45306
CTRL_KB = 75.0
CTRL_KB_CATCH = 75 * 1.22
GENOME_KB = 2_728_222  # mm39 total length / 1e3, for the undigested-background sanity check
CNS = (100, 200, 300)


def eff_len(variant):
    rows = list(csv.DictReader(open(os.path.join(HERE, 'validation', f'mappability_{variant}.tsv')), delimiter='\t'))
    frac = sum(float(r['frac_reads_MAPQ20_on_BK']) * (int(r['bin_end']) - int(r['bin_start']) + 1) for r in rows)
    obs = sum((int(r['bin_end']) - int(r['bin_start']) + 1) for r in rows if r['observable'] == '1')
    return min(frac, L) / 1e3, min(obs, L) / 1e3


def poisson_ci(k, z=1.96):  # Wilson-type approx on log scale, fine for k >> 1
    se = 1 / math.sqrt(k)
    return math.exp(-z * se), math.exp(z * se)


out = []
lines = []
for variant in ('frozen', 'noMU'):
    Lfrac, Lobs = eff_len(variant)
    lines.append(f'\n=== {variant}: effective rDNA length {Lfrac:.2f} kb (mappability-weighted), '
                 f'{Lobs:.1f} kb (observable bins), {L/1e3:.1f} kb (full unit)')
    rows = list(csv.DictReader(open(os.path.join(RES, f'per_sample_{variant}.tsv')), delimiter='\t'))
    groups = {}
    for r in rows:
        rd, ct, rp = int(r['rdna_fragments']), int(r['control_fragments']), int(r['read_pairs_total'])
        d_r, d_c = rd / Lfrac, ct / CTRL_KB
        E = d_r / d_c
        E_lo = (rd / L * 1e3) / d_c                         # full-unit length: most conservative
        E_hi = (rd / Lobs) / (ct / CTRL_KB_CATCH)          # observable-only length + control catchment
        lo_c, hi_c = poisson_ci(ct)
        rec = dict(variant=variant, sample=r['sample'], run=r['run'], age=r['age'],
                   rdna_fragments=rd, control_fragments=ct,
                   rdna_per_kb=round(d_r, 1), control_per_kb=round(d_c, 2),
                   enrichment_E=round(E, 1), E_poisson95_lo=round(E / hi_c, 1), E_poisson95_hi=round(E / lo_c, 1),
                   E_bound_low=round(E_lo, 1), E_bound_high=round(E_hi, 1),
                   control_per_kb_undigested_expect=round(rp / GENOME_KB, 1),
                   control_vs_undigested=round(d_c / (rp / GENOME_KB), 2))
        for cn in CNS:
            rec[f'linear_share_CN{cn}'] = round(min(1.0, cn / E), 2)
        out.append(rec)
        g = groups.setdefault(r['age'], dict(rd=0, ct=0, Es=[]))
        g['rd'] += rd; g['ct'] += ct; g['Es'].append(E)
        lines.append(f"{r['sample']:5s} {r['age']:6s} rDNA {rd:6d} ({d_r:7.1f}/kb)  ctrl {ct:5d} ({d_c:5.2f}/kb)  "
                     f"E = {E:6.1f} [Poisson {E/hi_c:.1f}-{E/lo_c:.1f}; length/catchment bounds {E_lo:.1f}-{E_hi:.1f}]  "
                     f"linear share @CN100/200/300 = {rec['linear_share_CN100']}/{rec['linear_share_CN200']}/{rec['linear_share_CN300']}  "
                     f"ctrl vs undigested genome = {rec['control_vs_undigested']}")
    for age, g in groups.items():
        E_pool = (g['rd'] / Lfrac) / (g['ct'] / CTRL_KB)
        lines.append(f"  {age:6s} pooled E = {E_pool:.1f}; per-sample {', '.join(f'{e:.1f}' for e in g['Es'])}")

# Region split: frozen counts = 45S-region (+promoter); noMU minus frozen = the IGS bins that noMU adds
# (MU069435 lies at 12,252-43,380, outside the frozen-observable runs, so 45S assignment is unchanged).
Lf, _ = eff_len('frozen'); Ln, _ = eff_len('noMU')
fz = {r['sample']: r for r in out if r['variant'] == 'frozen'}
nm = {r['sample']: r for r in out if r['variant'] == 'noMU'}
lines.append(f'\n=== region split (45S = frozen-observable {Lf:.2f} kb; IGS-added = {Ln - Lf:.2f} kb), controls from noMU run')
for s in fz:
    d_c = nm[s]['control_fragments'] / CTRL_KB
    e45 = fz[s]['rdna_fragments'] / Lf / d_c
    eigs = (nm[s]['rdna_fragments'] - fz[s]['rdna_fragments']) / (Ln - Lf) / d_c
    nm[s]['E_45S_region'] = round(e45, 1); nm[s]['E_IGS_added'] = round(eigs, 1)
    fz[s]['E_45S_region'] = round(e45, 1); fz[s]['E_IGS_added'] = round(eigs, 1)
    lines.append(f"{s:5s} {fz[s]['age']:6s} E_45S = {e45:6.1f}   E_IGS = {eigs:6.1f}   45S/IGS = {e45 / eigs:.2f}")

with open(os.path.join(RES, 'linear_carryover.tsv'), 'w', newline='') as fh:
    w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter='\t')
    w.writeheader(); w.writerows(out)
open(os.path.join(RES, 'linear_carryover.txt'), 'w').write(__doc__ + '\n'.join(lines) + '\n')
print('\n'.join(lines))
