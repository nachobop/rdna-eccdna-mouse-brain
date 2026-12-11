#!/usr/bin/env python3
"""Aggregate per-sample results -> results/per_sample_<variant>.tsv, results/breakpoints_<variant>.tsv,
results/breakpoint_clustering_<variant>.txt. Descriptive only (n = 2 per age group).
Run from junction_pilot/."""
import os, json, gzip, csv, collections, math

HERE = os.path.dirname(os.path.abspath(__file__))
SAMPLES = [('SRR25905167', 'CbY1', 'young'), ('SRR25905189', 'CbY2', 'young'),
           ('SRR25905243', 'CbA1', 'aged'), ('SRR25905209', 'CbA5', 'aged')]
L = 45306
meta = {r['run']: r for r in csv.DictReader(open(os.path.join(HERE, '..', 'metadata', 'sample_metadata_PRJNA1012841.tsv'), encoding='utf-8-sig'), delimiter='\t')}
ecc = {r['sample']: r for r in csv.DictReader(open(os.path.join(HERE, '..', 'insilico', 'rdna_circles_per_sample.tsv')), delimiter='\t')}
os.makedirs(os.path.join(HERE, 'results'), exist_ok=True)
landmarks = [r for r in csv.DictReader(open(os.path.join(HERE, 'validation', 'rdna_landmarks.tsv')), delimiter='\t')]
WINDOWS = {  # canonical windows for clustering test
    "RFB: 3'ETS Sal-box cluster T1-T9 (13,400-14,100)": [(13400, 14100)],
    'T0 + promoter/UCE + TSS (45,100-45,306 & 1-200)': [(45100, 45306), (1, 200)],
    'spacer-promoter Sal box (43,250-43,500)': [(43250, 43500)],
}


def binom_sf(k, n, p):  # P(X >= k)
    from scipy.stats import binom
    return float(binom.sf(k - 1, n, p))


for variant in ('frozen', 'noMU'):
    mp = [r for r in csv.DictReader(open(os.path.join(HERE, 'validation', f'mappability_{variant}.tsv')), delimiter='\t')]
    obs = set()
    for r in mp:
        if r['observable'] == '1':
            obs.update(range(int(r['bin_start']), int(r['bin_end']) + 1))
    rows, bps, evrows = [], [], []
    for run, sid, age in SAMPLES:
        d = os.path.join(HERE, 'samples', run, variant)
        if not os.path.exists(os.path.join(d, 'summary.json')):
            continue
        S = json.load(open(os.path.join(d, 'summary.json')))
        E = json.load(open(os.path.join(d, 'extract_counts.json')))
        pairs = int(meta[run]['read_pairs'])
        rd = S.get('rdna_fragments', 0); mapped = S.get('mapped_fragments', 0)
        nc = S['rdna_noncanonical_fragments_T1000']
        inter = S['inter_contig_fragments_excl_rdna_decoy']; inter_all = S['inter_contig_fragments']
        r_nc = 1e6 * nc / rd if rd else float('nan')
        r_int = 1e6 * inter / mapped if mapped else float('nan')
        r_int_all = 1e6 * inter_all / mapped if mapped else float('nan')
        rows.append(dict(run=run, sample=sid, age=age, read_pairs_total=pairs,
                         fragments_aligned_dedup=S['fragments_dedup'], fragments_aligned_raw=S['fragments_raw'],
                         dup_rate=round(1 - S['fragments_dedup'] / S['fragments_raw'], 4) if S['fragments_raw'] else '',
                         mapped_fragments_mapq20=mapped, rdna_fragments=rd, decoy_fragments=S.get('decoy_fragments', 0),
                         control_fragments=S.get('control_fragments', 0),
                         rdna_nc_T500=S['rdna_noncanonical_fragments_T500'], rdna_nc_T1000=nc,
                         rdna_nc_T5000=S['rdna_noncanonical_fragments_T5000'],
                         rdna_nc_T1000_norepeat=S['rdna_noncanonical_fragments_T1000_norepeat'],
                         rdna_inverted=S['rdna_inverted_fragments'], rdna_foldback=S['rdna_inverted_foldback_fragments'],
                         rdna_small_indel=S['rdna_small_indel_fragments'],
                         rdna_canonical_rotation_break=S['rdna_canonical_rotation_break_fragments'],
                         inter_contig_excl_rdna_decoy=inter, inter_contig_all=inter_all,
                         inter_by_category=json.dumps(S['inter_contig_by_category']),
                         rdna_nc_per_1e6_rdna=round(r_nc, 2), inter_per_1e6_mapped=round(r_int, 2),
                         normalized_ratio=round(r_nc / r_int, 4) if r_int else 'NA',
                         normalized_ratio_all_inter=round(r_nc / r_int_all, 4) if r_int_all else 'NA',
                         published_total_eccDNA_mm39=ecc[sid]['total_ecc_mm39'],
                         published_chrM_eccDNA_mm39=ecc[sid]['chrM_ecc_mm39'],
                         clips_adapter_trimmed=E.get('clip_adapter_trimmed', 0)))
        # ---- POST-HOC event-level metrics (added after sample 1 showed RCA-amplified recurrent junctions) ----
        with gzip.open(os.path.join(d, 'junctions.tsv.gz'), 'rt') as fh:
            hdr = next(fh).rstrip('\n').split('\t')
            J = [dict(zip(hdr, l.rstrip('\n').split('\t'))) for l in fh]
        ncev = collections.Counter((round(int(r['canA']) / 10), round(int(r['canB']) / 10)) for r in J
                                   if r['kind'] == 'split' and r.get('catA') == 'rdna' and r.get('catB') == 'rdna' and r.get('nc1000') == '1')
        invev = collections.Counter((round(int(r['canA']) / 10), round(int(r['canB']) / 10)) for r in J
                                    if r['kind'] == 'split' and r.get('catA') == 'rdna' and r.get('catB') == 'rdna' and r.get('cls') == 'inverted')
        iev = collections.Counter((r['contigA'], round(int(r['rotA']) / 10), r['contigB'], round(int(r['rotB']) / 10)) for r in J
                                  if r['kind'] == 'split' and r.get('cls') == 'inter_contig' and {r['catA'], r['catB']} != {'rdna', 'decoy'})
        n_ncev, n_iev = len(ncev), len(iev)
        n_iev1 = sum(1 for v in iev.values() if v == 1)
        rows[-1].update(rdna_nc_events_split=n_ncev, rdna_nc_singleton_events=sum(1 for v in ncev.values() if v == 1),
                        rdna_nc_top_event_support=max(ncev.values()) if ncev else 0,
                        rdna_inverted_events_split=len(invev),
                        inter_events_split=n_iev, inter_singleton_events=n_iev1,
                        event_rate_rdna_per_1e4_rdna_frag=round(1e4 * n_ncev / rd, 3) if rd else 'NA',
                        singleton_chimera_rate_per_1e4_mapped=round(1e4 * n_iev1 / mapped, 3) if mapped else 'NA',
                        event_ratio_posthoc=round((n_ncev / rd) / (n_iev1 / mapped), 4) if rd and mapped and n_iev1 else 'NA')
        for (a, b), v in ncev.items():
            evrows.append(dict(sample=sid, age=age, canA_approx=a * 10, canB_approx=b * 10, split_support=v, variant=variant))
        if True:
            seen = set()
            for r in J:
                if r.get('catA') == 'rdna' and r.get('catB') == 'rdna' and r.get('nc1000') == '1' and r['q'] not in seen:
                    seen.add(r['q'])
                    bps.append(dict(sample=sid, age=age, kind=r['kind'], canA=r['canA'], canB=r['canB'],
                                    d=r.get('d', ''), ins=r.get('ins', ''), subtype=r.get('subtype', ''),
                                    mh=r.get('mh', ''), rep=r.get('rep', '')))
    if not rows:
        continue
    with open(os.path.join(HERE, 'results', f'per_sample_{variant}.tsv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t'); w.writeheader(); w.writerows(rows)
    with open(os.path.join(HERE, 'results', f'breakpoints_{variant}.tsv'), 'w', newline='') as f:
        if bps:
            w = csv.DictWriter(f, fieldnames=list(bps[0]), delimiter='\t'); w.writeheader(); w.writerows(bps)
    # clustering: split-read breakpoints (exact) vs uniform over observable positions
    ends = [int(b[k]) for b in bps if b['kind'] == 'split' for k in ('canA', 'canB')]
    out = [f'variant {variant}: {len(bps)} non-canonical (T1000) fragments; {len(ends)} split-read breakpoint ends; '
           f'observable positions {len(obs)} bp']
    for name, wins in WINDOWS.items():
        wpos = set(p for a, b in wins for p in range(a, b + 1))
        wobs = len(wpos & obs)
        k = sum(e in wpos for e in ends)
        p = wobs / len(obs) if obs else 0
        exp = p * len(ends)
        pv = binom_sf(k, len(ends), p) if ends and wobs else float('nan')
        out.append(f'  {name}: observable {wobs} bp; breakpoint ends {k} (expected {exp:.2f} if uniform over observable); '
                   f'one-sided binomial P(X>={k}) = {pv:.3g}' + ('' if wobs else '  [window NOT observable under this reference]'))
    hist = collections.Counter((e - 1) // 1000 for e in ends)
    out.append('  breakpoint ends per kb (canonical): ' + ', '.join(f'{k+1}kb:{v}' for k, v in sorted(hist.items())))
    mh = collections.Counter(b['mh'] for b in bps if b['kind'] == 'split')
    out.append('  microhomology (bp) at split non-canonical junctions: ' + ', '.join(f'{k}:{v}' for k, v in sorted(mh.items(), key=lambda x: int(x[0]) if x[0].isdigit() else 99)))
    # event-level (distinct junctions): cross-sample sharing + clustering of distinct breakpoint ends
    key = lambda e: (e['canA_approx'], e['canB_approx'])
    share = collections.defaultdict(dict)
    for e in evrows:
        share[key(e)][e['sample']] = e['split_support']
    order = [s for _, s, _ in SAMPLES]
    with open(os.path.join(HERE, 'results', f'events_{variant}.tsv'), 'w') as f:
        f.write('canA_approx\tcanB_approx\td_approx\tsubtype\tn_samples\t' + '\t'.join(order) + '\n')
        for (a, b), m in sorted(share.items(), key=lambda x: (-len(x[1]), -sum(x[1].values()))):
            dd = (b - a - 1) % L
            f.write(f"{a}\t{b}\t{dd}\t{'deletion' if dd <= L // 2 else 'duplication_or_backsplice'}\t{len(m)}\t" +
                    '\t'.join(str(m.get(s, 0)) for s in order) + '\n')
    out.append(f'  EVENT LEVEL (post-hoc): {len(share)} distinct non-canonical split junctions across samples; '
               f'shared by >=2 samples: {sum(1 for m in share.values() if len(m) >= 2)}; by all present samples: '
               f'{sum(1 for m in share.values() if len(m) == len(rows))}')
    ev_ends = [p for (a, b) in share for p in (a, b)]
    for name, wins in WINDOWS.items():
        wpos = set(p for a, b in wins for p in range(a, b + 1)); wobs = len(wpos & obs)
        k = sum(e in wpos for e in ev_ends); p = wobs / len(obs) if obs else 0
        pv = binom_sf(k, len(ev_ends), p) if ev_ends and wobs else float('nan')
        out.append(f'  [events] {name}: distinct ends {k} of {len(ev_ends)} (expected {p*len(ev_ends):.2f}); P(X>={k}) = {pv:.3g}'
                   + ('' if wobs else '  [NOT observable]'))
    out.append('  [events] distinct ends per kb: ' + ', '.join(f'{k+1}kb:{v}' for k, v in sorted(collections.Counter((e - 1) // 1000 for e in ev_ends).items())))
    txt = '\n'.join(out)
    open(os.path.join(HERE, 'results', f'breakpoint_clustering_{variant}.txt'), 'w').write(txt + '\n')
    print(txt)
    print(f'\n{variant} per-sample:')
    for r in rows:
        print(f"  {r['sample']} {r['age']:5s} rDNA frags {r['rdna_fragments']:>8} nc1000 {r['rdna_nc_T1000']:>5} "
              f"({r['rdna_nc_per_1e6_rdna']}/1e6)  inter {r['inter_contig_excl_rdna_decoy']:>5} ({r['inter_per_1e6_mapped']}/1e6 mapped)  "
              f"ratio {r['normalized_ratio']}  rotbreak {r['rdna_canonical_rotation_break']}  inv {r['rdna_inverted']}  dup {r['dup_rate']}")
