#!/usr/bin/env python3
"""Re-run every analysis downstream of the alignments, in order.

  python run_all.py                    all default steps
  python run_all.py --list             show the steps
  python run_all.py --only aggregate   one step
  python run_all.py --from final_stats from a step onward
  python run_all.py --with-alignment   also rebuild the bowtie2 indexes and re-run the mappability
                                       map and the simulated-junction validation (needs bowtie2;
                                       overwrites junction_pilot/validation/)

Steps that need the published eccDNA calls (insilico_03 to insilico_06) need `python fetch_data.py` first.
The per-sample alignments themselves (junction_pilot/process_all.py) are not re-run here: they need
~25 GB of SRA data. Their outputs, the junction calls in junction_pilot/samples/, are in the repository.
Each step's console output goes to logs/<step>.log; steps whose console output is a recorded result
also write it to that file (for example insilico/03_output.txt).
"""
import argparse
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
JP = 'junction_pilot'
# (name, script, stdout file that is itself a recorded result or None, needs figshare data, alignment-only)
STEPS = [
    ('verify_reference', f'{JP}/verify_reference.py', None, False, False),
    ('insilico_01', 'insilico/01_rdna_features_and_paper_terms.py', None, False, False),
    ('insilico_02', 'insilico/02_map_MU069435_to_BK000964.py', None, False, False),
    ('insilico_03', 'insilico/03_rdna_circles_in_published_calls.py', 'insilico/03_output.txt', True, False),
    ('insilico_04', 'insilico/04_age_comparison_published_calls.py', 'insilico/04_output.txt', True, False),
    ('insilico_05', 'insilico/05_mm10_chr17_rdna_like_and_repeat_ends.py', 'insilico/05_output.txt', True, False),
    ('insilico_06', 'insilico/06_control_loci_in_published_calls.py', 'insilico/06_output.txt', True, False),
    ('build_indexes', f'{JP}/build_indexes.py', None, False, True),
    ('mappability', f'{JP}/mappability.py', None, False, True),
    ('simulate_validation', f'{JP}/simulate_validation.py', None, False, True),
    ('rdna_landmarks', f'{JP}/rdna_landmarks.py', None, False, False),
    ('aggregate', f'{JP}/aggregate.py', f'{JP}/results/aggregate_stdout.txt', False, False),
    ('final_stats', f'{JP}/final_stats.py', None, False, False),
    ('linear_carryover', f'{JP}/linear_carryover.py', None, False, False),
    ('rarefaction', f'{JP}/rarefaction.py', None, False, False),
    ('rarefaction_45S', f'{JP}/rarefaction_45S.py', None, False, False),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--list', action='store_true')
    ap.add_argument('--only', metavar='STEP')
    ap.add_argument('--from', dest='start', metavar='STEP')
    ap.add_argument('--with-alignment', action='store_true')
    a = ap.parse_args()

    names = [s[0] for s in STEPS]
    if a.list:
        for name, script, _, fig, aln in STEPS:
            tag = ' [needs fetch_data.py]' if fig else (' [--with-alignment, needs bowtie2]' if aln else '')
            print(f'{name:<20} {script}{tag}')
        return
    for opt in (a.only, a.start):
        if opt and opt not in names:
            sys.exit(f'unknown step {opt}; see --list')
    steps = [s for s in STEPS if a.with_alignment or not s[4]]
    if a.only:
        steps = [s for s in STEPS if s[0] == a.only]
    elif a.start:
        kept = [s[0] for s in steps]
        if a.start not in kept:
            sys.exit(f'{a.start} is an alignment step: add --with-alignment')
        steps = steps[kept.index(a.start):]

    if any(s[3] for s in steps) and not os.path.isdir(os.path.join(ROOT, 'figshare_eccDNA_calls', 'Annotation')):
        sys.exit('published eccDNA calls not found: run  python fetch_data.py  first')

    env = dict(os.environ, PYTHONHASHSEED='0', MPLBACKEND='Agg')
    os.makedirs(os.path.join(ROOT, 'logs'), exist_ok=True)
    t0 = time.time()
    for name, script, record, _, _ in steps:
        t = time.time()
        log = os.path.join(ROOT, 'logs', name + '.log')
        r = subprocess.run([sys.executable, script], cwd=ROOT, env=env, capture_output=True, text=True)
        open(log, 'w').write(r.stdout + (('\n--- stderr ---\n' + r.stderr) if r.stderr else ''))
        if r.returncode:
            print(f'FAILED  {name} (exit {r.returncode}); see logs/{name}.log')
            sys.exit(r.returncode)
        if record:
            open(os.path.join(ROOT, record), 'w').write(r.stdout)
        print(f'done    {name:<20} {time.time() - t:6.1f} s')
    print(f'\nall {len(steps)} steps finished in {(time.time() - t0) / 60:.1f} min')


if __name__ == '__main__':
    main()
