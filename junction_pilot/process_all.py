#!/usr/bin/env python3
"""Orchestrate the 4-sample pilot.
Source: NCBI SRA normalized .sra from the AWS open-data mirror (sra-pub-run-odp), because ENA FTP/HTTPS ran at
~0.3 MB/s from this machine. Per run: vdb-validate (.sra internal checksums) -> fasterq-dump --split-files ->
frozen (primary) and noMU (sensitivity) -> delete FASTQ and .sra.
Scratch: $CS_SCRATCH, see config.py (local, deleted after). Expects <scratch>/sra/<run>.sra. Results -> junction_pilot/samples/<run>/<variant>/."""
import os, sys, subprocess, time, shutil, glob

HERE = os.path.dirname(os.path.abspath(__file__))
from config import SCRATCH as SCR, sra_tool  # tool paths and scratch: see config.py
RUNS = ['SRR25905167', 'SRR25905189', 'SRR25905243', 'SRR25905209']
os.makedirs(os.path.join(HERE, 'results'), exist_ok=True)
log = open(os.path.join(HERE, 'results', 'process_log.txt'), 'a')


def say(*a):
    s = time.strftime('%Y-%m-%d %H:%M:%S ') + ' '.join(map(str, a)); print(s, flush=True); log.write(s + '\n'); log.flush()


for run in (sys.argv[1:] or RUNS):
    sra = os.path.join(SCR, 'sra', f'{run}.sra')
    fqd = os.path.join(SCR, 'fastq', run)
    NCH = 8
    chunks = [os.path.join(fqd, f'p{k}') for k in range(NCH)]
    fq = [','.join(os.path.join(c, f'{run}_{i}.fastq') for c in chunks) for i in (1, 2)]  # bowtie2 comma lists
    done = all(os.path.exists(os.path.join(HERE, 'samples', run, v, 'summary.json')) for v in ('frozen', 'noMU'))
    if done:
        say(run, 'already processed'); continue
    if not all(os.path.exists(f) for f in fq[0].split(',') + fq[1].split(',')):
        r = subprocess.run([sra_tool('vdb-validate'), sra], capture_output=True, text=True)
        txt = (r.stdout + r.stderr).strip().replace('\n', ' | ')
        ok = r.returncode == 0 and ' ok' in txt.lower() and 'corrupt' not in txt.lower() and 'err' not in txt.lower().replace('stderr', '')
        say(run, 'vdb-validate rc', r.returncode, 'OK' if ok else 'PROBLEM', '::', txt[-400:])
        if not ok:
            raise SystemExit('vdb-validate failed for ' + run)
        # fasterq-dump stalled on this machine (<0.4 GB in 40 min); use 8 parallel fastq-dump spot ranges instead
        import csv as _csv
        spots = int({r['run']: r for r in _csv.DictReader(open(os.path.join(HERE, '..', 'metadata', 'sample_metadata_PRJNA1012841.tsv'),
                     encoding='utf-8-sig'), delimiter='\t')}[run]['read_pairs'])
        step = -(-spots // NCH)
        t = time.time(); procs = []
        for k, c in enumerate(chunks):
            os.makedirs(c, exist_ok=True)
            a, b = k * step + 1, min(spots, (k + 1) * step)
            procs.append(subprocess.Popen([sra_tool('fastq-dump'), '-N', str(a), '-X', str(b), '--split-files',
                                           '-O', c, sra], stdout=open(os.path.join(c, 'dump.log'), 'w'), stderr=subprocess.STDOUT))
        rcs = [p.wait() for p in procs]
        if any(rcs):
            raise SystemExit(f'fastq-dump failed {rcs} for {run}')
        n1 = sum(1 for f in fq[0].split(',') for _ in open(f)) // 4
        say(run, f'fastq-dump x{NCH} {round((time.time()-t)/60,1)} min; spots dumped {n1} of {spots}')
        if n1 != spots:
            raise SystemExit(f'spot count mismatch for {run}')
    for variant in ('frozen', 'noMU'):
        out = os.path.join(HERE, 'samples', run, variant)
        if os.path.exists(os.path.join(out, 'summary.json')):
            say(run, variant, 'already done'); continue
        t = time.time()
        subprocess.run([sys.executable, os.path.join(HERE, 'run_sample.py'), run, fq[0], fq[1],
                        os.path.join(SCR, 'work', run, variant), out, variant], check=True, stdout=subprocess.DEVNULL)
        say(run, variant, f'done in {round((time.time()-t)/60,1)} min')
        shutil.rmtree(os.path.join(SCR, 'work', run, variant), ignore_errors=True)
    shutil.rmtree(fqd, ignore_errors=True)
    os.remove(sra)
    say(run, 'FASTQ and .sra deleted from scratch')
