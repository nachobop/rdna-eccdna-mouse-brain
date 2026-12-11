#!/usr/bin/env python3
"""Driver: pass-1 bowtie2 --local (paired) -> extract clips -> pass-2 bowtie2 end-to-end -> classify.
Usage: python run_sample.py <sample_id> <r1.fastq[.gz]> <r2.fastq[.gz]> <scratch_workdir> <dropbox_outdir>
Raw FASTQ and full SAMs stay in scratch; only filtered alignments + results are written to dropbox_outdir."""
import sys, os, subprocess, shutil, gzip, json, time, hashlib

HERE = os.path.dirname(os.path.abspath(__file__))
from config import BOWTIE2 as BT, INDEX, THREADS  # tool paths and scratch: see config.py
VARIANTS = {  # frozen = primary analysis; noMU = sensitivity (frozen minus decoy_chrUn_MU069435v1)
    'frozen': (INDEX['frozen'], 'combined_v2_unconverted.fasta',
               '64933548bd2d0e0f8f3291a0fa8c26ff4e131e5600ff638c05712cfeea7dda3f'),
    'noMU': (INDEX['noMU'], 'combined_v2_noMU_SENSITIVITY.fasta',
             '6d53f4d51ee25bfac9b1b9d6e71f3f04fbf87a8042c7b3652f1e8efbfb08b861'),
}
VARIANT = sys.argv[6] if len(sys.argv) > 6 else 'frozen'
IDX, _ref, REF_SHA = VARIANTS[VARIANT]
REF = os.path.join(HERE, 'ref_rebuild', _ref)
PASS1 = ['--local', '--very-sensitive-local', '-X', '1000', '--no-unal', '--reorder', '-p', THREADS]
PASS2 = ['--end-to-end', '--sensitive', '--reorder', '-p', THREADS]


def run(cmd, log):
    t = time.time()
    with open(log, 'w') as lf:
        r = subprocess.run(cmd, stderr=lf, stdout=subprocess.DEVNULL)
    if r.returncode:
        raise SystemExit(f'failed ({r.returncode}): {" ".join(cmd)}  see {log}')
    return round(time.time() - t)


def main(sid, r1, r2, work, out):
    assert hashlib.sha256(open(REF, 'rb').read()).hexdigest() == REF_SHA, 'reference checksum mismatch'
    os.makedirs(work, exist_ok=True); os.makedirs(out, exist_ok=True)
    sam1 = os.path.join(work, f'{sid}.pass1.sam'); sam2 = os.path.join(work, f'{sid}.clips.sam')
    t1 = run([BT, '-x', IDX, '-1', r1, '-2', r2, '-S', sam1] + PASS1, os.path.join(out, 'bowtie2_pass1.log'))
    subprocess.run([sys.executable, os.path.join(HERE, 'junction_pipeline.py'), 'extract', sam1, work], check=True)
    t2 = run([BT, '-x', IDX, '-U', os.path.join(work, 'clips.fq'), '-S', sam2] + PASS2, os.path.join(out, 'bowtie2_pass2.log'))
    subprocess.run([sys.executable, os.path.join(HERE, 'junction_pipeline.py'), 'classify', work, sam2, REF], check=True)
    # results only to Dropbox; alignments (SAM, primaries.tsv.gz) stay in local scratch per user instruction
    for f in ('summary.json', 'junctions.tsv.gz', 'extract_counts.json'):
        shutil.copy(os.path.join(work, f), os.path.join(out, f))
    json.dump(dict(sample=sid, variant=VARIANT, r1=r1, r2=r2, bowtie2=BT, pass1_args=PASS1, pass2_args=PASS2, ref=REF, ref_sha256=REF_SHA,
                   pass1_seconds=t1, pass2_seconds=t2, finished=time.strftime('%Y-%m-%dT%H:%M:%S')),
              open(os.path.join(out, 'run_manifest.json'), 'w'), indent=1)


if __name__ == '__main__':
    main(*sys.argv[1:6])
