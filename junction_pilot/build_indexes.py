#!/usr/bin/env python3
"""Build the two bowtie2 indexes used by run_sample.py and mappability.py
(frozen = combined_v2_unconverted.fasta, noMU = combined_v2_noMU_SENSITIVITY.fasta).
The original indexes were built once by hand in C:\\Users\\nacho\\cs_scratch\\index; this script
records that step. Indexes go to $CS_SCRATCH/index (see config.py)."""
import os
import subprocess

from config import BOWTIE2_BUILD, INDEX, REFERENCE

for variant, prefix in INDEX.items():
    if os.path.exists(prefix + '.1.bt2'):
        print(variant, 'index already present:', prefix)
        continue
    os.makedirs(os.path.dirname(prefix), exist_ok=True)
    subprocess.run([BOWTIE2_BUILD, '--quiet', REFERENCE[variant], prefix], check=True)
    print(variant, 'index built:', prefix)
