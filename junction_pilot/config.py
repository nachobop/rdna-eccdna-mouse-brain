"""Machine-specific settings for the alignment steps (process_all, run_sample, mappability,
simulate_validation, build_indexes). The original runs used Windows builds of bowtie2 2.5.5 and
sra-tools 3.4.1 with scratch in C:\\Users\\nacho\\cs_scratch; everything is now set by environment
variables, falling back to tools found on PATH.

  CS_SCRATCH        scratch folder for SRA files, FASTQ, SAMs and bowtie2 indexes (default ~/cs_scratch)
  BOWTIE2_ALIGN     bowtie2 aligner binary (default: bowtie2-align-s on PATH, else bowtie2)
  BOWTIE2_BUILD     bowtie2 index builder (default: bowtie2-build on PATH)
  SRATOOLKIT_BIN    folder holding vdb-validate and fastq-dump (default: found on PATH)
  CS_THREADS        threads for bowtie2 (default 10, as in the original runs)
"""
import os
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = os.environ.get('CS_SCRATCH', os.path.join(os.path.expanduser('~'), 'cs_scratch'))
THREADS = os.environ.get('CS_THREADS', '10')


def _first(*names):
    for n in names:
        p = shutil.which(n)
        if p:
            return p
    return names[0]


BOWTIE2 = os.environ.get('BOWTIE2_ALIGN') or _first('bowtie2-align-s', 'bowtie2')
BOWTIE2_BUILD = os.environ.get('BOWTIE2_BUILD') or _first('bowtie2-build')


def sra_tool(name):
    """vdb-validate / fastq-dump from SRATOOLKIT_BIN (adds .exe on Windows), else from PATH."""
    d = os.environ.get('SRATOOLKIT_BIN')
    exe = name + ('.exe' if os.name == 'nt' else '')
    return os.path.join(d, exe) if d else _first(name)


INDEX = {
    'frozen': os.path.join(SCRATCH, 'index', 'cv2'),
    'noMU': os.path.join(SCRATCH, 'index', 'cv2noMU'),
}
REFERENCE = {
    'frozen': os.path.join(HERE, 'ref_rebuild', 'combined_v2_unconverted.fasta'),
    'noMU': os.path.join(HERE, 'ref_rebuild', 'combined_v2_noMU_SENSITIVITY.fasta'),
}
