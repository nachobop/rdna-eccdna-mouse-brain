# Extrachromosomal rDNA circles in the aging mouse brain: a reanalysis of public Circle-seq data

J. Ignacio Gutierrez, PhD · [github.com/nachobop](https://github.com/nachobop)

In budding yeast, extrachromosomal rDNA circles (ERCs) accumulate in old mother cells and help drive replicative aging. This repository asks whether anything similar can be seen in the mammalian brain, using the public Circle-seq atlas of young and aged mouse brains (Hong et al. 2024, *Scientific Data*: 84 libraries from 6 brain regions of 7 young (3-month) and 7 aged (19-month) male mice).

The answer is that **this dataset cannot test the question**. The repository records why. It also holds a small, pre-registered pilot that measured what the data *can* measure, and the checks that make every number here reproducible.

## Findings

1. **Whole-unit rDNA circles are invisible to this method.** A circle made of one complete 45 kb rDNA unit, the true ERC analogue, has the same head-to-tail junction as two neighbouring units in the chromosomal array. Short reads cannot tell them apart. On top of that, none of the 2,042,824 published eccDNA calls reaches 45 kb; the largest is 24 kb ([reports/AUDIT.md](reports/AUDIT.md)).
2. **Sub-unit rDNA microcircles are fewer in aged brains, not more.** In the authors' own calls, small rDNA-derived circles (median ~400 bp, mostly from the intergenic spacer, IGS) number a median of 14 per aged mouse against 27 per young mouse (Mann–Whitney p = 0.002, n = 7 v 7, summed over 6 regions). This is reproduced from the published calls by `insilico/04`.
3. **Junction pilot: no robust age difference.** Four deep cerebellum libraries (2 young, 2 aged) were re-aligned from raw reads and scanned for non-canonical rDNA junctions, normalised to 75 single-copy control loci. The junction definition was fixed before any real data were seen ([reports/PILOT_JUNCTIONS.md](reports/PILOT_JUNCTIONS.md)).
   - Under the pre-registered reference, all four samples together give 10 distinct junctions (young 4 and 4, aged 0 and 2).
   - An apparent 1.5× aged excess per rDNA fragment under a sensitivity reference shrinks to about 1.2× once depth and region composition are matched, which is within the spread of the two young samples.
   - Whether rDNA rearrangement exceeds phi29 amplification background cannot be decided from these data. 87% of junction ends lie in IGS 15–27 kb, and junctions shared across mice match known IGS length variants, which points to inherited array structure ([reports/JUNCTION_PILOT_REPORT.md](reports/JUNCTION_PILOT_REPORT.md) §8–10).
4. **An observation, not a result.** In the two aged libraries the transcribed 45S region is under-represented relative to the IGS of the same library (45S:IGS read density 0.15 and 0.13, against 0.69 and 0.60 in the young libraries). Uniform loss of rDNA copies would lower both regions together. This is n = 2 per group, library batch is confounded with age, and it was found post hoc. It is a hypothesis to test in sorted neuronal nuclei, not evidence of rDNA loss with age (§8.5).

**What would answer the original question:** rDNA copy number by ddPCR or WGS in sorted NeuN+ nuclei from young and aged brains; long-read (Nanopore) sequencing of exonuclease-enriched DNA, where one read can span a whole 45 kb circle; and a circular rDNA spike-in taken through phi29 amplification to measure rDNA's own chimera rate.

## Quick start

Python 3.12 or newer.

```
git clone https://github.com/nachobop/rdna-eccdna-mouse-brain.git
cd rdna-eccdna-mouse-brain
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
python fetch_data.py
python run_all.py
```

`fetch_data.py` downloads the published eccDNA calls from figshare (103 MB) and checks every file and archive member against recorded checksums. `run_all.py` re-runs all 13 downstream steps in about a minute. `python run_all.py --list` shows them. What was re-run, and how the results compared with the originals, is in [REPRODUCIBILITY.md](REPRODUCIBILITY.md).

## Layout

| Path | Contents |
|---|---|
| `reports/` | `AUDIT.md` (dataset audit and no-go verdict), `PILOT_JUNCTIONS.md` (pre-registration and design decisions), `JUNCTION_PILOT_REPORT.md` (pilot methods, results, verdict) |
| `insilico/` | Analyses of the published calls (`01`–`06`), with their recorded outputs and the rDNA reference sequences (BK000964.3, MU069435.1, JH584304.1) |
| `junction_pilot/` | Junction caller (`junction_pipeline.py`), per-sample driver and orchestration, post-hoc analyses, `config.py` for tool paths |
| `junction_pilot/ref_rebuild/` | The two aligner references (422 and 421 contigs) with sha256, the scripts that rebuilt them, and `VERIFICATION.txt` |
| `junction_pilot/samples/` | Per-sample junction calls (`junctions.tsv.gz`), bowtie2 logs and run manifests for the 4 libraries and 2 reference variants. These are the inputs to every downstream table |
| `junction_pilot/validation/` | Simulated-junction validation, mappability maps, rDNA landmarks |
| `junction_pilot/results/` | Per-sample tables, junction events and breakpoints, statistics, linear-carryover and rarefaction analyses |
| `control_loci/` | The 75 single-copy, GC-matched control loci and contig manifest, from the companion rDNA methylation project |
| `metadata/` | SRA/ENA run tables, BioSample metadata for all 84 runs, the figshare record, and the paper's full text |

## Data and credit

- Circle-seq data: Hong et al. (2024) The extrachromosomal circular DNA atlas of aged and young mouse brains. *Scientific Data* 11, 318. [doi:10.1038/s41597-024-03146-x](https://doi.org/10.1038/s41597-024-03146-x). Reads: SRA BioProject PRJNA1012841. eccDNA calls: figshare [10.6084/m9.figshare.24086121](https://doi.org/10.6084/m9.figshare.24086121). The paper and the figshare files are CC BY 4.0. The paper's full text is included in `metadata/` under that license; the eccDNA calls are downloaded by `fetch_data.py` rather than redistributed.
- Mouse rDNA unit: GenBank BK000964.3. Mouse genome: mm39 and mm10 via the UCSC Genome Browser.
- Code: MIT license (see `LICENSE`).
