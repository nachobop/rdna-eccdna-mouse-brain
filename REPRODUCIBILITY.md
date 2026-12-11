# Reproducibility

The analysis was first run in September 2026 on Windows (bowtie2 2.5.5, sra-tools 3.4.1). For this repository, paths were made portable and every step downstream of the alignments was re-run from a clean copy on Linux (Python 3.13, the versions in `requirements.txt`). The results were then compared with the original outputs, file by file.

## What `run_all.py` re-runs, and how it compared

| Step(s) | Inputs | Result of the re-run |
|---|---|---|
| `verify_reference` | the two shipped aligner FASTAs, `control_loci/`, `insilico/BK000964.3.fa` | 9/9 checks pass. The shipped reference, converted C→T and G→A as the original pipeline did, hashes to the sha256 of the frozen bisulfite references used in the companion methylation project. `ref_rebuild/02` re-creates the noMU reference byte-identically. |
| `insilico_01` to `insilico_06` | published eccDNA calls (`fetch_data.py`), rDNA sequences, sample metadata | All tables and recorded outputs have the same content as the originals. Differences are limited to line endings and byte-order marks, the row order of `rdna_circles_mm10_chr17.tsv` (identical once sorted), and the key order of one printed dictionary in `05_output.txt`. Both came from the order in which the filesystem listed the annotation files; the scripts now sort that list, so these outputs are the same on every machine. |
| `rdna_landmarks`, `aggregate`, `final_stats`, `linear_carryover`, `rarefaction`, `rarefaction_45S` | per-sample junction calls in `junction_pilot/samples/` | Same content as the originals. Tables are byte-identical; text summaries differ only in line endings and one character that Windows had written in cp1252 (§). Rarefaction uses fixed seeds (100 per point), so its intervals reproduce exactly. `rarefaction_curves.png` was re-drawn with matplotlib 3.11.2 on macOS. The plotted data are identical everywhere, but the image bytes depend on the fonts a system has, so on some machines git will show the PNG as modified after a run. |
| `--with-alignment`: `build_indexes`, `mappability`, `simulate_validation` | the shipped references | Run with bowtie2 2.5.2 on Linux. Both mappability maps are identical to the originals. In the simulated-junction validation, `summary.json`, `extract_counts.json` and `validation_report.json` are identical, and the junction calls are the same set of rows (in a different order). bowtie2 2.5.2 reports a different split between uniquely and multiply aligned pairs in its pass-1 log than 2.5.5 did; the calls did not change. The repository keeps the original Windows outputs in `junction_pilot/validation/`; running with `--with-alignment` overwrites them. |

A full run takes about 1 minute (`python run_all.py`), plus a few seconds with `--with-alignment`. `PYTHONHASHSEED=0` and a non-interactive matplotlib backend are set for every step.

## What was not re-run

**Per-sample alignment of the four cerebellum libraries** (`junction_pilot/process_all.py` → `run_sample.py` → `junction_pipeline.py`). This needs about 25 GB of SRA data. On the original machine each library took 20–35 minutes to dump and 20–30 minutes per reference variant to align (`results/process_log.txt`). The outputs of that step, the junction calls, bowtie2 logs and run manifests, are in `junction_pilot/samples/`, and every downstream table is computed from them. The same `run_sample.py` → `junction_pipeline.py` path was exercised on Linux by the simulated-junction validation above, but the real-data alignment has not been repeated since the scripts were ported.

| Run | Sample | Age | Read pairs |
|---|---|---|---|
| SRR25905167 | CbY1 | 3 months | 59,547,388 |
| SRR25905189 | CbY2 | 3 months | 50,274,705 |
| SRR25905243 | CbA1 | 19 months | 58,201,123 |
| SRR25905209 | CbA5 | 19 months | 54,617,651 |

To repeat it:

1. Install bowtie2 and sra-tools (for example `conda install -c bioconda bowtie2 sra-tools`).
2. Set `CS_SCRATCH` to a folder with about 60 GB free. Tool locations can be set with `BOWTIE2_ALIGN`, `BOWTIE2_BUILD` and `SRATOOLKIT_BIN`; otherwise they are taken from `PATH` (see `junction_pilot/config.py`).
3. For each run, put the .sra file at `$CS_SCRATCH/sra/<run>.sra`, for example with `prefetch <run> --output-file $CS_SCRATCH/sra/<run>.sra`.
4. `python junction_pilot/build_indexes.py`, then `python junction_pilot/process_all.py`. It validates each .sra file, dumps it, aligns it against both references, writes to `junction_pilot/samples/<run>/`, and deletes the raw files.
5. `python run_all.py --from rdna_landmarks`.

**Reference rebuild from public sequence** (`junction_pilot/ref_rebuild/00` and `01`). `00` calibrated FASTA conventions against files in the companion methylation project, and `01` rebuilt the 422-contig reference from BK000964.3 plus mm39 sequence fetched from the UCSC API. Neither the companion project nor the UCSC cache is included. `verify_reference.py` replaces both with an offline proof that the shipped reference is the frozen one (table above). The original rebuild record is `ref_rebuild/VERIFICATION.txt`.

## Inputs

| Input | Where it comes from | Check |
|---|---|---|
| `figshare_eccDNA_calls/mm39.eccDNA.bed.gz`, `Annotation.tar.gz` (423 files) | figshare 10.6084/m9.figshare.24086121.v4, downloaded by `fetch_data.py` | md5 published by figshare, plus sha256 for each file and each archive member (`data_sources.tsv`, `data_sources_members.tsv`) |
| `junction_pilot/samples/` | this analysis (alignment of the SRA runs above) | reference sha256 recorded in every `run_manifest.json` |
| `junction_pilot/ref_rebuild/*.fasta` | rebuilt from BK000964.3 and mm39 | `.sha256` files and `verify_reference.py` |
| `control_loci/` | companion rDNA methylation project (75 single-copy, GC-matched loci; design notes in `CONTROL_LOCUS_EXPANSION_V2.md`) | sequences checked by `verify_reference.py` |
| `insilico/*.fa`, `BK000964.3.gb`, `mm10_chr17_39.80-39.90Mb.json` | NCBI and UCSC | `BK000964.3.fa` sha256 a59d6651… matches the reference used in the companion project |
| `metadata/` | SRA, ENA, BioSample, figshare, Europe PMC | as downloaded |
