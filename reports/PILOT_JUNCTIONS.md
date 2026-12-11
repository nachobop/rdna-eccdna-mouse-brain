# Pilot: non-canonical rDNA junctions, normalised to single-copy control loci

> **Repository note (December 2026).** This report was written in the original `Circle-seq atlas/` analysis folder, and paths in it are relative to that folder. In this repository the dataset metadata and paper full text are in `metadata/`, the three reports are in `reports/`, and the control-locus files from the companion methylation project are in `control_loci/`. The UCSC `mm39_cache/` used by `ref_rebuild/01` and the Windows-only `check_dropbox_sync.ps1` are not included. Tool paths now come from `junction_pilot/config.py`. For re-running, see `REPRODUCIBILITY.md`. The analysis and its numbers are unchanged.

*Status update 2026-09-29 (later the same day): all four decisions below were answered by the user and the pilot was run. Answers: (1) rebuild the reference here with the checksum proof, which **passed**; (2) minimap2/bwa-mem2 approved but turned out to be Linux-only, so a bowtie2 two-pass split-read method was used and validated instead; (3) raw data in local scratch; (4) inter-contig denominator. **Results, verdict and run status are in `JUNCTION_PILOT_REPORT.md`.** The rest of this file is the original design and blocker record, kept unchanged for provenance. Correction to blocker 5: 346 decoys is correct (checksum-verified); the 347 figure was the pre-assembly window count.*

*Original status: BLOCKED before download. No sequencing data had been fetched. This file holds the pre-registered design, the pre-download checks, and the decisions needed to proceed. It supersedes the sub-unit-circle pilot proposed in AUDIT.md §7. The samples are the same; the endpoint is different.*

Tags: **[V]** verified from a file · **[I]** inference · **[U]** user-supplied, not re-checked.

## Why this pilot (read AUDIT.md first for the dataset)

AUDIT.md showed that a whole-unit rDNA circle cannot be told apart from the tandem array by short reads, because its junction is the array's own head-to-tail junction. The reframe drops the question of whether a molecule was circular. It asks instead whether rDNA↔rDNA junctions exist that an intact array cannot produce: two positions joined that are not adjacent in the canonical unit (e.g. promoter↔IGS, 28S↔5′ETS). Such junctions indicate rearrangement, excision or circularisation, all of which point to locus degeneration. Circle-seq concentrates non-linear molecules, which makes it a good place to look.

The confound is phi29 template-switch chimeras. The proposed control is the per-sample junction rate at the 75 GC-matched single-copy control loci of the frozen reference. The comparison metric is rDNA non-canonical rate divided by control-locus rate, per sample. [U]

## Samples [V]

| Run | Sample | Age | Read pairs | fastq.gz |
|---|---|---|---|---|
| SRR25905167 | CbY1 | young, 3 mo | 59.5 M | 6.75 GB |
| SRR25905189 | CbY2 | young, 3 mo | 50.3 M | 5.64 GB |
| SRR25905243 | CbA1 | aged, 19 mo | 58.2 M | 6.52 GB |
| SRR25905209 | CbA5 | aged, 19 mo | 54.6 M | 6.17 GB |

The split is **2 young / 2 aged, confirmed** from BioSample `dev_stage`/`age` (`sample_metadata_PRJNA1012841.tsv`). Total 25.1 GB.

Input and amplification proxies are **not recoverable from metadata** [V]:
- The paper gives only a 129–1000 ng input range and 7–12 day PSD digestion, with no per-sample values.
- The number of RCA cycles is not defined (phi29 runs isothermally for 72 h).
- Usable proxies after download: total eccDNA calls (CbY1 14,533; CbY2 13,929; CbA1 8,831; CbA5 9,842 [V, published mm39 calls]), duplicate rate, and mtDNA read fraction.

## Blockers found (why nothing was run)

1. **The frozen reference is not on this machine [V].** `C:\Users\nacho\rdna_feasibility\` does not exist here. The pilot manifests in `GSE89274/results/pilot16/*/manifest.json` show it was local-only on the machine that ran the WGBS pipeline. The Dropbox copy holds only:
   - the contig manifest (`GSE89274/results/pilot/feasibility/dynamic_range/control_locus_expansion_v2/combined_v2_contigs.tsv`)
   - the 75 control sequences (`control_loci_v2.fasta`)
   - `GSE89274/reference/BK000964.3.fasta`
   - checksums of the converted files
2. **The frozen reference exists only in bisulfite-converted form [V].** The files are `combined_CT.fasta` (sha256 `601dc233…04ed`) and `combined_GA.fasta` (`3e110275…8d95`). A C→T-converted reference cannot be used for native Circle-seq reads. "Use the reference unmodified" therefore has to mean the *unconverted* `combined_v2` sequence. Whether an unconverted FASTA was ever written to disk is unknown [I]. `pipeline_config.py` line 34 builds canonical, rotated, CT and GA versions in memory, so the unconverted sequence can be regenerated deterministically.
   - **Proof route [I]:** rebuild the unconverted 422-contig FASTA from the manifest (BK000964.3 rotated by 20,000; decoys and controls extracted from mm39 by the coordinates in their names). Apply the pipeline's own `replace('C','T')`. Require the sha256 to equal `601dc233…`. If it matches, the unconverted reference is provably the frozen one.
3. **No split-read aligner is available [V].** The only aligner is bowtie2 2.5.5 (mingw build, in `GSE89274/tools`). There is no bwa, minimap2 or samtools, and WSL is not installed. bowtie2 does not report supplementary (split) alignments, so junction detection would need a custom soft-clip re-mapping step. bwa-mem or minimap2 is the right tool. Either would require downloading and running a new executable, which needs your OK, or running on the lab machine.
4. **Where the 25 GB goes.** You asked that nothing be written to local-only directories, but syncing 25 GB of FASTQ through Dropbox is impractical. Recommendation: stream each run through the aligner and keep only rDNA/decoy/control-aligned reads (probably well under 1 GB per sample [I]) plus results in Dropbox, with raw FASTQ in a local scratch folder that is deleted afterwards.
5. **Version and count mismatch [V].**
   - `CONTROL_LOCUS_EXPANSION_V2.md` defines `combined_v2` as **422 contigs = 1 rDNA + 346 decoys + 75 controls**. You said 347 decoys.
   - The version is recorded as `1.2.0-frozen-2026-09-24`. Later manifests run it under `1.3.0-frozen-2026-09-24+c90618f1ed47` with the same `combined_v2` checksums.
   - I will treat the reference identity as the sha256, not the version label.

## Design problem with the proposed normalisation (needs your decision)

- **The control denominator is ≈ 0 at this depth [V, `insilico/06_output.txt`].** In the authors' own mm39 calls (≥2 split reads), the 75 control loci carry junction events as follows:
  - pilot samples: CbY1 1, CbY2 0, CbA1 0, CbA5 0
  - all 84 samples together: 97
  - for comparison, the rDNA scaffold (MU069435.1, 31 kb of the unit) carries 2–3 per pilot sample

  The upper bound for reads at the controls, assuming no exonuclease depletion, is about 1,500 pairs per sample, and digestion removes most linear DNA. A per-sample ratio with a denominator of 0–1 events is undefined or meaningless. Pooling across samples to fix it would remove the per-sample normalisation you want.
- **"Same class of event" is impossible at the controls [I].** Each control locus is 1 kb. A junction joining two non-adjacent positions more than 1 kb apart within the same locus cannot occur there. Any threshold large enough to exclude IGS length variants in rDNA (see below) leaves the controls with nothing to count.
- **Single-copy controls underestimate rDNA's chimera propensity [I].** phi29 template switching is homology-driven. rDNA has hundreds of near-identical copies, and 38.7% of positions sit in intra-unit repeated 31-mers [V, AUDIT.md]. A 1 kb single-copy locus has no homologous partner. So the controls can indicate whether chimera *propensity differs between samples* (the age worry), but they cannot set rDNA's absolute background. "Above background" cannot be established this way.

**Proposed alternative denominators** (same libraries, same enzyme; pick one or more):
- **(a) Inter-contig chimera rate.** Count split reads/pairs joining rDNA to a control locus, or a control locus to any unrelated contig, per mapped read. These joins are biologically implausible, so they measure pure technical chimera in each library, with far more events because every control-mapped read is at risk.
- **(b) Within-contig small-deletion junctions (50 bp–800 bp)**, counted identically at rDNA and at controls. The class is the same, but it overlaps IGS length polymorphism at rDNA.
- **(c) Junction-structure signatures.** Template-switch chimeras are enriched for inverted (fold-back) orientation and short microhomology. Report rDNA junction classes by orientation and microhomology length, and compare the composition to the inter-contig chimeras.

## Pre-registered junction definition (to be used once unblocked)

Coordinates are reported in **canonical BK000964.3 positions**, L = 45,306. They are converted from the rotated contig with the pipeline's `canonical()` function (ROTATE = 20,000, so the contig's own start/end break falls in the IGS at canonical position 20,000).

**Split reads.** A primary plus a supplementary alignment (SA tag), with these requirements:
- both segments on BK000964.3
- MAPQ ≥ 20 each
- each segment ≥ 30 aligned bp
- ≤ 10 bp overlap between segments (microhomology recorded, not filtered)
- PCR/optical duplicates removed by (breakpoint A, breakpoint B, strand, mate-start) key

Breakpoint A is the last aligned base of the 5′ segment in read order; breakpoint B is the first aligned base of the 3′ segment.

**Discordant pairs.** Both mates MAPQ ≥ 20 on BK000964.3, and either:
- non-FR orientation, or
- a canonical circular insert > 1,000 bp. The library insert is 259–306 bp [V paper], so 1,000 bp is far outside the normal distribution.

Pairs are clustered: events are discordant pairs whose mates fall within ±500 bp windows.

**Distance.** d = (B − A − 1) mod L, measured along the unit in the read's direction, with the circular distance d_c = min(d, L − d).

**Classes:**

| Class | Rule | Interpretation |
|---|---|---|
| Canonical / rotation-break | same strand, d_c ≤ 50 bp, and the junction straddles the contig end (canonical 19,999/20,000) | Artefact of linear reference representation; indistinguishable from intact array. **Reported, uninterpretable.** |
| Small indel | same strand, 50 < d_c ≤ 1,000 bp | Mostly IGS length / repeat-number variation between units. Reported separately. |
| **Non-canonical, deletion-type** | same strand, d > 1,000 and L − d > 1,000 | Joins non-adjacent positions (excision / circle / rearranged unit). Primary endpoint. |
| **Non-canonical, inverted** | opposite strands, any distance > 50 bp | Inversion or fold-back. Reported separately because it is the phi29 hallmark. |
| Repeat-internal | either breakpoint within 30 bp of an intra-unit repeated 31-mer | Flagged in all classes; primary endpoint reported with and without. |

Sensitivity thresholds: 500 bp and 5,000 bp for the non-canonical cut.

**Rate** = non-canonical events per 10⁶ read pairs assigned to BK000964.3 (MAPQ ≥ 20). This is reported alongside the raw count and total enriched (post-dedup mapped) read pairs.

**Endpoint mapping (§6 of the request).** Breakpoints are binned in 250 bp windows and tested against:
- the promoter/UCE (45,165–45,305)
- the spacer promoter and enhancer repeats
- the 3′ETS / Sal-box terminators just downstream of 13,403
- the replication fork barrier

Mouse RFB/Sal-box coordinates on BK000964.3 are **not yet located [I]**. They should come from the GenBank feature table plus the literature, not be assumed.

With n = 2 per group, any age comparison is **descriptive only**: individual samples shown, no p-values.

## What needs your decision

1. **Reference:** (a) run on the machine that has `C:\Users\nacho\rdna_feasibility\reference\combined_v2`; or (b) let me rebuild the unconverted FASTA here and accept it only if the C→T checksum matches `601dc233…`. Option (b) needs mm39 sequence for the 346 decoy and 75 control windows, which is small (UCSC API or NCBI).
2. **Aligner:** OK to download bwa-mem2 or minimap2 from their official GitHub releases? Otherwise, run on a machine that already has them.
3. **Raw data location:** OK to put the 25 GB of FASTQ in local scratch (deleted after), with only filtered BAMs and results in Dropbox?
4. **Denominator:** keep the within-locus control rate as specified (expected ~0 events per sample), or switch to (a) inter-contig chimera rate, with (b)/(c) as secondary?

## Files added for this pilot

- `insilico/06_control_loci_in_published_calls.py` → `insilico/06_output.txt`: pre-download check of control-locus junction counts in the published calls.
