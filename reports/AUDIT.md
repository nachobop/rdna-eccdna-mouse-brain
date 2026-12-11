# Feasibility audit: rDNA-derived eccDNA in the aged/young mouse brain Circle-seq atlas

> **Repository note (December 2026).** This report was written in the original `Circle-seq atlas/` analysis folder, and paths in it are relative to that folder. In this repository the dataset metadata and paper full text are in `metadata/`, the three reports are in `reports/`, and the control-locus files from the companion methylation project are in `control_loci/`. The UCSC `mm39_cache/` used by `ref_rebuild/01` and the Windows-only `check_dropbox_sync.ps1` are not included. Tool paths now come from `junction_pilot/config.py`. For re-running, see `REPRODUCIBILITY.md`. The analysis and its numbers are unchanged.

> **Follow-up (2026-09-29):** the pilot proposed in §7 was replaced by a non-canonical-junction pilot. Its design is in `PILOT_JUNCTIONS.md`; results and verdict are in `JUNCTION_PILOT_REPORT.md`.

*Audit date: 2026-09-28. Scope: metadata, paper text, the authors' published eccDNA call tables, and reference sequences only. **No sequencing reads were downloaded.***

Tags used throughout:
- **[V]** verified directly from a primary file in this folder
- **[P]** stated in the paper (paper text in `paper_PMC10973517_fulltext.xml`)
- **[I]** my inference or domain reasoning, not checked against data
- **[U]** a claim the user supplied that I did not re-check

---

## 0. Context for a fresh reader

**The biological question.** In budding yeast, instability of the ribosomal DNA (rDNA) tandem array produces extrachromosomal rDNA circles (ERCs), which build up as mother cells age. The lab's view is that ERCs follow from degradation of the rDNA locus rather than causing it. Johnson & Strehler (1972) proposed that aging causes rDNA loss specifically in post-mitotic cells such as neurons. There is 1970s support (Gaubatz & Cutler 1978, mouse brain; Strehler & Chang 1979, dog brain and human cortex) and almost no modern follow-up. Vaughan et al. 2026 (bioRxiv, skeletal muscle) proposed transcription-associated recombination and R-loops as a way to lose rDNA without cell division, but could not test it. **[U]**, citations not re-checked.

**The question for this dataset.** Do aged mouse brains carry more rDNA-derived eccDNA than young brains? If they do, that would be direct evidence of rDNA excision in a post-mitotic tissue, the mammalian counterpart of the yeast ERC result.

**The lab's existing assets [U].**
- A competitive-mapping reference, frozen at v1.2.0: BK000964.3 looped, plus 347 decoys and 75 GC-matched single-copy controls.
- A prior finding that mm39 contains a 31 kb rDNA copy, 100% identical to the canonical unit, on unplaced scaffold `chrUn_MU069435v1`.
- A prior finding that without competitive mapping the 3′ETS signal is 0% genuine rDNA and the IGS signal about 6%.

---

## 1. Dataset reality check

| Item | Value | Source |
|---|---|---|
| Paper | Hong *et al.*, "The extrachromosomal circular DNA atlas of aged and young mouse brains", *Scientific Data* 2024, doi:10.1038/s41597-024-03146-x, PMC10973517 | [V] |
| Raw data | **SRA BioProject PRJNA1012841**. It is SRA, not GEO. No GEO series is cited. | [V] data availability statement |
| Processed calls | Figshare doi:10.6084/m9.figshare.24086121 (v4): `Annotation.tar.gz` (mm10 calls + annotations, 423 files), `mm39.eccDNA.bed.gz` | [V] downloaded, 103 MB total, coordinate tables only |
| Runs | **84** paired-end runs (SRR25905160 to SRR25905243), one per sample | [V] ENA filereport |
| Design | 6 structures (OB, mPFC, NAc, CPu, Hip, Cb) × 2 ages × **7** = 84. Each cell of the design has exactly 7. | [V] BioSample `tissue` + `dev_stage` |
| Animals | 7 young + 7 aged mice. The paper implies all six structures come from each mouse. | [P] |
| Sample naming | `{Cb,Cpu,Hip,NAc,OB,PFC}{A,Y}{1-7}`. That the trailing digit means the same animal across structures is **[I]**; it is not stated anywhere. | [V] names / [I] pairing |
| Ages | Young **3 months**, aged **19 months** | [P] + [V] BioSample `age` |
| Sex | Paper: **male**. BioSample `sex` field: "missing" for all 84. | [P] / [V] |
| Strain | **Not stated** in the paper (no "C57" or "strain" anywhere in the text) and absent from BioSample. Supplier not given. | [V] |
| Platform | MGISEQ-2000, PE150 | [V] ENA / [P] |
| Depth | The paper gives **no per-sample depth**, only QC summaries (mapping rate 90.1%, soft-clip ~31%, insert 259–306 bp). From ENA: **31.5–89.7 M read pairs per sample, mean 53.4 M** (aged 52.4 M, young 54.4 M). About 16 Gb per sample. | [P] / [V] |
| Input DNA | 129–1000 ng; PSD 7–12 days; phi29 RCA 72 h with exo-resistant random primers; Covaris shearing to 300–400 bp; MGIEasy library kit | [P] |

Per-sample metadata is in `sample_metadata_PRJNA1012841.tsv`, and the run list is in `SRR_accessions_all84.txt`.

## 2. Circle-seq method: the gating question

**What was actually done [P]:** Plasmid-Safe ATP-dependent DNase (PSD) for 7–12 days, followed by phi29 multiply-primed RCA for 72 h. Two standard Circle-seq steps are **absent**:
- There was **no restriction enzyme step to linearise mtDNA**. As a result, mtDNA makes up 11–12% of raw reads.
- Removal of linear DNA was checked **by agarose gel only**. There was no qPCR against a linear single-copy marker.

A gel cannot detect sub-nanogram leftover linear DNA, and phi29 amplifies any surviving linear fragments.

**Q2a. Does RCA bias for or against rDNA-like sequence? [I]**
- **Size bias, the dominant effect.** Multiply-primed phi29 amplification favours small circles: more primer sites per molecule, faster completion of each round, and exponential hyper-branching on short templates. This is why Circle-seq call sets are dominated by circles of a few hundred bp. Here the median of all 2.04 M mm39 calls is **416 bp** [V]. A 45 kb circle is at a kinetic disadvantage of orders of magnitude relative to a 400 bp microDNA.
- **GC bias, against rDNA.** The 28S and ITS2 blocks of the rDNA unit are strongly GC-rich (BK000964.3 overall GC is 48.9% [V], and its annotation flags multiple "CG-rich regions" in 28S and ITS2). High-GC, structured templates slow phi29 strand displacement and random-hexamer priming. The downstream sonication and PCR-based MGI library prep lose them further. Net effect: under-representation of the transcribed core and relative over-representation of AT-richer IGS segments. The mm39 rDNA scaffold, which is mostly IGS, is 41.7% GC [V].
- **Repeat bias, toward artefacts.** phi29 template switching creates chimeric junctions, and these are enriched in repeats. 38.7% of positions in the rDNA unit lie in 31-mers that recur within the unit [V]. Half of the 311 published rDNA circles (155/311) have at least one endpoint within 30 bp of such an intra-unit repeat [V].

**Q2b. Can an rDNA circle be told apart from linear rDNA that survived digestion? [I]**
- A genuine circle shows two signatures:
  - **back-splice (outward-facing) split reads and discordant pairs** at one junction
  - coverage bounded sharply at that junction
- With PE150 reads and ~280 bp inserts, junctions are easily detectable for small circles.
- **The fatal problem is the tandem array.** In the chromosomal array, the end of unit *n* joins the start of unit *n+1*. That head-to-tail junction is identical in sequence to the junction of a circle made of exactly one unit, or any whole number of units. The same holds for any circle whose breakpoints are one unit period apart. Linear array DNA therefore produces exactly the "circle" signature. Coverage cannot help either, because the array gives uniform coverage across the unit.
- **Only sub-unit circles are diagnostic:** circles whose junction is *not* at the unit period.
- Even these are confounded by three things:
  - natural IGS length variants between units (repeat-number polymorphism), which look like deletion junctions against a single reference unit
  - phi29 chimeras
  - linear leftovers within an insert size of real junctions
- **So the circle that is the true ERC analogue, a whole-unit excision, is structurally undetectable by short-read Circle-seq.**

**Q2c. Size range.** Across all 2,042,824 published mm39 calls [V]: p10 221 bp, median 416 bp, p90 1.06 kb, p99 2.4 kb, max 24 kb. Only 0.01% are ≥10 kb and **none are ≥45 kb**. A single-repeat (~45 kb) or multi-repeat rDNA circle is outside the range this protocol and caller recovered in this dataset. Even if one were recovered, point 2b means it could not be distinguished from the array.

## 3. Reference problem

- **mm10 (primary analysis) [P][V].** Reads were aligned with BWA-MEM to GRCm38/mm10. The published mm10 calls contain **only canonical chromosomes** (zero unplaced or random contigs) [V]. mm10 has no complete rDNA unit.
  - I verified that **chr17:39,843,107–39,848,829** is an rDNA-like fragment. It matches BK000964.3 positions **765–6475** (5′ETS, 18S, start of ITS1) in interrupted unique-31-mer blocks, so it is partial or diverged rather than an identical copy [V; `insilico/05_output.txt`].
  - Reads from the 5′ETS and 18S of real rDNA units will be mis-assigned to this chr17 locus as though it were a single-copy genomic region.
  - **364 mm10 circles fall in chr17:39.80–39.90 Mb, and 331 of them have both ends on BK-matching sequence** [V].
- **mm39 (supplementary calls) [V].** These calls do include unplaced scaffolds (GenBank names, e.g. `MU069435.1`). I confirmed the user's claim: MU069435.1 (31,129 bp) is **100.00% identical, ungapped,** to BK000964.3 positions **12,252–43,380**. That covers the last 600 bp of 28S, the 3′ETS and most of the IGS [V; `insilico/02_*`, `03_output.txt`].
  - **311 mm39 circles sit on MU069435.1** [V].
- **Neither build contains BK000964.3 positions 6,476–12,251** (rest of ITS1, 5.8S, ITS2, almost all of 28S) or the IGS tail after 43,380. Reads from those regions go unmapped or are mis-placed. No competitive rDNA-versus-homolog assignment was done.
- **What needs adding**, which is the lab's v1.2.0 reference in essence:
  1. one full BK000964.3 unit, looped so the unit boundary is represented
  2. the existing chr17 fragment and MU069435.1 masked or re-labelled as rDNA, so reads are not split across them
  3. the 347 decoys and 75 single-copy controls
  4. an explicit rule that discards any circle call whose breakpoints are separated by a whole number of unit lengths (±IGS variant tolerance)

  Whether the user's "3′ETS 0% / IGS 6% genuine" benchmark transfers to a whole-genome BWA alignment like this one is **[I] untested**. That benchmark came from the lab's own pipeline.

## 4. What the authors reported

- **They did not look.** A full-text search finds **zero** occurrences of rDNA, ribosom*, 45S, 18S, 28S, rRNA, nucleol*, NOR or satellite [V; `insilico/01_*`]. Repeat annotation covered only RepeatMasker SINE, LINE and LTR classes.
- Their age headline is **fewer eccDNA in aged mice**:
  - 876,918 aged versus 1,168,079 young
  - mean EPM 203 aged versus 258 young [P]
  - mitochondrial split-read CPM higher in aged (6,450 versus 4,486) [P]
- **This is the opening:** nobody has annotated rDNA-derived circles in this atlas.

**My exploratory pass on the authors' own calls** [V numbers; `insilico/04_output.txt`]. This is not a reanalysis. It uses the non-competitive calls described above, and counts are tiny: 0–7 rDNA circles per sample.

| Metric (mm39 MU069435.1 circles) | Aged | Young | MWU p |
|---|---|---|---|
| Per mouse, summed over 6 structures (n=7 v 7) | median 14 | median 27 | 0.002 |
| Per 1,000 eccDNA, per mouse | 0.123 | 0.175 | 0.018 |
| Per 10 M read pairs, per mouse | 0.44 | 0.86 | 0.004 |
| mm10 chr17 rDNA-fragment circles (total) | 127 | 204 | — |

- **Direction: fewer rDNA-mapped circles in aged brain, not more.** This holds even after normalising to total eccDNA, and holds for both rDNA segments (the mm10 5′ETS/18S fragment and the mm39 3′ETS/IGS scaffold).
- It is not uniform across structures: Hip and OB go the other way, non-significantly.
- The circles are small, not ERC-like:
  - median ~400 bp
  - 260 of 311 lie entirely in the IGS
  - 22 samples share an identical 15.4 kb call (MU 12584–28043), which looks like a repeat-boundary artefact. Excluding it does not change the direction (p=0.02).

## 5. What a reanalysis could and could not show

**Could show [I]:**
- Whether **sub-unit rDNA microcircles**, junctions not at the unit period, are enriched above the linear background in Circle-seq libraries. This requires the lab's single-copy GC-matched controls to estimate leftover linear DNA per sample.
- Whether that sub-unit signal differs by age, normalised to total eccDNA, to single-copy control coverage and to mtDNA. Given the published calls, expect **no increase with age**.
- Region comparisons exist (n=7 per cell), but with 0–7 events per sample, power per structure is poor.

**Could not show:**
- **Whole-unit rDNA excision (the ERC analogue).** It cannot be separated from the array (§2b) and is outside the recovered size range (§2c). This alone blocks the headline claim.
- **Array copy number.** Circle-seq has deliberately destroyed the linear genome. Leftover rDNA coverage mixes digestion efficiency, GC bias and RCA stochasticity, so it is not a copy-number readout. Copy number would need the matching non-enriched WGS, which this study does not have.
- **Attribution to post-mitotic neurons.** These are bulk tissues containing dividing and gliogenic cells (OPCs, microglia; OB receives adult-born neurons). Age shifts cell composition: microglial and astrocytic expansion, neuronal loss in some areas. The higher mtDNA CPM in aged mice may partly reflect composition. Cerebellum, dominated by granule neurons, is the least bad case.

**Confounds:**
- cell-composition shift with age
- small-circle and AT bias of phi29
- GC dropout of the 28S core
- phi29 chimeras in intra-unit repeats
- IGS length polymorphism between units, and possibly between the two age cohorts' animals: strain not stated, and the young and aged cohorts may not be littermates
- leftover linear DNA, whose removal was verified by gel only
- mtDNA left circular, which takes up 11% of reads and differs by age
- 7–12 day PSD digestion time that varied between samples
- reference gaps and mis-assignment (§3)

## 6. Cost

- **Data:** 84 runs, **503 GB fastq.gz** (4.49 billion read pairs, 1.35 Tb) [V].
- **Download time [I]:** about 1.5 h at 100 MB/s, about 14 h at 10 MB/s (ENA FTP/Aspera; URLs are in `ena_runs_PRJNA1012841.tsv`).
- **Storage can be avoided:** stream each run through a k-mer pre-filter against the v1.2.0 reference (BK000964.3 + decoys + controls) and keep only matching read pairs [I].
- **Reusable from the existing pipeline [U/I]:**
  - v1.2.0 competitive reference and read assignment
  - the 75 GC-matched single-copy controls, which are directly useful here as the per-sample linear-background estimator
  - per-region (ETS / 18S / ITS / 28S / IGS) accounting
- **To build [I]:**
  1. circle-junction detection on the looped unit (Circle-Map Realign against a reference that also contains the genome, or a custom split-read caller)
  2. a unit-period and IGS-variant junction filter
  3. a phi29-chimera filter (e.g. require discordant-pair support in addition to split reads; exclude junctions with microhomology inside intra-unit repeats)
  4. normalisation to total eccDNA, mtDNA and single-copy controls, plus a mixed model with mouse as a random effect across structures

## 7. Verdict

**No-go for the question as framed.** The single thing that kills it: **Circle-seq with short reads cannot distinguish a whole-unit rDNA circle, the actual ERC analogue, from the chromosomal tandem array.** Its head-to-tail junction is identical to the one between neighbouring array units. On top of that, the protocol recovered nothing ≥45 kb across 2 million calls. The largest call in the set is 24 kb.

What remains measurable is sub-unit rDNA microcircles (~400 bp, mostly IGS). The authors' own calls already point to **fewer** of these in aged brains (per mouse, 14 v 27, p=0.002), not more. Even a clean increase would not show locus excision in neurons, because the tissue is bulk and array copy number is unmeasurable here.

**Optional cheap pilot:** only worth doing if sub-unit circles matter in their own right. Stream-filter four deep cerebellum runs (CbY1 SRR25905167, CbY2 SRR25905189, CbA1 SRR25905243, CbA5 SRR25905209; 25 GB) through v1.2.0 and ask: are non-unit-period rDNA junctions enriched above the single-copy linear background? If not, stop. If yes, extend to all 14 cerebellum runs (73 GB).

---

## Next step for whoever picks this up

1. Decide whether sub-unit rDNA microcircles are scientifically interesting in their own right. They are **not** the ERC analogue.
2. If yes, run the four-sample pilot in §7. Stream from the ENA FTP URLs in `ena_runs_PRJNA1012841.tsv`, filter through reference v1.2.0, and use the single-copy controls for linear background.
3. If the goal remains whole-locus rDNA loss in post-mitotic cells, this dataset is the wrong instrument. Better instruments would be:
   - matched WGS or ddPCR rDNA copy number in sorted neuronal (NeuN+) nuclei, young versus aged
   - long-read, ideally Nanopore, sequencing of exonuclease-enriched DNA, where a single read can span a whole 45 kb circle and show it is not an array

## Files in this folder

| File | What it is |
|---|---|
| `AUDIT.md` | this report |
| `paper_PMC10973517_fulltext.xml` | Europe PMC full text (source for all [P]) |
| `ena_runs_PRJNA1012841.tsv` | ENA run table: read counts, bytes, FTP URLs |
| `sample_metadata_PRJNA1012841.tsv` | 84 runs joined to BioSample attributes (isolate, age, tissue, sex, strain) |
| `SRR_accessions_all84.txt` | run accessions, sorted by sample name |
| `figshare_24086121_metadata.json` | Figshare record |
| `figshare_eccDNA_calls/` | authors' published eccDNA calls: mm10 annotation tables (`Annotation/`) and `mm39.eccDNA.bed.gz`. Processed coordinates, not reads. |
| `insilico/BK000964.3.{fa,gb}`, `MU069435.1.fa`, `JH584304.1.fa`, `mm10_chr17_39.80-39.90Mb.json` | reference sequences (NCBI efetch / UCSC API) |
| `insilico/01_rdna_features_and_paper_terms.py` | rDNA feature table + paper keyword search |
| `insilico/02_map_MU069435_to_BK000964.py` → `MU069435_to_BK000964_blocks.tsv` | places the mm39 scaffold on the rDNA unit |
| `insilico/03_rdna_circles_in_published_calls.py` → `03_output.txt`, `rdna_circles_mm39.tsv`, `rdna_circles_per_sample.tsv` | rDNA circle extraction and per-sample counts |
| `insilico/04_age_comparison_published_calls.py` → `04_output.txt` | exploratory age comparison + genome-wide size distribution |
| `insilico/05_mm10_chr17_rdna_like_and_repeat_ends.py` → `05_output.txt`, `rdna_circles_mm10_chr17.tsv` | mm10 rDNA-like fragment + repeat-endpoint analysis |

Run the scripts from the `Circle-seq atlas` folder with Python 3 (scipy optional, for p-values). The only external fetch is reference sequence.
