# Non-canonical rDNA junctions in aged vs young mouse cerebellum Circle-seq: pilot report

> **Repository note (December 2026).** This report was written in the original `Circle-seq atlas/` analysis folder, and paths in it are relative to that folder. In this repository the dataset metadata and paper full text are in `metadata/`, the three reports are in `reports/`, and the control-locus files from the companion methylation project are in `control_loci/`. The UCSC `mm39_cache/` used by `ref_rebuild/01` and the Windows-only `check_dropbox_sync.ps1` are not included. Tool paths now come from `junction_pilot/config.py`. For re-running, see `REPRODUCIBILITY.md`. The analysis and its numbers are unchanged.

*Last updated: 2026-09-29 (see §9 Run status for what completed).*

Tags: **[V]** verified from data or files in this folder · **[I]** inference or literature · **[U]** user-supplied, not re-checked.

## 1. Background and question (for a reader with no context)

- **Biology.**
  - In yeast, instability of the ribosomal DNA (rDNA) tandem array produces extrachromosomal rDNA circles as cells age. The lab's view is that these circles are a consequence of rDNA locus degeneration.
  - A 1970s hypothesis (Johnson & Strehler 1972) holds that aging causes rDNA loss in post-mitotic cells such as neurons [U].
  - The question here: do aged mouse brains show more evidence of rDNA rearrangement than young ones?
- **Dataset.**
  - Hong *et al.* 2024, *Sci Data*, "The extrachromosomal circular DNA atlas of aged and young mouse brains". SRA BioProject **PRJNA1012841**.
  - Circle-seq: exonuclease digestion of linear DNA, then phi29 rolling-circle amplification, then MGISEQ PE150.
  - 6 brain structures × 3-month vs 19-month male mice × 7 [V].
  - Full dataset audit: `AUDIT.md`.
- **Why junctions, not circles.** `AUDIT.md` showed that a whole-unit rDNA circle cannot be told apart from the intact tandem array by short reads, because its junction is the array's own head-to-tail junction. This pilot asks a different question instead: are there **rDNA↔rDNA junctions that an intact array cannot produce** (two positions joined that are not adjacent in the canonical 45,306-bp unit BK000964.3)? Such junctions would signal rearrangement, excision or circularisation, whatever the source molecule was. Exonuclease enrichment should concentrate such molecules.
- **Main confound.** phi29 creates chimeric junctions by template switching, and a high-copy near-identical repeat is the worst case for this. Chimera rate may also differ by age, since aged libraries had fewer eccDNA calls.

## 2. Samples [V]

| Run | Sample | Age | Structure | Read pairs |
|---|---|---|---|---|
| SRR25905167 | CbY1 | young, 3 mo | cerebellum | 59,547,388 |
| SRR25905189 | CbY2 | young, 3 mo | cerebellum | 50,274,705 |
| SRR25905243 | CbA1 | aged, 19 mo | cerebellum | 58,201,123 |
| SRR25905209 | CbA5 | aged, 19 mo | cerebellum | 54,617,651 |

- The age mapping comes from the BioSample `dev_stage` and `age` attributes (`sample_metadata_PRJNA1012841.tsv`). The split is 2 young / 2 aged.
- **Data source.** NCBI SRA normalized `.sra` files from the AWS open-data mirror (`sra-pub-run-odp`).
  - ENA FASTQ was tried first, but it ran at about 0.3 MB/s from this machine, against about 20 MB/s from AWS.
  - Each `.sra` was checked with `vdb-validate` (internal column MD5s) before `fasterq-dump --split-files`.
  - All four samples come from the same source.
- FASTQ, `.sra` and alignments were kept in local scratch (`C:\Users\nacho\cs_scratch`) and are not in Dropbox.

## 3. Reference: rebuild and checksum proof [V]

- **The problem.** The frozen v1.2.0 `combined_v2` reference lived in `C:\Users\nacho\rdna_feasibility\` on another machine. It is not present here, and it only ever existed as bisulfite-converted `combined_CT` and `combined_GA` FASTAs, which can't be used for native Circle-seq reads.
- **The rebuild.**
  - Contig list: `GSE89274/results/.../combined_v2_contigs.tsv`. Its sha256 `d7e66bac…930a` matches the frozen `contigs.tsv` checksum recorded in the pipeline manifests.
  - rDNA contig: BK000964.3, taken from `GSE89274/reference/BK000964.3.fasta` (sha256 matches the manifest), rotated by 20,000.
  - Decoys and controls: mm39 sequence at the coordinates encoded in each contig name, fetched from the UCSC API.
  - The 75 controls are byte-identical to the archived `control_loci_v2.fasta`.
- **The proof.** Applying the pipeline's own `replace('C','T')` (and `replace('G','A')`) to the rebuild gives sha256 **`601dc233…04ed`** and **`3e110275…8d95`**. These are exactly the frozen `combined_CT` and `combined_GA` checksums, so the unconverted rebuild is provably the frozen reference. The conventions were: uppercase, 80 columns, CRLF.
  - Scripts: `junction_pilot/ref_rebuild/00_calibrate_conventions.py`, `01_rebuild_and_verify.py`
  - Record: `VERIFICATION.txt`
  - Unconverted reference sha256: `64933548…da3f`
- **Decoy count settled: 346, not 347.** `combined_v2` is 422 contigs = 1 rDNA + **346** decoys + 75 controls, and the contig list is checksum-verified.
  - The 347 in earlier notes is the decoy *window count before reference assembly*. `results/pilot/feasibility/REPORT.md` says "merged into 347 non-overlapping windows".
  - One window was evidently dropped or merged at build time [I on why].
- **Version label.** The same `combined_v2` checksums appear under pipeline versions `1.2.0-frozen-2026-09-24` and `1.3.0-frozen-2026-09-24`. The reference is identified here by checksum.
- **What changed from the WGBS pipeline.** No bisulfite steps: no read conversion, no CT/GA index pair, no directional strand logic, no methylation calling. Reads are aligned natively to the unconverted sequence. The reference sequence itself is unmodified.

## 4. Aligner: bowtie2 two-pass substitution and its validated limits

- **Why a substitution.** The approved tools (official minimap2 v2.31 and bwa-mem2 v2.3 GitHub releases) ship **Linux binaries only**. There is no Windows build and no Windows `mappy` wheel, and this machine has no compiler and no WSL [V]. Rather than install a toolchain that wasn't approved, split reads are recovered with the lab's existing bowtie2 2.5.5 in two passes (`junction_pilot/junction_pipeline.py`, `run_sample.py`):
  1. `bowtie2 --local --very-sensitive-local -X 1000`, paired, against the reference.
  2. Every soft-clipped segment of ≥30 bp from a MAPQ ≥ 20 primary is adapter-trimmed and re-aligned with `bowtie2 --end-to-end --sensitive`. A split read is the primary plus the re-aligned clip, **both MAPQ ≥ 20**. Discordant pairs come from pass 1 (both mates MAPQ ≥ 20).
- **Validation by simulation** (`simulate_validation.py` → `validation/validation_report.json`). Synthetic PE150 reads: 300-bp fragments, 0.3% substitutions, with known junctions. Sensitivity is per simulated fragment, T = 1,000 bp:

| Simulated class | n | Called | Breakpoint accuracy |
|---|---|---|---|
| Normal rDNA fragments (false-positive test) | 3,000 | **0 non-canonical** | — |
| Normal control-locus fragments | 300 | 0 | — |
| Deletion join 2,000→9,000 (45S region) | 200 | 128 (64%) | 98/98 split reads within 5 bp (97 exact) |
| Deletion join 44,000→3,000 (across promoter) | 200 | 50 (25%) | 39/39 within 5 bp |
| Inverted join 2,000 / 8,000 | 100 | 65 (65%) as inverted | — |
| rDNA↔control chimera | 100 | 82 (82%) as inter-contig | — |
| Join with one end at 30,000 (IGS) | 200 | **0** | end not assignable (§5) |
| Small indel 3,000→3,300 | 100 | **0** | reads near 3.3 kb lose MAPQ when clipped (decoy competition) |
| Rotation-break (canonical) fragments | 200 | 0 | position not assignable (§5) |

- **Why sensitivity is below 100%:**
  - A junction must leave at least 30 bp on both sides within one 150-bp read, or else fall between mates.
  - Clipping lowers the alignment score, so reads near decoy-homologous sequence drop below MAPQ 20.
- **Consequences.**
  - Absolute counts are underestimates.
  - Sensitivity depends on position, so where breakpoints fall has to be read against the observability map in §5.
  - Because every sample goes through the same reference, caller and thresholds, **between-sample comparison is not biased by this**, provided junction positions are similar across samples [I].

## 5. Observability: frozen vs sensitivity reference [V]

- Competitive mapping against 346 rDNA-homologous decoys makes much of the unit unassignable.
- `decoy_chrUn_MU069435v1` alone is **100% identical to BK000964.3 12,252–43,380** (see `AUDIT.md`).
- The map uses error-free tiled 150-bp reads (`mappability.py` → `validation/mappability_*.tsv`). A 100-bp bin is observable if at least half of its reads reach MAPQ ≥ 20 on BK000964.3.

| Reference | Observable | Observable canonical runs |
|---|---|---|
| **frozen** (primary; exact v1.2.0 reference) | **12.6 kb / 45.3 kb (27.8%)** | 1–4,400; 5,101–9,300; 9,801–11,500; 43,301–45,400 |
| **noMU** (sensitivity; frozen minus the MU069435 decoy only) | 29.5 kb (65.1%) | adds 12,801–19,900; 20,301–24,700; 24,901–25,200; 25,501–26,700; 38,901–40,500; 42,001–43,300 |

What this means for the question:
- **Under the frozen reference** the observable region is essentially the transcribed 45S region (5′ETS, 18S, ITS1/2, most of 28S) plus the promoter. The 3′ETS and 94% of the IGS are blind.
- **The replication fork barrier is not observable with the frozen reference.** The RFB is the TTF-I Sal-box cluster: 9 motifs at 13,426–14,089, found by motif scan in `validation/rdna_landmarks.tsv` [V motif; I function]. It is only observable with noMU.
- **The canonical rotation-break junction** (canonical 19,999|20,000) is not observable in either reference. The "canonical-boundary" count you asked to see is therefore **structurally zero, not biologically zero**.
- `noMU` is a **modified** reference, used only for sensitivity. It is justified because MU069435 is itself rDNA sequence (an unplaced mm39 piece of an rDNA array), so reads there are rDNA reads whichever copy they came from.

## 6. Junction definitions (pre-registered before any real data)

Coordinates are canonical BK000964.3 (L = 45,306), converted from the rotated contig with the pipeline's `canonical()` (ROTATE = 20,000).

- **Split read.** Primary plus re-aligned clip; each segment ≥30 aligned bp and MAPQ ≥ 20.
  - A = last base before the junction, B = first base after, in the primary's reference-forward orientation.
  - Same orientation: d = (B − A − 1) mod L, d_c = min(d, L − d).
- **Discordant pair.** Both mates MAPQ ≥ 20 on rDNA.
  - FR insert on the circle ≤ 1,000 bp → concordant. The library insert is 259–306 bp.
  - Non-canonical if 1,000 + T < insert < L − T.
  - Same-strand pairs → inverted.
- **Classes:**
  - canonical/rotation-break: d_c ≤ 50 and straddles the contig end
  - adjacent-trivial: d_c ≤ 50, no straddle
  - small indel: 50 < d_c ≤ 1,000, which is largely IGS length variation
  - **non-canonical:** d_c > T, with T = 1,000 bp primary and 500 / 5,000 as sensitivity
  - **inverted:** opposite strands, > 50 bp
  - inverted fold-back: ≤ 50 bp
  - repeat-flagged: either end within 30 bp of an intra-unit repeated 31-mer; reported with and without
- **Deduplication.** By fragment key (both mates' contig, 5′ position, strand).
- **Rates.**
  - rDNA non-canonical rate = non-canonical fragments per 10⁶ deduplicated rDNA fragments (MAPQ ≥ 20).
  - Inter-contig rate = inter-contig junction fragments per 10⁶ deduplicated mapped fragments.

## 7. Denominator: inter-contig chimera rate, and why the within-locus control was abandoned

- **The original plan** was to normalise the rDNA rate by the same class of junction at the 75 single-copy GC-matched control loci. It failed on three counts:
  1. **The count would be ≈ 0.** In the authors' own calls, the 75 loci carry 1, 0, 0 and 0 junction events in the four pilot samples, and 97 across all 84 samples [V, `insilico/06_output.txt`].
  2. **The event class is impossible there.** Each control is 1 kb, so it cannot contain a join more than 1 kb apart.
  3. **Single-copy loci lack a homologous partner.** Template switching is homology-driven, so they would underestimate rDNA's chimera rate anyway [I].
- **Adopted denominator (user decision 2026-09-29).** The per-library rate of **inter-contig junctions**: split reads or discordant pairs joining two different reference contigs. These are almost entirely technical chimeras.
  - The primary version excludes rDNA↔decoy joins, which are ambiguous because the decoys are rDNA-homologous. All inter-contig joins are also reported.
  - Normalised ratio = (rDNA non-canonical rate) / (inter-contig rate).
- **What this denominator can and cannot do.** It indexes each library's **propensity for chimeras**, so it can show whether libraries differ from each other, e.g. aged versus young. It is **not** a within-rDNA technical background. It cannot say whether rDNA non-canonical junctions exceed what phi29 would generate from rDNA itself. The question of whether rDNA rearrangement exists at all is **unanswerable** with this design.

## 8. Results

All numbers are [V] from `junction_pilot/results/`:
- `per_sample_frozen.tsv`, `per_sample_noMU.tsv`
- `events_*.tsv`, `breakpoints_*.tsv`
- `breakpoint_clustering_*.txt`, `final_stats.txt`

n = 2 per age group, so **everything below is descriptive**. No p-values are offered for age.

### 8.1 Library-level quantities (input and amplification proxies)

| | CbY1 (young) | CbY2 (young) | CbA1 (aged) | CbA5 (aged) |
|---|---|---|---|---|
| Read pairs sequenced | 59.5 M | 50.3 M | 58.2 M | 54.6 M |
| Fragments aligned to the 422-contig reference (raw) | 5.85 M | 4.45 M | 7.39 M | 4.63 M |
| Duplicate rate among aligned fragments | 0.84 | 0.82 | 0.85 | 0.83 |
| Dedup fragments with MAPQ ≥ 20 (frozen) | 431,051 | 395,742 | 593,693 | 401,279 |
| rDNA fragments, frozen (45S region) | 17,463 | 16,531 | **3,197** | **2,236** |
| rDNA fragments, noMU (adds IGS) | 55,588 | 48,122 | 31,923 | 25,690 |
| Control-locus fragments | 792 | 570 | 1,094 | 789 |
| Published eccDNA calls (authors, mm39) | 14,533 | 13,929 | 8,831 | 9,842 |

- Per-sample input DNA and amplification cycles are not in the metadata. The proxies available are duplicate rate (similar across samples, 0.82–0.85) and published eccDNA totals (lower in aged, as in the full dataset).
- **The aged libraries carry 5–7× fewer reads in the 45S region** under the frozen reference.
- This difference is dominated by a few highly amplified circles: in each young sample, one junction alone has 84–91 supporting split reads.
- RCA copies each template circle many times, so **fragment counts measure amplification rather than number of molecules** [I, supported by the event data below].

### 8.2 Pre-registered primary metric (frozen reference, fragment-based)

| | CbY1 | CbY2 | CbA1 | CbA5 |
|---|---|---|---|---|
| rDNA non-canonical fragments, T = 1,000 (T500 / T5000) | 166 (166 / 0) | 97 (160 / 0) | 0 (0 / 0) | 26 (33 / 1) |
| per 10⁶ rDNA fragments | 9,506 | 5,868 | 0 | 11,628 |
| Inter-contig fragments (excl. rDNA↔decoy) | 73,870 | 63,063 | 101,456 | 76,284 |
| per 10⁶ mapped fragments | 171,372 | 159,354 | 170,890 | 190,102 |
| **Normalised ratio** | **0.056** | **0.037** | **0.000** | **0.061** |
| Distinct non-canonical junctions (post-hoc) | 4 | 4 | 0 | 2 |
| Support of the single largest junction (split reads) | 84 | 91 | — | 18 |
| Inverted fragments / fold-back | 45 / 39 | 26 / 10 | 12 / 7 | 8 / 3 |
| Small indel (50 bp–1 kb) | 1,458 | 1,339 | 21 | 373 |
| **Canonical rotation-break** | **0** | **0** | **0** | **0** (structurally unobservable, §5) |

- The two age groups overlap: young 0.056 and 0.037, aged 0.000 and 0.061.
- Each sample's value comes from 0–4 distinct junctions, and one of them dominates.
- **Across all four samples the frozen reference yields 10 distinct non-canonical rDNA junctions in total.** None is shared between mice, all are duplication/back-splice type, and all have 0–3 bp microhomology. Examples: CbY1 3,535→944 (5′ETS, 84 reads); CbY2 1,170→50 (5′ETS, 91 reads).

**Two post-hoc findings about the denominator:**
1. **Most inter-contig joins are recurrent decoy↔decoy joins on different chromosomes,** not diffuse chimeras. In CbY1, 74,167 of 74,404 inter-contig joins are decoy↔decoy, and the top 10 contig pairs carry 47,205. These most likely reflect repeat content shared between decoy windows [I]. Random chimeras should be unique, so a post-hoc **singleton** inter-contig junction rate was also computed. It is very similar across libraries: 28.7–36.4 per 10⁴ mapped fragments in both variants.
2. **Rolling-circle amplification inflates fragment counts.** A post-hoc **distinct-junction** count (split-read breakpoints clustered to 10 bp) was also computed, and it is the more meaningful unit.

### 8.3 Sensitivity reference (noMU: IGS visible), distinct junctions (post-hoc)

| | CbY1 | CbY2 | CbA1 | CbA5 |
|---|---|---|---|---|
| Distinct non-canonical junctions (T = 1,000) | 210 | 156 | 173 | 148 |
| … per 10⁶ read pairs sequenced | 3.53 | 3.10 | 2.97 | 2.71 |
| … per 10⁴ rDNA fragments | 37.8 | 32.4 | 54.2 | 57.6 |
| Singleton inter-contig chimeras per 10⁴ mapped fragments | 33.4 | 28.7 | 34.5 | 30.4 |
| **Event ratio** (rDNA junctions per rDNA fragment ÷ singleton chimeras per mapped fragment) | **1.13** | **1.13** | **1.57** | **1.89** |
| Fragment-based normalised ratio (pre-registered form) | 0.051 | 0.043 | 0.046 | 0.048 |
| Distinct inverted junctions | 1,400 | 959 | 1,023 | 847 |

- **The age comparison depends on the normalisation:**
  - Per rDNA fragment, the aged samples are about 1.5× higher (event ratio 1.57 and 1.89 vs 1.13 and 1.13).
  - Per sequenced read pair, they are slightly *lower* (2.97 and 2.71 vs 3.53 and 3.10).
  - The fragment-based pre-registered ratio shows no difference (0.046 and 0.048 vs 0.051 and 0.043).
  - The per-rDNA-fragment difference comes from the denominator: aged libraries have fewer rDNA fragments, not more junctions. The rDNA fragment count is itself shaped by RCA amplification of individual circles (§8.1).
- **No normalisation-robust age difference exists** at n = 2.

### 8.4 Where breakpoints cluster (distinct junction ends, noMU; `results/final_stats.txt`)

| Window | Observed ends | Expected if uniform over observable sequence | Direction |
|---|---|---|---|
| **RFB**: 3′ETS Sal-box/TTF-I cluster, 13,400–14,100 (9 Sal-box motifs, [V] motif scan) | 2 / 1,180 | 28.1 | **depleted**, P(X ≤ 2) = 1.9 × 10⁻¹⁰ |
| T0 + promoter/UCE + TSS | 3 / 1,180 | 16.3 | depleted, P = 6.6 × 10⁻⁵ |
| Spacer-promoter Sal box (43,250–43,500) | 0 / 1,180 | 10.1 | depleted, P = 4 × 10⁻⁵ |
| **IGS 15–27 kb** | **1,032 / 1,180 (87%)** | 433 (37%) | **enriched**, P ≈ 10⁻²⁸⁷ |

- At fragment level, the promoter window looks enriched. That is entirely the single RCA-amplified CbY2 junction (1,170→50) and disappears at event level. The event level is the right unit.
- Junction character:
  - 422 of 590 distinct junctions (72%) have an end within 30 bp of a sequence repeated within the unit.
  - Median microhomology is 4 bp: 472 with 1–10 bp, 76 with more than 10 bp.
  - 413 are duplication/back-splice type and 177 are deletion type.
- **67 junctions occur in two or more mice and 8 in all four.**
  - The most-shared ones appear in **both orientations**, e.g. 15,630→19,240 (deletion) and 19,240→15,630 (duplication).
  - They span a ~3.6 kb spacing and have long microhomology (median 7 bp for shared vs 4 bp for private junctions; up to 37–50 bp).
  - This is the signature expected from **inherited IGS length variants**: rDNA units carrying one more or one fewer copy of a ~3.5 kb IGS repeat block. It is not expected from somatic rearrangement [I].
- Under the frozen reference, the RFB and IGS windows are not observable, and the 20 distinct ends are too few to test.

**Mechanistic reading [I].** Breakpoints concentrate in the repeat-rich IGS (15–27 kb) and avoid the fork barrier and promoters. This fits homology-mediated events, meaning inherited unit-length variants plus repeat-driven phi29 template switching. It does not fit a replication-fork-barrier or transcription-associated fragile-site mechanism. With no within-rDNA technical background, even the "fragile-site" negative can't separate biology from artefact.

### 8.5 Is rDNA enriched above linear carryover? (post-hoc, 2026-09-29; `junction_pilot/linear_carryover.py` → `results/linear_carryover.{tsv,txt}`)

**Logic.** The 75 controls are single-copy, 1 kb, and GC-matched to rDNA (66%), so their fragments measure how much linear DNA survived digestion. The enrichment E is (rDNA fragments per effective kb) ÷ (control fragments per kb).
- Linear array carryover alone predicts E ≈ rDNA copies per haploid genome, taken as 100–300 [U].
- E well above that range would mean excess rDNA, i.e. circles.
- Effective rDNA length is mappability-weighted: 12.47 kb frozen, 28.93 kb noMU.
- The input is the dedup fragment counts already in `per_sample_*.tsv`. No realignment was done.

| | CbY1 (young) | CbY2 (young) | CbA1 (aged) | CbA5 (aged) |
|---|---|---|---|---|
| Control fragments per kb | 10.6 | 7.6 | 14.6 | 10.5 |
| Control density ÷ undigested-genome expectation (lower bound) | 0.48 | 0.41 | 0.68 | 0.53 |
| **E, frozen** (45S + promoter) | **133** | **175** | **17.6** | **17.1** |
| **E, noMU** (adds IGS) | **180** | **216** | **75** | **85** |
| E, IGS bins added by noMU only | 217 | 249 | 119 | 136 |
| 45S ÷ IGS density | 0.60 | 0.69 | 0.15 | 0.13 |
| Linear share of rDNA signal (noMU) at CN 100 / 200 / 300 | 0.56 / 1 / 1 | 0.46 / 0.93 / 1 | 1 / 1 / 1 | 1 / 1 / 1 |

Pooled by age: frozen E is young 150 vs aged 17; noMU E is young 195 vs aged 79.

**Uncertainty.**
- Poisson 95% intervals on E are about ±7%. They do not include locus-to-locus variation among the controls, because per-locus counts were not kept.
- Bounds from the choice of rDNA length and control catchment are wider. For noMU they are 115–259 for young and 48–101 for aged.

**Readings [I]:**
1. **The controls are not nearly absent.** The dedup density at the controls is at least 41–68% of what an undigested genome would give at this depth. Duplicates only lower the dedup count, so the true fraction is higher. These libraries therefore carry substantial linear genomic DNA, and aged libraries carry more.
2. **Young: E lies inside the copy-number range.** The rDNA signal is fully explained by linear carryover if CN is at least about 220. Only at the bottom of the range (CN ≈ 100) would up to about half of it be excess.
   - The RCA-amplified 5′ETS junctions (84 and 91 split reads) are the one clear circle signature. They are real, but small in mass.
   - **No sample is "substantially above" copy number.**
3. **Aged: E is below the copy-number floor** (17 in the 45S region, 75–85 overall). The 45S region is 7× under-represented relative to the IGS in the same library, whereas young libraries show about 1.5×.
   - An intact linear array predicts equal density across the unit. Uniform copy loss would lower 45S and IGS together.
   - So the aged deficit is **specific to the 45S region**, not a plain drop in copy number. Its cause cannot be determined from these tables. Possibilities: region-specific loss of transcribed copies, extraction or digestion behaviour of the 45S region, or GC-related library bias that differs by batch.
   - Taking the aged libraries as a pure-carryover baseline, young show about 8.6× more 45S signal per control kb (about 2.5× across the whole unit). That could come from young-specific circles, from lower 45S representation in aged, or from library differences. n = 2 per group cannot separate these.

**Consequence for the junctions.** Nearly all of the rDNA reads, and therefore most junctions, most likely come from linear array DNA rather than enriched circles. The IGS junctions (87% of ends, at 15–27 kb) sit in the region where E is closest to pure carryover. The non-canonical junctions should therefore be read as **structure of the rDNA array itself**: unit-length variants and rearranged units, plus phi29 chimeras made on linear templates. They are not evidence of circularization.
- This is a different claim, not a weaker one. It concerns the array, not extrachromosomal circles.
- It inherits the §8.4 finding that the shared junctions look inherited (IGS length variants in both orientations). Array rearrangement read this way is germline structure, **not** age-acquired degeneration, unless future data show private, age-biased junctions.
- The exception is the few very high-support 5′ETS back-splice junctions in young (e.g. 3,535→944, a ~2.6 kb sub-unit circle). RCA-scale support points to single circular templates.

### 8.6 Rarefaction check on the distinct-event rate (post-hoc, 2026-09-29; `junction_pilot/rarefaction.py` → `results/rarefaction_{summary.txt,depth_matched.tsv,curves.tsv,curves.png}`)

> **This is a post-hoc analysis of a post-hoc metric** (§8.3). Batch (library prep and sequencing run) is **confounded with age** in this dataset. Depth matching removes a sampling artefact only, and cannot separate age from batch whatever it shows. n = 2 per group; descriptive only.

**Concern.** Aged libraries have about 1.8× fewer rDNA fragments. Distinct-event counts per fragment rise as depth falls, so the aged excess in §8.3 (54.2 and 57.6 vs 37.8 and 32.4 per 10⁴ rDNA fragments) could be a rarefaction effect.

**Method.**
- Event keys and filters are copied from `aggregate.py`. The full-depth counts are reproduced exactly (asserted in the script).
- The sampling unit is the deduplicated fragment, drawn without replacement from the full population. That is N = `rdna_fragments` for rDNA events and N = `mapped_fragments` for inter-contig events. The fragments without junctions, which are not in `junctions.tsv.gz`, are the rest of the population.
- Each point uses 100 seeds.

**1–2. Depth-matched rDNA event rate** (per 10⁴ rDNA fragments, mean [min–max] over 100 subsamples):

| | Full depth | At 31,923 (CbA1 depth) | At 25,690 (CbA5 depth) |
|---|---|---|---|
| CbY1 (young, 55,588) | 37.8 | 40.4 [35.7–44.8] | 40.6 [33.9–47.1] |
| CbY2 (young, 48,122) | 32.4 | 33.9 [29.4–37.9] | 34.8 [28.0–40.5] |
| CbA1 (aged, 31,923) | 54.2 | 54.2 | 55.7 [50.6–60.3] |
| CbA5 (aged, 25,690) | 57.6 | — | 57.6 |

- At a common depth of 25,690, the young rates are 40.6 and 34.8 and the aged rates are 55.7 and 57.6. The ranges do not overlap: the highest young value is 47.1 and the lowest aged value is 50.6.
- **The aged:young ratio falls from 1.59 to 1.50.** Depth accounts for about 15% of the excess.

**3. Rarefaction curves** (`rarefaction_curves.png`):
- The aged rDNA curves sit above the young ones at every matched depth. At 5,000 fragments: 62.5 and 66.6 vs 47.0 and 39.6. At 10,000: 59.4 and 63.4 vs 44.5 and 37.9.
- The rDNA curves are nearly linear: halving the depth reduces events by a factor of 1.85–1.89, against 2.0 for no saturation. Most events are observed once, so rarefaction has little leverage here. That is why depth explains so little of the gap.

**4. Inter-contig chimeras (control).**
- These curves are more concave (full/half-depth factor 1.69–1.73). The recurrent decoy↔decoy hotspots (§8.2) saturate.
- At a common mapped depth of 424,048, the distinct-event rates are 46.9 and 38.2 for young and 49.7 and 40.0 for aged. The singleton rates are 34.5 and 28.7 for young and 38.2 and 30.4 for aged. The aged:young ratio is about 1.05.
- **The curves pair up by sample, not by age:** CbY1 matches CbA1, and CbY2 matches CbA5.
- So the two event classes do rarefy differently: rDNA events are mostly singletons, while inter-contig events are hotspot-dominated. The inter-contig class shows no age structure at matched depth.

**Composition check (added: the confound that matters more than depth).**
- §8.5 showed aged rDNA fragments are much more IGS-heavy: 90–91% of rDNA fragments are in the IGS bins added by noMU, against 66–69% in young.
- 93–96% of distinct events have both ends in those IGS bins.
- Restricted to IGS events per IGS fragment, and depth-matched within the IGS stratum (23,454 fragments):

| CbY1 | CbY2 | CbA1 | CbA5 |
|---|---|---|---|
| 53.4 [47.8–59.7] | 45.1 [39.7–49.5] | 58.8 [54.6–64.8] | 58.8 |

- **The aged:young ratio falls to 1.19,** and CbY1's range overlaps both aged samples.

**5. Verdict.**
- Depth matching alone leaves the aged excess mostly intact: ratio 1.50, ranges separated.
- Matching both depth and region composition leaves a residual of about 1.2×. That residual is within the spread of the two young samples, whose IGS rates are 53.4 and 45.1.
- **Most of the apparent aged excess is a denominator effect.** Aged libraries have fewer 45S fragments (§8.5), which are nearly junction-free, so events per rDNA fragment rise without any more events per IGS fragment.
- The small residual cannot be attributed to age, because batch is confounded with age. This post-hoc metric **does not show a robust age difference**, which agrees with §8.3.

### 8.7 45S counterpart and region census (post-hoc, 2026-09-29; `junction_pilot/rarefaction_45S.py` → `results/rarefaction_45S_{summary.txt,events.tsv}`)

> Post-hoc analysis of a post-hoc metric. Batch is confounded with age; n = 2 per group.

**Two region schemes.** They are kept separate because the reference strata do not coincide with transcribed vs non-transcribed sequence.
- **Strata, used for rates** because they have fragment denominators:
  - **F** = frozen-observable bins: 5′ETS–28S within 1–11,500, **plus 43,301–45,400 of IGS/promoter**. Denominator = frozen rDNA fragments.
  - **I** = bins observable only under noMU: the IGS, **plus 12,801–13,400 of the 3′ETS**.
- **Biology, used for the structural census:** transcribed 45S = 1–13,403 (GenBank TSS to 3′ETS end); IGS = 13,404–45,306.
- Event ends use the exact split-read coordinates. Subsampling is the same as in §8.6.

**F-stratum (45S) rate, depth-matched to 2,236 fragments:**

| | Events (numerator) | F fragments (denominator) | Rate per 10⁴, full depth | Events at 2,236, mean [min–max] |
|---|---|---|---|---|
| CbY1 (young) | 2 | 17,463 | 1.15 | 1.1 [1–2] |
| CbY2 (young) | 2 | 16,531 | 1.21 | 1.5 [1–2] |
| CbA1 (aged) | 0 | 3,197 | 0 | 0 |
| CbA5 (aged) | 2 | 2,236 | 8.94 | 2 |

**This is too few events to support a rate or an age ratio.** Even the counts above overstate them:
- In each young sample, the two "events" are **one junction split across adjacent 10-bp keys**: CbY1 3,535→944 (84 reads) with 3,523→932 (1 read), and CbY2 1,174→47 (91) with 1,176→49 (4).
- The real 45S-internal counts are **1, 1, 0 and 2 junctions**.
- Rates of 4.9 and 6.7 vs 0 and 8.9 at matched depth reflect a single event appearing or not; they are not a measurement.
- The I-stratum counterpart (§8.6) rests on 138–194 events per sample.

**Event census (all 687 distinct events):**

| | Total | Both ends transcribed | Both ends IGS | One end in each |
|---|---|---|---|---|
| CbY1 (young) | 210 | 4 | 206 | 0 |
| CbY2 (young) | 156 | 5 | 151 | 0 |
| CbA1 (aged) | 173 | 0 | 173 | 0 |
| CbA5 (aged) | 148 | 1 | 146 | **1** |
| Young, pooled | 366 | 9 | 357 | 0 |
| Aged, pooled | 321 | 1 | 319 | 1 |

**What the few events touching transcribed sequence are.** Every one of the 11 is duplication/back-splice type with d_c of 1.0–2.6 kb. The listing is in `rarefaction_45S_summary.txt`.
- **The only cross-region event** is CbA5 666→44,657 (18 reads, repeat-flagged). It is a 1.3 kb duplication or circle spanning the TSS: 44,657 is about 650 bp upstream of the promoter.
- It does **not** join transcribed sequence to distant IGS. No such junction exists in any sample.
- Across the observable sequence, junctions joining transcribed to non-transcribed sequence are **absent**, not merely rare.
- Detection is not the explanation. Both regions are observable, and the simulation recovered a cross-promoter join (44,000→3,000) at 25% per fragment (§4). A class with real frequency would have appeared among about 690 events.
- Several transcribed-region junctions have RCA-scale support (84, 91, 21, 18 reads), the signature of individual small sub-unit circles (§8.5).

**Reading.** 99% of events are IGS–IGS, and the age comparison of §8.6 is entirely an IGS comparison. At this depth, 45S-internal events amount to one or two junctions per sample, **so no 45S rate or age claim can be made**. The cross-region structural class is unobserved except for one TSS-spanning duplication.

## 9. Run status

**The run completed for all 4 samples × both reference variants** (`junction_pilot/results/process_log.txt`).

| Step | Status |
|---|---|
| Reference rebuild + checksum proof (CT and GA) | done, **passed** |
| Simulation validation + observability maps | done |
| Download (NCBI AWS `.sra`, 4 runs) | done; all 4 passed `vdb-validate` |
| FASTQ extraction | done; spot counts equal SRA read pairs for all 4 (8-way ranged `fastq-dump`; `fasterq-dump` stalled on this machine) |
| Pass 1 / pass 2 / classify, frozen | done ×4 (20–32 min each) |
| Pass 1 / pass 2 / classify, noMU | done ×4 |
| Aggregation + post-hoc statistics | done |
| Raw data cleanup | FASTQ and `.sra` deleted after each sample. The whole local scratch folder `C:\Users\nacho\cs_scratch` (index, simulated reads, simulated alignments, logs) was deleted at the end and verified absent. No FASTQ, `.sra` or alignment files are in Dropbox. |
| Dropbox upload | verified with `junction_pilot/check_dropbox_sync.ps1`: every file in `Circle-seq atlas/` reported Windows Cloud Files state 2 (in sync) after the final edit |

**Deviations from the plan**, all disclosed here:
1. **bowtie2 two-pass** instead of minimap2 or bwa-mem2 (§4). The approved aligners have no Windows builds.
2. **Sensitivity reference (noMU)** added after simulation revealed the observability problem (§5). The frozen reference remains the primary analysis.
3. **Post-hoc event-level metrics** (distinct junctions; singleton inter-contig chimeras) were added after sample 1 revealed RCA-amplified recurrent junctions and hotspot-dominated decoy↔decoy joins. The pre-registered fragment-based metrics are reported unchanged alongside them.
4. **Data source.** NCBI `.sra` via AWS instead of ENA FASTQ, for speed. Integrity was checked with `vdb-validate` instead of ENA MD5s.
5. Early in the session, one ENA download attempt used aria2 with TLS certificate checking disabled. It was abandoned, and those partial files were deleted without being used. The AWS downloads that were used had certificate checking on.
6. Filtered alignments were **not** copied to Dropbox, per the later instruction; only junction calls and summaries were.

## 10. Verdict

**What this can and cannot establish.** The denominator is an inter-contig chimera rate, not a within-rDNA technical background. So this analysis can compare libraries with each other, but **it cannot say whether rDNA rearrangement exceeds rDNA's own phi29 chimera rate**, and so it cannot say whether rDNA rearrangement exists at all.

**Above background?** Unanswerable by design. Everything observed is consistent with a technical or inherited origin:
- 72% of junction ends lie in intra-unit repeats
- microhomology is 1–10 bp
- 87% of ends are in IGS 15–27 kb
- junctions shared across mice match IGS length variants

**Age difference?** No robust one.
- Frozen reference (primary): 10 distinct junctions in total; young 4 and 4, aged 0 and 2.
- Sensitivity reference: aged is 1.5× higher per rDNA fragment but slightly lower per read pair.

**Breakpoint location?** Depleted, not enriched, at the fork barrier (2 ends vs 28 expected) and at the promoters.

**Extend to the full dataset?** No. More samples fix neither the missing within-rDNA background nor the frozen reference's blindness to 72% of the unit. Two things would be needed first:
- a circular rDNA spike-in taken through phi29, to measure rDNA's own chimera rate
- long-read sequencing to catalogue inherited IGS variants

## 11. Files (all under `Circle-seq atlas/`)

| Path | Content |
|---|---|
| `JUNCTION_PILOT_REPORT.md` | this report |
| `PILOT_JUNCTIONS.md` | design and decision record (pre-registration, blockers, user decisions) |
| `AUDIT.md` | dataset audit and why whole-unit circles are undetectable |
| `junction_pilot/junction_pipeline.py` | junction caller (extract / classify) |
| `junction_pilot/run_sample.py`, `process_all.py` | per-sample driver; orchestration (validate, dump, both variants, delete raw) |
| `junction_pilot/aggregate.py` | per-sample tables, breakpoint table, clustering test |
| `junction_pilot/simulate_validation.py`, `validation/validation_report.json`, `validation/{frozen,noMU}/` | simulation validation |
| `junction_pilot/mappability.py`, `validation/mappability_{frozen,noMU}.tsv` | observability maps |
| `junction_pilot/rdna_landmarks.py`, `validation/rdna_landmarks.tsv` | Sal-box / promoter landmarks |
| `junction_pilot/ref_rebuild/` | reference rebuild, checksum proof (`VERIFICATION.txt`), both FASTAs + sha256, mm39 cache |
| `junction_pilot/samples/<run>/<variant>/` | per-sample `summary.json`, `junctions.tsv.gz` (junction calls, not alignments), bowtie2 logs, `run_manifest.json` |
| `junction_pilot/results/` | `per_sample_{frozen,noMU}.tsv` (all per-sample metrics), `events_*.tsv` (distinct junctions × sample support), `breakpoints_*.tsv` (per-fragment non-canonical breakpoints), `breakpoint_clustering_*.txt`, `final_stats.txt`, `aggregate_stdout.txt`, `process_log.txt` |
| `junction_pilot/linear_carryover.py`, `results/linear_carryover.{tsv,txt}` | rDNA vs control-locus enrichment against copy number (§8.5) |
| `junction_pilot/rarefaction.py`, `results/rarefaction_{summary.txt,depth_matched.tsv,curves.tsv,curves.png}` | depth-matched and region-stratified event rates, rarefaction curves (§8.6) |
| `junction_pilot/rarefaction_45S.py`, `results/rarefaction_45S_{summary.txt,events.tsv}` | 45S-stratum rate, region-pair census, per-event table (§8.7) |
| `junction_pilot/final_stats.py`, `inspect_sample.py` | post-hoc event statistics; per-sample diagnostics |
| `junction_pilot/check_dropbox_sync.ps1` | Dropbox sync-state checker (Windows Cloud Files property) |

**To re-run on another machine:** you need bowtie2 (any OS; on Linux, minimap2 or bwa-mem2 would be preferable) and sratoolkit.
1. Rebuild the index from `ref_rebuild/combined_v2_unconverted.fasta` and check its sha256.
2. Edit the paths at the top of `run_sample.py` and `process_all.py`.
3. Run `process_all.py`, then `aggregate.py`, then `final_stats.py`.
