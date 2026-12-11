# Control-locus expansion v2 — 2026-09-24

Selection, filtering, and reference rebuild only. No sample processing.

## Method (revised mid-build; documented honestly)

Original plan (from the prior report) was to tile 5kb windows genome-wide and rank by GC. That failed to find good matches: the best of 477 candidate 5kb windows (tiled every 5Mb across all 19 autosomes) only reached **55.2% GC** against a 66.0% target — 5kb is too coarse to land on a GC-rich stretch without dilution by surrounding average-GC sequence.

Replaced with a direct genome-wide scan: single sequential pass over `mm39.fa` (already local, no download), sliding 1kb window (250bp step) with a prefix-sum GC calculation, keeping every window ≥55% GC. This is also dramatically faster (70 seconds vs. an extrapolated ~15+ minutes for the blastdbcmd-per-window approach) because it makes zero subprocess calls.

**Result: 42,232 windows ≥55% GC genome-wide, 4,791 of them ≥66.0%.** Shortlisted the 800 closest to the 66.0% target (all landed within 66.0–66.4% — essentially exact).

## Single-copy screening

Self-BLAST (megablast) of all 800 shortlisted candidates against the mm39 BLAST db: **189/786 disqualified** (non-self hit ≥90% identity and ≥100bp) — a 24% failure rate, lower than feared given how repeat-associated GC-rich sequence often is. **611 survived as verified single-copy.**

## Final selection

**75 loci selected** (target range was 50–100; comfortably clears the 50-minimum threshold, so no need to flag a shortfall), each capped at ≤5 per chromosome, prioritized by closeness to the 66.0% target among survivors:

- **GC range: 65.9–66.1%, mean 66.0%** — essentially exact match to rDNA's trusted-region GC content (vs. the old 3-locus set's 39.4%, a real mismatch this replaces).
- **Spread: all 19 autosomes represented**, 1–5 loci each (uneven — chr1 and chr4 got only 1 apiece, most others got 4–5; reflects where GC-matched single-copy candidates happened to survive screening, not a deliberate imbalance).
- Each locus is 1000bp (vs. 5000bp for the original 3) — smaller individual windows, a direct consequence of what it took to hit the GC target (see precision note below).
- Total new control footprint: 75,000bp (5.0× the old 15,003bp).

## Expected precision — revised down from the original estimate, and here's why

The original plan's precision estimate (~4% relative SE) assumed 75 loci at 5kb each (375,000bp, 25× the old footprint). That assumption doesn't survive contact with the data: 5kb windows couldn't hit the GC target at all, so the achievable GC-matched loci are 1kb each. Actual new footprint is 75,000bp — a 5.0× increase, not 25×.

Revised math: old control read count was ~19–41/animal (SE 16–23%, dominated entirely by the control term). At 5.0× the footprint, expect roughly **~95–205 reads/animal**, giving control-term SE of roughly **7–10%**. Combined with the rDNA-side term (~1.5–2%, already small): **total relative SE of roughly 7–9%**, versus 16–23% today. A real ~2–2.5× improvement, not the ~4–5× originally projected.

**If more precision than this is wanted, the lever is window size, not locus count**: the 75 selected loci could each be extended with flanking sequence (e.g., 1kb core → 5kb padded) to recover something closer to the original footprint target. That was *not* done here because it trades against GC purity — the hand-verified 1kb cores are exactly-matched and individually confirmed single-copy; padding them with flanking sequence would pull the average GC back down toward bulk-genome levels and requires re-verifying single-copy status of the *extended* windows (flanking sequence could introduce repeat content the tight core doesn't have). This is a real, unresolved tradeoff between GC purity and precision that I did not decide unilaterally — worth a specific go/no-go before doing it, not folded into this build silently.

## New reference

- `reference/combined_v2/` — 422 contigs (1 rDNA + 346 decoys + 75 new control loci), bowtie2-indexed (`combined_CT`/`combined_GA`, built in <2s each given the reference's small total size).
- `pipeline_config.py` updated: `COMBINED_DIR` now points to `combined_v2`, checksums updated to match.
- **Pipeline version bumped to `1.2.0-frozen-2026-09-24`** (hash suffix `58448d459b3e`, confirmed via `verify_frozen_inputs()` passing cleanly against the new reference — no sample was processed to check this, just the integrity/checksum gate).
- **The old `reference/combined/` (v1, 3 control loci) is untouched, not deleted** — it's what all 12 done animals' `copynum_contig_counts.tsv` were computed against, and stays available if that exact provenance is ever needed again.
- **Applies automatically to the remaining 4 samples** and any future run. The 12 already-done animals are NOT retrofitted here (that was already flagged in the prior plan as a separate decision — cheap for the 4 original pilot samples with `.sra` kept, expensive/re-download-requiring for the other 8).

## .sra persistence fix (also requested)

`download_helpers.prefetch_and_validate()` now calls `persist_sra()` after every successful validation — copies the `.sra` into `raw_data/pilot/` (the same directory the original 4 pilot samples' archives already live in) if it isn't there already, for *every* accession, not just the original 4. Applies uniformly to both the main pipeline's inline download and `prefetch_ahead.py`'s background pre-staging, since both route through the same function. Best-effort: a persistence failure (disk full, permissions) is logged and does not fail the run, since the `.sra` already served its purpose for that run either way.

**Verified**, not just written: confirmed the no-op path (already-persistent file, e.g. the original 4) returns immediately without copying, and confirmed the fresh-copy path with a throwaway dummy file (not a real accession) actually copies to `raw_data/pilot/`, then deleted that test artifact. No real download was performed to test this, per "no sample processing."

**Practical effect**: the next time any reference changes, *all* processed samples (not just the first 4) can skip re-download for a copy-number-only re-run — closing the asymmetry flagged in the prior cost estimate.
