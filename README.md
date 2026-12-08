# pdac-cnv-driver-nf

Calls recurrent copy-number drivers in the audited PDAC WGS cohort (one sample per patient) with three tools:
GISTIC2 2.0.23, RUBIC 1.0.2 and CRESCENT. It runs on AWS Batch through Seqera.

## Why this rerun

A review on 2026-12-07 found two problems with the earlier 571-sample run.

- **PCAWG liftover holes.** The GRCh37 PCAWG consensus segments were lifted to hg38, and only the longest mapped
  piece of each segment was kept. This left holes of up to about 20 Mb in 74–185 samples. GISTIC2 then merged
  markers across those holes, so chr9:16.3–42.8 Mb became a single block. As a result:
  - there was no CDKN2A peak, although 231 of 570 samples have a homozygous deletion there;
  - false wide peaks appeared on 1q (45 Mb) and at 18q11.2;
  - RUBIC filled the same holes with zero.
- **Cohort.** The 571 samples were only 562 patients, and 28 of those patients were later excluded by the cohort audit.

## Inputs (`PREP_INPUTS`, `bin/prepare_cn_inputs.py`)

- **PURPLE segments** (hg38) for the manifest samples.
- **PCAWG consensus segments**, lifted over with UCSC liftOver `-multiple`.
  - Each segment keeps its longest mapped piece on the source chromosome. This is the same rule as the 571 run, and
    overlaps between these pieces are trimmed in the same way.
  - Other pieces on the source chromosome within 5 Mb of the source segment (`--liftover_window`) are used only to
    fill sequence that no primary piece covers. They never overwrite a neighbouring segment's copy number.
  - The counts go to `input_qc.json` → `pcawg_liftover` (`extra_fill_bp`, `extra_pieces_fully_covered`).
- **chrX (since 2026-12-08)** is included as chromosome 23 for all three callers.
  - PURPLE chrX segments come from `purple_raw_x`. PCAWG chrX consensus segments are lifted over in `LIFTOVER_X`
    with the same liftOver version (482) and options as the autosomes.
  - The manifest needs a `sex` column (male/female). For male samples the expected chrX copy number is ploidy / 2:
    `Seg.CN = log2(CN / (ploidy / 2))`, and the CRESCENT integer copy numbers are doubled.
  - CRESCENT skips any chromosome named chrX, so its input labels chrX as `chr23`.
- **Masking (`cn_mask`, since 2026-12-08).** Regions are removed from every sample before calling:
  - UCSC hg38 centromere models (`centromeres` table), from the first to the last model of each chromosome;
  - UCSC hg38 gap-table `heterochromatin` (1q12, 9q12, 16q11.2 and small centromere flanks);
  - the short arms of the acrocentrics 13, 14, 15, 21 and 22, from base 1 to the centromere;
  - the chrX pseudo-autosomal regions, extended to the chromosome ends.

  Do not use cytoband `acen`/`gvar` bands: they are coarse. The gvar bands 3q11.2, 19p12 and 19q12 are gene-rich
  euchromatin (19q12 holds CCNE1), and the acen bands cover genes such as ROCK1, FRYL and IL17RA. The 2026-12-08 run
  that used them (cnv535x_20261208) lost CCNE1 and gained a 13 Mb 19q13.11 peak at the mask edge.

  Each chromosome is split into the unmasked blocks between these regions.
- **Short segments.** Segments under `min_seg_bp` (1 kb) after clipping to the blocks are dropped. Their sequence is
  bridged like any other hole.
- **Hole bridging, inside each unmasked block** (never across a masked region):
  - neighbours with the same allele-specific copy number are merged;
  - otherwise the hole is split at its midpoint;
  - the first and last segments of each block are extended to the block ends;
  - a block with no segment in a sample takes the copy number of the nearest segment on the chromosome
    (`fill_empty_block`).

  Every bridged interval is listed in `bridge_audit.tsv`. The step fails unless every sample covers every unmasked
  base of chr1–22 and chrX.
- **Values.** `Seg.CN = log2(max(total_cn, 0.01) / expected)`, where `expected` is the ploidy (ploidy / 2 for male
  chrX). `NumMarkers = ceil(length / 1 kb)` for all sources. CRESCENT receives major and minor copy numbers rounded
  to integers. The RUBIC 10-kb marker grid covers the unmasked blocks only.

## Tools

| Step | Version / source | Notes |
|---|---|---|
| GISTIC2 | `gp_gistic2_from_seg` from Broad `GISTIC_2_0_23.tar.gz` (sha256 checked; same binary as the Gadi install), run with the MATLAB runtime v83 in `genepattern/docker-gistic` (pinned digest) | `-genegistic 1 -smallmem 1 -broad 1 -brlen 0.5 -conf 0.90 -armpeel 1 -savegene 1 -gcm extreme -ta 0.1 -td 0.1 -cap 1.5 -rx 0 -qvt 0.25 -maxseg 20000`. With `-cap 1.5` GISTIC2's own high-level deletion flag (copy change < −1.3) can never be set (−1.5 log2 = −1.29), so homozygous deletion must be counted from the seg file. Run on the subsets `all`, `purple_only` and `no_models`. |
| RUBIC | NKI-CCB/RUBIC `d34d5b8` | FDR 0.25, amplification/deletion levels ±0.1, 10 Mb focal threshold, 10-kb marker grid, same three degenerate-null guards as the 571 paper-parity run (hit counts in `run_summary.tsv`). |
| CRESCENT | BioThinkLab/CRESCENT `812b242` | `only_use_focal = False`, threshold 0.5. One task per mode and chromosome; inference runs on CPU. |

`SUMMARIZE` writes the following:
- `gistic_peaks.tsv`
- `sentinel_loci.tsv`: CDKN2A, SMAD4, KRAS, MYC, GATA6, ERBB2 and other PDAC loci (GENCODE v38 hg38), per caller and
  subset; a gene with no overlapping call gets the distance to the nearest call. CRESCENT intervals that touch
  (≤ 1 bp apart) are merged first and 1-bp fragments dropped.
- `gistic_long_blocks.tsv`: GISTIC2 score blocks over 5 Mb; `summary.json` lists those that do not overlap a centromere
  or the 1q12/9q12/16q11.2 heterochromatin (none in the 535 run)

## Run

Launched with `Result/cnv_driver_535_20261207/scripts/launch.py <name> <sha>` (Seqera API, large-disk compute environment).

## Known limitations (535 run, 2026-12-07)

The 2026-12-08 rerun (chrX, masking, < 1 kb filter) addresses the first two items below: no bridging across a
centromere, and no segments inside centromeric or satellite regions or under 1 kb.

- **Bridging across centromeres.** PCAWG holes that span a centromere are split at their midpoint like any other
  hole. On chr18 this put the same breakpoint (18,410,019) in 43 PCAWG samples and created the 18q11.1 amplification
  peak (residual q 0.18), which is the 18q11.2 GATA6 amplicon pushed into the centromere. It is absent from
  `purple_only`. Treat 18q11.1 as an artifact; a future run should not bridge across a centromere.
- **Pericentromeric and micro-segment peaks.** 1q11, 9q11, 12q11, 17p11.1 and 19q11 (PURPLE segments inside
  centromeric satellite) and the sub-kb PURPLE peaks at 2p11.2, 22q12.1 (TTC28) and 14q23.1 are technical; filter
  them before gene-level analyses.
- **RUBIC and short segments.** RUBIC drops segments that contain no 10-kb grid marker (about 35,000 segments under
  10 kb in 490 samples). Those sample × position cells are zero-filled (`run_summary.tsv`), so RUBIC is blind to
  deletions under 10 kb.
- **PCAWG liftover QC.** `input_qc.json` → `pcawg_liftover` now records overlap trimming between primary pieces
  (852 Mb, 324 records in the 535 run, almost all in 1q12/9q12 heterochromatin) and primary pieces more than
  `--liftover_window` from their source (80 pieces, 58.5 Mb: 71 on chr9, 7 on chr1, 2 on chr10). Both are
  recorded, not filtered; the segments are identical to those the 535 run used.
