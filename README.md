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
- **Hole bridging.** Holes between segments are bridged:
  - neighbours with the same allele-specific copy number are merged;
  - otherwise the hole is split at its midpoint;
  - the first and last segments of each chromosome are extended to the chromosome ends.

  Every bridged interval is listed in `bridge_audit.tsv`. The step fails unless every sample covers every base of chr1–22.
- **Values.** `Seg.CN = log2(max(total_cn, 0.01) / ploidy)`. `NumMarkers = ceil(length / 1 kb)` for all sources.
  CRESCENT receives major and minor copy numbers rounded to integers.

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
