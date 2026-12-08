#!/usr/bin/env python3
"""Build gap-free hg38 copy-number inputs for GISTIC2, RUBIC and CRESCENT.

Differences from the 2026-09 571-sample preparation (Result/cnv_driver/workflow/prepare_571_cn_inputs.py):
  1. PCAWG liftOver pieces: each segment keeps its longest same-chromosome piece (the old rule, unchanged).
     Its other same-chromosome pieces within --window of the source are used only to fill sequence that no
     primary piece covers (they never overwrite another segment); the old rule left holes of up to ~20 Mb.
  2. Remaining holes inside a chromosome are bridged: neighbours with the same allele-specific CN are merged,
     otherwise the hole is split at its midpoint. The first and last segment of every chromosome are extended
     to the chromosome ends, so every sample covers every base of chr1-22 (GISTIC2 otherwise merges markers
     across any position missing in one sample).
  3. NumMarkers = ceil(length / 1 kb) for every source (PURPLE depth windows are 1 kb), so GISTIC2's
     segment-joining rule treats PURPLE and PCAWG segments alike.
  4. (2026-12-08) chrX is included as chromosome 23, sex-aware: for male samples (manifest column `sex`) the expected
     chrX copy number is ploidy / 2, so Seg.CN = log2(CN / (ploidy / 2)) and the CRESCENT integer CN is doubled.
  5. (2026-12-08, --mask) regions in the mask (centromere models, satellite heterochromatin, acrocentric p arms, chrX PAR)
     are removed from every sample. Each chromosome is split into the unmasked blocks between them; bridging and
     end extension happen inside a block, never across a masked region. A block with no segment in a sample takes
     the copy number of the nearest segment on the same chromosome (fill_empty_block; audited).
  6. (2026-12-08, --min-seg-bp) segments shorter than 1 kb after clipping are dropped before bridging; their
     sequence goes to the neighbours like any other hole.
Everything that changes is written to bridge_audit.tsv and input_qc.json.
"""
import argparse
import csv
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path


CHROMS = range(1, 24)  # 23 = chrX


def chrom_number(value):
    token = str(value)
    token = token[3:] if token.startswith("chr") else token
    if token.upper() == "X":
        return 23
    return int(token) if token.isdigit() and 1 <= int(token) <= 23 else None


def read_tsv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path, rows, fields):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def load_sizes(fai):
    sizes = {}
    for line in open(fai):
        f = line.split("\t")
        c = chrom_number(f[0])
        if c is not None:
            sizes[c] = int(f[1])
    assert set(sizes) == set(CHROMS), "fai must contain chr1-22 and chrX"
    return sizes


def seg(sample, chrom, start, end, total, major, minor, source):
    return {"sample": sample, "chromosome": chrom, "start": int(start), "end": int(end),
            "total_cn": float(total), "major_cn": float(major), "minor_cn": float(minor), "source": source}


def load_purple(manifest, purple_raws, purple_dir):
    want_raw = {r["sample_id"]: r for r in manifest if r["cn_source"] == "purple_raw"}
    rows = []
    for purple_raw in purple_raws:
        with open(purple_raw, newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                if r["sample"] in want_raw:
                    rows.append(seg(r["sample"], chrom_number(r["chromosome"]), r["start"], r["end"], r["total_cn"],
                                    r["major_cn"], r["minor_cn"], want_raw[r["sample"]]["source_cohort"]))
    for m in manifest:
        if m["cn_source"] != "purple_file":
            continue
        with open(Path(purple_dir) / m["cn_file"], newline="") as handle:
            for r in csv.DictReader(handle, delimiter="\t"):
                c = chrom_number(r["chromosome"])
                if c is None:
                    continue
                rows.append(seg(m["sample_id"], c, r["start"], r["end"], r["copyNumber"],
                                r["majorAlleleCopyNumber"], r["minorAlleleCopyNumber"], m["source_cohort"]))
    return rows


def lines(paths):
    for path in paths:
        yield from open(path)


def load_pcawg(manifest, raw_beds, metadata_paths, lifted_beds, window):
    want = {r["sample_id"] for r in manifest if r["cn_source"] == "pcawg_lifted"}
    meta = {r["record_id"]: r for path in metadata_paths for r in read_tsv(path) if r["sample"] in want}
    src = {}
    for line in lines(raw_beds):
        c, s, e, rid = line.rstrip("\n").split("\t")[:4]
        if rid in meta:
            src[rid] = (chrom_number(c), int(s), int(e))
    pieces, stats = defaultdict(list), Counter()
    for line in lines(lifted_beds):
        c, s, e, rid = line.rstrip("\n").split("\t")[:4]
        if rid not in meta:
            continue
        stats["pieces"] += 1
        chrom = chrom_number(c)
        if chrom != src[rid][0]:
            stats["pieces_other_chromosome"] += 1
            continue
        pieces[rid].append((int(s), int(e)))
    primary, extra = [], []
    for rid, ps in pieces.items():
        m = meta[rid]
        _, ss, se = src[rid]
        # primary = longest same-chromosome piece (the 2026-09 rule, unchanged)
        best = max(ps, key=lambda iv: (iv[1] - iv[0], -iv[0]))
        primary.append(seg(m["sample"], src[rid][0], best[0] + 1, best[1], m["total_cn"], m["major_cn"],
                           m["minor_cn"], m["source"]))
        primary[-1]["record_id"] = rid
        # recorded, not filtered: the 535 run had 80 such pieces (58.5 Mb; 71 chr9, 7 chr1, 2 chr10)
        if best[1] < ss - window or best[0] > se + window:
            stats["primary_pieces_far_from_source"] += 1
            stats["primary_far_bp"] += best[1] - best[0]
            stats[f"primary_far_chr{src[rid][0]}"] += 1
        for s, e in ps:
            if (s, e) == best:
                continue
            if e < ss - window or s > se + window:
                stats["pieces_far_from_source"] += 1
                continue
            extra.append(seg(m["sample"], src[rid][0], s + 1, e, m["total_cn"], m["major_cn"], m["minor_cn"],
                             m["source"]))
            extra[-1]["record_id"] = rid
    stats["records"] = len(meta)
    stats["records_with_primary_piece"] = len(primary)
    stats["extra_pieces_candidate"] = len(extra)
    return primary, extra, stats


def fill_only(primary_rows, extra_rows):
    """Clip extra liftOver pieces to sequence not covered by any primary piece (or an earlier extra) in the
    same sample/chromosome. Extras never overwrite a primary segment; longer extras are placed first."""
    cover = defaultdict(list)
    for r in primary_rows:
        cover[(r["sample"], r["chromosome"])].append((r["start"], r["end"]))
    for k in cover:
        cover[k] = merge_intervals(cover[k])
    out, stats = [], Counter()
    for r in sorted(extra_rows, key=lambda r: -(r["end"] - r["start"])):
        k = (r["sample"], r["chromosome"])
        pos, frags = r["start"], []
        for a, b in cover[k]:
            if b < pos:
                continue
            if a > r["end"]:
                break
            if a > pos:
                frags.append((pos, a - 1))
            pos = max(pos, b + 1)
            if pos > r["end"]:
                break
        if pos <= r["end"]:
            frags.append((pos, r["end"]))
        for s, e in frags:
            out.append(dict(r, start=s, end=e))
            stats["extra_fragments_added"] += 1
            stats["extra_fill_bp"] += e - s + 1
        if frags:
            cover[k] = merge_intervals(cover[k] + frags)
        else:
            stats["extra_pieces_fully_covered"] += 1
    return out, stats


def merge_intervals(ivs):
    ivs = sorted(ivs)
    out = []
    for s, e in ivs:
        if out and s <= out[-1][1] + 1:
            out[-1] = (out[-1][0], max(out[-1][1], e))
        else:
            out.append((s, e))
    return out


def normalize_only(rows, sizes):
    """Overlap trimming of the 2026-09 preparation (sort by start, end, record; earlier piece wins)."""
    by_key = defaultdict(list)
    for r in rows:
        r = dict(r, start=max(1, r["start"]), end=min(r["end"], sizes[r["chromosome"]]))
        if r["end"] >= r["start"]:
            by_key[(r["sample"], r["chromosome"])].append(r)
    out, trimmed, dropped = [], 0, 0
    for _, segs in by_key.items():
        segs.sort(key=lambda r: (r["start"], r["end"], r.get("record_id", "")))
        prev_end = 0
        for r in segs:
            if r["start"] <= prev_end:
                if prev_end + 1 > r["end"]:
                    dropped += 1
                    continue
                trimmed += prev_end + 1 - r["start"]
                r["start"] = prev_end + 1
            out.append(r)
            prev_end = r["end"]
    return out, trimmed, dropped


def same_state(a, b):
    return all(abs(a[k] - b[k]) < 1e-6 for k in ("total_cn", "major_cn", "minor_cn"))


def load_blocks(mask_path, sizes):
    """Unmasked blocks per chromosome: [(start, end), ...] (1-based, inclusive)."""
    masked = defaultdict(list)
    if mask_path:
        for r in read_tsv(mask_path):
            c = chrom_number(r["chromosome"])
            if c is not None:
                masked[c].append((max(1, int(r["start"])), min(sizes[c], int(r["end"]))))
    blocks = {}
    for c in CHROMS:
        pos, out = 1, []
        for s, e in merge_intervals(masked[c]):
            if s > pos:
                out.append((pos, s - 1))
            pos = max(pos, e + 1)
        if pos <= sizes[c]:
            out.append((pos, sizes[c]))
        blocks[c] = out
    return blocks


def bridge_block(segs, bs, be, sample, chrom, audit, qc):
    """Bridge holes inside one unmasked block and extend the first/last segment to the block ends."""
    merged = [segs[0]]
    for r in segs[1:]:
        a = merged[-1]
        gap = r["start"] - a["end"] - 1
        if gap > 0:
            kind = "merge_same_cn" if same_state(a, r) else "split_midpoint"
            audit.append({"sample": sample, "chromosome": chrom, "gap_start": a["end"] + 1,
                          "gap_end": r["start"] - 1, "gap_bp": gap, "kind": kind, "source": r["source"]})
            qc[f"internal_{kind}"] += 1
            qc["internal_bridged_bp"] += gap
            if kind == "merge_same_cn":
                a["end"] = r["end"]
                continue
            mid = a["end"] + gap // 2
            a["end"] = mid
            r["start"] = mid + 1
        elif same_state(a, r):                      # adjacent identical states: coalesce
            a["end"] = r["end"]
            continue
        merged.append(r)
    if merged[0]["start"] > bs:
        audit.append({"sample": sample, "chromosome": chrom, "gap_start": bs, "gap_end": merged[0]["start"] - 1,
                      "gap_bp": merged[0]["start"] - bs, "kind": "extend_block_start", "source": merged[0]["source"]})
        qc["block_start_extended_bp"] += merged[0]["start"] - bs
        merged[0]["start"] = bs
    if merged[-1]["end"] < be:
        audit.append({"sample": sample, "chromosome": chrom, "gap_start": merged[-1]["end"] + 1, "gap_end": be,
                      "gap_bp": be - merged[-1]["end"], "kind": "extend_block_end", "source": merged[-1]["source"]})
        qc["block_end_extended_bp"] += be - merged[-1]["end"]
        merged[-1]["end"] = be
    return merged


def normalize_and_bridge(rows, sizes, blocks, min_seg_bp):
    by_key = defaultdict(list)
    for r in rows:
        r["start"] = max(1, r["start"])
        r["end"] = min(r["end"], sizes[r["chromosome"]])
        if r["end"] >= r["start"]:
            by_key[(r["sample"], r["chromosome"])].append(r)
    final, audit, qc = [], [], Counter()
    for (sample, chrom), segs in sorted(by_key.items()):
        segs.sort(key=lambda r: (r["start"], -(r["end"] - r["start"]), r.get("record_id", "")))
        clean, prev_end = [], 0
        for r in segs:                                   # overlaps: earlier-starting piece wins
            if r["start"] <= prev_end:
                if r["end"] <= prev_end:
                    qc["overlap_rows_dropped"] += 1
                    continue
                qc["overlap_bases_trimmed"] += prev_end + 1 - r["start"]
                r = dict(r, start=prev_end + 1)
            clean.append(dict(r))
            prev_end = r["end"]
        per_block = []
        for bs, be in blocks[chrom]:                     # clip to unmasked blocks, then drop < min_seg_bp
            inside = []
            for r in clean:
                if r["end"] < bs or r["start"] > be:
                    continue
                s, e = max(r["start"], bs), min(r["end"], be)
                if e - s + 1 < min_seg_bp:
                    qc["short_segments_dropped"] += 1
                    qc["short_segment_bp_dropped"] += e - s + 1
                    continue
                inside.append(dict(r, start=s, end=e))
            per_block.append((bs, be, inside))
        for i, (bs, be, inside) in enumerate(per_block):
            if inside:
                final.extend(bridge_block(inside, bs, be, sample, chrom, audit, qc))
                continue
            # no segment in this block: nearest segment on the same chromosome
            near = [r for r in clean if r["end"] - r["start"] + 1 >= min_seg_bp] or clean
            src = min(near, key=lambda r: max(r["start"] - be, bs - r["end"], 0))
            audit.append({"sample": sample, "chromosome": chrom, "gap_start": bs, "gap_end": be,
                          "gap_bp": be - bs + 1, "kind": "fill_empty_block", "source": src["source"]})
            qc["fill_empty_block"] += 1
            qc["fill_empty_block_bp"] += be - bs + 1
            final.append(dict(src, start=bs, end=be))
    return final, audit, qc


def check_complete(rows, samples, blocks):
    by_key = defaultdict(list)
    for r in rows:
        by_key[(r["sample"], r["chromosome"])].append((r["start"], r["end"]))
    bad = []
    for s in samples:
        for c in CHROMS:
            got = by_key.get((s, c), [])
            # union equals the blocks and lengths add up (so no overlaps)
            if merge_intervals(got) != blocks[c] or sum(e - b + 1 for b, e in got) != sum(
                    e - b + 1 for b, e in blocks[c]):
                bad.append(((s, c), len(got)))
    return bad


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--manifest", required=True)
    p.add_argument("--purple-raw", required=True, nargs="+")
    p.add_argument("--purple-dir", required=True)
    p.add_argument("--pcawg-raw-bed", required=True, nargs="+")
    p.add_argument("--pcawg-metadata", required=True, nargs="+")
    p.add_argument("--pcawg-lifted-bed", required=True, nargs="+")
    p.add_argument("--mask", default=None, help="regions removed from every sample: chromosome, start, end (1-based)")
    p.add_argument("--min-seg-bp", type=int, default=1000)
    p.add_argument("--fai", required=True)
    p.add_argument("--window", type=int, default=5_000_000)
    p.add_argument("--marker-bp", type=int, default=1000)
    p.add_argument("--rubic-marker-spacing", type=int, default=10000)
    p.add_argument("--prefix", default="cohort")
    a = p.parse_args()

    manifest = read_tsv(a.manifest)
    samples = [r["sample_id"] for r in manifest]
    assert len(samples) == len(set(samples)), "duplicate sample ids"
    assert len({r["patient_id"] for r in manifest}) == len(samples), "more than one sample per patient"
    ploidy = {r["sample_id"]: float(r["ploidy"]) for r in manifest}
    assert all(r.get("sex") in ("male", "female") for r in manifest), "manifest needs sex = male/female"
    male = {r["sample_id"] for r in manifest if r["sex"] == "male"}
    sizes = load_sizes(a.fai)
    blocks = load_blocks(a.mask, sizes)

    def expected(sample, chrom):          # copy number of an unaltered region
        return ploidy[sample] / 2 if chrom == 23 and sample in male else ploidy[sample]

    purple = load_purple(manifest, a.purple_raw, a.purple_dir)
    pcawg_primary, pcawg_extra, lift_stats = load_pcawg(manifest, a.pcawg_raw_bed, a.pcawg_metadata,
                                                        a.pcawg_lifted_bed, a.window)
    # primary pieces first resolve their own overlaps exactly as in the 571 preparation, then extras fill holes
    primary_rows, trimmed, dropped = normalize_only(pcawg_primary, sizes)
    lift_stats["primary_overlap_trimmed_bp"] = trimmed
    lift_stats["primary_overlap_dropped_records"] = dropped
    fill_rows, fill_stats = fill_only(primary_rows, pcawg_extra)
    lift_stats.update(fill_stats)
    rows, audit, qc = normalize_and_bridge(purple + primary_rows + fill_rows, sizes, blocks, a.min_seg_bp)
    missing = sorted(set(samples) - {r["sample"] for r in rows})
    if missing:
        raise SystemExit(f"samples without segments: {missing}")
    bad = check_complete(rows, samples, blocks)
    if bad:
        raise SystemExit(f"incomplete coverage after bridging: {bad[:10]}")

    seg_rows, cres_rows = [], []
    for r in rows:
        length = r["end"] - r["start"] + 1
        seg_rows.append({"Sample": r["sample"], "Chromosome": r["chromosome"], "Start": r["start"], "End": r["end"],
                         "NumMarkers": max(1, math.ceil(length / a.marker_bp)),
                         "Seg.CN": f"{math.log2(max(r['total_cn'], 0.01) / expected(r['sample'], r['chromosome'])):.12g}"})
        major = max(0, int(math.floor(r["major_cn"] + 0.5)))
        minor = max(0, int(math.floor(r["minor_cn"] + 0.5)))
        if r["chromosome"] == 23 and r["sample"] in male:   # one X is the normal state: scale to the autosomal level
            major, minor = 2 * major, 2 * minor
        cres_rows.append({"GDC_Aliquot": r["sample"], "Chromosome": f"chr{r['chromosome']}", "Start": r["start"],
                          "End": r["end"], "Copy_Number": major + minor, "Major_Copy_Number": major,
                          "Minor_Copy_Number": minor})
    pre = a.prefix
    write_tsv(f"{pre}.seg.tsv", seg_rows, ["Sample", "Chromosome", "Start", "End", "NumMarkers", "Seg.CN"])
    write_tsv(f"{pre}.integer_cn.tsv", cres_rows,
              ["GDC_Aliquot", "Chromosome", "Start", "End", "Copy_Number", "Major_Copy_Number", "Minor_Copy_Number"])
    write_tsv(f"{pre}.bridge_audit.tsv", audit,
              ["sample", "chromosome", "gap_start", "gap_end", "gap_bp", "kind", "source"])
    with open(f"{pre}.samples.txt", "w") as h:
        h.writelines(s + "\n" for s in samples)
    subsets = {"all": samples,
               "purple_only": [r["sample_id"] for r in manifest if r["cn_source"] != "pcawg_lifted"],
               "no_models": [r["sample_id"] for r in manifest if "model" not in r.get("sample_type", "").lower()]}
    for name, members in subsets.items():
        keep = set(members)
        write_tsv(f"{pre}.{name}.seg.tsv", [r for r in seg_rows if r["Sample"] in keep],
                  ["Sample", "Chromosome", "Start", "End", "NumMarkers", "Seg.CN"])
    n = 0
    with open(f"{pre}.rubic_markers.tsv", "w") as h:
        h.write("Name\tChromosome\tPosition\n")
        for c in CHROMS:
            for pos in range(a.rubic_marker_spacing // 2, sizes[c] + 1, a.rubic_marker_spacing):
                if not any(bs <= pos <= be for bs, be in blocks[c]):
                    continue
                n += 1
                h.write(f"M{n:07d}\t{c}\t{pos}\n")
    # sentinel: CDKN2A (hg38 chr9:21,967,752-21,995,301) deep deletions, per source
    cdkn2a = Counter()
    for r in seg_rows:
        if r["Chromosome"] == 9 and r["Start"] <= 21_980_000 <= r["End"] and float(r["Seg.CN"]) < -3:
            cdkn2a[r["Sample"]] = 1
    src = {r["sample_id"]: r["source_cohort"] for r in manifest}
    internal = [x for x in audit if x["kind"] in ("merge_same_cn", "split_midpoint")]
    per_sample = Counter(r["Sample"] for r in seg_rows)
    out = {
        "samples": len(samples), "patients": len({r["patient_id"] for r in manifest}),
        "by_source": dict(Counter(r["source_cohort"] for r in manifest)),
        "by_cn_source": dict(Counter(r["cn_source"] for r in manifest)),
        "segments": len(seg_rows),
        "segments_per_sample_min_median_max": [min(per_sample.values()), statistics.median(per_sample.values()),
                                               max(per_sample.values())],
        "pcawg_liftover": dict(lift_stats),
        "pcawg_piece_window_bp": a.window,
        "bridging": dict(qc),
        "internal_gaps": len(internal),
        "internal_gaps_by_source": dict(Counter(src[x["sample"]] for x in internal)),
        "internal_gap_bp_max": max((x["gap_bp"] for x in internal), default=0),
        "internal_gaps_over_1mb": sum(x["gap_bp"] > 1_000_000 for x in internal),
        "cdkn2a_deep_deletion_samples": sum(cdkn2a.values()),
        "cdkn2a_deep_deletion_by_source": dict(Counter(src[s] for s in cdkn2a)),
        "gistic_subsets": {k: len(v) for k, v in subsets.items()},
        "rubic_markers": n,
        "marker_bp_for_NumMarkers": a.marker_bp,
        "log_ratio": "log2(max(total_cn,0.01)/expected); expected = ploidy, or ploidy/2 for chrX (23) of male samples",
        "sex": dict(Counter(r["sex"] for r in manifest)),
        "chromosomes": "1-22 and X (written as 23)",
        "mask_file": a.mask, "mask_bp_per_sample": sum(sizes.values()) - sum(e - s + 1 for c in CHROMS for s, e in blocks[c]),
        "unmasked_blocks": sum(len(blocks[c]) for c in CHROMS),
        "min_seg_bp": a.min_seg_bp,
        "fill_empty_block_by_kind": dict(Counter(f"chr{x['chromosome']}" for x in audit if x["kind"] == "fill_empty_block")),
        "coverage_check": "every sample covers every unmasked base of chr1-22 and chrX: PASS",
    }
    Path(f"{pre}.input_qc.json").write_text(json.dumps(out, indent=2) + "\n")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
