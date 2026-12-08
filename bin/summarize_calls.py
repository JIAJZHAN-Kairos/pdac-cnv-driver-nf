#!/usr/bin/env python3
"""Collect GISTIC2 / RUBIC / CRESCENT calls and check sentinel PDAC loci and GISTIC2 marker collapse.

usage: summarize_calls.py GISTIC_DIR[,GISTIC_DIR...] RUBIC_DIR CRESCENT_DIR
GISTIC dirs are named gistic2_<subset> (sorted by name, so column/row order is stable). CRESCENT intervals are merged
when touching (<= 1 bp) and 1-bp fragments dropped. A sentinel gene with no overlapping call gets the distance to the
nearest call of the same direction. Writes gistic_peaks.tsv, sentinel_loci.tsv, gistic_long_blocks.tsv,
summary.json.
"""
import csv
import json
import re
import sys
from pathlib import Path

GENES = {  # hg38, GENCODE v38
    "CDKN2A": (9, 21967752, 21995301, "DEL"), "MTAP": (9, 21802636, 21941115, "DEL"),
    "SMAD4": (18, 51028394, 51085045, "DEL"), "ARID1A": (1, 26693236, 26782104, "DEL"),
    "MAP2K4": (17, 12020829, 12143830, "DEL"), "TP53": (17, 7661779, 7687538, "DEL"),
    "KRAS": (12, 25205246, 25250929, "AMP"), "MYC": (8, 127735434, 127742951, "AMP"),
    "GATA6": (18, 22169589, 22202528, "AMP"), "ERBB2": (17, 39687914, 39730426, "AMP"),
    "AKT2": (19, 40230317, 40285536, "AMP"), "CCND1": (11, 69641156, 69654474, "AMP"),
    "TERT": (5, 1253167, 1295068, "AMP"),
}
# hg38 centromere (approx., UCSC centromeres) plus flanking heterochromatin (1q12, 9q12, 16q11.2) and the whole
# short arm of the acrocentrics, where long GISTIC blocks are expected
HETERO = {1: (121.7e6, 143.2e6), 2: (91.8e6, 96.0e6), 3: (90.5e6, 93.7e6), 4: (49.7e6, 51.8e6),
          5: (46.5e6, 50.1e6), 6: (58.5e6, 59.9e6), 7: (58.1e6, 61.0e6), 8: (44.0e6, 45.9e6), 9: (38.0e6, 68.3e6),
          10: (39.6e6, 41.6e6), 11: (51.1e6, 54.4e6), 12: (34.7e6, 37.2e6), 13: (0, 18.1e6), 14: (0, 18.2e6),
          15: (0, 19.8e6), 16: (36.3e6, 46.4e6), 17: (22.7e6, 26.9e6), 18: (15.4e6, 20.9e6), 19: (24.4e6, 27.2e6),
          20: (25.6e6, 30.4e6), 21: (0, 13.0e6), 22: (0, 15.1e6), 23: (58.1e6, 63.8e6)}  # 23 = chrX


def cnum(value):
    token = str(value).strip().removeprefix("chr")
    return 23 if token.upper() == "X" else int(token)


def parse_gistic(d):
    rows = []
    path = Path(d) / "all_lesions.conf_90.txt"
    with open(path) as h:
        for r in csv.DictReader(h, delimiter="\t"):
            name = r["Unique Name"].strip()
            if "CN values" in name:
                continue
            m = re.match(r"chr(\d+|X):(\d+)-(\d+)", r["Wide Peak Limits"].strip())
            p = re.match(r"chr(\d+|X):(\d+)-(\d+)", r["Peak Limits"].strip())
            rows.append({"subset": Path(d).name.replace("gistic2_", ""), "peak": name,
                         "alteration": "AMP" if name.startswith("Amp") else "DEL",
                         "cytoband": r["Descriptor"].strip(), "chrom": cnum(m[1]), "wide_start": int(m[2]),
                         "wide_end": int(m[3]), "wide_mb": round((int(m[3]) - int(m[2])) / 1e6, 3),
                         "peak_start": int(p[2]), "peak_end": int(p[3]),
                         "q": r["q values"].strip(), "residual_q": r["Residual q values after removing segments shared with higher peaks"].strip()})
    return rows


def long_blocks(d, min_mb=5):
    out = []
    with open(Path(d) / "scores.gistic") as h:
        for r in csv.DictReader(h, delimiter="\t"):
            c, s, e = cnum(r["Chromosome"]), int(r["Start"]), int(r["End"])
            if e - s < min_mb * 1e6:
                continue
            het = HETERO[c]
            inside = s <= het[1] and e >= het[0]  # block overlaps the centromere / heterochromatin
            out.append({"subset": Path(d).name.replace("gistic2_", ""), "type": r["Type"], "chrom": c, "start": s,
                        "end": e, "mb": round((e - s) / 1e6, 2), "overlaps_centromere": inside})
    return out


def regions(path, chrom_col, start_col, end_col, merge_gap=None, min_len=0):
    """merge_gap: merge intervals separated by <= merge_gap bp (CRESCENT writes touching 1-based intervals);
    min_len: then drop intervals of <= min_len bp (CRESCENT 1-bp boundary fragments)."""
    out = []
    with open(path) as h:
        for r in csv.DictReader(h, delimiter="\t"):
            out.append((cnum(r[chrom_col]), int(float(r[start_col])), int(float(r[end_col]))))
    if merge_gap is not None:
        out.sort()
        merged = []
        for c, s, e in out:
            if merged and merged[-1][0] == c and s <= merged[-1][2] + merge_gap:
                merged[-1][2] = max(merged[-1][2], e)
            else:
                merged.append([c, s, e])
        out = [tuple(x) for x in merged if x[2] - x[1] > min_len]
    return out


def hit(regs, c, s, e):
    return [x for x in regs if x[0] == c and x[1] <= e and x[2] >= s]


def size(bp):
    return f"{bp / 1e6:.2f}Mb" if bp >= 1e6 else f"{bp / 1e3:.1f}kb"


def nearest(regs, c, s, e):
    d = [min(abs(x[1] - e), abs(x[2] - s)) for x in regs if x[0] == c]
    return f"-(nearest {size(min(d))})" if d else "-"


def main():
    gdirs = sorted(sys.argv[1].split(","), key=lambda d: Path(d).name)
    rubic, crescent = Path(sys.argv[2]), Path(sys.argv[3])
    peaks = [p for d in gdirs for p in parse_gistic(d)]
    blocks = [b for d in gdirs for b in long_blocks(d)]
    calls = {"RUBIC_AMP": regions(rubic / "focal_amplifications.tsv", "Chromosome", "Start", "End"),
             "RUBIC_DEL": regions(rubic / "focal_deletions.tsv", "Chromosome", "Start", "End")}
    for mode in ("amp", "del"):
        f = next(crescent.glob(f"*_om_{mode}.tsv"))
        calls[f"CRESCENT_{mode.upper()}"] = regions(f, "Chromosome", "Start", "End", merge_gap=1, min_len=1)
    sent = []
    for g, (c, s, e, alt) in GENES.items():
        row = {"gene": g, "expected": alt}
        for d in gdirs:
            sub = Path(d).name.replace("gistic2_", "")
            hp = [p for p in peaks if p["subset"] == sub and p["alteration"] == alt and p["chrom"] == c
                  and p["wide_start"] <= e and p["wide_end"] >= s]
            near = [(p["chrom"], p["wide_start"], p["wide_end"]) for p in peaks
                    if p["subset"] == sub and p["alteration"] == alt]
            row[f"GISTIC2_{sub}"] = (";".join(f"{p['cytoband']}|{p['wide_mb']}Mb|q={p['q']}" for p in hp)
                                     or nearest(near, c, s, e))
        for tool in ("RUBIC", "CRESCENT"):  # same column for AMP and DEL genes; 'expected' says which call set
            hh = hit(calls[f"{tool}_{alt}"], c, s, e)
            row[tool] = ";".join(size(x[2] - x[1]) for x in hh) or nearest(calls[f"{tool}_{alt}"], c, s, e)
        sent.append(row)
    for name, rows in (("gistic_peaks.tsv", peaks), ("gistic_long_blocks.tsv", blocks), ("sentinel_loci.tsv", sent)):
        if rows:
            with open(name, "w", newline="") as h:
                fields = list(dict.fromkeys(k for r in rows for k in r))
                w = csv.DictWriter(h, fieldnames=fields, delimiter="\t", lineterminator="\n", restval="")
                w.writeheader()
                w.writerows(rows)
    summary = {
        "gistic_peaks_by_subset": {Path(d).name: {"AMP": sum(p["alteration"] == "AMP" for p in peaks if p["subset"] == Path(d).name.replace("gistic2_", "")),
                                                  "DEL": sum(p["alteration"] == "DEL" for p in peaks if p["subset"] == Path(d).name.replace("gistic2_", ""))} for d in gdirs},
        "gistic_long_blocks_off_centromere": [b for b in blocks if not b["overlaps_centromere"]],
        "rubic": {k: len(v) for k, v in calls.items() if k.startswith("RUBIC")},
        "crescent": {k: len(v) for k, v in calls.items() if k.startswith("CRESCENT")},
        "cdkn2a": next(r for r in sent if r["gene"] == "CDKN2A"),
    }
    Path("summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
