#!/usr/bin/env python3
"""CRESCENT (BioThinkLab/CRESCENT 812b242) in three steps, unchanged model code.

  prep  MODE ROOT PROJECT              integer CN table already in ROOT/Main_pack/Data/input/PROJECT/ -> 23 chromosome bins (chrX as chr23)
  chrom MODE ROOT PROJECT CHR OUTDIR   inference + integration for one chromosome bin -> OUTDIR/cnv_chrN.txt (with prob)
  final MODE ROOT PROJECT INDIR OUTDIR 23 annotated bins -> CRESCENT final regions (threshold 0.5)

Same calls as the 2026-09 Gadi wrappers (Result/cnv_driver/workflow/{prepare_crescent_mode,run_crescent_chromosome,
finalize_crescent}.py); only the project name and paths are parameters, and inference runs on CPU.
"""
import json
import os
import shutil
import sys
from pathlib import Path

# chr1-22 plus chrX, which the inputs label chr23: CRESCENT itself skips any chromosome named chrX/chrY
N_CHROM = int(os.environ.get("CRESCENT_N_CHROM", "23"))


def enter(root):
    run_dir = Path(root).resolve() / "Main_pack" / "run"
    os.chdir(run_dir)
    sys.path.insert(0, str(run_dir))
    return run_dir


def clear(path):
    path.mkdir(parents=True, exist_ok=True)
    for child in path.iterdir():
        shutil.rmtree(child) if child.is_dir() else child.unlink()


def prep(mode, root, project):
    run_dir = enter(root)
    from compress import compress
    from pipeline import INPUT_DIR, _compile_processor, _prepare_input, _run_processor, _standardize_bin_files
    prepared_dir, processed, modified = _prepare_input(INPUT_DIR / project)
    print(f"Prepared {project}: table_files={processed}, modified={modified}")
    out = run_dir / f"bin_with_case_{mode}" / project
    exe = _compile_processor(mode)
    rc = _run_processor(exe, prepared_dir, out, False)          # only_use_focal = False
    if rc:
        raise RuntimeError(f"CRESCENT {mode} preprocessing failed: {rc}")
    _standardize_bin_files(out)
    compress(base_input_dir=str(out), output_dir=str(out), include_root=True)
    files = sorted(out.glob("cnv_chr*.txt"))
    if len(files) != N_CHROM or any(f.stat().st_size == 0 for f in files):
        raise RuntimeError(f"expected {N_CHROM} nonempty chromosome bins, found {len(files)}")
    print(f"CRESCENT_{mode.upper()}_PREP_OK")


def chrom(mode, root, project, chrom_number, outdir, chunk_size=5000, batch_size=256):
    outdir = Path(outdir).resolve()
    run_dir = enter(root)
    from check import run_inference
    from mapping import run_integration
    from pipeline import DEL_SCALE_SHAPES
    from window_sampling import generate_sample_chunks
    name = f"chr{chrom_number}"
    bin_root = run_dir / f"bin_with_case_{mode}"
    bin_file = bin_root / project / f"cnv_{name}.txt"
    if not bin_file.is_file():
        raise FileNotFoundError(bin_file)
    inst = run_dir / "buffer" / "instance"
    infer = run_dir / "buffer" / "inference_buffer"
    clear(inst)
    clear(infer)
    infer_path = infer / f"inference_results_{mode}_{project}.tsv"
    seen = total = 0
    for idx, count, n in generate_sample_chunks(project, name, chunk_size=chunk_size, base_dir=str(bin_root),
                                                scale_shapes=DEL_SCALE_SHAPES if mode == "del" else None):
        seen, total = count, total + n
        print(f"{mode} {name}: chunk {idx}/{count} ({n})", flush=True)
        run_inference(str(inst), f"../Model/model_{mode}.pth", batch_size=batch_size, output_file=infer_path.name,
                      chr_list=[name], append_results=idx > 1)
        clear(inst)
    if seen == 0 or not infer_path.is_file():
        raise RuntimeError(f"no inference output for {mode} {name}")
    other = run_dir / ("bin_with_case_del" if mode == "amp" else "bin_with_case_amp")
    run_integration(infer_dir=infer, mut=mode, cancer_types=[project],
                    full_root_amp=bin_root if mode == "amp" else other,
                    full_root_del=bin_root if mode == "del" else other,
                    out_root_amp=bin_root if mode == "amp" else other,
                    out_root_del=bin_root if mode == "del" else other,
                    chrom_list=[chrom_number])
    import pandas as pd
    annotated = pd.read_csv(bin_file, sep="\t")
    if "prob" not in annotated.columns or annotated["prob"].isna().any():
        raise RuntimeError(f"incomplete probability mapping for {mode} {name}")
    outdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(bin_file, outdir / bin_file.name)
    print(f"CRESCENT_{mode.upper()}_{name.upper()}_OK samples={total} rows={len(annotated)}")


def final(mode, root, project, indir, outdir):
    indir, outdir = Path(indir).resolve(), Path(outdir).resolve()
    files = [indir / f"cnv_chr{c}.txt" for c in range(1, N_CHROM + 1)]
    missing = [str(f) for f in files if not f.is_file() or f.stat().st_size == 0]
    if missing:
        raise RuntimeError(f"missing chromosome results: {missing}")
    run_dir = enter(root)
    from threshold import to_segment
    combined = run_dir / f"bin_with_case_{mode}" / project
    combined.mkdir(parents=True, exist_ok=True)
    for f in files:
        shutil.copy2(f, combined / f.name)
    to_segment(project, mode, threshold=0.5, chrom_list=range(1, N_CHROM + 1))
    result = run_dir / "result" / project / mode / f"{project}_om_{mode}.tsv"
    if not result.is_file() or result.stat().st_size == 0:
        raise RuntimeError(f"final CRESCENT result missing: {result}")
    outdir.mkdir(parents=True, exist_ok=True)
    shutil.copy2(result, outdir / result.name)
    (outdir / f"validation_{mode}.json").write_text(json.dumps(
        {"mode": mode, "chromosomes": N_CHROM, "threshold": 0.5, "result": result.name,
         "result_bytes": result.stat().st_size}, indent=2) + "\n")
    print(f"CRESCENT_{mode.upper()}_FINAL_OK")


if __name__ == "__main__":
    step, mode, root, project = sys.argv[1:5]
    assert mode in ("amp", "del")
    if step == "prep":
        prep(mode, root, project)
    elif step == "chrom":
        chrom(mode, root, project, int(sys.argv[5]), sys.argv[6])
    elif step == "final":
        final(mode, root, project, sys.argv[5], sys.argv[6])
    else:
        raise SystemExit(f"unknown step {step}")
