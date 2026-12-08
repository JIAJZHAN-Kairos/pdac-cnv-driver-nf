#!/usr/bin/env nextflow
nextflow.enable.dsl = 2

/*
 * Recurrent copy-number driver calling on the audited PDAC WGS cohort (one sample per patient):
 * gap-free hg38 inputs (chr1-22 + chrX as 23, sex-aware; centromere/satellite/PAR masked; < 1 kb segments dropped)
 * -> GISTIC2 (all / purple_only / no_models) + RUBIC + CRESCENT (amp, del x 23 chr) -> summary.
 */

process LIFTOVER_X {
    // PCAWG chrX consensus segments GRCh37 -> hg38, same UCSC liftOver version and options as the autosomes
    container params.container_liftover
    cpus 1
    memory '4 GB'
    publishDir "${params.outdir}/inputs", mode: 'copy'

    input:
    path raw_bed
    path chain

    output:
    path "pcawg_chrX_hg38.lifted.bed", emit: lifted
    path "pcawg_chrX_hg38.unmapped.bed"

    script:
    """
    liftOver -multiple -noSerial -minMatch=0.01 ${raw_bed} ${chain} pcawg_chrX_hg38.lifted.bed pcawg_chrX_hg38.unmapped.bed
    test -s pcawg_chrX_hg38.lifted.bed
    """
}

process PREP_INPUTS {
    tag "${params.prefix}"
    container params.container_py
    cpus 2
    memory '16 GB'
    publishDir "${params.outdir}/inputs", mode: 'copy'

    input:
    path manifest
    path purple_raw
    path purple_dir
    path pcawg_raw_bed
    path pcawg_metadata
    path pcawg_lifted_bed
    path purple_raw_x
    path pcawg_x_raw_bed
    path pcawg_x_metadata
    path pcawg_x_lifted_bed
    path mask
    path fai

    output:
    path "${params.prefix}.seg.tsv",            emit: seg
    path "${params.prefix}.*.seg.tsv",          emit: subset_segs
    path "${params.prefix}.integer_cn.tsv",     emit: integer_cn
    path "${params.prefix}.samples.txt",        emit: samples
    path "${params.prefix}.rubic_markers.tsv",  emit: markers
    path "${params.prefix}.bridge_audit.tsv"
    path "${params.prefix}.input_qc.json"

    script:
    """
    prepare_cn_inputs.py --manifest ${manifest} --purple-raw ${purple_raw} ${purple_raw_x} --purple-dir ${purple_dir} \\
        --pcawg-raw-bed ${pcawg_raw_bed} ${pcawg_x_raw_bed} --pcawg-metadata ${pcawg_metadata} ${pcawg_x_metadata} \\
        --pcawg-lifted-bed ${pcawg_lifted_bed} ${pcawg_x_lifted_bed} --mask ${mask} --min-seg-bp ${params.min_seg_bp} \\
        --fai ${fai} --window ${params.liftover_window} --marker-bp ${params.marker_bp} --prefix ${params.prefix}
    """
}

process DIAG_SUBSETS {
    // diagnostic GISTIC2 subsets, kept out of PREP_INPUTS so its outputs (and the cache below it) stay unchanged
    tag "${params.prefix}"
    container params.container_py
    cpus 1
    memory '4 GB'
    publishDir "${params.outdir}/inputs", mode: 'copy'

    input:
    path seg
    path manifest

    output:
    path "${params.prefix}.*.seg.tsv", emit: subset_segs
    path "${params.prefix}.diag_subsets.json"

    script:
    """
    #!/usr/bin/env python3
    import csv, json
    from collections import defaultdict
    man = list(csv.DictReader(open("${manifest}"), delimiter="\t"))
    pcawg = {r["sample_id"] for r in man if r["cn_source"] == "pcawg_lifted"}
    rows = list(csv.reader(open("${seg}"), delimiter="\t"))
    head, rows = rows[0], rows[1:]
    distinct = defaultdict(set)
    for r in rows:
        distinct[r[0]].add(r[5])
    flat = sorted(s for s, v in distinct.items() if len(v) < 3)
    subsets = {"pcawg_only": pcawg, "no_flat": set(distinct) - set(flat)}
    for name, keep in subsets.items():
        with open("${params.prefix}." + name + ".seg.tsv", "w") as h:
            w = csv.writer(h, delimiter="\t", lineterminator="\n")
            w.writerow(head)
            w.writerows(r for r in rows if r[0] in keep)
    json.dump({"flat_samples_lt3_values": flat, "sizes": {k: len(v) for k, v in subsets.items()}},
              open("${params.prefix}.diag_subsets.json", "w"), indent=2)
    """
}

process FETCH_GISTIC {
    container params.container_py
    storeDir "${params.store}/gistic_2_0_23"
    cpus 2
    memory '4 GB'

    output:
    path "gistic", emit: dir

    script:
    """
    wget -q -O GISTIC_2_0_23.tar.gz ${params.gistic_url}
    mkdir -p src gistic
    tar -xzf GISTIC_2_0_23.tar.gz -C src
    cp "\$(find src -type f -name gp_gistic2_from_seg | head -1)" gistic/
    cp "\$(find src -type f -name ${params.gistic_refgene} | head -1)" gistic/
    chmod +x gistic/gp_gistic2_from_seg
    rm -rf src GISTIC_2_0_23.tar.gz
    cd gistic
    echo "${params.gistic_sha256_gp}  gp_gistic2_from_seg" > expected.sha256
    echo "${params.gistic_sha256_refgene}  ${params.gistic_refgene}" >> expected.sha256
    sha256sum -c expected.sha256
    """
}

process GISTIC2 {
    tag "${subset}"
    container params.container_gistic
    cpus 4
    memory { 48.GB * task.attempt }
    time '24h'
    errorStrategy { task.exitStatus in [137, 140, 143, 2147483647] ? 'retry' : params.gistic_error_strategy }
    maxRetries 3
    publishDir "${params.outdir}", mode: 'copy'

    input:
    tuple val(subset), path(seg)
    path gistic

    output:
    path "gistic2_${subset}", emit: dir

    script:
    """
    mkdir -p gistic2_${subset}
    export LD_LIBRARY_PATH=/usr/local/MATLAB/MATLAB_Compiler_Runtime/v83/runtime/glnxa64:/usr/local/MATLAB/MATLAB_Compiler_Runtime/v83/bin/glnxa64:/usr/local/MATLAB/MATLAB_Compiler_Runtime/v83/sys/os/glnxa64:\${LD_LIBRARY_PATH:-}
    export XAPPLRESDIR=/usr/local/MATLAB/MATLAB_Compiler_Runtime/v83/X11/app-defaults
    export MCR_CACHE_ROOT=\$PWD/mcr_cache
    # files restaged from storeDir lose the execute bit
    cp ${gistic}/gp_gistic2_from_seg ./gp_gistic2_from_seg && chmod +x ./gp_gistic2_from_seg
    ./gp_gistic2_from_seg -b gistic2_${subset} -seg ${seg} -refgene ${gistic}/${params.gistic_refgene} ${params.gistic_args}
    test -s gistic2_${subset}/all_lesions.conf_90.txt
    sha256sum ${seg} ./gp_gistic2_from_seg ${gistic}/${params.gistic_refgene} > gistic2_${subset}/inputs.sha256
    echo "${params.gistic_args}" > gistic2_${subset}/gistic_args.txt
    """
}

process FETCH_RUBIC {
    container params.container_r
    storeDir "${params.store}/rubic_${params.rubic_commit.take(7)}"
    cpus 2
    memory '8 GB'

    output:
    path "Rlib", emit: lib

    script:
    """
    mkdir -p Rlib src
    Rscript -e 'download.file("https://github.com/NKI-CCB/RUBIC/archive/${params.rubic_commit}.tar.gz", "rubic.tar.gz", mode = "wb")'
    tar -xzf rubic.tar.gz -C src --strip-components 1
    R CMD INSTALL --no-docs --no-html --library=Rlib src
    Rscript -e '.libPaths(c("Rlib", .libPaths())); library(RUBIC); cat(as.character(packageVersion("RUBIC")), "\\n")'
    """
}

process RUBIC {
    container params.container_r
    cpus 2
    memory { 96.GB * task.attempt }
    time '36h'
    errorStrategy { task.exitStatus in [137, 140, 143, 2147483647] ? 'retry' : 'finish' }
    maxRetries 2
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path seg
    path markers
    path samples
    path genes
    path rlib

    output:
    path "rubic", emit: dir

    script:
    """
    run_rubic.R ${seg} ${markers} ${samples} ${genes} rubic ${rlib} ${params.rubic_min_probes}
    """
}

process FETCH_CRESCENT {
    container params.container_py
    storeDir "${params.store}/crescent_${params.crescent_commit.take(7)}"
    cpus 2
    memory '4 GB'

    output:
    path "CRESCENT", emit: dir

    script:
    """
    wget -q -O crescent.tar.gz https://github.com/BioThinkLab/CRESCENT/archive/${params.crescent_commit}.tar.gz
    mkdir CRESCENT
    tar -xzf crescent.tar.gz -C CRESCENT --strip-components 1
    test -s CRESCENT/Main_pack/Model/model_amp.pth
    test -s CRESCENT/Main_pack/Model/model_del.pth
    """
}

process CRESCENT_PREP {
    tag "${mode}"
    container params.container_crescent
    cpus 8
    memory '64 GB'
    time '12h'
    errorStrategy { task.exitStatus in [137, 140, 143, 2147483647] ? 'retry' : 'finish' }
    maxRetries 2

    input:
    tuple val(mode), path(integer_cn)
    path crescent

    output:
    tuple val(mode), path("bins/cnv_chr*.txt"), emit: bins

    script:
    """
    cp -rL ${crescent} work_crescent
    mkdir -p work_crescent/Main_pack/Data/input/${params.project}
    cp ${integer_cn} work_crescent/Main_pack/Data/input/${params.project}/
    crescent_step.py prep ${mode} work_crescent ${params.project}
    mkdir -p bins
    cp work_crescent/Main_pack/run/bin_with_case_${mode}/${params.project}/cnv_chr*.txt bins/
    """
}

process CRESCENT_CHROM {
    tag "${mode} chr${chrom}"
    container params.container_crescent
    containerOptions '--shm-size 16g'   // DataLoader workers share tensors via /dev/shm (Docker default 64 MB)
    cpus 16
    memory { 64.GB * task.attempt }
    time '24h'
    errorStrategy { task.exitStatus in [137, 140, 143, 2147483647] ? 'retry' : 'finish' }
    maxRetries 4

    input:
    tuple val(mode), val(chrom), path(bin)
    path crescent

    output:
    tuple val(mode), path("annotated/cnv_chr${chrom}.txt"), emit: annotated

    script:
    """
    export CRESCENT_NUM_WORKERS=${task.cpus}
    export OMP_NUM_THREADS=${task.cpus}
    export MPLBACKEND=Agg
    cp -rL ${crescent} work_crescent
    mkdir -p work_crescent/Main_pack/run/bin_with_case_${mode}/${params.project}
    cp ${bin} work_crescent/Main_pack/run/bin_with_case_${mode}/${params.project}/
    crescent_step.py chrom ${mode} work_crescent ${params.project} ${chrom} annotated
    """
}

process CRESCENT_FINAL {
    tag "${mode}"
    container params.container_crescent
    cpus 4
    memory '32 GB'
    publishDir "${params.outdir}/crescent", mode: 'copy'

    input:
    tuple val(mode), path(annotated, stageAs: 'annotated/*')
    path crescent

    output:
    path "${mode}", emit: dir

    script:
    """
    cp -rL ${crescent} work_crescent
    crescent_step.py final ${mode} work_crescent ${params.project} annotated ${mode}
    mkdir -p ${mode}/annotated_bins && cp annotated/cnv_chr*.txt ${mode}/annotated_bins/
    """
}

process SUMMARIZE {
    container params.container_py
    cpus 2
    memory '8 GB'
    publishDir "${params.outdir}/summary", mode: 'copy'

    input:
    path gistic_dirs
    path rubic
    path crescent_dirs, stageAs: 'crescent/*'

    output:
    path "*.tsv"
    path "summary.json"

    script:
    """
    mkdir -p crescent_all
    cp crescent/*/*_om_*.tsv crescent_all/
    summarize_calls.py ${gistic_dirs.collect { it.toString() }.join(',')} ${rubic} crescent_all
    """
}

process RNA_SUPPORT {
    container params.container_r
    cpus 2
    memory '16 GB'
    publishDir "${params.outdir}/rna_support", mode: 'copy'

    input:
    path gistic_all
    path rubic
    path crescent_dirs, stageAs: 'crescent/*'
    path genes
    path technical
    path pairing
    path local_tpm
    path paca_au
    path paca_ca

    output:
    path "*.tsv"
    path "validation.txt"

    script:
    """
    rna_support.R ${gistic_all} ${rubic} crescent/amp/${params.project}_om_amp.tsv crescent/del/${params.project}_om_del.tsv \
        ${genes} ${technical} ${pairing} ${local_tpm} ${paca_au} ${paca_ca}
    """
}

workflow {
    if (params.rna_only) {
        // RNA support from the published caller outputs in params.outdir (no caller rerun)
        def o = params.outdir
        RNA_SUPPORT(file("${o}/gistic2_all", type: 'dir'), file("${o}/rubic", type: 'dir'),
                    [file("${o}/crescent/amp", type: 'dir'), file("${o}/crescent/del", type: 'dir')],
                    file(params.pc_genes), file(params.technical_peaks), file(params.rna_pairing),
                    file(params.expr_local), file(params.expr_paca_au), file(params.expr_paca_ca))
        return
    }
    def req = ['manifest', 'purple_raw', 'purple_dir', 'pcawg_raw_bed', 'pcawg_metadata', 'pcawg_lifted_bed',
               'purple_raw_x', 'pcawg_x_raw_bed', 'pcawg_x_metadata', 'liftover_chain', 'cn_mask',
               'fai', 'rubic_genes', 'outdir', 'store']
    req.each { if (!params[it]) error "--${it} is required" }

    lifted_x = LIFTOVER_X(file(params.pcawg_x_raw_bed), file(params.liftover_chain)).lifted
    prep = PREP_INPUTS(file(params.manifest), file(params.purple_raw), file(params.purple_dir, type: 'dir'),
                       file(params.pcawg_raw_bed), file(params.pcawg_metadata), file(params.pcawg_lifted_bed),
                       file(params.purple_raw_x), file(params.pcawg_x_raw_bed), file(params.pcawg_x_metadata), lifted_x,
                       file(params.cn_mask), file(params.fai))

    def subsets = params.gistic_subsets.tokenize(',')
    def diag = ['pcawg_only', 'no_flat'].intersect(subsets)
    def subset_segs = diag ? prep.subset_segs.flatten().mix(DIAG_SUBSETS(prep.seg, file(params.manifest)).subset_segs.flatten())
                           : prep.subset_segs.flatten()
    gistic_in = subset_segs
        .map { f -> tuple(f.name.replace("${params.prefix}.", '').replace('.seg.tsv', ''), f) }
        .filter { s, f -> s in subsets }
    gistic = GISTIC2(gistic_in, FETCH_GISTIC().dir)

    rubic = RUBIC(prep.seg, prep.markers, prep.samples, file(params.rubic_genes), FETCH_RUBIC().lib)

    crescent_src = FETCH_CRESCENT().dir
    modes = Channel.of('amp', 'del').combine(prep.integer_cn)
    bins = CRESCENT_PREP(modes, crescent_src).bins
        .transpose()
        .map { mode, f -> tuple(mode, (f.name =~ /cnv_chr(\d+)\.txt/)[0][1] as int, f) }
    annotated = CRESCENT_CHROM(bins, crescent_src).annotated.groupTuple(size: 23)   // chr1-22 + chrX (chr23)
    crescent = CRESCENT_FINAL(annotated, crescent_src).dir

    SUMMARIZE(gistic.dir.collect(), rubic.dir, crescent.collect())

    if (params.rna_pairing) {
        gistic_all = gistic.dir.filter { it.name == 'gistic2_all' }
        RNA_SUPPORT(gistic_all, rubic.dir, crescent.collect(), file(params.pc_genes), file(params.technical_peaks),
                    file(params.rna_pairing), file(params.expr_local), file(params.expr_paca_au), file(params.expr_paca_ca))
    }
}
