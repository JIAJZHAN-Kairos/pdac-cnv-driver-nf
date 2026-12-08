#!/usr/bin/env Rscript
# RNA dosage support for recurrent CNA genes (port of Result/cnv_driver/workflow/plot_recurrent_peak_gene_rna_support.R,
# the 571 analysis), applied to the 535 run.
#
# Same as the 571 analysis:
#   - candidate genes = autosomal protein-coding GENCODE v38 genes overlapping any recurrent call of GISTIC2
#     (wide peaks, q <= 0.25, subset `all`), RUBIC (focal calls) or CRESCENT (om calls);
#   - gene CN = GISTIC2 all_data_by_genes.txt (mean over duplicate symbols);
#   - expression = log2(x + 1) of the local TPM matrix (HMF, internal, APGI) or the ICGC normalised read counts
#     (PACA-AU, PACA-CA; max over Ensembl ids sharing a symbol);
#   - pairs = primary-tumour RNA with rna_qc_pass; strict sensitivity = explicit WGS-WTS / same-specimen pairs;
#   - per study: Spearman rho if n >= 10, >= 3 distinct CN values and expression variance > 0; one-sided t p;
#   - fixed-effect Fisher z across studies (weights n - 3); testable = >= 2 studies;
#     supported = testable, combined rho > 0 and BH q < 0.05 over the candidate genes.
# Changes for the 535 run:
#   - GISTIC2 wide peaks listed in technical_peaks.tsv are dropped;
#   - CRESCENT intervals that touch (gap <= 1 bp) are merged and 1-bp fragments dropped;
#   - background: the same test on every other protein-coding gene (BH within the background), to show how often a
#     gene outside the recurrent calls passes.
# Usage: rna_support.R <gistic_all_dir> <rubic_dir> <crescent_amp.tsv> <crescent_del.tsv> <genes.tsv>
#        <technical_peaks.tsv> <pairing.tsv> <local_tpm.tsv> <paca_au.tsv.gz> <paca_ca.tsv.gz>
suppressPackageStartupMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 10L)
gistic_dir <- a[1]; rubic_dir <- a[2]; crescent <- c(AMP = a[3], DEL = a[4]); genes_path <- a[5]
technical_path <- a[6]; pairing_path <- a[7]
expr_paths <- c(local = a[8], `PACA-AU` = a[9], `PACA-CA` = a[10])
focal_bp <- 3000000L
studies <- c("HMF", "internal", "APGI", "PACA-AU", "PACA-CA")

bh <- function(p) {
  out <- rep(NA_real_, length(p))
  ok <- is.finite(p)
  out[ok] <- p.adjust(p[ok], method = "BH")
  out
}

genes <- fread(genes_path, colClasses = list(character = c("gene_id", "gene")))
genes[, chrom := as.integer(chrom)]

# ---- recurrent calls -------------------------------------------------------------------------------------------
technical <- fread(technical_path)
parse_gistic <- function(alteration) {
  mode <- if (alteration == "AMP") "amp" else "del"
  lines <- strsplit(readLines(file.path(gistic_dir, paste0(mode, "_genes.conf_90.txt")), warn = FALSE), "\t", fixed = TRUE)
  names(lines) <- vapply(lines, `[`, character(1), 1)
  q <- as.numeric(lines[["q value"]][-1])
  bounds <- lines[["wide peak boundaries"]][-1]
  band <- lines[["cytoband"]][-1]
  keep <- is.finite(q) & q <= 0.25 & nzchar(bounds)
  tech <- bounds %in% technical[type == alteration, wide_peak]
  m <- regmatches(bounds, regexec("^chr([0-9]+):([0-9]+)-([0-9]+)$", bounds))
  x <- rbindlist(lapply(which(keep), function(i) {
    b <- m[[i]]
    data.table(tool = "GISTIC2", alteration = alteration, chrom = as.integer(b[2]), start = as.integer(b[3]),
               end = as.integer(b[4]), call_id = paste0(band[i], ":", bounds[i]), q_value = q[i], technical = tech[i])
  }))
  x
}
merge_touching <- function(x, gap = 1L) {
  setorder(x, chrom, start)
  x[, grp := cumsum(c(TRUE, start[-1] > cummax(end)[-.N] + gap)), by = chrom]
  x[, .(start = min(start), end = max(end)), by = .(chrom, grp)][, grp := NULL][]
}
calls <- rbindlist(list(parse_gistic("AMP"), parse_gistic("DEL")), fill = TRUE)
n_technical <- calls[technical == TRUE, .N, by = alteration]
calls <- calls[technical == FALSE][, technical := NULL]
for (alt in c("AMP", "DEL")) {
  mode <- if (alt == "AMP") "amplifications" else "deletions"
  x <- fread(file.path(rubic_dir, paste0("focal_", mode, ".tsv")))
  x <- x[, .(tool = "RUBIC", alteration = alt, chrom = as.integer(Chromosome), start = as.integer(Start),
             end = as.integer(End), q_value = NA_real_)]
  x[, call_id := sprintf("chr%d:%d-%d", chrom, start, end)]
  calls <- rbind(calls, x, fill = TRUE)
  x <- fread(crescent[[alt]])
  x <- x[, .(chrom = as.integer(sub("^chr", "", Chromosome)), start = as.integer(Start), end = as.integer(End))]
  n_raw <- nrow(x)
  x <- merge_touching(x)[end - start > 1L]
  message(sprintf("CRESCENT %s: %d raw intervals -> %d after merging touching and dropping 1-bp", alt, n_raw, nrow(x)))
  x[, `:=`(tool = "CRESCENT", alteration = alt, q_value = NA_real_, call_id = sprintf("chr%d:%d-%d", chrom, start, end))]
  calls <- rbind(calls, x, fill = TRUE)
}
calls[, length_bp := end - start]
stopifnot(all(calls$chrom %between% c(1L, 23L)), all(calls$start < calls$end))  # 23 = chrX

overlap_genes <- function(stratum) {
  x <- copy(calls)
  if (stratum == "focal_lt_3mb") x <- x[length_bp < focal_bp]
  setkey(x, chrom, start, end)
  g <- copy(genes)
  setkey(g, chrom, start, end)
  hit <- foverlaps(g, x, type = "any", nomatch = 0L)
  out <- hit[, .(call_id = paste(unique(call_id), collapse = ";"), region_mb = round(min(length_bp) / 1e6, 3)),
             by = .(alteration, tool, gene)]
  out[, stratum := stratum]
  setcolorder(out, "stratum")
  out[]
}
membership <- rbindlist(list(overlap_genes("native_all"), overlap_genes("focal_lt_3mb")))
candidate_genes <- sort(unique(membership[stratum == "native_all", gene]))
all_genes <- sort(unique(genes$gene))
message(sprintf("candidate genes %d of %d protein-coding", length(candidate_genes), length(all_genes)))

# ---- CN, expression, pairs ---------------------------------------------------------------------------------------
cn_dt <- fread(file.path(gistic_dir, "all_data_by_genes.txt"), showProgress = FALSE)
cn_dt[, gene := sub("\\|.*$", "", `Gene Symbol`)]
cn_dt <- cn_dt[gene %in% all_genes]
sample_cols <- setdiff(names(cn_dt), c("Gene Symbol", "Gene ID", "Locus ID", "Cytoband", "gene"))
cn_dt <- cn_dt[, lapply(.SD, mean, na.rm = TRUE), by = gene, .SDcols = sample_cols]
cn <- as.matrix(cn_dt[, ..sample_cols]); rownames(cn) <- cn_dt$gene; storage.mode(cn) <- "double"
rm(cn_dt)

max_na <- function(v) if (all(is.na(v))) NA_real_ else max(v, na.rm = TRUE)
load_expression <- function(path, local) {
  x <- if (grepl("\\.gz$", path)) fread(cmd = paste("gzip -cd", shQuote(path)), na.strings = c("", "NA"), showProgress = FALSE)
       else fread(path, na.strings = c("", "NA"), showProgress = FALSE)  # no R.utils in the container
  id_col <- names(x)[1]
  if (local) {
    setnames(x, id_col, "gene")
    x <- x[gene %in% all_genes]
  } else {
    setnames(x, id_col, "gene_id")
    x[, gene_id := sub("\\..*$", "", gene_id)]
    x <- merge(x, unique(genes[, .(gene_id, gene)]), by = "gene_id", all = FALSE)
    value_cols <- setdiff(names(x), c("gene_id", "gene"))
    x <- x[, lapply(.SD, max_na), by = gene, .SDcols = value_cols]
  }
  value_cols <- setdiff(names(x), "gene")
  for (column in value_cols) set(x, j = column, value = log2(as.numeric(x[[column]]) + 1))
  x <- x[!duplicated(gene)]
  m <- as.matrix(x[, ..value_cols]); rownames(m) <- x$gene; storage.mode(m) <- "double"
  m
}
expression <- list(local = load_expression(expr_paths[["local"]], TRUE),
                   `PACA-AU` = load_expression(expr_paths[["PACA-AU"]], FALSE),
                   `PACA-CA` = load_expression(expr_paths[["PACA-CA"]], FALSE))

pairing_all <- fread(pairing_path, colClasses = list(character = "rna_qc_pass"))
pairing <- pairing_all[primary_tumour_rna == "yes" & toupper(rna_qc_pass) == "TRUE" & wgs_sample_id %in% colnames(cn)]
stopifnot(uniqueN(pairing$wgs_sample_id) == nrow(pairing))
pairing_strict <- pairing[pair_level %in% c("explicit_project_WGS_WTS_mapping", "same_ICGC_specimen")]

expand_rows <- function(m, g) {
  out <- matrix(NA_real_, nrow = length(g), ncol = ncol(m), dimnames = list(g, colnames(m)))
  common <- intersect(g, rownames(m))
  out[common, ] <- m[common, , drop = FALSE]
  out
}

# per-study Spearman, identical rules to the 571 script (vectorised over genes)
run_study <- function(p, gene_set) {
  rows <- list()
  for (study in studies) {
    ps <- p[study_project == study]
    e <- expression[[if (study %in% c("HMF", "internal", "APGI")) "local" else study]]
    ps <- ps[wgs_sample_id %in% colnames(cn) & rna_matrix_column %in% colnames(e)]
    X <- expand_rows(cn[, ps$wgs_sample_id, drop = FALSE], gene_set)
    Y <- expand_rows(e[, ps$rna_matrix_column, drop = FALSE], gene_set)
    res <- vapply(seq_along(gene_set), function(i) {
      x <- X[i, ]; y <- Y[i, ]
      ok <- is.finite(x) & is.finite(y)
      n <- sum(ok)
      rho <- NA_real_; pv <- NA_real_
      if (n >= 10L && length(unique(x[ok])) >= 3L && sd(y[ok]) > 0) {
        rho <- suppressWarnings(cor(x[ok], y[ok], method = "spearman"))
        if (is.finite(rho)) {
          rc <- max(min(rho, 0.999999), -0.999999)
          pv <- pt(rc * sqrt((n - 2) / max(1e-12, 1 - rc^2)), df = n - 2, lower.tail = FALSE)
        }
      }
      c(n, rho, pv)
    }, numeric(3))
    rows[[study]] <- data.table(gene = gene_set, study_project = study, n = as.integer(res[1, ]),
                                spearman_rho = res[2, ], one_sided_p = res[3, ])
  }
  rbindlist(rows)
}
run_meta <- function(per_study, gene_set) {
  meta <- per_study[is.finite(spearman_rho) & n >= 10L, {
    z <- atanh(pmax(pmin(spearman_rho, 0.999999), -0.999999))
    w <- pmax(n - 3, 1)
    zbar <- sum(w * z) / sum(w)
    .(n_total = sum(n), n_studies = .N, meta_rho = tanh(zbar),
      one_sided_meta_p = pnorm(zbar * sqrt(sum(w)), lower.tail = FALSE))
  }, by = gene]
  out <- merge(data.table(gene = gene_set), meta, by = "gene", all.x = TRUE)
  out[, n_studies := fifelse(is.na(n_studies), 0L, n_studies)]
  out[, testable := is.finite(one_sided_meta_p) & n_studies >= 2L]
  out[, q_bh := bh(fifelse(testable, one_sided_meta_p, NA_real_))]
  out[, supported := testable & meta_rho > 0 & q_bh < 0.05]
  out[]
}

background_genes <- setdiff(all_genes, candidate_genes)
primary_ps <- run_study(pairing, all_genes)
strict_ps <- run_study(pairing_strict, all_genes)
primary <- run_meta(primary_ps[gene %in% candidate_genes], candidate_genes)
strict <- run_meta(strict_ps[gene %in% candidate_genes], candidate_genes)
background <- run_meta(primary_ps[gene %in% background_genes], background_genes)

# ---- outputs -------------------------------------------------------------------------------------------------------
gene_stats <- merge(primary, strict, by = "gene", all = TRUE, suffixes = c("_primary", "_strict"))
fwrite(gene_stats, "candidate_gene_cn_expression_support.tsv", sep = "\t")
fwrite(primary_ps[gene %in% candidate_genes], "candidate_gene_cn_expression_by_study.tsv", sep = "\t")
fwrite(background, "background_gene_cn_expression_support.tsv", sep = "\t")

status <- function(sup, tst) fifelse(sup %in% TRUE, "RNA-supported", fifelse(tst %in% TRUE, "Tested, not supported", "Not testable"))
tool_gene <- merge(membership, gene_stats[, .(gene, n_total_primary, n_studies_primary, meta_rho_primary, q_bh_primary,
                                               testable_primary, supported_primary, supported_strict)],
                   by = "gene", all.x = TRUE)
tool_gene[, support_status := status(supported_primary, testable_primary)]
setorder(tool_gene, stratum, alteration, tool, gene)
fwrite(tool_gene, "tool_peak_gene_rna_support.tsv", sep = "\t")

lev <- c("RNA-supported", "Tested, not supported", "Not testable")
counts <- tool_gene[, .N, by = .(stratum, alteration, tool, support_status)]
counts <- dcast(counts, stratum + alteration + tool ~ support_status, value.var = "N", fill = 0L)
for (l in lev) if (!l %in% names(counts)) counts[, (l) := 0L]
counts[, total_genes := `RNA-supported` + `Tested, not supported` + `Not testable`]
counts[, pct_supported := round(100 * `RNA-supported` / total_genes, 1)]
counts[, pct_supported_of_tested := round(100 * `RNA-supported` / (`RNA-supported` + `Tested, not supported`), 1)]
setcolorder(counts, c("stratum", "alteration", "tool", "total_genes", lev))
fwrite(counts, "stacked_bar_counts.tsv", sep = "\t")

strict_counts <- tool_gene[stratum == "native_all", .(
  total_genes = .N, supported_primary = sum(supported_primary %in% TRUE),
  supported_strict = sum(supported_strict %in% TRUE),
  supported_both = sum(supported_primary %in% TRUE & supported_strict %in% TRUE)), by = .(alteration, tool)]
fwrite(strict_counts, "strict_pairing_sensitivity_counts.tsv", sep = "\t")

# genes supported per tool combination (venn), native_all
sup <- tool_gene[stratum == "native_all" & support_status == "RNA-supported"]
venn_member <- sup[, .(tools = paste(sort(unique(tool)), collapse = "+"), n_tools = uniqueN(tool),
                       GISTIC2 = paste(call_id[tool == "GISTIC2"], collapse = ""),
                       RUBIC = paste(call_id[tool == "RUBIC"], collapse = ""),
                       CRESCENT = paste(call_id[tool == "CRESCENT"], collapse = ""),
                       meta_rho = round(meta_rho_primary[1], 3), q_bh = signif(q_bh_primary[1], 3)),
                   by = .(alteration, gene)]
setorder(venn_member, alteration, -n_tools, gene)
fwrite(venn_member, "rna_supported_gene_venn_membership.tsv", sep = "\t")
fwrite(venn_member[, .N, by = .(alteration, tools)][order(alteration, -N)], "rna_supported_gene_venn_counts.tsv", sep = "\t")

bg <- data.table(set = c("candidate (in any recurrent call)", "background (all other protein-coding genes)"),
                 genes = c(nrow(primary), nrow(background)),
                 testable = c(sum(primary$testable), sum(background$testable)),
                 supported = c(sum(primary$supported), sum(background$supported)))
bg[, pct_supported_of_testable := round(100 * supported / testable, 1)]
bg[, median_meta_rho := c(median(primary$meta_rho, na.rm = TRUE), median(background$meta_rho, na.rm = TRUE))]
fwrite(bg, "background_summary.tsv", sep = "\t")

n_by_study <- pairing[, .N, by = study_project]
writeLines(c(
  sprintf("pairs_primary=%d", nrow(pairing)), sprintf("pairs_strict=%d", nrow(pairing_strict)),
  sprintf("pairs_primary_by_study=%s", paste(n_by_study$study_project, n_by_study$N, sep = ":", collapse = ",")),
  sprintf("cn_samples=%d", ncol(cn)), sprintf("protein_coding_genes=%d", length(all_genes)),
  sprintf("candidate_genes=%d", length(candidate_genes)),
  sprintf("gistic_technical_peaks_dropped=%s", paste(n_technical$alteration, n_technical$N, sep = ":", collapse = ",")),
  sprintf("candidate_testable=%d", sum(primary$testable)), sprintf("candidate_supported=%d", sum(primary$supported)),
  sprintf("background_supported=%d/%d", sum(background$supported), sum(background$testable))
), "validation.txt")
