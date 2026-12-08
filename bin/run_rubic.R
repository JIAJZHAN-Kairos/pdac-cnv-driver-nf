#!/usr/bin/env Rscript
# RUBIC 1.0.2 (NKI-CCB/RUBIC d34d5b8) on a seg file. Same parameters and the same guards as the
# 2026-09 Gadi paper-parity run (Result/cnv_driver/workflow/run_rubic_paper_parity.R); input paths are arguments here.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(6, 7)) stop("usage: run_rubic.R SEG MARKERS SAMPLES GENES OUTDIR R_LIB [MIN_PROBES]")
seg <- args[[1]]; markers <- args[[2]]; samples <- args[[3]]; genes <- args[[4]]
output_dir <- args[[5]]; r_lib <- args[[6]]
# RUBIC's ensure.min.probes adds grid markers only when a sample has fewer probes than min.probes, and that branch
# fails (data.table length mismatch) when the merge adds different numbers of rows per sample. 260000 = the 571 run
# (the 535 run had more probes than that, so the branch was skipped). The chrX + mask run has fewer native probes
# (segment boundaries) and failed with 260000 and with 250000; it uses 1, which always skips the branch.
min_probes <- if (length(args) == 7) as.numeric(args[[7]]) else 260000
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(r_lib, .libPaths()))
suppressPackageStartupMessages(library(RUBIC))

# RUBIC 1.0.2 can pass degenerate parameter rows to pracma::interp1 when a breakpoint scale has fewer than
# two finite null estimates. Keep linear interpolation; flat-fill a single estimate; zero for none.
# Same three guards as the 571 paper-parity run (Result/cnv_driver/workflow/run_rubic_paper_parity.R):
#  - interp1: linear on finite points; out-of-range points clamp to the nearest estimate; flat-fill one; zero for none
#  - params.at.kws: undefined null moments -> RUBIC's own zero-variance branch (break not significant)
#  - max.mode: undefined filter width -> no mode
guard_hits <- new.env(); guard_hits$interp1_clamped <- 0; guard_hits$params_zero_var <- 0; guard_hits$max_mode <- 0
safe_interp1 <- function(x, y, xi, method = "linear", ...) {
  keep <- is.finite(x) & is.finite(y)
  if (sum(keep) >= 2) {
    value <- pracma::interp1(x[keep], y[keep], xi, method = method, ...)
    bad <- !is.finite(value)
    if (any(bad)) {
      guard_hits$interp1_clamped <- guard_hits$interp1_clamped + sum(bad)
      value[bad] <- stats::approx(x[keep], y[keep], xout = xi, rule = 2, ties = "ordered")$y[bad]
    }
    return(value)
  }
  if (sum(keep) == 1) return(rep(y[keep][1], length(xi)))
  rep(0, length(xi))
}
rubic_imports <- parent.env(asNamespace("RUBIC"))
unlockBinding("interp1", rubic_imports)
assign("interp1", safe_interp1, envir = rubic_imports)
lockBinding("interp1", rubic_imports)

rubic_ns <- asNamespace("RUBIC")
original_params_at_kws <- get("params.at.kws", envir = rubic_ns)
safe_params_at_kws <- function(kw1, kw2, params) {
  value <- original_params_at_kws(kw1, kw2, params)
  ok <- all(vapply(value[c("mu.est", "var.est", "int.sqrt.v.est")],
                   function(x) length(x) == 1 && is.finite(x), logical(1)))
  if (!ok || value$var.est <= 0) {
    guard_hits$params_zero_var <- guard_hits$params_zero_var + 1
    return(list(mu.est = 0, var.est = 0, int.sqrt.v.est = 0))
  }
  value
}
unlockBinding("params.at.kws", rubic_ns)
assign("params.at.kws", safe_params_at_kws, envir = rubic_ns)
lockBinding("params.at.kws", rubic_ns)
original_max_mode <- get("max.mode", envir = rubic_ns)
safe_max_mode <- function(profile, filter.std) {
  if (length(filter.std) != 1 || !is.finite(filter.std) || filter.std <= 0) {
    guard_hits$max_mode <- guard_hits$max_mode + 1
    return(list(x = 0, y.orig = 0, z = 0, peak = 0))
  }
  original_max_mode(profile, filter.std)
}
unlockBinding("max.mode", rubic_ns)
assign("max.mode", safe_max_mode, envir = rubic_ns)
lockBinding("max.mode", rubic_ns)

result <- rubic(
  fdr = 0.25, seg.cna = seg, markers = markers, samples = samples, genes = genes,
  amp.level = 0.1, del.level = -0.1, min.seg.markers = 1, min.probes = min_probes, focal.threshold = 1e7,
  seg.cna.header = TRUE, markers.header = TRUE, samples.header = FALSE,
  col.sample = 1, col.chromosome = 2, col.start = 3, col.end = 4, col.log.ratio = 6
)
# Same flow as the 571 paper-parity run: build the sample x marker matrix, count and zero-fill non-finite cells
# (157,524 in the 571 run; gap-free input should give few or none), then estimate the null parameters.
cna_matrix <- RUBIC:::extract.matrix(result$map.loc)
bad_cells <- !is.finite(cna_matrix)
nonfinite <- sum(bad_cells)
if (nonfinite > 0) {
  per_sample <- rowSums(bad_cells)
  rn <- rownames(cna_matrix); if (is.null(rn)) rn <- seq_len(nrow(cna_matrix))
  per_marker <- colSums(bad_cells)
  cn <- colnames(cna_matrix); if (is.null(cn)) cn <- seq_len(ncol(cna_matrix))
  write.table(data.frame(sample = rn, nonfinite_cells = per_sample)[per_sample > 0, ],
              file.path(output_dir, "nonfinite_by_sample.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(data.frame(marker = cn, nonfinite_cells = per_marker)[per_marker > 0, ],
              file.path(output_dir, "nonfinite_by_marker.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  cna_matrix[bad_cells] <- 0
}
map_loc_agr <- RUBIC:::sum.map.loc(result$map.loc)
nonfinite_agr <- sum(!is.finite(map_loc_agr$LogRatio))
if (nonfinite_agr > 0) map_loc_agr$LogRatio[!is.finite(map_loc_agr$LogRatio)] <- 0
cat("RUBIC_NONFINITE_MATRIX_FILLED", nonfinite, "\n")
cat("RUBIC_NONFINITE_AGGREGATE_FILLED", nonfinite_agr, "\n")
params <- RUBIC:::estimate.parameters(
  cna_matrix, map_loc_agr, RUBIC:::max.chrom.length(result$map.loc),
  result$amp.level, result$del.level, result$fdr
)
result$cna.matrix <- cna_matrix
result$map.loc.agr <- map_loc_agr
result$params.p <- params$params.p
result$params.n <- params$params.n
result$segment()
result$call.events()
result$call.focal.events()
result$save.focal.gains(file.path(output_dir, "focal_amplifications.tsv"))
result$save.focal.losses(file.path(output_dir, "focal_deletions.tsv"))
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
summary <- data.frame(
  metric = c("samples", "markers", "focal_amplifications", "focal_deletions", "fdr", "amp_level", "del_level",
             "nonfinite_cells_filled", "nonfinite_aggregate_filled", "guard_interp1_clamped", "guard_params_zero_var", "guard_max_mode"),
  value = c(length(result$samples), nrow(result$markers), length(result$focal.p.events),
            length(result$focal.n.events), result$fdr, result$amp.level, result$del.level, nonfinite, nonfinite_agr,
            guard_hits$interp1_clamped, guard_hits$params_zero_var, guard_hits$max_mode)
)
write.table(summary, file.path(output_dir, "run_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("RUBIC_RUN_OK\n")
