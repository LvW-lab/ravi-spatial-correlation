## =====================================================================
## 00_qc_report.R -- what the QC thresholds are actually doing, per slide
##
##   Rscript R/00_qc_report.R
##
## Reads raw counts only (no normalisation), so it takes a few minutes for the
## whole cohort. Run this BEFORE settling on thresholds. Blanket absolute
## cutoffs across slides of different sequencing depth is how you lose a slide
## like UKF256_TC without noticing why.
## =====================================================================

source("R/00_config.R")
source("R/utils_spatial.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr) })

dirs <- list.dirs(DATA_DIR, recursive = FALSE)
samples <- Filter(Negate(is.null), lapply(dirs, function(d) {
  p <- parse_sample_id(d); if (is.null(p)) NULL else c(p, list(path = d))
}))

qc <- purrr::map_dfr(samples, function(s) {
  outs <- file.path(s$path, "outs"); if (!dir.exists(outs)) outs <- s$path
  h5 <- file.path(outs, "filtered_feature_bc_matrix.h5")
  cts <- if (file.exists(h5) && requireNamespace("hdf5r", quietly = TRUE))
    Seurat::Read10X_h5(h5) else Seurat::Read10X(file.path(outs, "filtered_feature_bc_matrix"))
  if (is.list(cts)) cts <- cts[[1]]

  n_umi  <- Matrix::colSums(cts)
  n_gene <- Matrix::colSums(cts > 0)
  mt     <- grep("^MT-", rownames(cts), value = TRUE)
  pct_mt <- if (length(mt)) 100 * Matrix::colSums(cts[mt, , drop = FALSE]) / pmax(n_umi, 1) else 0

  tibble::tibble(
    sample_id = s$sample_id, tissue = s$tissue,
    n_spots   = ncol(cts),
    umi_med   = median(n_umi),   umi_q10  = quantile(n_umi, .10),
    gene_med  = median(n_gene),  gene_q10 = quantile(n_gene, .10),
    mt_med    = median(pct_mt),  mt_q90   = quantile(pct_mt, .90),
    ## how many spots each criterion removes ON ITS OWN
    fail_umi  = sum(n_umi  < MIN_COUNTS),
    fail_gene = sum(n_gene < MIN_FEATURES),
    fail_mt   = sum(pct_mt > MAX_MT_PCT),
    pass_all  = sum(n_umi >= MIN_COUNTS & n_gene >= MIN_FEATURES & pct_mt <= MAX_MT_PCT)
  ) %>% mutate(pct_pass = round(100 * pass_all / n_spots, 1))
})

qc <- qc %>% arrange(pct_pass)
print(as.data.frame(qc), row.names = FALSE)
readr::write_csv(qc, file.path(TAB_DIR, "qc_report.csv"))

cat("\n--- slides losing more than half their spots ---\n")
bad <- qc %>% filter(pct_pass < 50)
if (nrow(bad) == 0) cat("  none\n") else {
  print(as.data.frame(bad[, c("sample_id","tissue","n_spots","umi_med","gene_med",
                              "mt_med","fail_umi","fail_gene","fail_mt","pct_pass")]),
        row.names = FALSE)
  cat("\nCompare umi_med / gene_med against MIN_COUNTS =", MIN_COUNTS,
      "and MIN_FEATURES =", MIN_FEATURES, "\n")
  cat("If the median is near or below the threshold, the slide is simply\n")
  cat("shallower than the rest and the ABSOLUTE cutoff is wrong for it --\n")
  cat("not evidence that the tissue is bad. Consider QC_MODE <- \"adaptive\".\n")
}

cat("\nThresholds currently in 00_config.R:\n")
cat("  MIN_COUNTS   =", MIN_COUNTS, "\n  MIN_FEATURES =", MIN_FEATURES,
    "\n  MAX_MT_PCT   =", MAX_MT_PCT, "\n  QC_MODE      =", QC_MODE, "\n")
