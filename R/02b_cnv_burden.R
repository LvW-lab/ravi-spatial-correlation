#!/usr/bin/env Rscript
# =============================================================================
# 02b_cnv_burden.R
#
# Marker-agnostic per-spot CNV burden from the existing inferCNV run, replacing
# the fixed chr7-gain / chr10-loss composite.
#
#   cnv_magnitude  mean squared deviation of the smoothed inferCNV profile from
#                  the slide's own reference baseline, genome-wide.
#   cnv_corr       correlation of each spot's deviation profile with the
#                  consensus profile of that slide's top-magnitude spots
#                  (leave-one-out for the spots that define the consensus).
#                  Patient-specific by construction, indifferent to WHICH arms
#                  are aberrant, far less depth-sensitive than magnitude.
#
# cnv_corr is the purity axis consumed by 07_geneset_correlations.R. Neither
# statistic derives from expression programs, so neither is circular with the
# module scores it will be used to adjust.
#
# Outputs (TAB_DIR):
#   02b_spot_cnv.tsv, 02b_arm_scan.tsv, 02b_arm_top.tsv,
#   02b_slide_summary.tsv, 02b_cortex_calibration.tsv
# Cache: CACHE_DIR/cnv_burden/<sample_id>.rds
#
# Env: TOP_FRAC (0.10) MIN_GENES (30) CAL_QUANTILE (1.0) FORCE (0)
#      SLIDE_LOADER (name of the loader in utils_spatial.R, if autodetect fails)
#      INFERCNV_ROOT (explicit path to the inferCNV output tree)
# =============================================================================

suppressPackageStartupMessages({ library(Matrix); library(Seurat) })

SCRIPT_DIR <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grepl("^--file=", a)])
  if (length(f)) dirname(normalizePath(f)) else getwd()
})
for (f in c("00_config.R", "utils_spatial.R", "utils_config_bridge.R")) {
  p <- file.path(SCRIPT_DIR, f)
  if (!file.exists(p)) stop(f, " not found next to this script: ", p)
  source(p)
}

CACHE_CNV <- file.path(CACHE_ROOT, "cnv_burden")
for (d in c(TAB_DIR, CACHE_CNV)) mk(d)

TOP_FRAC     <- as.numeric(Sys.getenv("TOP_FRAC", "0.10"))
MIN_GENES    <- as.integer(Sys.getenv("MIN_GENES", "30"))
CAL_QUANTILE <- as.numeric(Sys.getenv("CAL_QUANTILE", "1.0"))
FORCE        <- Sys.getenv("FORCE", "0") == "1"

msg <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "")

# ---- provenance banner ------------------------------------------------------
# Prints this file's own checksum and mtime at startup, so each log records
# exactly which version of the script produced it.
local({
  f <- tryCatch({
    a <- commandArgs(trailingOnly = FALSE)
    sub("^--file=", "", a[grepl("^--file=", a)])[1]
  }, error = function(e) NA_character_)
  if (!is.na(f) && file.exists(f))
    cat(sprintf("[script] %s\n[script] md5 %s  modified %s\n",
                normalizePath(f), unname(tools::md5sum(f)),
                format(file.info(f)$mtime, "%Y-%m-%d %H:%M:%S")))
})


# ---- hg38 centromere midpoints (Mb), UCSC track, for p/q assignment ---------
CENTROMERE_MB <- c("1"=123.4,"2"=93.9,"3"=90.9,"4"=50.0,"5"=48.8,"6"=59.8,
                   "7"=60.1,"8"=45.2,"9"=43.0,"10"=39.8,"11"=53.4,"12"=35.5,
                   "13"=17.7,"14"=17.2,"15"=19.0,"16"=36.8,"17"=25.1,"18"=18.5,
                   "19"=26.2,"20"=28.1,"21"=12.0,"22"=15.0,"X"=60.6,"Y"=10.4)

assign_arm <- function(chr, start) {
  chr <- sub("^chr", "", as.character(chr))
  cen <- CENTROMERE_MB[chr] * 1e6
  ifelse(is.na(cen), NA_character_,
         paste0(chr, ifelse(start < cen, "p", "q")))
}

# ---- locate inferCNV output -------------------------------------------------
find_infercnv <- function(sid) {
  roots <- c(Sys.getenv("INFERCNV_ROOT", ""),
             file.path(CACHE_ROOT, "infercnv", sid),
             file.path(CACHE_ROOT, "infercnv_control", sid),   # cortex controls
             file.path(CACHE_ROOT, sid, "infercnv"),
             file.path(OUT_DIR, "infercnv", sid))
  roots <- roots[nzchar(roots) & dir.exists(roots)]
  for (r in roots) {
    o <- list.files(r, pattern = "run\\.final\\.infercnv_obj$",
                    full.names = TRUE, recursive = TRUE)
    if (length(o)) return(list(kind = "obj", path = o[1]))
    m <- list.files(r, pattern = "infercnv\\.observations\\.txt$",
                    full.names = TRUE, recursive = TRUE)
    if (length(m)) return(list(kind = "txt", dir = dirname(m[1])))
  }
  NULL
}

load_cnv_profiles <- function(sid) {
  loc <- find_infercnv(sid)
  if (is.null(loc))
    stop("no inferCNV output for ", sid, " - searched under ", CACHE_ROOT,
         " and ", OUT_DIR, "; set INFERCNV_ROOT to the correct tree")

  if (loc$kind == "obj") {
    ic <- readRDS(loc$path)
    expr <- ic@expr.data
    go   <- ic@gene_order
    ref  <- colnames(expr)[unlist(ic@reference_grouped_cell_indices, use.names = FALSE)]
    obs  <- colnames(expr)[unlist(ic@observation_grouped_cell_indices, use.names = FALSE)]
  } else {
    ob <- as.matrix(read.delim(file.path(loc$dir, "infercnv.observations.txt"),
                               row.names = 1, check.names = FALSE))
    rf <- file.path(loc$dir, "infercnv.references.txt")
    if (!file.exists(rf)) stop("references matrix missing for ", sid)
    rfm <- as.matrix(read.delim(rf, row.names = 1, check.names = FALSE))
    g <- intersect(rownames(ob), rownames(rfm))
    expr <- cbind(ob[g, , drop = FALSE], rfm[g, , drop = FALSE])
    obs <- colnames(ob); ref <- colnames(rfm)
    gof <- path.expand(GENE_ORDER_FILE)
    if (!file.exists(gof))
      stop("GENE_ORDER_FILE not found (", gof, ") - needed for the arm scan")
    go <- read.delim(gof, header = FALSE, row.names = 1,
                     col.names = c("gene", "chr", "start", "stop"))
  }
  keep <- intersect(rownames(expr), rownames(go))
  if (length(keep) < 1000)
    stop(sid, ": only ", length(keep), " genes shared between CNV matrix and ",
         "gene order - misaligned")
  list(expr = expr[keep, , drop = FALSE], gene_order = go[keep, , drop = FALSE],
       obs_cells = obs, ref_cells = ref)
}

# ---- the two statistics -----------------------------------------------------
compute_burden <- function(p, sid) {
  expr <- p$expr
  ref <- intersect(p$ref_cells, colnames(expr))
  obs <- intersect(p$obs_cells, colnames(expr))
  if (length(ref) < 20) stop(sid, ": only ", length(ref), " reference cells")
  if (!length(obs)) stop(sid, ": no observation cells")

  baseline <- rowMeans(expr[, ref, drop = FALSE])
  dev_obs <- expr[, obs, drop = FALSE] - baseline
  dev_ref <- expr[, ref, drop = FALSE] - baseline

  magnitude <- colMeans(dev_obs^2)
  n_top <- min(length(obs), max(20L, ceiling(TOP_FRAC * length(obs))))
  top <- names(sort(magnitude, decreasing = TRUE))[seq_len(n_top)]
  consensus <- rowMeans(dev_obs[, top, drop = FALSE])
  top_sum <- rowSums(dev_obs[, top, drop = FALSE])

  cnv_corr <- vapply(colnames(dev_obs), function(cl) {
    rp <- if (cl %in% top) (top_sum - dev_obs[, cl]) / (n_top - 1) else consensus
    suppressWarnings(cor(dev_obs[, cl], rp))
  }, numeric(1))

  list(magnitude = magnitude, cnv_corr = cnv_corr,
       magnitude_ref = colMeans(dev_ref^2),
       cnv_corr_ref = vapply(colnames(dev_ref), function(cl)
         suppressWarnings(cor(dev_ref[, cl], consensus)), numeric(1)),
       consensus_sd = sd(consensus), dev_obs = dev_obs, dev_ref = dev_ref,
       gene_order = p$gene_order, n_top = n_top)
}

arm_scan <- function(b, sid) {
  go <- b$gene_order
  arm <- assign_arm(go[[1]], as.numeric(go[[2]]))
  ok <- !is.na(arm); arm <- arm[ok]
  do <- b$dev_obs[ok, , drop = FALSE]; dr <- b$dev_ref[ok, , drop = FALSE]
  arms <- names(table(arm))[table(arm) >= MIN_GENES]
  if (!length(arms)) stop(sid, ": no arm has >= ", MIN_GENES, " genes")
  do.call(rbind, lapply(arms, function(a) {
    i <- which(arm == a)
    os <- colMeans(do[i, , drop = FALSE]); rs <- colMeans(dr[i, , drop = FALSE])
    s <- sd(rs)
    data.frame(sample_id = sid, arm = a, n_genes = length(i),
               mean_obs = mean(os), mean_ref = mean(rs), sd_ref = s,
               z_vs_ref = if (is.finite(s) && s > 0) (mean(os) - mean(rs)) / s else NA_real_,
               frac_spots_gain = mean(os >  2 * s),
               frac_spots_loss = mean(os < -2 * s),
               stringsAsFactors = FALSE)
  }))
}

# ---- per-slide --------------------------------------------------------------
process_slide <- function(sid, type) {
  cache <- file.path(CACHE_CNV, paste0(sid, ".rds"))
  if (file.exists(cache) && !FORCE) { msg(sid, ": cached"); return(readRDS(cache)) }

  msg(sid, ": loading inferCNV output")
  b <- compute_burden(load_cnv_profiles(sid), sid)

  depth <- setNames(rep(NA_real_, length(b$magnitude)), names(b$magnitude))
  so <- try(load_slide_any(sid), silent = TRUE)
  if (!inherits(so, "try-error")) {
    cc <- grep("^nCount", colnames(so@meta.data), value = TRUE)[1]
    if (!is.na(cc)) {
      nc <- setNames(so@meta.data[[cc]], rownames(so@meta.data))
      sh <- intersect(names(depth), names(nc)); depth[sh] <- nc[sh]
    }
    rm(so); gc(verbose = FALSE)
  } else msg(sid, ": WARNING could not load Seurat object - depth unavailable")

  ld <- log10(pmax(depth, 1))
  mag_resid <- rep(NA_real_, length(b$magnitude))
  rho_m <- NA_real_; rho_c <- NA_real_
  if (sum(is.finite(ld)) > 30) {
    fit <- lm(b$magnitude ~ ld, na.action = na.exclude)
    mag_resid <- as.numeric(residuals(fit)) + mean(b$magnitude, na.rm = TRUE)
    rho_m <- suppressWarnings(cor(b$magnitude, ld, method = "spearman", use = "complete.obs"))
    rho_c <- suppressWarnings(cor(b$cnv_corr,  ld, method = "spearman", use = "complete.obs"))
  }

  spots <- data.frame(sample_id = sid, spot = names(b$magnitude),
                      cnv_magnitude = as.numeric(b$magnitude),
                      cnv_corr = as.numeric(b$cnv_corr),
                      cnv_mag_resid = mag_resid, n_count = as.numeric(depth),
                      log_depth = as.numeric(ld), stringsAsFactors = FALSE)
  refs <- data.frame(sample_id = sid, spot = names(b$magnitude_ref),
                     cnv_magnitude = as.numeric(b$magnitude_ref),
                     cnv_corr = as.numeric(b$cnv_corr_ref), stringsAsFactors = FALSE)
  q <- function(x, p) as.numeric(quantile(x, p, na.rm = TRUE))
  summ <- data.frame(sample_id = sid, type = type, n_spots = nrow(spots),
                     n_ref = nrow(refs), n_top_consensus = b$n_top,
                     consensus_sd = b$consensus_sd,
                     median_magnitude = median(spots$cnv_magnitude, na.rm = TRUE),
                     q90_magnitude = q(spots$cnv_magnitude, .90),
                     median_corr = median(spots$cnv_corr, na.rm = TRUE),
                     q10_corr = q(spots$cnv_corr, .10),
                     q90_corr = q(spots$cnv_corr, .90),
                     iqr_corr = IQR(spots$cnv_corr, na.rm = TRUE),
                     ref_median_magnitude = median(refs$cnv_magnitude, na.rm = TRUE),
                     ref_q95_corr = q(refs$cnv_corr, .95),
                     rho_depth_mag = rho_m, rho_depth_corr = rho_c,
                     stringsAsFactors = FALSE)

  out <- list(spots = spots, ref_spots = refs, arms = arm_scan(b, sid), summary = summ)
  saveRDS(out, cache)                       # saved BEFORE any summarisation
  msg(sid, ": ", nrow(spots), " spots, median corr ", round(summ$median_corr, 3),
      ", depth rho(mag) ", round(rho_m, 3))
  out
}

# ---- run --------------------------------------------------------------------
samples <- discover_samples(include_cortex = TRUE)
msg("processing ", nrow(samples), " slides (",
    sum(samples$type == "tumour"), " tumour, ",
    sum(samples$type == "cortex"), " cortex)")

results <- list(); failed <- character(0)
for (i in seq_len(nrow(samples))) {
  sid <- samples$sample_id[i]
  r <- tryCatch(process_slide(sid, samples$type[i]),
                error = function(e) { msg("FAILED ", sid, ": ", conditionMessage(e)); NULL })
  if (is.null(r)) failed <- c(failed, sid) else results[[sid]] <- r
}
if (!length(results)) stop("every slide failed - see messages above")
if (length(failed)) msg("failed slides: ", paste(failed, collapse = ", "))

spot_tbl <- do.call(rbind, lapply(results, `[[`, "spots"))
arm_tbl  <- do.call(rbind, lapply(results, `[[`, "arms"))
sum_tbl  <- do.call(rbind, lapply(results, `[[`, "summary"))
wt <- function(x, f) write.table(x, file.path(TAB_DIR, f), sep = "\t",
                                 quote = FALSE, row.names = FALSE)
wt(spot_tbl, "02b_spot_cnv.tsv"); wt(arm_tbl, "02b_arm_scan.tsv")

top_arms <- do.call(rbind, lapply(split(arm_tbl, arm_tbl$sample_id), function(d) {
  sid <- d$sample_id[1]
  d <- d[is.finite(d$z_vs_ref), , drop = FALSE]
  if (!nrow(d)) return(NULL)
  dd <- head(d[order(-abs(d$z_vs_ref)), , drop = FALSE], 8)
  if (!nrow(dd)) return(NULL)
  a7  <- d[d$arm %in% c("7p", "7q"), ]; a10 <- d[d$arm %in% c("10p", "10q"), ]
  data.frame(sample_id = sid,
             top_arms = paste0(dd$arm, ifelse(dd$z_vs_ref > 0, "+", "-"),
                               "(", sprintf("%.1f", dd$z_vs_ref), ")", collapse = " "),
             has_7gain = any(a7$z_vs_ref > 2, na.rm = TRUE),
             has_10loss = any(a10$z_vs_ref < -2, na.rm = TRUE),
             max_abs_z = max(abs(dd$z_vs_ref), na.rm = TRUE),
             stringsAsFactors = FALSE)
}))
top_arms$canonical_7_10 <- top_arms$has_7gain & top_arms$has_10loss
wt(top_arms, "02b_arm_top.tsv")

# ---- cortex recalibration ---------------------------------------------------
cx <- sum_tbl$sample_id[sum_tbl$type == "cortex"]
if (length(cx)) {
  cs <- sum_tbl[sum_tbl$sample_id %in% cx, , drop = FALSE]
  qq <- function(x) as.numeric(quantile(x, CAL_QUANTILE, na.rm = TRUE))
  cal <- data.frame(n_cortex_slides = length(cx), cal_quantile = CAL_QUANTILE,
                    thr_median_corr = qq(cs$median_corr),
                    thr_q90_corr = qq(cs$q90_corr),
                    thr_median_magnitude = qq(cs$median_magnitude),
                    cortex_slides = paste(cx, collapse = ","),
                    stringsAsFactors = FALSE)
  wt(cal, "02b_cortex_calibration.tsv")
  sum_tbl$passes_calibration <- sum_tbl$q90_corr > cal$thr_q90_corr &
    sum_tbl$consensus_sd > 0
  # Second, independent check that does not depend on n=2 cortex slides:
  # the arm scan must find at least one arm clearly displaced from this
  # slide's own reference.
  mz <- setNames(top_arms$max_abs_z, top_arms$sample_id)
  sum_tbl$max_abs_z <- as.numeric(mz[sum_tbl$sample_id])
  sum_tbl$passes_armscan <- sum_tbl$max_abs_z >= 2
  sum_tbl$passes_calibration[sum_tbl$type == "cortex"] <- NA
  if (length(cx) < 3)
    msg("WARNING: calibration rests on ", length(cx), " cortex slide(s)")
} else {
  msg("WARNING: no cortex slides found - no calibration")
  sum_tbl$passes_calibration <- NA
  mz <- setNames(top_arms$max_abs_z, top_arms$sample_id)
  sum_tbl$max_abs_z <- as.numeric(mz[sum_tbl$sample_id])
  sum_tbl$passes_armscan <- sum_tbl$max_abs_z >= 2
}
wt(sum_tbl, "02b_slide_summary.tsv")


cat("\n=== per-slide CNV burden ===\n")
print(sum_tbl[, c("sample_id","type","n_spots","q10_corr","median_corr",
                  "q90_corr","iqr_corr","rho_depth_mag","rho_depth_corr",
                  "max_abs_z","passes_armscan","passes_calibration")],
      row.names = FALSE, digits = 3)
cat("\n=== arm-level aberrations (top 8 by |z| vs that slide's reference) ===\n")
print(top_arms, row.names = FALSE, digits = 3)
nc <- top_arms$sample_id[!top_arms$canonical_7_10]
cat("\nSlides WITHOUT the canonical +7/-10 pattern:\n",
    if (length(nc)) paste("  ", nc, collapse = "\n") else "  (none)", "\n", sep = "")
cat("\nRead each of those in top_arms: aberrations elsewhere with |z| > 2 mean\n",
    "the old chr7/chr10 contrast was simply the wrong marker. max_abs_z below 2\n",
    "means there is no CNV signal anywhere and the slide cannot anchor purity.\n", sep = "")
msg("done. tables in ", TAB_DIR)
