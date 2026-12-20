## =====================================================================
## 06_cortex_control.R -- the real negative control for tumour content
##
##   Rscript R/06_cortex_control.R          # 2 cortex slides, ~1-2 h
##   N_CONTROL=4 Rscript R/06_cortex_control.R
##
## WHY THIS IS NEEDED. The main run cannot validate its own purity proxy:
## cortex slides were the inferCNV reference, so their residuals are zero by
## construction. Here a cortex slide is instead treated as the QUERY, with
## the OTHER cortex slides as reference -- leave-one-out. It contains no
## tumour, so a working proxy must produce a flat, low-amplitude, spatially
## unstructured chr7/chr10 composite.
##
## What a PASS looks like:
##   - |chr7 - chr10| composite amplitude much smaller than on tumour slides
##   - no bimodality: cortex has one population, tumour slides have two
##   - chr7 and chr10 uncorrelated (no +7/-10 signature to find)
## A FAIL -- cortex looking like tumour -- means the composite is tracking
## something technical (depth, tissue density, region-specific expression)
## and every purity-adjusted result in 04/05 is void.
## =====================================================================

source("R/00_config.R")
source("R/utils_spatial.R")
suppressPackageStartupMessages({ library(Seurat); library(dplyr) })

N_CONTROL <- as.integer(Sys.getenv("N_CONTROL", "2"))
manifest  <- readr::read_csv(file.path(TAB_DIR, "sample_manifest.csv"), show_col_types = FALSE)
cortex    <- manifest$sample_id[manifest$tissue == "C"]
if (length(cortex) < 3) stop("need at least 3 cortex slides for leave-one-out")

get_slide <- function(id) {
  f <- file.path(CACHE_DIR, paste0(id, "_scored.rds"))
  if (!file.exists(f)) stop("missing cached object for ", id, " -- rerun 01")
  readRDS(f)
}


run_control <- function(query_id) {
  out_rds <- file.path(CACHE_DIR, paste0(query_id, "_CONTROL_cnv.rds"))
  if (file.exists(out_rds)) return(readRDS(out_rds))

  ref_ids <- setdiff(cortex, query_id)
  message("control: ", query_id, "  reference: ", paste(ref_ids, collapse = ", "))

  q <- SeuratObject::JoinLayers(get_slide(query_id), assay = "Spatial")
  r <- merge(get_slide(ref_ids[1]), lapply(ref_ids[-1], get_slide))
  r <- SeuratObject::JoinLayers(r, assay = "Spatial")

  cts_t <- Seurat::GetAssayData(q, assay = "Spatial", layer = "counts")
  cts_r <- Seurat::GetAssayData(r, assay = "Spatial", layer = "counts")
  colnames(cts_r) <- paste0("REF_", colnames(cts_r))
  g <- intersect(rownames(cts_t), rownames(cts_r))
  cts <- cbind(cts_t[g, ], cts_r[g, ])
  ann <- data.frame(row.names = colnames(cts),
                    group = c(rep("query", ncol(cts_t)), rep("reference", ncol(cts_r))))
  ann_file <- tempfile(); write.table(ann, ann_file, sep = "\t", col.names = FALSE, quote = FALSE)

  icnv <- infercnv::CreateInfercnvObject(
    raw_counts_matrix = cts, annotations_file = ann_file,
    gene_order_file = path.expand(GENE_ORDER_FILE), ref_group_names = "reference")
  out_dir <- file.path(CACHE_DIR, "infercnv_control", query_id)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  icnv <- infercnv::run(icnv, cutoff = 0.1, out_dir = out_dir,
                        cluster_by_groups = FALSE, denoise = TRUE, HMM = FALSE,
                        num_threads = N_CORES)

  go <- read.table(path.expand(GENE_ORDER_FILE), sep = "\t", row.names = 1)
  colnames(go) <- c("chr", "start", "end")
  mat  <- icnv@expr.data[, colnames(cts_t), drop = FALSE]
  chrs <- go[rownames(mat), "chr"]
  chrmeans <- t(apply(mat, 2, function(v) tapply(v, chrs, mean, na.rm = TRUE)))
  res <- data.frame(barcodes = rownames(chrmeans), chrmeans, check.names = FALSE)
  saveRDS(res, out_rds); res
}

controls <- lapply(head(cortex, N_CONTROL), run_control)
names(controls) <- head(cortex, N_CONTROL)

## ---- compare control amplitude against real tumour slides -----------
comp <- function(d) {
  c7  <- d[[grep("^Chr?7$",  names(d), ignore.case = TRUE, value = TRUE)[1]]]
  c10 <- d[[grep("^Chr?10$", names(d), ignore.case = TRUE, value = TRUE)[1]]]
  list(composite = scale(c7)[,1] - scale(c10)[,1], chr7 = c7, chr10 = c10)
}

tumour_ids <- manifest$sample_id[manifest$tissue %in% c("T","TC","TI")]
tum <- lapply(tumour_ids, function(id) {
  f <- file.path(CACHE_DIR, paste0(id, "_cnv.rds"))
  if (file.exists(f)) comp(readRDS(f)) else NULL
})
names(tum) <- tumour_ids; tum <- Filter(Negate(is.null), tum)

summarise_one <- function(x, id, type) tibble::tibble(
  sample_id = id, type = type,
  ## raw amplitude, NOT the 0-1 rescaled version -- rescaling would erase
  ## exactly the difference this control is designed to detect
  chr7_iqr  = IQR(x$chr7,  na.rm = TRUE),
  chr10_iqr = IQR(x$chr10, na.rm = TRUE),
  comp_sd   = sd(x$composite, na.rm = TRUE),
  r_7_10    = suppressWarnings(cor(x$chr7, x$chr10, method = "spearman",
                                   use = "complete.obs")),
  ## dip-style bimodality proxy: two populations (tumour + normal) give a
  ## wider spread relative to the middle than one homogeneous population
  spread_ratio = diff(quantile(x$composite, c(.05,.95), na.rm=TRUE)) /
                 diff(quantile(x$composite, c(.35,.65), na.rm=TRUE)))

res <- dplyr::bind_rows(
  purrr::imap_dfr(controls, ~ summarise_one(comp(.x), .y, "CORTEX CONTROL")),
  purrr::imap_dfr(tum,      ~ summarise_one(.x, .y, "tumour")))

cat("\n=========== CORTEX NEGATIVE CONTROL ===========\n")
print(as.data.frame(res %>% mutate(across(where(is.numeric), ~round(.x, 3)))),
      row.names = FALSE)
readr::write_csv(res, file.path(TAB_DIR, "cortex_control.csv"))

ctl <- res %>% filter(type == "CORTEX CONTROL")
tmr <- res %>% filter(type == "tumour")
cat(sprintf("\nchr7 IQR   -- cortex %.3f vs tumour median %.3f\n",
            median(ctl$chr7_iqr), median(tmr$chr7_iqr)))
cat(sprintf("composite SD -- cortex %.3f vs tumour median %.3f\n",
            median(ctl$comp_sd), median(tmr$comp_sd)))
cat(sprintf("chr7~chr10 r -- cortex %+.3f vs tumour median %+.3f\n",
            median(ctl$r_7_10), median(tmr$r_7_10)))
cat("\nPASS: cortex amplitude clearly lower, and chr7~chr10 near zero in\n")
cat("cortex while negative in tumours.\n")
cat("FAIL: cortex looks like tumour -- the composite is tracking something\n")
cat("technical, and the purity-adjusted results in 04/05 are void.\n")
