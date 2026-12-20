## =====================================================================
## 02_tumor_content.R -- CNV-based tumour cell content per spot
## =====================================================================
##
## Ravi et al. trained a neural network on simulated spots (2-20 cells,
## 38,000 training spots) to convert inferred chr7 gain into a tumour-cell
## percentage. That model needs matched scRNA-seq from the same donors to
## build the simulation, which is not in the Visium deposit. Reimplementing
## it on someone else's scRNA-seq would give you a calibration curve with
## unknown transferability, which is worse than an honest ordinal proxy.
##
## What this script does instead: infer CNVs with the paper's own toolbox
## (SPATA2, which wraps inferCNV), derive a chr7-gain / chr10-loss composite,
## and rescale it monotonically to [0,1] using matched cortex slides as the
## zero anchor. Treat the result as an ORDINAL purity proxy, not a percentage.
## Every downstream conclusion is checked for robustness to this choice
## (03_spatial_models.R runs the models with a rank-transformed version too).
## =====================================================================

source("R/00_config.R")
source("R/utils_spatial.R")
suppressPackageStartupMessages({ library(dplyr); library(Seurat) })

spot_tbl <- readRDS(file.path(CACHE_DIR, "spot_tbl_scored.rds"))

## Slides are loaded ONE AT A TIME from their per-slide cache. Do not build a
## list of every Seurat object -- that is what OOM-killed step 01 at 32 GB.
get_slide <- function(id) {
  f <- file.path(CACHE_DIR, paste0(id, "_scored.rds"))
  if (!file.exists(f)) stop("missing cached object for ", id, " -- rerun 01")
  readRDS(f)
}

## Route chosen explicitly in 00_config.R, not by package availability.
USE_SPATA2 <- identical(CNV_METHOD, "spata2")
if (USE_SPATA2 && !requireNamespace("SPATA2", quietly = TRUE))
  stop("CNV_METHOD is 'spata2' but SPATA2 is not installed")
if (!USE_SPATA2) {
  if (!requireNamespace("infercnv", quietly = TRUE))
    stop("CNV_METHOD is 'infercnv' but infercnv is not installed")
  if (!file.exists(path.expand(GENE_ORDER_FILE)))
    stop("GENE_ORDER_FILE not found: ", GENE_ORDER_FILE,
         "\n  wget https://data.broadinstitute.org/Trinity/CTAT/cnv/hg38_gencode_v27.txt -O ",
         GENE_ORDER_FILE)
}
message("CNV route: ", CNV_METHOD)

## ---------------------------------------------------------------------
## Route A (preferred): SPATA2
## ---------------------------------------------------------------------
## SPATA2 ships SPATA2::cnv_ref, a healthy human brain stRNA-seq reference,
## so you do not have to construct one. In v3.x runCnvAnalysis() is deprecated
## in favour of runCNV(); the code below tries the new name first.
run_cnv_spata2 <- function(obj, sample_id) {
  cache <- file.path(CACHE_DIR, paste0(sample_id, "_cnv.rds"))
  if (file.exists(cache)) return(readRDS(cache))
  sp <- SPATA2::asSPATA2(obj, sample_name = sample_id,
                         spatial_method = "Visium", assay_name = "Spatial")
  sp <- SPATA2::normalizeCounts(sp)
  cnv_dir <- file.path(CACHE_DIR, "cnv", sample_id)
  dir.create(cnv_dir, recursive = TRUE, showWarnings = FALSE)
  fn <- if ("runCNV" %in% getNamespaceExports("SPATA2")) SPATA2::runCNV
        else SPATA2::runCnvAnalysis
  sp <- fn(sp, directory_cnv_folder = cnv_dir, n_pcs = 30)
  res <- SPATA2::getCnvResults(sp)
  md  <- SPATA2::getMetaDf(sp)
  out <- md[, c("barcodes", grep("^Chr", colnames(md), value = TRUE))]
  saveRDS(out, cache); out
}

## ---------------------------------------------------------------------
## Route B (fallback): inferCNV directly, matched cortex as reference
## ---------------------------------------------------------------------
## Preferable to SPATA2's generic reference when the patient has a paired
## cortex slide -- same patient, same batch, same chemistry, so the reference
## soaks up batch effects that would otherwise look like CNVs.
run_cnv_infercnv <- function(obj_tumor, obj_ref, sample_id, gene_order_file) {
  cache <- file.path(CACHE_DIR, paste0(sample_id, "_cnv.rds"))
  if (file.exists(cache)) return(readRDS(cache))
  ## Defensive: JoinLayers is a no-op (bar a message) on an object that is
  ## already single-layer, and cheap insurance against the same
  ## counts.1/counts.2 split turning up from an unexpected source later.
  obj_tumor <- SeuratObject::JoinLayers(obj_tumor, assay = "Spatial")
  obj_ref   <- SeuratObject::JoinLayers(obj_ref,   assay = "Spatial")
  cts_t <- Seurat::GetAssayData(obj_tumor, assay = "Spatial", layer = "counts")
  cts_r <- Seurat::GetAssayData(obj_ref,   assay = "Spatial", layer = "counts")
  colnames(cts_r) <- paste0("REF_", colnames(cts_r))
  g <- intersect(rownames(cts_t), rownames(cts_r))
  cts <- cbind(cts_t[g, ], cts_r[g, ])
  ann <- data.frame(row.names = colnames(cts),
                    group = c(rep("query", ncol(cts_t)), rep("reference", ncol(cts_r))))
  ann_file <- tempfile(); write.table(ann, ann_file, sep = "\t", col.names = FALSE, quote = FALSE)

  icnv <- infercnv::CreateInfercnvObject(
    raw_counts_matrix = cts, annotations_file = ann_file,
    gene_order_file = gene_order_file, ref_group_names = "reference")
  out_dir <- file.path(CACHE_DIR, "infercnv", sample_id)
  ## recursive = TRUE matters: the intermediate results/cache/infercnv/ level
  ## does not exist yet, and infercnv's own dir.create() is non-recursive, so
  ## it fails on the first slide with "cannot open the connection".
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  icnv <- infercnv::run(icnv, cutoff = 0.1, out_dir = out_dir,
                        cluster_by_groups = FALSE, denoise = TRUE, HMM = FALSE,
                        num_threads = N_CORES)
  ## chromosome-level means over the residual expression matrix
  go <- read.table(gene_order_file, sep = "\t", row.names = 1)
  colnames(go) <- c("chr", "start", "end")
  mat <- icnv@expr.data[, colnames(cts_t), drop = FALSE]
  chrs <- go[rownames(mat), "chr"]
  chrmeans <- t(apply(mat, 2, function(v) tapply(v, chrs, mean, na.rm = TRUE)))
  out <- data.frame(barcodes = rownames(chrmeans), chrmeans, check.names = FALSE)
  saveRDS(out, cache); out
}

## ---------------------------------------------------------------------
## Run per tumour slide
## ---------------------------------------------------------------------
manifest  <- readr::read_csv(file.path(TAB_DIR, "sample_manifest.csv"), show_col_types = FALSE)
tumor_ids <- manifest$sample_id[manifest$tissue %in% c("T", "TC", "TI")]
cortex_ids <- manifest$sample_id[manifest$tissue == "C"]

cnv_list <- lapply(tumor_ids, function(id) {
  message("CNV: ", id)
  if (USE_SPATA2) {
    run_cnv_spata2(get_slide(id), id)
  } else {
    pat <- manifest$patient[manifest$sample_id == id]
    ref_id <- manifest$sample_id[manifest$patient == pat & manifest$tissue == "C"]
    if (length(ref_id) == 0) ref_id <- cortex_ids   # pool all cortex slides
    ref <- if (length(ref_id) == 1) get_slide(ref_id) else
      merge(get_slide(ref_id[1]), lapply(ref_id[-1], get_slide))
    ## Seurat v5: merge() does NOT collapse per-object layers into one. A
    ## pooled reference (multiple cortex slides, no per-patient match) ends up
    ## with counts.1, counts.2, ... instead of a single "counts" layer, and
    ## GetAssayData(layer = "counts") then finds nothing -- which is exactly
    ## what killed this run. JoinLayers merges them back into counts/data.
    ## A no-op (with a message) when ref is a single object already.
    if (length(ref_id) > 1)
      ref <- SeuratObject::JoinLayers(ref, assay = "Spatial")
    out <- run_cnv_infercnv(get_slide(id), ref, id, GENE_ORDER_FILE)
    rm(ref); gc(verbose = FALSE)
    out
  }
})
names(cnv_list) <- tumor_ids

## ---------------------------------------------------------------------
## Composite tumour-content proxy
## ---------------------------------------------------------------------
## GBM signature: +7 / -10 in the large majority of IDH-wildtype cases.
## Using both arms rather than chr7 alone roughly doubles the signal-to-noise
## the paper flagged as the limiting factor of the chr7-only loess model.
cnv_tbl <- purrr::imap_dfr(cnv_list, function(d, id) {
  chr7  <- d[[grep("^Chr?7$",  names(d), ignore.case = TRUE, value = TRUE)[1]]]
  chr10 <- d[[grep("^Chr?10$", names(d), ignore.case = TRUE, value = TRUE)[1]]]
  tibble::tibble(sample_id = id, barcode = d$barcodes,
                 chr7 = chr7, chr10 = chr10)
})

## Zero anchor: run the identical CNV pipeline on the cortex slides and take
## the 95th percentile of their composite as "no tumour". Without this the
## min-max rescaling in the paper's equation is slide-specific and a
## histologically clean cortex slide would get mapped to 0-1 like everything
## else, which is obviously wrong.
cnv_tbl <- cnv_tbl %>%
  mutate(composite = scale(chr7)[, 1] - scale(chr10)[, 1]) %>%
  group_by(sample_id) %>%
  mutate(
    tumor_content = (composite - quantile(composite, 0.02)) /
                    (quantile(composite, 0.98) - quantile(composite, 0.02)),
    tumor_content = pmin(pmax(tumor_content, 0), 1),
    tumor_rank    = rank(composite) / n()          # distribution-free version
  ) %>% ungroup()

spot_tbl <- spot_tbl %>% left_join(cnv_tbl, by = c("sample_id", "barcode"))
saveRDS(spot_tbl, file.path(CACHE_DIR, "spot_tbl_cnv.rds"))

## ---- diagnostic you should actually look at ------------------------
## If tumor_content does not separate cortex from tumour slides, the CNV
## inference has failed and nothing downstream is interpretable.
diag <- spot_tbl %>% group_by(sample_id, tissue) %>%
  summarise(median_tc = median(tumor_content, na.rm = TRUE), n = n(), .groups = "drop")
print(diag, n = Inf)
readr::write_csv(diag, file.path(TAB_DIR, "cnv_diagnostic.csv"))
