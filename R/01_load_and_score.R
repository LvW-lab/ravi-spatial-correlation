## =====================================================================
## 01_load_and_score.R
## Discover the #UKFxxx_Y_ST folders, load spaceranger output, QC,
## normalise, and score the gene sets. One object per slide -- slides are
## NOT merged for modelling (see note below), only for QC overview.
## =====================================================================
##
## WHY NOT MERGE: geographically weighted models operate in a single
## coordinate frame. Two slides pasted into one Seurat object share a
## barcode namespace but not a tissue, so a distance-based kernel would
## happily borrow strength across patients. Everything spatial is fitted
## per slide; cross-slide comparison happens at the level of fitted
## coefficients, with patient as the unit of replication.
## =====================================================================

source("R/00_config.R")
source("R/utils_spatial.R")

suppressPackageStartupMessages({
  library(Seurat); library(dplyr); library(purrr); library(tibble)
  library(future); library(future.apply)
})
## Sequential on purpose. future's multicore plan FORKS: each worker begins as
## a copy-on-write clone, and SCTransform writes enough that copy-on-write
## stops helping fast. Eight workers x a multi-GB Seurat object is how this
## step got OOM-killed at 32 GB. Slide-level work is disk-bound and cached
## anyway, so parallelism buys little here. Steps 02-03 can still parallelise.
plan(sequential)
options(future.globals.maxSize = 8 * 1024^3)

## ---- 1. discover samples -------------------------------------------
dirs <- list.dirs(DATA_DIR, recursive = FALSE)
found_all <- purrr::compact(lapply(dirs, function(d) {
  p <- parse_sample_id(d)
  if (is.null(p)) NULL else c(p, list(path = d))
}))
if (length(found_all) == 0)
  stop("No folders matching #UKF<digits>_<TYPE>_ST found in ", DATA_DIR)

## Drop the slides excluded on QC grounds in 00_config.R.
excl <- vapply(found_all, function(s) s$sample_id %in% EXCLUDE_SAMPLES, logical(1))
if (any(excl))
  message("Excluded by EXCLUDE_SAMPLES: ",
          paste(vapply(found_all[excl], `[[`, "", "sample_id"), collapse = ", "))
samples <- found_all[!excl]

meta_samples <- purrr::map_dfr(samples, ~ tibble(
  sample_id = .x$sample_id, patient = .x$patient,
  tissue = .x$tissue, path = .x$path))

message(sprintf("Found %d slides from %d patients", nrow(meta_samples),
                dplyr::n_distinct(meta_samples$patient)))
print(table(meta_samples$tissue))

## Sanity: which patients have a paired cortex slide? Those cortex spots are
## the natural inferCNV reference (same patient, same chemistry, same batch).
paired <- meta_samples %>% count(patient) %>% filter(n > 1) %>% pull(patient)
message(sprintf("%d patients have >1 slide (usable as matched CNV reference)",
                length(paired)))
readr::write_csv(meta_samples, file.path(TAB_DIR, "sample_manifest.csv"))

## ---- 2. load one slide ---------------------------------------------
load_slide <- function(s) {
  cache <- file.path(CACHE_DIR, paste0(s$sample_id, "_seurat.rds"))
  if (file.exists(cache)) {
    message("  cached: ", s$sample_id); return(readRDS(cache))
  }
  outs <- file.path(s$path, "outs")
  if (!dir.exists(outs)) outs <- s$path   # some deposits drop the outs/ level

  ## Dryad deposit ships filtered_feature_bc_matrix(.h5) + spatial/.
  ## These are RAW COUNTS -- they still need normalising.
  ##
  ## Prefer the .h5 (one file, faster), but fall back to the matrix DIRECTORY
  ## when hdf5r is unavailable. Your data has both, so a failed hdf5r build is
  ## not a blocker -- the two paths give identical count matrices.
  h5_path  <- file.path(outs, "filtered_feature_bc_matrix.h5")
  mtx_path <- file.path(outs, "filtered_feature_bc_matrix")
  use_h5   <- file.exists(h5_path) && requireNamespace("hdf5r", quietly = TRUE)

  if (use_h5) {
    obj <- Seurat::Load10X_Spatial(data.dir = outs,
                                   filename = basename(h5_path),
                                   slice = s$sample_id)
  } else {
    if (!dir.exists(mtx_path))
      stop("neither a readable .h5 nor a matrix directory for ", s$sample_id)
    message("  reading matrix directory (hdf5r not in use)")
    cts <- Seurat::Read10X(mtx_path)
    obj <- Seurat::CreateSeuratObject(counts = cts, assay = "Spatial")
    img <- Seurat::Read10X_Image(file.path(outs, "spatial"),
                                 filter.matrix = TRUE)
    img <- img[colnames(obj)]
    Seurat::DefaultAssay(img) <- "Spatial"
    obj[[s$sample_id]] <- img
  }
  obj$sample_id <- s$sample_id
  obj$patient   <- s$patient
  obj$tissue    <- s$tissue

  ## -- coordinates in um --
  ## Read array_row / array_col straight from tissue_positions rather than via
  ## GetTissueCoordinates(): that function's signature and return columns
  ## changed between Seurat v4 and v5, and the raw file is stable across both.
  ## Spaceranger <2.0 names it tissue_positions_list.csv with NO header;
  ## >=2.0 names it tissue_positions.csv WITH a header. Handle both.
  tp_path <- list.files(file.path(outs, "spatial"),
                        pattern = "tissue_positions.*\\.csv$", full.names = TRUE)[1]
  if (is.na(tp_path)) stop("no tissue_positions file under ", file.path(outs, "spatial"))
  has_header <- grepl("barcode", readLines(tp_path, n = 1), ignore.case = TRUE)
  tp <- readr::read_csv(tp_path, col_names = has_header, show_col_types = FALSE)
  names(tp)[1:6] <- c("barcode","in_tissue","array_row","array_col",
                      "pxl_row_in_fullres","pxl_col_in_fullres")
  tp <- tp[match(colnames(obj), tp$barcode), ]
  if (anyNA(tp$array_row))
    stop("barcodes in the count matrix are missing from tissue_positions: ", s$sample_id)
  obj$array_row <- tp$array_row
  obj$array_col <- tp$array_col
  xy <- coords_um_from_array(tp$array_row, tp$array_col)
  obj$x_um <- xy$x_um; obj$y_um <- xy$y_um
  check_lattice(xy)

  ## -- QC --
  ## PercentageFeatureSet divides by total counts, so a spot with zero counts
  ## yields NaN. That NaN propagates through median/mad into the cutoff, into
  ## `keep`, and finally makes sum(keep) itself NA. Sanitise at the source.
  obj[["percent_mt"]] <- Seurat::PercentageFeatureSet(obj, pattern = "^MT-")
  pmt <- obj$percent_mt
  pmt[!is.finite(pmt)] <- 0        # zero-count spots: no mito signal to speak of
  obj$percent_mt <- pmt
  nc <- obj$nCount_Spatial; nf <- obj$nFeature_Spatial

  if (identical(QC_MODE, "adaptive")) {
    ## Per-slide outlier detection on the log scale. A slide sequenced at half
    ## the depth of its neighbours keeps its own good spots instead of being
    ## deleted wholesale by a cohort-wide constant.
    ##
    ## mad() can legitimately return 0 (or NA) when a slide's values are
    ## near-constant; in that case the MAD rule carries no information and we
    ## fall back to the hard floor rather than cutting at the median.
    lo_cut <- function(v, floor_v) {
      lv <- log10(pmax(v, 1))
      m <- mad(lv, na.rm = TRUE)
      if (!is.finite(m) || m <= 0) return(floor_v)
      max(floor_v, 10^(median(lv, na.rm = TRUE) - MAD_N * m))
    }
    cut_counts <- lo_cut(nc, FLOOR_COUNTS)
    cut_feats  <- lo_cut(nf, FLOOR_FEATURES)
    m_mt <- mad(pmt, na.rm = TRUE)
    cut_mt <- if (!is.finite(m_mt) || m_mt <= 0) MAX_MT_PCT else
      max(MAX_MT_PCT, median(pmt, na.rm = TRUE) + MAD_N * m_mt)
    message(sprintf("  %s: adaptive cutoffs  counts>=%.0f genes>=%.0f mt<=%.1f%%",
                    s$sample_id, cut_counts, cut_feats, cut_mt))
  } else {
    cut_counts <- MIN_COUNTS; cut_feats <- MIN_FEATURES; cut_mt <- MAX_MT_PCT
  }

  keep <- nc >= cut_counts & nf >= cut_feats & pmt <= cut_mt
  if (DROP_LOW_UMI_DECILE) {
    ## Necrosis proxy, mirroring the paper's "<10th UMI percentile" rule.
    ## Necrotic and pseudopalisading tissue is both non-proliferative and
    ## concentrated in the tumour core -- leaving it in would bias the core
    ## group downwards and manufacture the opposite of the expected result.
    keep <- keep & nc > quantile(nc, 0.10, na.rm = TRUE)
  }
  ## Any NA left anywhere means "do not keep", never "unknown".
  keep <- keep %in% TRUE
  message(sprintf("  %s: %d/%d spots pass QC", s$sample_id, sum(keep), ncol(obj)))

  if (sum(keep) < MIN_SPOTS_PER_SLIDE) {
    message(sprintf("  !! %s SKIPPED: only %d spots survive QC (need %d).",
                    s$sample_id, sum(keep), MIN_SPOTS_PER_SLIDE))
    message("  !! Check R/00_qc_report.R for this slide before accepting that.")
    return(NULL)
  }

  obj$qc_pass <- keep
  obj <- subset(obj, cells = colnames(obj)[keep])

  ## -- normalisation --
  ## The Spatial assay is ALWAYS log-normalised, and module scoring always
  ## reads from it. Reason: AddModuleScore bins genes by mean expression and
  ## draws `ctrl` control genes per bin, so it needs a large gene universe.
  ## The SCT assay carries a reduced one, which is what made AddModuleScore
  ## fail with "cannot take a sample larger than the population". Scoring on
  ## the full log-normalised matrix is also the more standard choice: the
  ## control-bin design already corrects for expression level, which was the
  ## main reason to prefer SCT here.
  obj <- Seurat::NormalizeData(obj, assay = "Spatial", verbose = FALSE)

  ## SCT is still run when requested -- useful if you later want residuals for
  ## clustering or DE -- but it is not what the module scores are built from.
  norm_used <- "lognorm"
  if (identical(NORM_METHOD, "sct")) {
    res <- try(Seurat::SCTransform(obj, assay = "Spatial", verbose = FALSE,
                                   return.only.var.genes = TRUE), silent = TRUE)
    if (!inherits(res, "try-error")) {
      obj <- res; norm_used <- "sct"
    } else {
      message("  !! SCTransform failed for ", s$sample_id, ": ",
              conditionMessage(attr(res, "condition")))
      message("  !! falling back to LogNormalize for this slide")
    }
  }
  if (is.na(norm_used)) norm_used <- "lognorm"
  ## Scoring reads from Spatial regardless of whether SCT ran, so the gene
  ## universe and the normalisation are identical on every slide -- no mixed
  ## -normalisation problem to reason about any more.
  Seurat::DefaultAssay(obj) <- "Spatial"
  obj$norm_method <- norm_used
  saveRDS(obj, cache)
  obj
}

## ---- 3. gene set scoring -------------------------------------------
## AddModuleScore subtracts a matched control set of expression-binned genes,
## which is what keeps a module score from just tracking library size.
add_scores <- function(obj) {
  assay_use <- "Spatial"                    # full log-normalised gene universe
  gs <- GS
  ## add Hallmark sets (the paper's control panel)
  if (requireNamespace("msigdbr", quietly = TRUE)) {
    hm <- msigdbr::msigdbr(species = "Homo sapiens", collection = "H")
    hm <- split(hm$gene_symbol, hm$gs_name)[HALLMARK_SETS]
    names(hm) <- sub("^HALLMARK_", "HM_", names(hm))
    gs <- c(gs, hm)
  } else message("msigdbr not installed -- skipping Hallmark control sets")

  gs <- lapply(gs, function(g) intersect(g, rownames(obj[[assay_use]])))
  gs <- gs[lengths(gs) >= 5]

  ## AddModuleScore splits genes into `nbin` expression bins and samples
  ## `ctrl` control genes from each. If any bin holds fewer than ctrl genes it
  ## errors with "cannot take a sample larger than the population". Size both
  ## to the gene universe actually present, and retry smaller if it still
  ## trips -- bins are equal-width in expression, not equal-count, so the
  ## sparse tails can be much thinner than n_genes/nbin suggests.
  n_genes <- nrow(obj[[assay_use]])
  nbin <- 24L
  ctrl <- max(5L, min(50L, floor(n_genes / nbin / 4)))
  ok <- FALSE
  for (attempt in 1:4) {
    res <- try(Seurat::AddModuleScore(obj, features = gs, name = "MS_",
                                      assay = assay_use, nbin = nbin,
                                      ctrl = ctrl, seed = SEED), silent = TRUE)
    if (!inherits(res, "try-error")) { obj <- res; ok <- TRUE; break }
    message(sprintf("  AddModuleScore failed (nbin=%d ctrl=%d), retrying smaller",
                    nbin, ctrl))
    nbin <- max(5L, nbin %/% 2L); ctrl <- max(5L, ctrl %/% 2L)
  }
  if (!ok) stop("AddModuleScore failed for this slide even at nbin=", nbin)
  message(sprintf("  scored %d gene sets on %s (%d genes, nbin=%d, ctrl=%d)",
                  length(gs), assay_use, n_genes, nbin, ctrl))
  ## AddModuleScore appends indices; rename to the set names
  idx <- grep("^MS_", colnames(obj@meta.data))
  colnames(obj@meta.data)[idx] <- names(gs)

  ## Seurat's own cell-cycle scoring as an orthogonal proliferation readout.
  ## It calls AddModuleScore internally, so it can trip the same binning error;
  ## if it does, cycling_score is left NA and prolif_z carries the analysis.
  cc <- Seurat::cc.genes.updated.2019
  res <- try(Seurat::CellCycleScoring(obj, s.features = cc$s.genes,
                                      g2m.features = cc$g2m.genes,
                                      set.ident = FALSE), silent = TRUE)
  if (!inherits(res, "try-error")) {
    obj <- res
    obj$cycling_score <- obj$S.Score + obj$G2M.Score
  } else {
    message("  !! CellCycleScoring failed; cycling_score set to NA")
    obj$cycling_score <- NA_real_
  }
  obj
}

## ---- 4. process one slide at a time --------------------------------
## THE MEMORY FIX. The previous version built `objs` -- a list holding every
## slide's full Seurat object simultaneously -- then scored the list, then
## saved the lot in one 20+ GB rds. Nothing downstream needs more than one
## slide at a time, so instead: load, score, write that slide's object and its
## metadata to disk, drop it, move on. Peak memory is now one slide, not
## twenty-four, and a killed job resumes from the last completed slide.
meta_list <- list(); dropped <- character(0)

for (s in samples) {
  scored_path <- file.path(CACHE_DIR, paste0(s$sample_id, "_scored.rds"))
  meta_path   <- file.path(CACHE_DIR, paste0(s$sample_id, "_meta.rds"))

  if (file.exists(meta_path)) {
    message("cached: ", s$sample_id)
    meta_list[[s$sample_id]] <- readRDS(meta_path)
    next
  }

  obj <- load_slide(s)
  if (is.null(obj)) { dropped <- c(dropped, s$sample_id); next }
  obj <- add_scores(obj)

  md <- obj@meta.data
  md$barcode   <- rownames(md)
  md$sample_id <- s$sample_id
  saveRDS(obj, scored_path)
  saveRDS(md,  meta_path)
  meta_list[[s$sample_id]] <- md

  rm(obj); gc(verbose = FALSE)
}

if (length(dropped))
  message("\n!! slides dropped at QC: ", paste(dropped, collapse = ", "),
          "\n!! if any of these matter to you, revisit QC_MODE / thresholds\n")

## ---- 5. flatten to a spot-level table ------------------------------
spot_tbl <- dplyr::bind_rows(meta_list)


## Within-slide z-scores. Absolute module scores are not comparable between
## slides (different depth, different tissue composition); the question is
## about *within-slide* contrast between regions, so standardise per slide.
zs <- function(v) as.numeric(scale(v))
spot_tbl <- spot_tbl %>%
  group_by(sample_id) %>%
  mutate(
    prolif_z    = zs(PROLIFERATION),
    cycling_z   = zs(cycling_score),
    e2f_z       = if ("HM_E2F_TARGETS" %in% names(.)) zs(HM_E2F_TARGETS) else NA_real_,
    neuronal_z  = zs(NEURONAL),
    oligo_z     = zs(OLIGO_WM),
    hypoxia_z   = zs(HYPOXIA_NECROSIS),
    inflam_z    = zs(INFLAMMATORY),
    ## invasion axis: residual brain parenchyma signal in the spot
    invasion_axis = zs(scale(NEURONAL)[, 1] + scale(OLIGO_WM)[, 1])
  ) %>% ungroup()

## No combined objs_scored.rds any more -- each slide is already on disk as
## <sample_id>_scored.rds, and 02 loads them one at a time.
saveRDS(spot_tbl, file.path(CACHE_DIR, "spot_tbl_scored.rds"))

## Mixed normalisation check -- see the note on NORM_METHOD in 00_config.R.
nm <- table(spot_tbl$norm_method)
if (length(nm) > 1) {
  warning("MIXED NORMALISATION across slides:\n",
          paste(sprintf("  %s: %d spots", names(nm), as.integer(nm)), collapse = "\n"),
          "\nScores are not computed the same way on every slide. Set ",
          "NORM_METHOD <- \"lognorm\" in 00_config.R, delete ", CACHE_DIR,
          "/*_seurat.rds, and rerun so the cohort is consistent.")
  message("\n!! MIXED NORMALISATION -- see warning above")
  print(with(spot_tbl, table(sample_id, norm_method)))
}
message("01 done: ", nrow(spot_tbl), " spots across ", length(meta_list), " slides")
