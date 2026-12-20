## =====================================================================
## utils_config_bridge.R -- binds 00_config.R's names to what 02b/07 need,
## plus slide discovery and slide loading.
##
## Deliberately thin: coordinate conversion, GW weights, local correlation,
## bandwidth selection and the torus-shift null all already exist in
## utils_spatial.R and are used from there rather than reimplemented.
##
## Source AFTER 00_config.R and utils_spatial.R.
## =====================================================================

.req <- function(nm) {
  if (!exists(nm, inherits = TRUE))
    stop("00_config.R does not define `", nm, "` - was it sourced?")
  get(nm, inherits = TRUE)
}

PROJ_DIR   <- .req("PROJ_DIR");  DATA_DIR <- .req("DATA_DIR")
OUT_DIR    <- .req("OUT_DIR");   TAB_DIR  <- .req("TAB_DIR")
FIG_DIR    <- .req("FIG_DIR");   CACHE_ROOT <- .req("CACHE_DIR")
GS_LIST    <- .req("GS")

mk <- function(d) if (!dir.exists(d) && !dir.create(d, recursive = TRUE))
  stop("could not create ", d)

## ---- slide discovery -------------------------------------------------
## DATA_DIR holds `#UKFxxx_Y_ST` directories; the leading '#' is not part of
## the sample id used everywhere else.
discover_samples <- function(include_cortex = TRUE) {
  dirs <- list.dirs(DATA_DIR, recursive = FALSE, full.names = FALSE)
  dirs <- dirs[grepl("UKF.*_ST$", dirs)]
  if (!length(dirs)) stop("no #UKF*_ST directories under ", DATA_DIR)
  sid <- sub("^#", "", dirs)
  keep <- !(sid %in% .req("EXCLUDE_SAMPLES"))
  if (any(!keep)) message("excluded by config: ", paste(sid[!keep], collapse = ", "))
  out <- data.frame(sample_id = sid[keep], dir = file.path(DATA_DIR, dirs[keep]),
                    type = ifelse(grepl("_C_ST$", sid[keep]), "cortex", "tumour"),
                    stringsAsFactors = FALSE)
  if (!include_cortex) out <- out[out$type != "cortex", , drop = FALSE]
  out[order(out$sample_id), , drop = FALSE]
}

## ---- slide loading ---------------------------------------------------
## 01_load_and_score.R caches one Seurat object per slide as
## CACHE_DIR/<sample_id>_seurat.rds. `<sid>_scored.rds` holds the same object
## with the project's module scores already attached; `_seurat` is used here
## because new sets are scored from scratch anyway.
slide_path <- function(sid, what = c("seurat", "scored", "meta", "cnv")) {
  what <- match.arg(what)
  file.path(CACHE_ROOT, paste0(sid, "_", what, ".rds"))
}

load_slide_any <- function(sid, what = "seurat") {
  p <- slide_path(sid, what)
  if (!file.exists(p)) {
    alt <- slide_path(sid, "scored")
    if (what == "seurat" && file.exists(alt)) {
      message("using ", basename(alt), " (no _seurat.rds for ", sid, ")")
      return(readRDS(alt))
    }
    stop("no cached object for ", sid, " at ", p)
  }
  readRDS(p)
}

## ---- array coordinates -----------------------------------------------
## Visium array_row / array_col, fed to utils_spatial.R's coords_um_from_array
## so spacing is exact rather than estimated from pixels.
array_coords <- function(obj) {
  md <- obj@meta.data
  if (all(c("array_row", "array_col") %in% colnames(md)))
    return(data.frame(row = md$array_row, col = md$array_col,
                      row.names = rownames(md)))
  im <- tryCatch(obj@images[[1]]@coordinates, error = function(e) NULL)
  if (!is.null(im) && all(c("row", "col") %in% colnames(im)))
    return(data.frame(row = im$row, col = im$col, row.names = rownames(im)))
  stop("cannot find array_row/array_col for this slide")
}

## ---- systematic spatial subsample ------------------------------------
## Above MAX_SPOTS_GWCOR the n x n weight matrix gets expensive. Every k-th
## spot in serpentine array order, so the lattice geometry survives; a random
## subsample would not.
subsample_spots <- function(arr, max_n) {
  n <- nrow(arr)
  if (n <= max_n) return(seq_len(n))
  ord <- order(arr$row, ifelse(arr$row %% 2 == 0, arr$col, -arr$col))
  sort(ord[seq(1, n, by = ceiling(n / max_n))])
}
