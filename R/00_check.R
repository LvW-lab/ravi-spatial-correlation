## =====================================================================
## 00_check.R -- fast dry run. Loads nothing heavy, runs in ~30 seconds.
##
##   Rscript R/00_check.R
##
## Run this interactively (it is cheap) BEFORE sbatch. It catches the
## failures that would otherwise surface 20 minutes into a queued job:
## missing packages, wrong module, unreadable data, malformed folder names.
## =====================================================================

cat("R:      ", R.version.string, "\n")
cat("libPath:", .libPaths()[1], "\n\n")

fail <- FALSE
ok  <- function(msg) cat("  [ ok ] ", msg, "\n")
bad <- function(msg) { cat("  [FAIL] ", msg, "\n"); fail <<- TRUE }
warn<- function(msg) cat("  [warn] ", msg, "\n")

## ---- 1. packages ----------------------------------------------------
cat("1. Packages\n")
required <- c("Seurat","dplyr","purrr","tibble","tidyr","readr","ggplot2",
              "jsonlite","sp","GWmodel","future","future.apply")
optional <- c("SPATA2","SPATAData","infercnv","msigdbr","metafor","hdf5r")
for (p in required)
  if (requireNamespace(p, quietly = TRUE)) ok(p) else bad(paste(p, "MISSING (required)"))
for (p in optional)
  if (requireNamespace(p, quietly = TRUE)) ok(paste(p, "(optional)")) else
    warn(paste(p, "missing -- see notes below"))

if (!requireNamespace("SPATA2", quietly = TRUE))
  warn("  without SPATA2, 02_tumor_content.R uses the inferCNV fallback and needs GENE_ORDER_FILE")
if (!requireNamespace("msigdbr", quietly = TRUE))
  warn("  without msigdbr, the Hallmark control gene sets are skipped")
if (!requireNamespace("hdf5r", quietly = TRUE))
  warn("  without hdf5r, .h5 matrices cannot be read -- the matrix DIRECTORY is used instead")

## ---- 2. config + paths ----------------------------------------------
cat("\n2. Config and paths\n")
cfg <- try(source("R/00_config.R"), silent = TRUE)
if (inherits(cfg, "try-error")) {
  bad(paste("00_config.R failed to source:", attr(cfg, "condition")$message))
  cat("\n(are you running from the project root, i.e. the folder containing R/ ?)\n")
  quit(status = 1)
}
ok(paste("DATA_DIR  ", DATA_DIR))
ok(paste("OUT_DIR   ", OUT_DIR))
if (file.access(OUT_DIR, 2) == 0) ok("OUT_DIR writable") else bad("OUT_DIR not writable")

## ---- 3. sample discovery --------------------------------------------
cat("\n3. Samples\n")
source("R/utils_spatial.R")
dirs <- list.dirs(DATA_DIR, recursive = FALSE)
## parse_sample_id() returns the parsed NAME only -- attach the directory
## path, which the structure check below needs.
parsed <- lapply(dirs, function(d) {
  p <- parse_sample_id(d)
  if (is.null(p)) NULL else c(p, list(path = d))
})
found  <- Filter(Negate(is.null), parsed)
missed <- basename(dirs)[vapply(parsed, is.null, logical(1))]

if (length(found) == 0) {
  bad("no folders matched #UKF<digits>_<TYPE>_ST")
  cat("     directories present:\n")
  cat(paste0("       ", head(basename(dirs), 20), collapse = "\n"), "\n")
} else {
  ok(sprintf("%d samples, %d patients", length(found),
             length(unique(vapply(found, `[[`, "", "patient")))))
  print(table(vapply(found, `[[`, "", "tissue")))
}
if (length(missed)) warn(paste("ignored (name did not match):",
                               paste(head(missed, 10), collapse = ", ")))

## ---- 4. structure of every sample ------------------------------------
cat("\n4. Per-sample file structure\n")
for (s in found) {
  if (is.null(s$path) || !nzchar(s$path)) { bad(paste(s$sample_id, "no path")); next }
  outs <- file.path(s$path, "outs")
  if (!dir.exists(outs)) outs <- s$path
  h5  <- file.exists(file.path(outs, "filtered_feature_bc_matrix.h5"))
  mtx <- dir.exists(file.path(outs, "filtered_feature_bc_matrix"))
  tp  <- length(list.files(file.path(outs, "spatial"),
                           pattern = "tissue_positions.*\\.csv$")) > 0
  sf  <- file.exists(file.path(outs, "spatial", "scalefactors_json.json"))
  if ((h5 || mtx) && tp && sf) {
    ok(sprintf("%-18s counts:%s spatial:ok", s$sample_id, if (h5) "h5" else "mtx"))
  } else {
    bad(sprintf("%-18s h5:%s mtx:%s positions:%s scalefactors:%s",
                s$sample_id, h5, mtx, tp, sf))
  }
}

## ---- 5. things that are decisions, not errors ------------------------
cat("\n5. Choices currently in effect\n")
cat("   Region labels: ")
if (exists("HISTOLOGY_FILE") && !is.null(HISTOLOGY_FILE) && file.exists(HISTOLOGY_FILE)) {
  cat("imported from", HISTOLOGY_FILE, "\n")
} else {
  cat("TRANSCRIPTIONAL FALLBACK (no histology file set)\n")
  cat("     -> 'invasive' is defined from the same data you then model.\n")
  cat("        Fine for a first pass; get the authors' labels via SPATAData,\n")
  cat("        or segment the H&E yourself, before this becomes a figure.\n")
}
cat("   Necrosis filter (low UMI decile drop): ", DROP_LOW_UMI_DECILE, "\n")
cat("   Monte Carlo permutations: ", N_PERM, "\n")
cat("   Cores requested: ", N_CORES, "\n")

## ---- 6. disk headroom -------------------------------------------------
cat("\n6. Disk\n")
avail <- try(system(sprintf("df -BG --output=avail %s | tail -1", shQuote(OUT_DIR)),
                    intern = TRUE), silent = TRUE)
if (!inherits(avail, "try-error")) {
  gb <- as.numeric(gsub("[^0-9]", "", avail))
  needed <- length(found) * 6
  if (is.finite(gb)) {
    if (gb < needed) bad(sprintf("%d GB free, ~%d GB likely needed for cache", gb, needed))
    else ok(sprintf("%d GB free (~%d GB likely needed)", gb, needed))
  }
}

cat("\n=====================================\n")
if (fail) { cat("NOT ready -- fix the [FAIL] items above.\n"); quit(status = 1) }
cat("Ready. Next: run step 01 on its own before the full chain.\n")
