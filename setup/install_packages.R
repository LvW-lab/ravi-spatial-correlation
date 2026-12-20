## =====================================================================
## install_packages.R -- all dependencies for the GBM GWR pipeline
## Run via setup/setup_r_env.sh, or directly: Rscript setup/install_packages.R
## Safe to re-run; it skips what is already installed.
## =====================================================================

lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(lib)) { dir.create(lib, recursive = TRUE, showWarnings = FALSE); .libPaths(lib) }
message("Installing into: ", .libPaths()[1])
message("Repo: ", getOption("repos")[["CRAN"]])

Ncpus <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4")))
options(Ncpus = Ncpus, timeout = 600)

## A package is "needed" unless it is present IN YOUR OWN LIBRARY.
##
## This deliberately does NOT use a bare requireNamespace(). That returns TRUE
## for a package found anywhere on .libPaths(), including the R module's site
## library, which may carry outdated versions (e.g. a ggplot2 older than
## 3.5.2 breaks patchwork, Seurat, infercnv and SPATA2 via the missing
## is_ggplot() export). Gate on location, not mere availability.
need <- function(p) {
  loc <- tryCatch(find.package(p), error = function(e) NA_character_)
  if (is.na(loc)) return(TRUE)
  !identical(normalizePath(dirname(loc), mustWork = FALSE),
             normalizePath(.libPaths()[1], mustWork = FALSE))
}

## Load-test helper: installing is not the same as working. A package can
## install cleanly and still fail at load time because of a version clash in
## one of its dependencies.
loads_ok <- function(p)
  isTRUE(tryCatch({ suppressPackageStartupMessages(loadNamespace(p)); TRUE },
                  error = function(e) FALSE))

## ---- 1. CRAN --------------------------------------------------------
cran <- c(
  "remotes", "BiocManager",
  "tidyverse", "data.table", "jsonlite",      # general
  "Seurat", "SeuratObject",                    # Visium ingestion + SCTransform
  "hdf5r",                                     # reading *_bc_matrix.h5
  "sp", "sf",                                  # spatial classes
  "GWmodel", "spgwr",                          # geographically weighted models
  "metafor",                                   # cross-patient meta-analysis
  "msigdbr",                                   # Hallmark gene sets
  "future", "future.apply",                    # parallelism
  "ggplot2", "patchwork"
)
todo <- cran[vapply(cran, need, logical(1))]
if (length(todo)) install.packages(todo)

## ---- 2. Bioconductor ------------------------------------------------
## Bioconductor is a separate repository whose release is pinned to your R
## version -- BiocManager resolves that for you. Do not mix versions.
if (need("infercnv")) BiocManager::install("infercnv", ask = FALSE, update = FALSE)
## Note: infercnv's HMM mode needs JAGS (a system binary). The pipeline runs
## with HMM = FALSE, so you can skip JAGS. If you later want HMM, you will
## need `module load jags` and install.packages("rjags").

## ---- 3. GitHub (SPATA2 stack) ---------------------------------------
## These are not on CRAN. remotes::install_github() needs outbound HTTPS to
## github.com AND a working compiler toolchain.
##
## SPATA2 3.1.4 Imports ggalt, which CRAN ARCHIVED on 2025-08-02. It therefore
## cannot resolve against a current repo. Install it first from a dated Posit
## Package Manager snapshot taken before the archival -- binaries, and it also
## brings ggalt's own dependencies (proj4, ash, maps, extrafont).
if (need("ggalt")) {
  message("ggalt is archived on CRAN; installing from a pre-archival snapshot")
  try(install.packages("ggalt",
        repos = sprintf("https://packagemanager.posit.co/cran/__linux__/%s/2025-07-15",
                        Sys.getenv("DISTRO", "noble"))),
      silent = TRUE)
  if (need("ggalt"))
    try(remotes::install_github("hrbrmstr/ggalt", upgrade = "never"), silent = TRUE)
}

if (need("confuns"))   remotes::install_github("kueckelj/confuns", upgrade = "never")
if (need("SPATA2"))    remotes::install_github("theMILOlab/SPATA2", upgrade = "never")
if (need("SPATAData")) remotes::install_github("theMILOlab/SPATAData", upgrade = "never")

## ---- 4. Report ------------------------------------------------------
all_pkgs <- c(cran, "infercnv", "confuns", "SPATA2", "SPATAData")
status <- vapply(all_pkgs, loads_ok, logical(1))
cat("\n================ INSTALL REPORT ================\n")
cat("(load-tested, not just checked for presence)\n")
for (p in all_pkgs) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "-")
  cat(sprintf("%-14s %-9s %s\n", p, v, if (status[[p]]) "OK" else "FAILS"))
}

if (any(!status)) {
  cat("\nMissing packages and their usual cause on a cluster:\n")
  hints <- c(
    hdf5r    = "needs libhdf5 headers -> `module load hdf5`, or read the matrix DIRECTORY instead of the .h5 (see README)",
    sf       = "needs GDAL/GEOS/PROJ -> `module load gdal geos proj`",
    GWmodel  = "depends on sf; fix sf first",
    Seurat   = "often a Matrix/irlba version clash -> install.packages('Matrix'); or missing libglpk for igraph",
    infercnv = "large Bioconductor dependency tree; rerun, it resumes",
    SPATA2   = "needs outbound HTTPS to github.com (check proxy settings)"
  )
  for (p in all_pkgs[!status]) if (!is.na(hints[p])) cat(sprintf("  %-9s %s\n", p, hints[p]))
  quit(status = 1)
}
cat("\nAll dependencies present.\n")
