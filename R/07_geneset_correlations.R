#!/usr/bin/env Rscript
# =============================================================================
# 07_geneset_correlations.R
#
# Cohort cross-correlation matrix of module scores, adjusted for tumour content
# using the marker-agnostic CNV burden from 02b_cnv_burden.R.
#
# Three safeguards, each protecting against a way this matrix manufactures
# results if built naively:
#
#  1. REDUNDANCY. The 17 integrin sets are nested and overlapping. All scored
#     sets (project sets from GS plus integrin sets) go into one Jaccard matrix;
#     integrin sets are clustered and ONE representative per cluster enters the
#     primary matrix. Note GS$INFLAMMATORY already contains ITGAM, so the
#     overlap report covers project sets too, not just the GMT.
#
#  2. COMPOSITIONAL ARTEFACT. Every score comes from one expression vector per
#     spot, and AddModuleScore's control-bin subtraction induces correlation
#     with zero biology - in exactly the direction go-or-grow predicts. Every
#     cell is reported as observed r MINUS an expression-bin-matched null.
#
#  3. SPOT-LEVEL n. Spots are autocorrelated; n = 3000 within a slide is
#     fiction. The patient is the unit: one matrix per slide, Fisher-z, then a
#     cross-patient test. Within-slide variance is effective-n corrected and is
#     reported only to expose heterogeneity.
#
# Outputs (TAB_DIR): 07_jaccard.tsv, 07_set_clusters.tsv, 07_scored_sets.tsv,
#   07_cor_per_slide.tsv, 07_cor_matrix_{raw,adj,delta}.tsv,
#   07_concordance.tsv, 07_meta.tsv
# Cache: CACHE_DIR/geneset_cor/<sample_id>.rds
#
# Env: GMT_FILE JACCARD_CUT(0.6) N_NULL(100) MIN_DETECTED(10)
#      PURITY_VAR(cnv_corr) PRIMARY_ONLY(1) FORCE(0) SLIDE_LOADER
# =============================================================================

suppressPackageStartupMessages({
  library(Seurat); library(GWmodel); library(sp); library(metafor); library(Matrix)
})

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

CACHE_COR <- file.path(CACHE_ROOT, "geneset_cor")
for (d in c(TAB_DIR, CACHE_COR)) mk(d)

GMT_FILE     <- Sys.getenv("GMT_FILE", file.path(PROJ_DIR, "gmt", "integrin.v2023.1.Hs.gmt"))
# h = 0.85 on 1 - Jaccard merges any pair sharing >= ~15% of their genes.
# At the old 0.6 the PID block stayed almost entirely unmerged (14 clusters
# from 17 sets) while pairs at Jaccard 0.15-0.36 were still correlating at
# r = 0.4-0.8 - i.e. the redundancy the clustering exists to remove survived it.
JACCARD_CUT  <- as.numeric(Sys.getenv("JACCARD_CUT", "0.85"))
N_NULL       <- as.integer(Sys.getenv("N_NULL", "100"))
MIN_DETECTED <- as.integer(Sys.getenv("MIN_DETECTED", "10"))
PURITY_VAR   <- Sys.getenv("PURITY_VAR", "cnv_corr")
PRIMARY_ONLY <- Sys.getenv("PRIMARY_ONLY", "1") == "1"
FORCE        <- Sys.getenv("FORCE", "0") == "1"
# Torus-shift null is the expensive one (N_PERM shifts per pair). Off by
# default; turn on for the final run.
RUN_SPATIAL_NULL <- Sys.getenv("RUN_SPATIAL_NULL", "0") == "1"
# cnv_corr and log depth are strongly collinear on this cohort (rho up to
# +0.75), because dense tumour tissue has both more RNA and more malignant
# cells, AND because a correlation-based purity axis is attenuated by noise in
# low-depth spots. The two mechanisms cannot be separated here. Residuals are
# unaffected by collinearity - only the individual coefficients are, and those
# are never used - but the SIZE of the adjustment differs between modes, so run
# all three and check the conclusions are stable.
#   both   score ~ purity + log_depth   (default)
#   purity score ~ purity
#   depth  score ~ log_depth            (how much is depth alone?)
#   none   no adjustment
# How a set becomes a per-spot score.
#   module  AddModuleScore: mean of the set minus matched control bins. Treats
#           every gene as an equal, interchangeable member - which is only
#           valid if the set is co-expressed. Curated PATHWAY sets group genes
#           by FUNCTION, not co-expression, so this assumption fails for them.
#   pc1     first principal component of the scaled set genes, sign-fixed so
#           positive loadings dominate. Weights genes by how much they actually
#           co-vary in this tissue, so a set containing two unrelated programs
#           yields the dominant one rather than their average.
# RELIABILITY IS THE TEST: if pc1 raises split-half reliability substantially,
# the set was never a coherent module under module scoring.
# AddModuleScore picks control genes by SAMPLING within expression bins, and
# Seurat seeds the RNG once per call, then loops over the sets in order. So
# adding a set changes the random draws for every set AFTER it in the list -
# scores shift slightly for reasons that have nothing to do with the new set.
# STABLE_SCORING scores each set in its own call with a seed derived from the
# set's name, making every score independent of what else is in the run. Costs
# one AddModuleScore call per set instead of one per slide.
STABLE_SCORING <- Sys.getenv("STABLE_SCORING", "1") == "1"

SCORE_METHOD <- Sys.getenv("SCORE_METHOD", "module")
stopifnot(SCORE_METHOD %in% c("module", "pc1"))

# Optional coherence filter: iteratively drop genes that do not correlate with
# the set's own leave-one-out mean. Retains the co-expressed core and reports
# how much of each set survives. 0 = off.
COHERENCE_MIN <- as.numeric(Sys.getenv("COHERENCE_MIN", "0"))

ADJ_MODE <- Sys.getenv("ADJ_MODE", "both")
stopifnot(ADJ_MODE %in% c("both", "purity", "depth", "none"))
set.seed(SEED)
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


# ---- gene sets --------------------------------------------------------------
read_gmt <- function(path) {
  if (!file.exists(path)) stop("GMT not found: ", path)
  ln <- readLines(path, warn = FALSE); ln <- ln[nzchar(trimws(ln))]
  o <- lapply(strsplit(ln, "\t"), function(f) unique(f[-c(1, 2)]))
  names(o) <- vapply(strsplit(ln, "\t"), `[`, character(1), 1)
  lapply(o, function(g) g[nzchar(g)])
}
# Neftel's states are distributed as a WIDE table - one column per state,
# genes down the rows, ragged columns padded with blanks - not as a GMT.
read_wide_sets <- function(path) {
  d <- read.delim(path, header = TRUE, check.names = FALSE,
                  stringsAsFactors = FALSE, na.strings = c("", "NA", "-"))
  out <- lapply(names(d), function(n) {
    g <- trimws(as.character(d[[n]]))
    unique(g[!is.na(g) & nzchar(g)])
  })
  setNames(out, trimws(names(d)))
}
# .xlsx is read directly if readxl or openxlsx is available. Everything is
# coerced to character on the way in: left as-is, readxl helpfully parses the
# Excel-corrupted SEPT/MARCH gene symbols as DATES, which is worse than the
# "sep-03" string the corruption already produced.
read_xlsx_any <- function(path) {
  if (requireNamespace("readxl", quietly = TRUE)) {
    d <- readxl::read_excel(path, col_types = "text")
    return(as.data.frame(d, stringsAsFactors = FALSE))
  }
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    d <- openxlsx::read.xlsx(path, detectDates = FALSE)
    d[] <- lapply(d, as.character)
    return(d)
  }
  stop("cannot read ", basename(path), ": neither readxl nor openxlsx is ",
       "installed.\n  Either install one:\n",
       "    install.packages('readxl')\n",
       "  or convert the sheet to TSV and point RAVI_MODULES at that.")
}

read_table_any <- function(path) {
  if (grepl("\\.xlsx?$", path, ignore.case = TRUE)) read_xlsx_any(path)
  else read.delim(path, header = TRUE, check.names = FALSE,
                  stringsAsFactors = FALSE, na.strings = c("", "NA", "-"))
}

read_sets_file <- function(path, format = c("auto", "gmt", "wide", "long")) {
  format <- match.arg(format)
  if (grepl("\\.gmt$", path, ignore.case = TRUE)) return(read_gmt(path))
  d <- read_table_any(path)
  if (format == "auto") format <- if (ncol(d) == 2) "long" else "wide"
  if (format == "long") {
    p <- trimws(as.character(d[[1]])); g <- trimws(as.character(d[[2]]))
    ok <- nzchar(p) & nzchar(g) & !is.na(p) & !is.na(g)
    lapply(split(g[ok], p[ok]), unique)
  } else {
    out <- lapply(names(d), function(n) {
      g <- trimws(as.character(d[[n]]))
      unique(g[!is.na(g) & nzchar(g)])
    })
    setNames(out, trimws(names(d)))
  }
}

# Symbol drift: the published state lists predate several HGNC renames, and a
# gene that no longer matches the reference is silently a missing gene rather
# than a warning. Extend this map from the unmatched-symbol report below.
SYMBOL_ALIASES <- c(
  # HGNC renames
  HMP19 = "NSG2", LPPR1 = "PLPPR1", HN1 = "JPT1", KIAA1199 = "CEMIP",
  GPR56 = "ADGRG1", FAM64A = "PIMREG", PTPLA = "HACD1", TMEM66 = "SARAF",
  MARCH6 = "MARCHF6", H3F3B = "H3-3B", ATP5MD = "ATP5MK",
  SEPT3 = "SEPTIN3", SEPT9 = "SEPTIN9", SEPT7 = "SEPTIN7", SEPT2 = "SEPTIN2",
  # Excel date corruption: SEPT/MARCH/DEC gene symbols autoconverted on export.
  # These arrive from spreadsheets as "sep-03", "mar-01" and similar.
  `sep-03` = "SEPTIN3", `sep-09` = "SEPTIN9", `sep-07` = "SEPTIN7",
  `sep-02` = "SEPTIN2", `sep-11` = "SEPTIN11", `mar-01` = "MARCHF1",
  `mar-02` = "MARCHF2", `dec-01` = "DELEC1"
)
resolve_symbols <- function(genes, detected) {
  miss <- setdiff(genes, detected)
  fix <- SYMBOL_ALIASES[miss]
  fix <- fix[!is.na(fix) & fix %in% detected]
  if (length(fix)) genes[match(names(fix), genes)] <- as.character(fix)
  unique(genes)
}

integrin_sets <- read_gmt(GMT_FILE)
msg("GMT: ", length(integrin_sets), " sets, ",
    length(unique(unlist(integrin_sets))), " unique genes")

subunits <- grep("^ITG[AB]", unique(unlist(integrin_sets)), value = TRUE)

# Every integrin subunit in the GMT is assigned, so the arms are as large as
# the gene universe allows rather than defaulting to a 9-gene shortlist.
#   tumour/ECM  collagen, laminin, fibronectin and RGD receptors expressed by
#               glioma cells. ITGA6 and ITGB8 are the GSC-relevant ones; ITGB3
#               is the alpha-v-beta-3 partner (the cilengitide target).
#   myeloid     leukocyte-restricted subunits - the explicit contamination
#               control. If this tracks the tumour arm, the signal is
#               composition, not adhesion biology.
#   excluded    ITGB1BP1 (ICAP-1, an intracellular adaptor, not a receptor),
#               ITGBL1 (a secreted ECM protein despite the name),
#               ITGA2B (platelet-restricted alpha-IIb).
TUMOUR_ECM_ITG <- intersect(c("ITGA1","ITGA2","ITGA3","ITGA5","ITGA6","ITGA7",
                              "ITGA8","ITGA9","ITGA10","ITGA11","ITGAV",
                              "ITGB1","ITGB3","ITGB4","ITGB5","ITGB6","ITGB8"),
                            subunits)
MYELOID_ITG    <- intersect(c("ITGAM","ITGAX","ITGAL","ITGAD","ITGAE","ITGB2",
                              "ITGB7","ITGA4"), subunits)
ITG_EXCLUDED   <- intersect(c("ITGB1BP1","ITGBL1","ITGA2B"), subunits)
un <- setdiff(subunits, c(TUMOUR_ECM_ITG, MYELOID_ITG, ITG_EXCLUDED))
msg("integrin arms: tumour/ECM ", length(TUMOUR_ECM_ITG), ", myeloid ",
    length(MYELOID_ITG), ", deliberately excluded ", length(ITG_EXCLUDED),
    if (length(un)) paste0(", UNASSIGNED: ", paste(un, collapse = ", ")) else "")

# The Neftel/state sets in 00_config.R are 8-9 gene placeholders that the
# config itself flags as abbreviated. Point NEFTEL_GMT at a GMT of the full
# published metaprograms (Neftel 2019 Table S2: MES1, MES2, AC, OPC, NPC1,
# NPC2, plus the G1/S and G2/M cycling programs) and they override the
# placeholders by name.
NEFTEL_FILE <- Sys.getenv("NEFTEL_FILE", Sys.getenv("NEFTEL_GMT", ""))
if (nzchar(NEFTEL_FILE)) {
  nf <- read_sets_file(NEFTEL_FILE)
  msg("Neftel states: ", paste(names(nf), collapse = ", "), " (sizes ",
      paste(lengths(nf), collapse = "/"), ")")
  GS_LIST[names(nf)] <- nf
  # The 8-gene placeholders are superseded by the full programs.
  GS_LIST <- GS_LIST[!(names(GS_LIST) %in%
    c("MES_LIKE", "AC_LIKE", "OPC_LIKE", "NPC_LIKE"))]
}

# Ravi et al.'s own regional programs - the actual sets behind the paper's
# spatially weighted regression figure, replacing the HALLMARK_SETS guess in
# 00_config.R. RAVI_REPLACE drops the project's ad-hoc sets that measure the
# same axis: running both would put the same program in the matrix twice and
# the strongest block would be that duplication.
RAVI_MODULES <- Sys.getenv("RAVI_MODULES", "")
RAVI_REPLACE <- Sys.getenv("RAVI_REPLACE", "1") == "1"
if (nzchar(RAVI_MODULES)) {
  rv <- read_sets_file(RAVI_MODULES)
  names(rv) <- gsub("[^A-Za-z0-9]+", "_", names(rv))
  msg("Ravi regional programs: ", paste(names(rv), collapse = ", "),
      " (sizes ", paste(lengths(rv), collapse = "/"), ")")
  GS_LIST[names(rv)] <- rv
  if (RAVI_REPLACE) {
    superseded <- c("HYPOXIA_NECROSIS", "NEURONAL", "INFLAMMATORY", "OLIGO_WM")
    hit <- intersect(superseded, names(GS_LIST))
    msg("RAVI_REPLACE: dropping ", paste(hit, collapse = ", "),
        " - superseded by Reactive_Hypoxia / Regional_NPC / Reactive_Immune / Regional_OPC")
    GS_LIST <- GS_LIST[!(names(GS_LIST) %in% hit)]
  }
}

# One integrin set carries the primary matrix; the rest stay in the redundancy
# panel. Cluster representatives are chosen by size, which is not the same as
# chosen by suitability.
PRIMARY_INTEGRIN <- Sys.getenv("PRIMARY_INTEGRIN", "BIOCARTA_INTEGRIN_PATHWAY")

# Hallmark controls. HALLMARK_SETS in 00_config.R names them; msigdbr supplies
# the genes. Their value is as EXTERNAL, independently defined proliferation
# measures: if the curated PROLIFERATION set tracks HALLMARK_G2M_CHECKPOINT
# closely while both correlate with everything else equally, the pan-positive
# pattern is a shared axis rather than proliferation biology.
USE_HALLMARK <- Sys.getenv("USE_HALLMARK", "1") == "1"
hallmark_sets <- list()
if (USE_HALLMARK && exists("HALLMARK_SETS") && requireNamespace("msigdbr", quietly = TRUE)) {
  hm <- try(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"), silent = TRUE)
  if (inherits(hm, "try-error"))
    hm <- try(msigdbr::msigdbr(species = "Homo sapiens", category = "H"), silent = TRUE)
  if (!inherits(hm, "try-error")) {
    gs_col <- intersect(c("gs_name"), colnames(hm))[1]
    sym_col <- intersect(c("gene_symbol", "human_gene_symbol"), colnames(hm))[1]
    hm <- hm[hm[[gs_col]] %in% HALLMARK_SETS, ]
    hallmark_sets <- lapply(split(hm[[sym_col]], hm[[gs_col]]), unique)
    msg("Hallmark: ", length(hallmark_sets), " of ", length(HALLMARK_SETS),
        " requested sets loaded (sizes ",
        paste(range(lengths(hallmark_sets)), collapse = "-"), ")")
  } else msg("WARNING: msigdbr query failed - no Hallmark controls")
} else if (USE_HALLMARK) msg("WARNING: msigdbr not available - no Hallmark controls")

ALL_SETS <- c(GS_LIST, integrin_sets, hallmark_sets,
              list(ITG_TUMOUR_ECM = TUMOUR_ECM_ITG, ITG_MYELOID = MYELOID_ITG))

# Curated receptor panels are small by nature - there are only so many
# leukocyte integrin subunits - so they get a lower floor than pathway sets.
# They are noisier, which is exactly what the compositional null accounts for:
# read them via delta_r, never via raw r.
# OLIGO_WM is 9 genes but they are myelin transcripts - among the most highly
# expressed in brain tissue - so it is reliable at that size and belongs here
# rather than being dropped by the pathway-set floor.
CURATED_SMALL <- c("ITG_TUMOUR_ECM", "ITG_MYELOID", "OLIGO_WM")
MIN_DETECTED_CURATED <- as.integer(Sys.getenv("MIN_DETECTED_CURATED", "6"))

cat("\n=== set sizes as defined (before detection filtering) ===\n")
print(data.frame(set = names(ALL_SETS), n_defined = lengths(ALL_SETS),
                 floor = ifelse(names(ALL_SETS) %in% CURATED_SMALL,
                                MIN_DETECTED_CURATED, MIN_DETECTED),
                 row.names = NULL), row.names = FALSE)

# ---- slides -----------------------------------------------------------------
cnv_path <- file.path(TAB_DIR, "02b_spot_cnv.tsv")
if (!file.exists(cnv_path)) stop("run 02b_cnv_burden.R first - missing ", cnv_path)
cnv <- read.delim(cnv_path, stringsAsFactors = FALSE)
if (!PURITY_VAR %in% colnames(cnv)) stop("PURITY_VAR '", PURITY_VAR, "' not a column")

slides <- discover_samples(include_cortex = FALSE)$sample_id
sump <- file.path(TAB_DIR, "02b_slide_summary.tsv")
if (PRIMARY_ONLY && file.exists(sump)) {
  ss <- read.delim(sump, stringsAsFactors = FALSE)
  # passes_armscan is the primary criterion. q90_corr (passes_calibration) is
  # the weaker one: cnv_corr measures correlation to a consensus profile built
  # from the slide's own top-magnitude spots, so on a slide with no real CNV
  # the consensus is just the dominant technical axis and spots still correlate
  # to it - the cortex controls themselves reach q90_corr 0.32-0.47. The arm
  # scan has no such failure mode.
  crit <- if ("passes_armscan" %in% colnames(ss)) "passes_armscan" else "passes_calibration"
  if (crit %in% colnames(ss)) {
    msg("slide selection criterion: ", crit)
    pass <- ss$sample_id[which(ss[[crit]])]
    drop <- setdiff(slides, pass); slides <- intersect(slides, pass)
    if (length(drop)) msg("PRIMARY_ONLY: dropping ", length(drop),
                          " slide(s) failing CNV calibration: ",
                          paste(drop, collapse = ", "))
  }
}
if (!length(slides)) stop("no slides left")
msg(length(slides), " slides in the analysis set")

# Cache key must depend on the SET DEFINITIONS, not just the slide and the
# adjustment mode. Otherwise adding gene sets silently reuses results computed
# without them - which is exactly what happened on the first Neftel run.
set_signature <- function(sets) {
  tf <- tempfile()
  writeLines(paste(names(sets),
                   vapply(sets, function(g) paste(sort(g), collapse = ","), ""),
                   sep = "\t"), tf)
  h <- unname(tools::md5sum(tf)); unlink(tf); substr(h, 1, 8)
}

# Columns this version of the script produces. A cache written before any of
# them existed is stale even when the gene sets are unchanged - the signature
# only covers the sets, not the code. Checked on every cache hit.
REQUIRED_PAIR_COLS <- c("r_raw", "r_adj", "null_mean", "local_median",
                        "local_median_raw", "local_iqr_raw",
                        "r_smooth", "r_smooth_adj",
                        "rel_a", "rel_b", "r_raw_disatt",
                        "bw_cv", "bw_clamped", "r2_a", "r2_b")

SET_SIG <- set_signature(ALL_SETS)
msg("gene-set signature ", SET_SIG, " (", length(ALL_SETS),
    " sets) - cache is keyed on this, so changing any set forces recomputation")

# ---- helpers ----------------------------------------------------------------
make_bins <- function(obj, nbin = 24) {
  avg <- Matrix::rowMeans(GetAssayData(obj, assay = "Spatial", layer = "data"))
  avg <- avg[is.finite(avg)]
  split(names(avg), cut(rank(avg, ties.method = "first"), breaks = nbin, labels = FALSE))
}
draw_null_set <- function(genes, bin_of, bins) {
  want <- table(bin_of[genes])
  unlist(lapply(names(want), function(b) {
    pool <- setdiff(bins[[b]], genes)
    k <- min(as.integer(want[[b]]), length(pool))
    if (k > 0) sample(pool, k) else character(0)
  }), use.names = FALSE)
}
fisher_z <- function(r) atanh(pmax(pmin(r, 0.999999), -0.999999))
inv_z    <- function(z) tanh(z)
eff_n    <- function(n, r1, r2) max(4, floor(n * (1 - r1*r2) / (1 + r1*r2)))

# Weight matrix built ONCE per slide; every pairwise local correlation is then
# matrix algebra rather than an n^2 loop per pair.
# GW weights, local correlation, bandwidth selection and the torus-shift null
# already live in utils_spatial.R and are used from there, not reimplemented.
# gw_local_cor(W, x, y, rowsums) is the vectorised form: W is built once per
# slide and every pair is matrix algebra against it.

# torus_shift_null() gives a spatially structured permutation - the right null
# for an autocorrelated field, where a free permutation is far too liberal.
# Its return shape is validated before use; if it does not match, the spatial
# p-value is skipped with a warning rather than silently fabricated.
spatial_null_cor <- function(x, y, arr, n_perm = N_PERM) {
  z <- try(torus_shift_null(value = x, array_row = arr$row,
                            array_col = arr$col, n_perm = n_perm), silent = TRUE)
  if (inherits(z, "try-error")) return(NULL)
  m <- if (is.matrix(z) && nrow(z) == length(x)) z else
       if (is.matrix(z) && ncol(z) == length(x)) t(z) else
       if (is.list(z) && length(z) && length(z[[1]]) == length(x)) do.call(cbind, z) else
       return(NULL)
  apply(m, 2, function(v) cor(v, y, method = "spearman"))
}
lag1_ac <- function(nbmat, x) {
  xm <- mean(x); den <- sum((x - xm)^2)
  if (den <= 0) return(0)
  num <- mean(apply(nbmat, 1, function(nb) (x[nb[1]] - xm) * mean(x[nb[-1]] - xm)))
  max(min(num / (den / length(x)), 0.99), 0)
}

# ---- per slide --------------------------------------------------------------
process_slide <- function(sid) {
  # Cache is keyed on ADJ_MODE so the three sensitivity runs do not overwrite
  # each other.
  cache <- file.path(CACHE_COR, paste0(sid, "_", ADJ_MODE, "_", SCORE_METHOD,
                                      if (COHERENCE_MIN > 0)
                                        paste0("_coh", COHERENCE_MIN) else "",
                                      "_", SET_SIG, ".rds"))
  if (file.exists(cache) && !FORCE) {
    cached <- readRDS(cache)
    miss <- setdiff(REQUIRED_PAIR_COLS, colnames(cached$pairs))
    if (!length(miss)) { msg(sid, ": cached"); return(cached) }
    msg(sid, ": cache predates ", length(miss), " output column(s) (",
        paste(head(miss, 4), collapse = ", "),
        if (length(miss) > 4) ", ..." else "", ") - recomputing")
  }
  msg(sid, ": loading")
  obj <- load_slide_any(sid)
  DefaultAssay(obj) <- "Spatial"
  # Scores are computed on the log-normalised Spatial assay, never SCT: SCT's
  # reduced gene universe breaks AddModuleScore's binning.
  if (!"data" %in% Layers(obj, assay = "Spatial")) obj <- NormalizeData(obj, verbose = FALSE)

  det <- rownames(obj)[Matrix::rowSums(
    GetAssayData(obj, assay = "Spatial", layer = "counts") > 0) > 0]
  cand <- lapply(ALL_SETS, function(g) intersect(resolve_symbols(g, det), det))

  # Symbols that never resolved, so a set silently shrinking is visible.
  unresolved <- lapply(names(ALL_SETS), function(n)
    setdiff(resolve_symbols(ALL_SETS[[n]], det), det))
  names(unresolved) <- names(ALL_SETS)
  bad <- unresolved[lengths(unresolved) > 0]
  if (length(bad) && sid == slides[1]) {
    cat("\n=== symbols not found in the reference (first slide only) ===\n")
    for (n in names(bad))
      cat(sprintf("  %-40s %2d/%2d missing: %s\n", n, length(bad[[n]]),
                  length(ALL_SETS[[n]]),
                  paste(head(bad[[n]], 12), collapse = ", ")))
  }
  floor_i <- ifelse(names(cand) %in% CURATED_SMALL, MIN_DETECTED_CURATED, MIN_DETECTED)
  keep <- lengths(cand) >= floor_i
  if (any(!keep)) {
    # Report defined vs detected so a set dropped for being SMALL is never
    # mistaken for a set dropped for being UNDETECTED.
    d <- data.frame(set = names(cand)[!keep],
                    n_defined = lengths(ALL_SETS)[names(cand)[!keep]],
                    n_detected = lengths(cand)[!keep],
                    floor = floor_i[!keep], row.names = NULL)
    msg(sid, ": dropping ", sum(!keep), " set(s)")
    print(d, row.names = FALSE)
  }
  cand <- cand[keep]

  ex <- GetAssayData(obj, assay = "Spatial", layer = "data")

  # Coherence filter, applied before scoring so both scoring routes see the
  # same gene lists.
  coherence <- setNames(rep(NA_real_, length(cand)), names(cand))
  if (COHERENCE_MIN > 0) {
    cand <- lapply(names(cand), function(nm2) {
      g <- cand[[nm2]]
      repeat {
        if (length(g) < 6) break
        m <- as.matrix(ex[g, , drop = FALSE])
        mu <- colMeans(m)
        # Leave-one-out mean, so a gene is never correlated against itself.
        r <- vapply(seq_along(g), function(i)
          suppressWarnings(cor(m[i, ], (mu * length(g) - m[i, ]) / (length(g) - 1),
                               method = "spearman")), numeric(1))
        drop_i <- which(!is.finite(r) | r < COHERENCE_MIN)
        if (!length(drop_i) || length(g) - length(drop_i) < 6) break
        g <- g[-drop_i]
      }
      g
    })
    names(cand) <- names(coherence)
    coherence <- lengths(cand) / lengths(ALL_SETS)[names(cand)]
  }

  # Deterministic per-set seed, so a set's controls and nulls depend only on
  # its own name and the global SEED.
  seed_for <- function(nm2) SEED + sum(utf8ToInt(nm2)) * 7L

  score_pc1 <- function(genes) {
    m <- t(as.matrix(ex[genes, , drop = FALSE]))
    keep <- apply(m, 2, sd) > 0
    if (sum(keep) < 3) return(rep(NA_real_, nrow(m)))
    p <- prcomp(scale(m[, keep, drop = FALSE]), center = FALSE, scale. = FALSE)
    v <- p$x[, 1]
    # PC sign is arbitrary; fix it so the component points the same way as the
    # set's mean expression, otherwise correlations flip sign between slides.
    if (cor(v, rowMeans(m[, keep, drop = FALSE])) < 0) v <- -v
    as.numeric(scale(v))
  }

  if (SCORE_METHOD == "module" && STABLE_SCORING) {
    scores <- as.data.frame(lapply(names(cand), function(nm2) {
      o <- AddModuleScore(obj, features = cand[nm2], name = "S_",
                          assay = "Spatial", nbin = 24, ctrl = 100,
                          seed = seed_for(nm2), verbose = FALSE)
      o@meta.data[["S_1"]]
    }))
    rownames(scores) <- colnames(obj)
  } else if (SCORE_METHOD == "module") {
    obj <- AddModuleScore(obj, features = cand, name = "SET_", assay = "Spatial",
                          nbin = 24, ctrl = 100, seed = SEED, verbose = FALSE)
    scores <- obj@meta.data[, paste0("SET_", seq_along(cand)), drop = FALSE]
  } else {
    scores <- as.data.frame(lapply(cand, score_pc1))
    # score_pc1 returns a bare vector in the column order of the expression
    # matrix. Without rownames, the later `scores[sh, ]` would match character
    # spot barcodes against integer row indices and return all NA.
    rownames(scores) <- colnames(ex)
  }
  colnames(scores) <- names(cand)

  cs <- cnv[cnv$sample_id == sid, , drop = FALSE]; rownames(cs) <- cs$spot
  sh <- intersect(rownames(scores), rownames(cs))
  if (length(sh) < 100) stop(sid, ": only ", length(sh), " spots shared with CNV table")

  arr_all <- array_coords(obj)[sh, , drop = FALSE]
  sel <- subsample_spots(arr_all, MAX_SPOTS_GWCOR)
  sh <- sh[sel]; arr <- arr_all[sel, , drop = FALSE]
  # Exact micrometre coordinates from the Visium array indices - no pixel
  # scale-factor estimation involved.
  xy <- as.matrix(coords_um_from_array(arr$row, arr$col))
  lat <- try(check_lattice(xy), silent = TRUE)
  if (!inherits(lat, "try-error") && isFALSE(lat))
    msg(sid, ": WARNING check_lattice() failed - geometry may be irregular")
  if (length(sh) < MIN_SPOTS_PER_SLIDE) stop(sid, ": ", length(sh), " spots after subsample")

  scores <- scores[sh, , drop = FALSE]
  purity <- cs[sh, PURITY_VAR]
  ncc <- grep("^nCount", colnames(obj@meta.data), value = TRUE)[1]
  log_depth <- log10(pmax(obj@meta.data[sh, ncc], 1))
  if (all(!is.finite(purity))) stop(sid, ": purity column is all NA")

  dmat <- gw.dist(xy)
  sp_df <- SpatialPointsDataFrame(xy, data.frame(
    purity = purity, log_depth = log_depth, scores, check.names = FALSE))

  # Bandwidth from the project's own selector, on the primary response, then
  # clamped to the config bounds and reused for every set so all scores on a
  # slide share one neighbourhood definition.
  bw <- try(select_bandwidth(
    as.formula(sprintf("`%s` ~ purity + log_depth", colnames(scores)[1])),
    sp_df, kernel = BW_KERNEL), silent = TRUE)
  bw_cv <- if (inherits(bw, "try-error") || !is.finite(as.numeric(bw)[1]))
             NA_real_ else as.numeric(bw)[1]
  bw <- if (is.na(bw_cv)) (BW_MIN_UM + BW_MAX_UM) / 2 else
          min(max(bw_cv, BW_MIN_UM), BW_MAX_UM)
  # CV picking a near-global bandwidth means the data do not support a local
  # fit; clamping to BW_MAX_UM then forces one, and the residuals are more
  # locally fitted than the slide warrants. Flagged per slide, not hidden.
  bw_clamped <- !is.na(bw_cv) && (bw_cv > BW_MAX_UM || bw_cv < BW_MIN_UM)
  if (bw_clamped) msg(sid, ": CV bandwidth ", round(bw_cv),
                      " um clamped to ", round(bw), " um")
  W <- gw_weights(xy, bw, kernel = BW_KERNEL)
  Wrs <- rowSums(W)
  msg(sid, ": ", length(sh), " spots, bandwidth ", round(bw), " um")
  rhs <- switch(ADJ_MODE, both = "purity + log_depth", purity = "purity",
                depth = "log_depth", none = NA_character_)
  resid <- scores
  r2 <- setNames(numeric(ncol(scores)), colnames(scores))
  for (s in colnames(scores)) {
    if (is.na(rhs)) { r2[s] <- 0; next }
    fit <- try(gwr.basic(as.formula(sprintf("`%s` ~ %s", s, rhs)),
                         data = sp_df, bw = bw, kernel = BW_KERNEL,
                         adaptive = BW_ADAPTIVE, dMat = dmat), silent = TRUE)
    resid[[s]] <- if (inherits(fit, "try-error")) {
      msg(sid, ": GWR failed for ", s, " - OLS residuals")
      residuals(lm(as.formula(sprintf("scores[[s]] ~ %s", rhs))))
    } else as.numeric(fit$SDF$residual)
    # Fraction of each score removed by the adjustment. A score losing most of
    # its variance leaves a small remnant for the correlation matrix, and that
    # needs to be visible rather than buried.
    r2[s] <- 1 - var(resid[[s]], na.rm = TRUE) / var(scores[[s]], na.rm = TRUE)
  }

  # ---- split-half reliability -------------------------------------------
  # A spot-level module score is a noisy measurement, and Pearson/Spearman is
  # attenuated by that noise: r_obs = r_true * sqrt(rel_a * rel_b). Splitting
  # each set in half, scoring both halves and Spearman-Brown correcting gives
  # rel per set per slide, so the observed correlation can be reported next to
  # what it implies about the underlying one.
  halves <- list()
  for (nm2 in names(cand)) {
    g <- cand[[nm2]]
    if (length(g) < 8) next
    set.seed(seed_for(nm2))
    h1 <- sample(g, floor(length(g) / 2))
    halves[[paste0(nm2, "__A")]] <- h1
    halves[[paste0(nm2, "__B")]] <- setdiff(g, h1)
  }
  reliab <- setNames(rep(NA_real_, length(cand)), names(cand))
  if (length(halves)) {
    if (SCORE_METHOD == "module") {
      hobj <- AddModuleScore(obj, features = halves, name = "HALF_",
                             assay = "Spatial", nbin = 24, ctrl = 100,
                             seed = SEED, verbose = FALSE)
      hs <- hobj@meta.data[sh, paste0("HALF_", seq_along(halves)), drop = FALSE]
      rm(hobj)
    } else {
      hs <- as.data.frame(lapply(halves, score_pc1))[match(sh, colnames(ex)), , drop = FALSE]
    }
    colnames(hs) <- names(halves)
    for (nm2 in unique(sub("__[AB]$", "", names(halves)))) {
      rr <- suppressWarnings(cor(hs[[paste0(nm2, "__A")]],
                                 hs[[paste0(nm2, "__B")]], method = "spearman"))
      # Spearman-Brown: reliability of the full-length set from its halves.
      reliab[nm2] <- if (is.finite(rr)) (2 * rr) / (1 + rr) else NA_real_
    }
  }

  bins <- make_bins(obj)
  bin_of <- setNames(rep(names(bins), lengths(bins)), unlist(bins))
  null_scores <- list()
  floor_of <- setNames(floor_i, names(cand))[names(cand)]
  for (s in names(cand)) {
    # Seeded per set for the same reason: otherwise the null distribution for
    # every set after a newly inserted one is drawn from a different stream.
    set.seed(seed_for(s))
    nl <- replicate(N_NULL, draw_null_set(cand[[s]], bin_of, bins), simplify = FALSE)
    # Filter on THIS set's floor, not the global one. Using MIN_DETECTED here
    # silently produced zero null draws for every curated small set, so their
    # null_mean came back NaN and delta_r was undefined.
    nl <- nl[lengths(nl) >= floor_of[[s]]]
    if (!length(nl)) next
    tmp <- AddModuleScore(obj, features = nl, name = "NULL_", assay = "Spatial",
                          nbin = 24, ctrl = 100, seed = SEED, verbose = FALSE)
    null_scores[[s]] <- tmp@meta.data[sh, paste0("NULL_", seq_along(nl)), drop = FALSE]
    rm(tmp)
  }
  rm(obj); gc(verbose = FALSE)

  # ---- spatially smoothed scores ----------------------------------------
  # Correlating SMOOTHED fields is a different operation from a geographically
  # weighted LOCAL correlation, and they move r in opposite directions:
  #   smoothing  averages each score over its neighbourhood before correlating,
  #              which cancels independent measurement noise while preserving
  #              the large-scale spatial gradient -> r goes UP, often a lot.
  #   local      correlates raw values WITHIN a neighbourhood, where the
  #              gradient is largely absent -> restricted range -> r goes DOWN.
  # Both are computed so the comparison to the published figure is empirical
  # rather than assumed.
  smooth_one <- function(x) as.numeric(W %*% x) / Wrs
  scores_sm <- as.data.frame(lapply(scores, smooth_one))
  resid_sm  <- as.data.frame(lapply(resid,  smooth_one))
  colnames(scores_sm) <- colnames(scores); colnames(resid_sm) <- colnames(resid)

  nbmat <- t(apply(dmat, 1, function(d) order(d)[1:7]))
  sets <- colnames(scores)
  ac_raw <- vapply(sets, function(s) lag1_ac(nbmat, scores[[s]]), numeric(1))
  ac_adj <- vapply(sets, function(s) lag1_ac(nbmat, resid[[s]]),  numeric(1))

  rows <- list()
  for (i in seq_along(sets)) for (j in seq_along(sets)) {
    if (j <= i) next
    a <- sets[i]; b <- sets[j]
    r_raw <- cor(scores[[a]], scores[[b]], method = "spearman")
    r_adj <- cor(resid[[a]],  resid[[b]],  method = "spearman")
    r_smooth     <- cor(scores_sm[[a]], scores_sm[[b]], method = "spearman")
    r_smooth_adj <- cor(resid_sm[[a]],  resid_sm[[b]],  method = "spearman")
    nm <- NA_real_; nsd <- NA_real_; pc <- NA_real_
    if (!is.null(null_scores[[a]])) {
      nv <- apply(null_scores[[a]], 2, function(x) cor(x, scores[[b]], method = "spearman"))
      nm <- mean(nv, na.rm = TRUE); nsd <- sd(nv, na.rm = TRUE)
      pc <- (1 + sum(abs(nv - nm) >= abs(r_raw - nm), na.rm = TRUE)) / (1 + sum(is.finite(nv)))
    }
    loc <- gw_local_cor(W, resid[[a]], resid[[b]], rowsums = Wrs)
    # Same statistic on the unadjusted scores. This is the closest analogue to
    # the "spatially weighted correlation" reported in Ravi et al.: a local
    # correlation inside one bandwidth, not a global one across the slide.
    loc_raw <- gw_local_cor(W, scores[[a]], scores[[b]], rowsums = Wrs)
    dom <- if (median(loc, na.rm = TRUE) >= 0) 1 else -1
    p_spatial <- NA_real_
    if (RUN_SPATIAL_NULL) {
      sv <- spatial_null_cor(resid[[a]], resid[[b]], arr)
      if (!is.null(sv))
        p_spatial <- (1 + sum(abs(sv) >= abs(r_adj), na.rm = TRUE)) /
          (1 + sum(is.finite(sv)))
    }
    rows[[length(rows) + 1]] <- data.frame(
      sample_id = sid, set_a = a, set_b = b, n_spots = length(sh), bw_um = bw,
      adj_mode = ADJ_MODE, bw_cv = bw_cv, bw_clamped = bw_clamped,
      r2_a = r2[a], r2_b = r2[b],
      n_eff_raw = eff_n(length(sh), ac_raw[a], ac_raw[b]),
      n_eff_adj = eff_n(length(sh), ac_adj[a], ac_adj[b]),
      r_raw = r_raw, r_adj = r_adj,
      r_smooth = r_smooth, r_smooth_adj = r_smooth_adj,
      null_mean = nm, null_sd = nsd,
      p_compositional = pc, p_spatial = p_spatial,
      r_adj_minus_null = r_adj - nm,
      local_median = median(loc, na.rm = TRUE),
      local_frac_same_sign = mean(sign(loc) == dom, na.rm = TRUE),
      local_iqr = IQR(loc, na.rm = TRUE),
      local_median_raw = median(loc_raw, na.rm = TRUE),
      local_iqr_raw = IQR(loc_raw, na.rm = TRUE),
      rel_a = reliab[[a]], rel_b = reliab[[b]],
      # Disattenuated: what the global correlation would be if both scores
      # were measured without noise. Capped at 1 - a ratio of noisy quantities
      # can exceed it, and reporting r > 1 helps nobody.
      # Disattenuation is only meaningful when both sets are reliably measured.
      # Below 0.3 the correction divides by a small, noisy number and returns
      # values pinned at +/-1 that mean nothing - so it is not computed.
      r_raw_disatt = if (is.finite(reliab[[a]]) && is.finite(reliab[[b]]) &&
                         reliab[[a]] >= 0.3 && reliab[[b]] >= 0.3)
        max(-1, min(1, r_raw / sqrt(reliab[[a]] * reliab[[b]]))) else NA_real_,
      stringsAsFactors = FALSE)
  }
  out <- list(pairs = do.call(rbind, rows),
              sets = data.frame(sample_id = sid, set = sets,
                                n_genes = lengths(cand)[sets], stringsAsFactors = FALSE),
              purity_cor = vapply(sets, function(s)
                cor(scores[[s]], purity, method = "spearman"), numeric(1)),
              depth_cor = vapply(sets, function(s2)
                cor(scores[[s2]], log_depth, method = "spearman"), numeric(1)),
              r2 = r2, reliability = reliab, coherence = coherence,
              score_method = SCORE_METHOD,
              rho_purity_depth = cor(purity, log_depth, method = "spearman"))
  saveRDS(out, cache)                        # saved BEFORE summarisation
  msg(sid, ": ", nrow(out$pairs), " pairs over ", length(sets), " sets")
  out
}

results <- list(); failed <- character(0)
for (sid in slides) {
  r <- tryCatch(process_slide(sid),
                error = function(e) { msg("FAILED ", sid, ": ", conditionMessage(e)); NULL })
  if (is.null(r)) failed <- c(failed, sid) else results[[sid]] <- r
}
if (!length(results)) stop("every slide failed")
if (length(failed)) msg("failed slides: ", paste(failed, collapse = ", "))

pairs <- do.call(rbind, lapply(results, `[[`, "pairs"))
sfx <- if (ADJ_MODE == "both") "" else paste0("_", ADJ_MODE)
wt <- function(x, f) write.table(x, file.path(TAB_DIR, sub("\\.tsv$", paste0(sfx, ".tsv"), f)),
                                 sep = "\t", quote = FALSE, row.names = FALSE)
wt(pairs, "07_cor_per_slide.tsv")

# ---- overlap bookkeeping across ALL scored sets -----------------------------
scored <- unique(unlist(lapply(results, function(r) r$sets$set)))
S <- ALL_SETS[scored]
J <- outer(seq_along(S), seq_along(S), Vectorize(function(i, j) {
  u <- length(union(S[[i]], S[[j]])); if (!u) 0 else length(intersect(S[[i]], S[[j]])) / u
}))
dimnames(J) <- list(names(S), names(S))
wt(data.frame(set = names(S), J, check.names = FALSE), "07_jaccard.tsv")

# Jaccard alone hides asymmetric overlap: 15 of PROLIFERATION's 27 genes sitting
# inside a 200-gene Hallmark set gives Jaccard 0.07 (unflagged) but an overlap
# coefficient of 0.56 - i.e. most of the small set is contained in the large
# one, and their correlation is largely arithmetic. Both are reported.
OVL <- outer(seq_along(S), seq_along(S), Vectorize(function(i, j) {
  m <- min(length(S[[i]]), length(S[[j]]))
  if (!m) 0 else length(intersect(S[[i]], S[[j]])) / m
}))
dimnames(OVL) <- list(names(S), names(S))
wt(data.frame(set = names(S), OVL, check.names = FALSE), "07_overlap_coef.tsv")

int_scored <- intersect(names(integrin_sets), scored)
cl <- if (length(int_scored) > 1) {
  cutree(hclust(as.dist(1 - J[int_scored, int_scored]), method = "average"),
         h = JACCARD_CUT)
} else {
  setNames(1L, int_scored)
}
cov_tbl <- data.frame(set = int_scored, n_genes = lengths(ALL_SETS[int_scored]),
                      cluster = cl[int_scored], representative = FALSE,
                      stringsAsFactors = FALSE)
for (k in unique(cov_tbl$cluster)) {
  d <- cov_tbl[cov_tbl$cluster == k, , drop = FALSE]
  cov_tbl$representative[cov_tbl$set == d$set[which.max(d$n_genes)]] <- TRUE
}
wt(cov_tbl, "07_set_clusters.tsv")
wt(do.call(rbind, lapply(results, `[[`, "sets")), "07_scored_sets.tsv")

# Hallmark controls belong in the primary matrix, not the redundancy panel:
# their whole purpose is to sit next to PROLIFERATION and show whether it
# behaves like an external proliferation measure.
primary_sets <- intersect(c(names(GS_LIST), names(hallmark_sets),
                            "ITG_TUMOUR_ECM", "ITG_MYELOID",
                            PRIMARY_INTEGRIN), scored)
if (!PRIMARY_INTEGRIN %in% scored)
  msg("WARNING: PRIMARY_INTEGRIN '", PRIMARY_INTEGRIN, "' was not scored")
msg("primary matrix: ", length(primary_sets), " sets")

# ---- cross-patient meta -----------------------------------------------------
meta <- do.call(rbind, lapply(split(pairs, paste(pairs$set_a, pairs$set_b, sep = "|")), function(d) {
  za <- fisher_z(d$r_adj); zd <- za - fisher_z(d$null_mean)
  zr <- fisher_z(d$r_raw)
  n <- sum(is.finite(za))
  tt <- if (n >= 3) t.test(za) else NULL
  # The raw matrix had no across-patient test at all, so its panel could not
  # carry significance marks. One-sample t on the per-patient Fisher-z, same
  # form as the adjusted test - patient is the unit either way.
  tr <- if (sum(is.finite(zr)) >= 3) t.test(zr) else NULL
  td <- if (n >= 3 && sum(is.finite(zd)) >= 3) t.test(zd) else NULL
  rr <- try(rma(yi = za, vi = 1 / pmax(d$n_eff_adj - 3, 1), method = "REML"), silent = TRUE)
  data.frame(set_a = d$set_a[1], set_b = d$set_b[1], n_patients = n,
             mean_r_raw = inv_z(mean(fisher_z(d$r_raw), na.rm = TRUE)),
             mean_r_adj = inv_z(mean(za, na.rm = TRUE)),
             mean_null  = inv_z(mean(fisher_z(d$null_mean), na.rm = TRUE)),
             delta_r    = inv_z(mean(zd, na.rm = TRUE)),
             ci_lo = if (!is.null(tt)) inv_z(tt$conf.int[1]) else NA_real_,
             ci_hi = if (!is.null(tt)) inv_z(tt$conf.int[2]) else NA_real_,
             p_raw_vs_zero = if (!is.null(tr)) tr$p.value else NA_real_,
             p_vs_zero = if (!is.null(tt)) tt$p.value else NA_real_,
             p_vs_null = if (!is.null(td)) td$p.value else NA_real_,
             frac_negative = mean(d$r_adj < 0, na.rm = TRUE),
             sign_p = if (n >= 3) binom.test(sum(d$r_adj < 0, na.rm = TRUE), n)$p.value else NA_real_,
             tau2 = if (!inherits(rr, "try-error")) rr$tau2 else NA_real_,
             I2   = if (!inherits(rr, "try-error")) rr$I2 else NA_real_,
             mean_local_concordance = mean(d$local_frac_same_sign, na.rm = TRUE),
             mean_smooth_raw = inv_z(mean(fisher_z(d$r_smooth), na.rm = TRUE)),
             mean_smooth_adj = inv_z(mean(fisher_z(d$r_smooth_adj), na.rm = TRUE)),
             mean_local_raw = inv_z(mean(fisher_z(d$local_median_raw), na.rm = TRUE)),
             mean_local_adj = inv_z(mean(fisher_z(d$local_median), na.rm = TRUE)),
             mean_r_raw_disatt = inv_z(mean(fisher_z(d$r_raw_disatt), na.rm = TRUE)),
             mean_reliability = mean(c(d$rel_a, d$rel_b), na.rm = TRUE),
             median_p_spatial = median(d$p_spatial, na.rm = TRUE),
             jaccard = J[d$set_a[1], d$set_b[1]],
             overlap_coef = OVL[d$set_a[1], d$set_b[1]],
             stringsAsFactors = FALSE)
}))
meta$p_vs_null_bh <- p.adjust(meta$p_vs_null, method = "BH")
meta$p_raw_bh <- p.adjust(meta$p_raw_vs_zero, method = "BH")
meta$p_adj_bh <- p.adjust(meta$p_vs_zero, method = "BH")
meta <- meta[order(meta$p_vs_null_bh), ]
wt(meta, "07_meta.tsv")

build_matrix <- function(col) {
  m <- matrix(NA_real_, length(primary_sets), length(primary_sets),
              dimnames = list(primary_sets, primary_sets)); diag(m) <- 1
  for (k in seq_len(nrow(meta))) {
    a <- meta$set_a[k]; b <- meta$set_b[k]
    if (a %in% primary_sets && b %in% primary_sets) { m[a,b] <- meta[[col]][k]; m[b,a] <- m[a,b] }
  }
  m
}
for (nm in names(c(raw = 1, adj = 1, delta = 1))) {
  col <- c(raw = "mean_r_raw", adj = "mean_r_adj", delta = "delta_r")[[nm]]
  m <- build_matrix(col)
  wt(data.frame(set = rownames(m), m, check.names = FALSE),
     paste0("07_cor_matrix_", nm, ".tsv"))
}
wt(meta[, c("set_a","set_b","n_patients","frac_negative","sign_p",
            "mean_local_concordance","tau2","I2","jaccard")], "07_concordance.tsv")

# ---- report -----------------------------------------------------------------
cat("\n=== integrin set redundancy (Jaccard clusters at h = ", JACCARD_CUT, ") ===\n", sep = "")
print(cov_tbl[order(cov_tbl$cluster, -cov_tbl$n_genes), ], row.names = FALSE)
cat("\nITG_TUMOUR_ECM:", paste(TUMOUR_ECM_ITG, collapse = ", "), "\n")
cat("ITG_MYELOID   :", paste(MYELOID_ITG, collapse = ", "), "\n")

cat("\n=== pairs with shared genes (Jaccard > 0.1) ===\n")
cat("The compositional null does NOT correct for this. A bin-matched random\n",
    "replacement for set A shares no genes with B, so the null captures the\n",
    "AddModuleScore artefact but not the arithmetic inflation from overlap -\n",
    "which is why delta_r can exceed r_raw here. Exclude these pairs on the\n",
    "Jaccard column; do not read their delta_r as corrected.\n", sep = "")
ov <- meta[meta$jaccard > 0.1, c("set_a","set_b","jaccard","mean_r_raw","delta_r")]
print(if (nrow(ov)) head(ov[order(-ov$jaccard), ], 20) else "(none)",
      row.names = FALSE, digits = 3)

cat("\n=== pairs involving the integrin arms ===\n")
key <- meta[grepl("^ITG_", meta$set_a) | grepl("^ITG_", meta$set_b), ]
print(key[key$set_a %in% primary_sets & key$set_b %in% primary_sets,
          c("set_a","set_b","n_patients","mean_r_raw","mean_r_adj","mean_null",
            "delta_r","p_vs_null_bh","frac_negative","mean_local_concordance")],
      row.names = FALSE, digits = 3)

cat("\nmean_r_raw is what a naive matrix reports. mean_r_adj removes the CNV\n",
    "purity axis and depth. mean_null is the same pair with expression-matched\n",
    "random genes - anything not exceeding it is arithmetic. delta_r with\n",
    "p_vs_null_bh is the reportable quantity. mean_local_concordance near 0.5\n",
    "means the correlation flips sign across the slide, so the cohort number is\n",
    "an average of opposing regions, not a property of the tumour.\n",
    "ITG_TUMOUR_ECM and ITG_MYELOID must be read as a pair: both track purity\n",
    "by construction, in opposite directions.\n", sep = "")

cat("\n=== the same pairs under six estimands (|r| over all pairs) ===\n")
cmp <- data.frame(
  estimand = c("global raw", "global adjusted", "smoothed raw", "smoothed adjusted",
               "local (GW) raw", "raw disattenuated", "delta vs null"),
  column = c("mean_r_raw", "mean_r_adj", "mean_smooth_raw", "mean_smooth_adj",
             "mean_local_raw", "mean_r_raw_disatt", "delta_r"),
  stringsAsFactors = FALSE)
cmp <- cmp[cmp$column %in% colnames(meta), ]
cmp$median_abs <- vapply(cmp$column, function(k)
  median(abs(meta[[k]]), na.rm = TRUE), numeric(1))
cmp$max_abs <- vapply(cmp$column, function(k)
  max(abs(meta[[k]]), na.rm = TRUE), numeric(1))
cmp$p90_abs <- vapply(cmp$column, function(k)
  as.numeric(quantile(abs(meta[[k]]), 0.90, na.rm = TRUE)), numeric(1))
print(cmp, row.names = FALSE, digits = 3)
cat("Smoothing should raise |r| and local weighting should lower it. If the\n",
    "smoothed column does not approach the published magnitudes, the remaining\n",
    "gap is aggregation (they pool spots; we average per patient) and the fact\n",
    "that several of their programs were derived from this same cohort.\n", sep = "")

cat("\n=== each score's correlation with sequencing depth (median across slides) ===\n")
cat("PC1 scoring has NO control-gene subtraction, unlike AddModuleScore. If most\n",
    "sets share a strong positive depth correlation, their PC1s are partly the\n",
    "same technical axis and every pair inherits a positive offset - which the\n",
    "compositional null subtracts, so read delta_r, not r_raw.\n", sep = "")
dc <- do.call(rbind, lapply(names(results), function(s2)
  data.frame(set = names(results[[s2]]$depth_cor),
             rho = as.numeric(results[[s2]]$depth_cor), stringsAsFactors = FALSE)))
print(aggregate(rho ~ set, dc, median), row.names = FALSE, digits = 3)

cat("\n=== split-half reliability per set (median across slides) ===\n")
cat("A set below ~0.3 is not measuring one coherent thing in this tissue. Its\n",
    "correlations are attenuated toward zero and its row of the matrix is a\n",
    "statement about the gene list, not about the biology.\n", sep = "")
cat("Spearman-Brown corrected. r_observed = r_true * sqrt(rel_a * rel_b), so a\n",
    "set at rel = 0.5 halves every correlation it appears in.\n", sep = "")
relt <- unique(rbind(
  data.frame(set = pairs$set_a, rel = pairs$rel_a, stringsAsFactors = FALSE),
  data.frame(set = pairs$set_b, rel = pairs$rel_b, stringsAsFactors = FALSE)))
print(aggregate(rel ~ set, relt, median), row.names = FALSE, digits = 3)

cat("\n=== variance removed by the ", ADJ_MODE, " adjustment (median R2 per set) ===\n", sep = "")
r2t <- do.call(rbind, lapply(names(results), function(s)
  data.frame(set = names(results[[s]]$r2), r2 = as.numeric(results[[s]]$r2),
             stringsAsFactors = FALSE)))
print(aggregate(r2 ~ set, r2t, median), row.names = FALSE, digits = 3)
cat("\npurity-depth collinearity per slide (Spearman):\n")
print(data.frame(sample_id = names(results),
                 rho_purity_depth = vapply(results, `[[`, numeric(1), "rho_purity_depth")),
      row.names = FALSE, digits = 3)

pc <- do.call(rbind, lapply(names(results), function(s)
  data.frame(set = names(results[[s]]$purity_cor),
             rho = as.numeric(results[[s]]$purity_cor), stringsAsFactors = FALSE)))
cat("\n=== each set's correlation with the CNV purity axis (median across slides) ===\n")
print(aggregate(rho ~ set, pc, median), row.names = FALSE, digits = 3)
msg("done. tables in ", TAB_DIR)
