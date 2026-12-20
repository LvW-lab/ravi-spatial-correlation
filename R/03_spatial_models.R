## =====================================================================
## 03_spatial_models.R -- region assignment + spatially weighted models
## =====================================================================
##
## Three analyses, deliberately in this order:
##   (A) descriptive contrast, invasive vs core, per slide  [the plain answer]
##   (B) GW correlation + Monte Carlo test (Ravi model 1)   [is it stationary?]
##   (C) semi-parametric mixed GWR (Ravi model 2)           [local coefficients]
##
## (A) is the thing that actually answers your question. (B) and (C) tell you
## whether the answer holds uniformly across the tissue or only in some
## niches -- which is the point of using geographically weighted models at
## all. Do not let (C) substitute for (A): a map of local betas is not a
## hypothesis test across patients.
## =====================================================================

source("R/00_config.R")
source("R/utils_spatial.R")
suppressPackageStartupMessages({
  library(dplyr); library(GWmodel); library(sp); library(purrr); library(tibble)
})

spot_tbl <- readRDS(file.path(CACHE_DIR, "spot_tbl_cnv.rds"))
manifest <- readr::read_csv(file.path(TAB_DIR, "sample_manifest.csv"), show_col_types = FALSE)

## =====================================================================
## 0. Region assignment
## =====================================================================
## Three possible sources, in descending order of preference:
##
##   1. The authors' own histology labels. SPATAData hosts curated SPATA2
##      objects for many UKF samples, some carrying a manual `histology`
##      segmentation (e.g. UKF269T: tumour / transition zone / infiltrated
##      cortex). If you can get these, use them -- it makes your reanalysis
##      a genuine reanalysis rather than a parallel one.
##        SPATAData::downloadSpataObjects(sample_names = ..., folder = ...)
##        SPATA2::getMetaDf(obj)$histology
##
##   2. Your own segmentation of the H&E in SPATA2::createSpatialSegmentation()
##      -- an afternoon's work for ~20 slides, and defensible for a paper.
##
##   3. The transcriptional rule below. Fully automatic, no image needed,
##      but it defines "invasive" partly from the same data you then model,
##      so it cannot be treated as an independent ground truth.
##
## Retraining their VGG16 H&E classifier is not worth it here: you would need
## the neuropathologist-labelled crops, which were not deposited.
## =====================================================================

HISTOLOGY_FILE <- NULL   # <- set to a csv with sample_id,barcode,histology if you have labels

assign_region <- function(df) {
  if (!is.null(HISTOLOGY_FILE) && file.exists(HISTOLOGY_FILE)) {
    h <- readr::read_csv(HISTOLOGY_FILE, show_col_types = FALSE)
    return(df %>% left_join(h, by = c("sample_id", "barcode")) %>%
             mutate(region = case_when(
               grepl("infiltr|leading|transition", histology, ignore.case = TRUE) ~ "invasive",
               grepl("cellular|tumou?r|core",      histology, ignore.case = TRUE) ~ "core",
               TRUE ~ "other")))
  }
  df %>% group_by(sample_id) %>%
    mutate(
      neuro_hi = neuronal_z > quantile(neuronal_z, INFILTR_NEURONAL_Q, na.rm = TRUE),
      region = case_when(
        tumor_content >= CORE_TUMOR_MIN & !neuro_hi                     ~ "core",
        tumor_content >= INFILTR_TUMOR_RANGE[1] &
          tumor_content <= INFILTR_TUMOR_RANGE[2] & neuro_hi            ~ "invasive",
        tumor_content <  INFILTR_TUMOR_RANGE[1]                         ~ "normal_brain",
        TRUE                                                            ~ "other")
    ) %>% ungroup()
}

spot_tbl <- assign_region(spot_tbl)
print(with(spot_tbl, table(tissue, region)))

## =====================================================================
## (A) Descriptive contrast -- the primary test
## =====================================================================
## Unit of replication is the SLIDE, not the spot. ~3000 spots per slide are
## nowhere near independent; a spot-level t-test would return p < 1e-50 on
## pure noise. Summarise within slide, then test across slides.
per_slide <- spot_tbl %>%
  filter(region %in% c("core", "invasive")) %>%
  group_by(patient, sample_id, tissue, region) %>%
  summarise(across(c(prolif_z, cycling_z, tumor_content, hypoxia_z),
                   ~ median(.x, na.rm = TRUE)),
            n = n(), .groups = "drop") %>%
  filter(n >= 50)                      # need both regions decently represented

paired <- per_slide %>%
  select(patient, sample_id, region, prolif_z, cycling_z, tumor_content) %>%
  tidyr::pivot_wider(names_from = region,
                     values_from = c(prolif_z, cycling_z, tumor_content)) %>%
  filter(!is.na(prolif_z_core), !is.na(prolif_z_invasive)) %>%
  mutate(delta_prolif   = prolif_z_invasive   - prolif_z_core,
         delta_cycling  = cycling_z_invasive  - cycling_z_core,
         delta_purity   = tumor_content_invasive - tumor_content_core)

test_A <- list(
  n_slides = nrow(paired),
  wilcox_prolif  = wilcox.test(paired$prolif_z_invasive,  paired$prolif_z_core,  paired = TRUE),
  wilcox_cycling = wilcox.test(paired$cycling_z_invasive, paired$cycling_z_core, paired = TRUE),
  median_delta   = median(paired$delta_prolif),
  ## purity-corrected: does the invasive deficit survive adjustment?
  lm_adjusted    = lm(delta_prolif ~ delta_purity, data = paired)
)
print(test_A$wilcox_prolif); print(summary(test_A$lm_adjusted))
readr::write_csv(paired, file.path(TAB_DIR, "per_slide_paired_contrast.csv"))

## =====================================================================
## (B) Geographically weighted correlation + Monte Carlo (Ravi model 1)
## =====================================================================
## Tested pair: proliferation vs the invasion axis, and -- as the paper's own
## control -- proliferation vs hypoxia and the Hallmark pairs they used.
gw_cor_pairs <- list(
  c("prolif_z", "invasion_axis"),
  c("prolif_z", "tumor_content"),
  c("prolif_z", "hypoxia_z"),
  c("HM_HYPOXIA", "HM_GLYCOLYSIS"),                 # paper control pair
  c("HM_HYPOXIA", "HM_TNFA_SIGNALING_VIA_NFKB")     # paper control pair
)

run_gwcor_slide <- function(df, pairs, bw) {
  ## The weight matrix is n x n, so cost is quadratic in spots. Above
  ## MAX_SPOTS_GWCOR, take every k-th spot in array order -- a spatially
  ## systematic thinning that preserves the lattice geometry, rather than a
  ## random subsample which would leave ragged neighbourhoods.
  if (nrow(df) > MAX_SPOTS_GWCOR) {
    k <- ceiling(nrow(df) / MAX_SPOTS_GWCOR)
    ord <- order(df$array_row, df$array_col)
    df <- df[ord[seq(1, length(ord), by = k)], ]
    message(sprintf("  GW correlation on every %d%s spot (%d of %d)",
                    k, c("st","nd","rd")[min(k,3)], nrow(df), length(ord)))
  }
  coords <- as.matrix(df[, c("x_um", "y_um")])
  purrr::map_dfr(pairs, function(p) {
    if (!all(p %in% names(df))) return(NULL)
    x <- df[[p[1]]]; y <- df[[p[2]]]
    ok <- is.finite(x) & is.finite(y)
    res <- gw_cor_montecarlo(coords[ok, ], x[ok], y[ok], bw = bw)
    tibble(sample_id = df$sample_id[1], var1 = p[1], var2 = p[2],
           barcode = df$barcode[ok], bandwidth_um = bw,
           local_cor = res$local_cor, p_two = res$p_two, direction = res$direction)
  })
}

## =====================================================================
## (C) Semi-parametric mixed GWR (Ravi model 2)
## =====================================================================
## Model:  prolif_z ~ tumor_content + invasion_axis + hypoxia_z
##
## tumor_content is entered as a GLOBAL (stationary) term in the mixed model
## and invasion_axis as a LOCAL term. Rationale: purity acts on the measured
## signal the same way everywhere (it is a dilution effect, not a biological
## niche effect), whereas the invasion relationship is exactly the thing you
## suspect varies across the tissue. gwr.mixed() implements this split; the
## fully-local gwr.basic() fit is run alongside as a check.
run_gwr_slide <- function(df) {
  df <- df %>% filter(if_all(all_of(c(GWR_RESPONSE, GWR_PREDICTORS)), is.finite))
  if (nrow(df) < 200) return(NULL)
  spdf <- sp::SpatialPointsDataFrame(
    coords = as.matrix(df[, c("x_um", "y_um")]),
    data   = as.data.frame(df[, c(GWR_RESPONSE, GWR_PREDICTORS)]))
  f <- as.formula(paste(GWR_RESPONSE, "~", paste(GWR_PREDICTORS, collapse = " + ")))

  t0 <- Sys.time()
  bw <- select_bandwidth(f, spdf)
  message(sprintf("  bandwidth: %.0f um (%.1f min)", bw,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  t0 <- Sys.time()
  basic <- GWmodel::gwr.basic(f, data = spdf, bw = bw,
                              kernel = BW_KERNEL, adaptive = BW_ADAPTIVE)
  message(sprintf("  gwr.basic done (%.1f min)",
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))

  mixed <- NULL
  if (RUN_GWR_MIXED) {
    ## Announce BEFORE starting: this can run for hours, and with the message
    ## only printed on completion the log looks identical to a hung job.
    message("  gwr.mixed starting (this is the slow one)...")
    t0 <- Sys.time()
    mixed <- try(GWmodel::gwr.mixed(f, data = spdf, bw = bw,
                                    fixed.vars = "tumor_content",
                                    diagnostic = GWR_MIXED_DIAGNOSTIC,
                                    kernel = BW_KERNEL, adaptive = BW_ADAPTIVE),
                 silent = TRUE)
    message(sprintf("  gwr.mixed done (%.1f min)",
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }

  ## Off by default -- see RUN_GWR_MONTECARLO in 00_config.R. Each sim is a
  ## full GWR refit, so this alone can exceed the wall clock.
  mc <- NULL
  if (RUN_GWR_MONTECARLO) {
    t0 <- Sys.time()
    mc <- try(GWmodel::montecarlo.gwr(f, data = spdf, nsims = N_MC_GWR, bw = bw,
                                      kernel = BW_KERNEL, adaptive = BW_ADAPTIVE),
              silent = TRUE)
    message(sprintf("  montecarlo.gwr done (%.1f min)",
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }

  ## non-spatial reference fit, for the variance-inflation comparison
  ols <- lm(f, data = as.data.frame(spdf))

  list(sample_id = df$sample_id[1], bw = as.numeric(bw),
       bw_cv_raw = attr(bw, "bw_cv_raw"),
       local = as.data.frame(basic$SDF) %>% mutate(barcode = df$barcode),
       diag  = basic$GW.diagnostic, mixed = mixed, mc = mc, ols = ols)
}

## ---- execute per slide ---------------------------------------------
## Cached PER SLIDE, like step 02. Without this, a wall-clock timeout part way
## through the cohort threw away every slide already fitted -- which is what
## happened on the first attempt.
tumor_slides <- manifest$sample_id[manifest$tissue %in% c("T", "TC", "TI")]

gwr_results <- list(); gwcor_results <- list()
for (id in tumor_slides) {
  cache_g  <- file.path(CACHE_DIR, paste0(id, "_gwr.rds"))
  cache_c  <- file.path(CACHE_DIR, paste0(id, "_gwcor.rds"))
  if (file.exists(cache_g) && file.exists(cache_c)) {
    message("cached: ", id)
    gwr_results[[id]]   <- readRDS(cache_g)
    gwcor_results[[id]] <- readRDS(cache_c)
    next
  }

  message("== ", id)
  t_slide <- Sys.time()
  df <- spot_tbl %>% filter(sample_id == id)
  if (nrow(df) < 200) { message("  too few spots, skipping"); next }

  g <- run_gwr_slide(df)
  if (is.null(g)) next
  saveRDS(g, cache_g)
  gwr_results[[id]] <- g

  t0 <- Sys.time()
  gc_res <- run_gwcor_slide(df, gw_cor_pairs, bw = g$bw)
  message(sprintf("  GW correlations done (%.1f min)",
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  saveRDS(gc_res, cache_c)
  gwcor_results[[id]] <- gc_res

  message(sprintf("== %s complete (%.1f min total)", id,
                  as.numeric(difftime(Sys.time(), t_slide, units = "mins"))))
  gc(verbose = FALSE)
}

saveRDS(gwr_results,   file.path(CACHE_DIR, "gwr_results.rds"))
saveRDS(gwcor_results, file.path(CACHE_DIR, "gwcor_results.rds"))
saveRDS(spot_tbl,      file.path(CACHE_DIR, "spot_tbl_final.rds"))
saveRDS(test_A,        file.path(CACHE_DIR, "test_A.rds"))
message("03 done: ", length(gwr_results), " slides modelled")
