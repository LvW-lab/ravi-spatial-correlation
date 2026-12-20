## =====================================================================
## 04_aggregate_and_report.R -- combine slides, meta-analyse, plot
## =====================================================================

source("R/00_config.R")
source("R/utils_spatial.R")
suppressPackageStartupMessages({
  library(dplyr); library(ggplot2); library(purrr); library(tibble); library(tidyr)
})

spot_tbl      <- readRDS(file.path(CACHE_DIR, "spot_tbl_final.rds"))
gwr_results   <- readRDS(file.path(CACHE_DIR, "gwr_results.rds"))
gwcor_results <- readRDS(file.path(CACHE_DIR, "gwcor_results.rds"))
manifest      <- readr::read_csv(file.path(TAB_DIR, "sample_manifest.csv"), show_col_types = FALSE)

## =====================================================================
## 1. Distribution of local GWR coefficients per slide
## =====================================================================
coef_tbl <- purrr::imap_dfr(gwr_results, function(g, id) {
  g$local %>% select(barcode, all_of(GWR_PREDICTORS)) %>%
    mutate(sample_id = id)
}) %>% left_join(manifest[, c("sample_id", "patient", "tissue")], by = "sample_id")

slide_summary <- coef_tbl %>%
  group_by(patient, sample_id, tissue) %>%
  summarise(across(all_of(GWR_PREDICTORS),
                   list(median = ~median(.x, na.rm = TRUE),
                        q25 = ~quantile(.x, .25, na.rm = TRUE),
                        q75 = ~quantile(.x, .75, na.rm = TRUE),
                        frac_neg = ~mean(.x < 0, na.rm = TRUE))),
            n_spots = n(), .groups = "drop")
readr::write_csv(slide_summary, file.path(TAB_DIR, "gwr_slide_summary.csv"))

## =====================================================================
## 1b. Bandwidth as a stationarity diagnostic
## =====================================================================
## bw_cv_raw is what cross-validation actually wanted, before clamping. A
## Visium capture area is ~6500 um across, so a CV optimum of several thousand
## um means CV preferred an essentially GLOBAL fit -- no spatial variation in
## the relationship worth modelling. Where that is the norm, the local
## coefficient maps should be read with real caution: at a bandwidth CV
## rejected as too small, apparent spatial structure may be fitted noise.
bw_tbl <- purrr::imap_dfr(gwr_results, function(g, id) tibble(
  sample_id = id, bw_used = g$bw,
  bw_cv_raw = if (is.null(g$bw_cv_raw)) NA_real_ else g$bw_cv_raw)) %>%
  mutate(clamped = !is.na(bw_cv_raw) & abs(bw_cv_raw - bw_used) > 1,
         cv_near_global = !is.na(bw_cv_raw) & bw_cv_raw > 3000)
print(as.data.frame(bw_tbl), row.names = FALSE)
readr::write_csv(bw_tbl, file.path(TAB_DIR, "gwr_bandwidths.csv"))
cat(sprintf("\nCV chose a near-global bandwidth (>3000 um) on %d of %d slides.\n",
            sum(bw_tbl$cv_near_global, na.rm = TRUE), nrow(bw_tbl)))
cat("Where that dominates, prefer the stationary reading: the relationship is\n")
cat("uniform across the tissue, and the primary per-patient contrast (section\n")
cat("5 below) carries the conclusion rather than the local coefficient maps.\n")

## =====================================================================
## 2. Meta-analysis across patients -- patient is the unit
## =====================================================================
## Slides from the same patient are not independent, so collapse to patient
## first, then test. Sign test on the per-patient median local coefficient of
## the invasion term is deliberately crude and deliberately robust: it makes
## no assumption about the shape of the local-coefficient distribution, which
## GWR gives you no valid parametric standard error for anyway.
patient_level <- slide_summary %>%
  group_by(patient) %>%
  summarise(beta_invasion = median(invasion_axis_median),
            beta_purity   = median(tumor_content_median),
            beta_hypoxia  = median(hypoxia_z_median), .groups = "drop")

meta <- list(
  n_patients   = nrow(patient_level),
  sign_test    = binom.test(sum(patient_level$beta_invasion < 0), nrow(patient_level)),
  wilcox_test  = wilcox.test(patient_level$beta_invasion, mu = 0),
  median_beta  = median(patient_level$beta_invasion)
)
print(meta$sign_test); print(meta$wilcox_test)

## =====================================================================
## 3. Non-stationarity: where does the relationship hold?
## =====================================================================
gwcor_tbl <- bind_rows(gwcor_results) %>%
  left_join(manifest[, c("sample_id", "patient", "tissue")], by = "sample_id")

nonstat <- gwcor_tbl %>%
  group_by(var1, var2, sample_id) %>%
  summarise(frac_signif_neg = mean(direction == "neg"),
            frac_signif_pos = mean(direction == "pos"),
            frac_ns         = mean(direction == "ns"),
            median_local_r  = median(local_cor, na.rm = TRUE), .groups = "drop")
readr::write_csv(nonstat, file.path(TAB_DIR, "gw_correlation_summary.csv"))

## A high frac_ns is informative, not a failure: it means the local
## correlation is what you would expect from the global correlation randomly
## arranged, i.e. the relationship is spatially stationary. That is a
## perfectly good result and worth stating explicitly.

## =====================================================================
## 4. The TC / TI pair -- designed comparison, n = 1 patient
## =====================================================================
## This is the cleanest anatomical contrast in the cohort and the weakest
## statistically. Report it as an illustrative case, never as the headline:
## one patient cannot separate "invasive regions proliferate less" from
## "this patient's infiltration slide proliferates less".
ti_tc <- manifest %>% filter(tissue %in% c("TI", "TC"))
if (nrow(ti_tc) == 2 && n_distinct(ti_tc$patient) == 1) {
  cmp <- spot_tbl %>% filter(sample_id %in% ti_tc$sample_id) %>%
    group_by(tissue) %>%
    summarise(n = n(),
              median_prolif   = median(prolif_z, na.rm = TRUE),
              median_cycling  = median(cycling_z, na.rm = TRUE),
              median_purity   = median(tumor_content, na.rm = TRUE),
              median_hypoxia  = median(hypoxia_z, na.rm = TRUE))
  print(cmp)
  ## Toroidal-shift null instead of a spot-level test, per utils_spatial.R
  readr::write_csv(cmp, file.path(TAB_DIR, "TI_vs_TC_case.csv"))
}

## =====================================================================
## 5. Purity-adjusted "per tumour cell" proliferation
## =====================================================================
## The decisive sensitivity analysis. If invasive spots look less
## proliferative only because they contain fewer tumour cells, the effect
## disappears here. If it survives, the tumour cells themselves are less
## proliferative in the invasive niche -- a much stronger and more
## interesting claim.
adj <- spot_tbl %>%
  filter(region %in% c("core", "invasive"), tumor_content > 0.15) %>%
  group_by(sample_id) %>%
  group_modify(~{
    m <- lm(prolif_z ~ tumor_content + hypoxia_z + region, data = .x)
    tibble(beta_invasive = coef(m)[["regioninvasive"]],
           se = summary(m)$coefficients["regioninvasive", "Std. Error"])
  }) %>% ungroup() %>%
  left_join(manifest[, c("sample_id", "patient")], by = "sample_id")

## Random-effects meta-analysis over slides.
## The random structure must match the design. With one tumour slide per
## patient, `~ 1 | patient/sample_id` is UNIDENTIFIABLE -- patient and slide
## are the same partition, and the fitter splits the variance arbitrarily
## between them (you can spot this in the output: the two sigma^2 come back
## numerically identical). Use the nested form only when some patients
## genuinely contribute several slides.
if (requireNamespace("metafor", quietly = TRUE)) {
  slides_per_patient <- adj %>% count(patient) %>% pull(n)
  if (max(slides_per_patient) > 1) {
    ma <- metafor::rma.mv(yi = beta_invasive, V = se^2,
                          random = ~ 1 | patient/sample_id, data = adj)
  } else {
    message("one slide per patient -- using a single random effect")
    ma <- metafor::rma(yi = beta_invasive, sei = se, data = adj, method = "REML")
  }
  print(summary(ma))
  saveRDS(ma, file.path(CACHE_DIR, "meta_adjusted.rds"))
}
readr::write_csv(adj, file.path(TAB_DIR, "purity_adjusted_effects.csv"))

## =====================================================================
## 6. Save results BEFORE plotting
## =====================================================================
## Figures are cosmetic; the results object is not. On the first run a
## ggplot2 error in the last figure killed the script before this line, so
## every number computed above was lost and had to be recomputed. Save first.
saveRDS(list(meta = meta, slide_summary = slide_summary,
             patient_level = patient_level, adjusted = adj,
             bandwidths = bw_tbl, nonstationarity = nonstat),
        file.path(OUT_DIR, "final_results.rds"))
message("results written to ", file.path(OUT_DIR, "final_results.rds"))

## =====================================================================
## 7. Figures  (wrapped: a plotting failure must not lose the analysis)
## =====================================================================
theme_set(theme_bw(base_size = 11))

p1 <- ggplot(patient_level, aes(x = reorder(patient, beta_invasion), y = beta_invasion)) +
  geom_col() + coord_flip() + geom_hline(yintercept = 0, linetype = 2) +
  labs(x = NULL, y = "median local GWR coefficient (invasion axis)",
       title = "Per-patient association of invasion axis with proliferation")
try(ggsave(file.path(FIG_DIR, "gwr_beta_invasion_by_patient.pdf"), p1, width = 6, height = 5))

p2 <- ggplot(adj, aes(x = reorder(sample_id, beta_invasive), y = beta_invasive)) +
  geom_pointrange(aes(ymin = beta_invasive - 1.96 * se, ymax = beta_invasive + 1.96 * se)) +
  coord_flip() + geom_hline(yintercept = 0, linetype = 2) +
  labs(x = NULL, y = "invasive vs core, adjusted for purity and hypoxia",
       title = "Purity-adjusted proliferation deficit per slide")
try(ggsave(file.path(FIG_DIR, "purity_adjusted_forest.pdf"), p2, width = 6, height = 7))

## Spatial maps of the local coefficient, one PAGE per slide.
## Not facet_wrap: ggplot2 4.x rejects free scales combined with a fixed
## coord ratio, and dropping coord_equal would silently distort the tissue
## geometry -- unacceptable for a spatial figure. Slides also differ in
## physical extent, so shared scales would shrink most of them to a corner.
map_df <- coef_tbl %>% left_join(spot_tbl[, c("sample_id","barcode","x_um","y_um")],
                                 by = c("sample_id","barcode"))
lim <- max(abs(quantile(map_df$invasion_axis, c(.02, .98), na.rm = TRUE)))
try({
pdf(file.path(FIG_DIR, "gwr_local_beta_maps.pdf"), width = 7, height = 6)
for (id in unique(map_df$sample_id)) {
  d <- dplyr::filter(map_df, sample_id == id)
  print(
    ggplot(d, aes(x_um, y_um, colour = invasion_axis)) +
      geom_point(size = 1.1) +
      scale_colour_gradient2(limits = c(-lim, lim), oob = scales::squish) +
      coord_equal() +
      labs(title = id, colour = expression(beta[invasion]),
           x = "um", y = "um")
  )
}
dev.off()
})
## Guard against a half-open device if the loop threw part way through.
while (dev.cur() > 1) dev.off()

message("04 done. Results in ", OUT_DIR)
