## =====================================================================
## 05_interpret.R -- read the result honestly
##
##   Rscript R/05_interpret.R
##
## Answers, in order:
##   (0) Did the CNV inference work at all? Everything else is void if not.
##   (1) How big is the RAW invasive-vs-core difference?
##   (2) How much of it survives adjustment for tumour content?
##   (3) Where does the huge between-slide heterogeneity come from?
##   (4) Is the relationship spatially stationary?
## =====================================================================

source("R/00_config.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })

spot_tbl <- readRDS(file.path(CACHE_DIR, "spot_tbl_final.rds"))
manifest <- readr::read_csv(file.path(TAB_DIR, "sample_manifest.csv"), show_col_types = FALSE)

## =====================================================================
## (0) THE GATE: is tumor_content measuring anything real?
## =====================================================================
## NOTE ON WHAT tumor_content IS. Two things constrain how it can be checked:
##
##  1. Cortex slides have NO score. They were the inferCNV REFERENCE, so their
##     residuals are centred at zero by construction. Comparing them to tumour
##     slides would be circular, not a control.
##  2. It is rescaled to [0,1] between each slide's own 2nd and 98th
##     percentile. So EVERY slide spans 0-1 and has a median near 0.5 whether
##     or not it contains tumour. Cross-slide comparison of the values is
##     meaningless; it is a WITHIN-SLIDE ORDINAL RANK of the +7/-10 composite.
##     That is fine for the analysis (every model is fitted within slide), but
##     it means "median = 0.51" tells you nothing on its own.
##
## So the check has to be: within each slide, does the CNV rank behave the way
## tumour content should? Two independent expectations:
##   (a) NEGATIVE correlation with brain parenchyma signal (neuronal + oligo).
##       Spots full of neurons and myelin contain fewer tumour cells.
##   (b) chr7 and chr10 should move in OPPOSITE directions (+7/-10 is the
##       defining IDH-wildtype GBM signature). If they correlate positively,
##       the inference is picking up a technical gradient, not copy number.
cat("=========== (0) CNV VALIDITY GATE ===========\n")
cat("Reminder: tumor_content is a within-slide rank, rescaled 0-1 per slide.\n")
cat("Its median is ~0.5 on every slide by construction -- not a result.\n\n")

gate <- spot_tbl %>%
  filter(tissue %in% c("T","TC","TI"), !is.na(tumor_content)) %>%
  group_by(sample_id) %>%
  summarise(
    n = n(),
    ## (a) purity should fall as parenchyma signal rises
    r_parenchyma = suppressWarnings(cor(tumor_content, invasion_axis,
                                        method = "spearman", use = "complete.obs")),
    ## (b) the +7/-10 signature: these should be ANTI-correlated
    r_chr7_chr10 = suppressWarnings(cor(chr7, chr10,
                                        method = "spearman", use = "complete.obs")),
    .groups = "drop") %>%
  mutate(a_ok = r_parenchyma < -0.1, b_ok = r_chr7_chr10 < 0) %>%
  arrange(r_parenchyma)
print(as.data.frame(gate %>% mutate(across(where(is.numeric), ~round(.x, 3)))),
      row.names = FALSE)

cat(sprintf("\n(a) purity anti-correlates with parenchyma on %d of %d slides\n",
            sum(gate$a_ok, na.rm = TRUE), nrow(gate)))
cat(sprintf("(b) chr7 and chr10 anti-correlate on %d of %d slides\n",
            sum(gate$b_ok, na.rm = TRUE), nrow(gate)))

if (mean(gate$a_ok, na.rm = TRUE) < 0.6) {
  cat("\n!! WARNING: on most slides the purity proxy does NOT track the\n")
  cat("!! expected loss of parenchyma signal. Every purity-adjusted number\n")
  cat("!! below is then uninterpretable. Run R/06_cortex_control.R for a\n")
  cat("!! true negative control before drawing any conclusion.\n")
} else {
  cat("\nBehaves as expected on most slides. This is supportive, NOT proof --\n")
  cat("check (a) shares input with invasion_axis. R/06_cortex_control.R is\n")
  cat("the independent test.\n")
}


## =====================================================================
## (1)+(2) Raw vs adjusted: how much is purity?
## =====================================================================
cat("\n=========== (1)(2) RAW vs PURITY-ADJUSTED ===========\n")
cat("region counts per slide:\n")
print(with(spot_tbl, table(sample_id, region)))

per_slide <- spot_tbl %>%
  filter(region %in% c("core","invasive")) %>%
  group_by(patient, sample_id, region) %>%
  summarise(prolif = median(prolif_z, na.rm = TRUE),
            purity = median(tumor_content, na.rm = TRUE),
            n = n(), .groups = "drop") %>%
  filter(n >= 50)

wide <- per_slide %>%
  select(patient, sample_id, region, prolif, purity) %>%
  pivot_wider(names_from = region, values_from = c(prolif, purity)) %>%
  filter(!is.na(prolif_core), !is.na(prolif_invasive)) %>%
  mutate(raw_delta = prolif_invasive - prolif_core,
         purity_delta = purity_invasive - purity_core)

cat(sprintf("\nslides with both regions: %d\n", nrow(wide)))
cat(sprintf("RAW median delta (invasive - core): %+.3f SD\n", median(wide$raw_delta)))
print(wilcox.test(wide$prolif_invasive, wide$prolif_core, paired = TRUE))

## How much of the raw gap does purity explain?
if (nrow(wide) >= 5) {
  m <- lm(raw_delta ~ purity_delta, data = wide)
  cat(sprintf("\nraw_delta ~ purity_delta:  slope %+.3f, R2 %.2f, p %.4f\n",
              coef(m)[2], summary(m)$r.squared,
              summary(m)$coefficients[2, 4]))
  cat(sprintf("intercept (raw gap at equal purity): %+.3f (p %.4f)\n",
              coef(m)[1], summary(m)$coefficients[1, 4]))
  cat("The INTERCEPT is the effect that is not explained by purity.\n")
}

adj <- readr::read_csv(file.path(TAB_DIR, "purity_adjusted_effects.csv"),
                       show_col_types = FALSE)
cat(sprintf("\nadjusted per-slide effects: %d negative / %d total, median %+.3f\n",
            sum(adj$beta_invasive < 0), nrow(adj), median(adj$beta_invasive)))

## =====================================================================
## (3) Heterogeneity: Q was enormous. Is there structure or just noise?
## =====================================================================
cat("\n=========== (3) HETEROGENEITY ===========\n")
adj2 <- adj %>% left_join(wide[, c("sample_id","purity_delta","raw_delta")],
                          by = "sample_id") %>% arrange(beta_invasive)
print(as.data.frame(adj2 %>% mutate(across(where(is.numeric), ~round(.x, 3)))),
      row.names = FALSE)

cat("\nA Q this large with a null pooled estimate usually means one of:\n")
cat("  (a) real biological variation -- some tumours DO show the effect,\n")
cat("      others do not, and averaging destroys it. Look for a split above.\n")
cat("  (b) the standard errors are too small because spots within a slide\n")
cat("      are not independent, so each slide looks falsely precise.\n")
cat("  (b) is the safer default assumption here. The per-slide se comes from\n")
cat("  an OLS fit over thousands of autocorrelated spots, which understates\n")
cat("  uncertainty badly -- which is exactly why the PRIMARY test is the\n")
cat("  patient-level rank test, not the inverse-variance meta-analysis.\n")

## =====================================================================
## (4) Stationarity
## =====================================================================
cat("\n=========== (4) STATIONARITY ===========\n")
nonstat <- readr::read_csv(file.path(TAB_DIR, "gw_correlation_summary.csv"),
                           show_col_types = FALSE)
print(nonstat %>%
        filter(var1 == "prolif_z", var2 == "invasion_axis") %>%
        mutate(across(where(is.numeric), ~round(.x, 3))) %>%
        as.data.frame(), row.names = FALSE)
cat("\nfrac_ns high = the local correlation is what you would get from the\n")
cat("global correlation randomly rearranged, i.e. spatially STATIONARY.\n")
