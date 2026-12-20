## =====================================================================
## utils_spatial.R -- geometry + geographically weighted machinery
## =====================================================================
suppressPackageStartupMessages({
  library(dplyr); library(jsonlite)
})

## ---------------------------------------------------------------------
## 1. Physical coordinates in micrometres
## ---------------------------------------------------------------------
## Pixel coordinates are not comparable between slides (different objective /
## scan resolution), so every bandwidth in pixels means something different per
## sample. Convert to um first. Two routes, in order of preference:
##   (a) array_row / array_col -> exact hexagonal lattice, 100 um pitch
##   (b) pxl coords x (55 um / spot_diameter_fullres) from scalefactors_json
## ---------------------------------------------------------------------
coords_um_from_array <- function(array_row, array_col) {
  ## Within a row, neighbouring spots differ by 2 in array_col -> 50 um per unit.
  ## Consecutive rows are offset; vertical pitch = 100 * sin(60 deg) = 86.6 um.
  data.frame(
    x_um = array_col * (VISIUM_SPOT_PITCH_UM / 2),
    y_um = array_row * (VISIUM_SPOT_PITCH_UM * sqrt(3) / 2)
  )
}

coords_um_from_pixels <- function(pxl_row, pxl_col, scalefactors_path) {
  sf_json <- jsonlite::fromJSON(scalefactors_path)
  um_per_px <- 55 / sf_json$spot_diameter_fullres   # spot diameter is 55 um
  data.frame(x_um = pxl_col * um_per_px, y_um = pxl_row * um_per_px)
}

## Sanity check: median nearest-neighbour distance should be ~100 um.
check_lattice <- function(coords, tol = 15) {
  d <- as.matrix(dist(coords[sample(nrow(coords), min(500, nrow(coords))), ]))
  diag(d) <- Inf
  nn <- median(apply(d, 1, min))
  if (abs(nn - VISIUM_SPOT_PITCH_UM) > tol)
    warning(sprintf("median NN distance = %.1f um, expected ~%d um",
                    nn, VISIUM_SPOT_PITCH_UM))
  nn
}

## ---------------------------------------------------------------------
## 2. Geographically weighted correlation with Monte Carlo testing
##    (Ravi et al. "model 1")
## ---------------------------------------------------------------------
## Implementation note: the weight matrix depends only on the coordinates,
## which the permutation holds fixed. So build W once and express the local
## weighted correlation as a single matrix product. 299 permutations on a
## 3000-spot slide then take seconds instead of hours.
## ---------------------------------------------------------------------

gw_weights <- function(coords, bw, kernel = c("bisquare", "gaussian")) {
  kernel <- match.arg(kernel)
  d <- as.matrix(dist(as.matrix(coords)))
  if (kernel == "bisquare") {
    W <- (1 - (d / bw)^2)^2
    W[d > bw] <- 0
  } else {
    W <- exp(-(d^2) / (bw^2))
  }
  W
}

## Local weighted Pearson correlation at every location, vectorised.
gw_local_cor <- function(W, x, y, rowsums = NULL) {
  s <- if (is.null(rowsums)) rowSums(W) else rowsums
  M <- W %*% cbind(x, y, x * y, x^2, y^2)
  mx <- M[, 1] / s; my <- M[, 2] / s
  cxy <- M[, 3] / s - mx * my
  vx  <- pmax(M[, 4] / s - mx^2, 0)
  vy  <- pmax(M[, 5] / s - my^2, 0)
  out <- cxy / sqrt(vx * vy)
  out[!is.finite(out)] <- NA_real_
  as.numeric(out)
}

## Monte Carlo test for non-stationarity, following the paper's five steps.
## The permutation shuffles spot *labels* while keeping coordinates fixed, and
## permutes x and y with the SAME index -- this preserves the global
## correlation and destroys only its spatial arrangement, which is the null
## the paper describes.
gw_cor_montecarlo <- function(coords, x, y, bw,
                              kernel = BW_KERNEL, n_perm = N_PERM,
                              use_rank = TRUE, seed = SEED) {
  stopifnot(length(x) == length(y), nrow(coords) == length(x))
  if (use_rank) { x <- rank(x); y <- rank(y) }   # local Spearman
  W <- gw_weights(coords, bw, kernel)
  s <- rowSums(W)
  obs <- gw_local_cor(W, x, y, rowsums = s)

  set.seed(seed)
  n <- length(x)
  ge <- le <- integer(n)
  for (p in seq_len(n_perm)) {
    idx <- sample.int(n)
    sim <- gw_local_cor(W, x[idx], y[idx], rowsums = s)
    ge <- ge + (sim >= obs)
    le <- le + (sim <= obs)
  }
  p_greater <- (ge + 1) / (n_perm + 1)
  p_less    <- (le + 1) / (n_perm + 1)
  p_two     <- pmin(2 * pmin(p_greater, p_less), 1)

  data.frame(
    local_cor  = obs,
    p_greater  = p_greater,
    p_less     = p_less,
    p_two      = p_two,
    signif     = p_two < MC_ALPHA,
    direction  = ifelse(p_two >= MC_ALPHA, "ns",
                        ifelse(obs > 0, "pos", "neg"))
  )
}

## ---------------------------------------------------------------------
## 3. Bandwidth selection
## ---------------------------------------------------------------------
## Ravi et al. used spgwr::gwr.sel (CV) with a non-adaptive bisquare kernel.
## GWmodel::bw.gwr is the maintained equivalent and is much faster. CV
## occasionally runs away to a bandwidth covering the whole slide (which makes
## GWR collapse to OLS) or shrinks below the spot pitch, so clamp it.
select_bandwidth <- function(formula, spdf, kernel = BW_KERNEL) {
  bw <- try(GWmodel::bw.gwr(formula, data = spdf, approach = "CV",
                            kernel = kernel, adaptive = BW_ADAPTIVE),
            silent = TRUE)
  if (inherits(bw, "try-error") || !is.finite(bw)) {
    warning("bw.gwr failed; falling back to 300 um")
    bw <- 300
  }
  clamped <- min(max(bw, BW_MIN_UM), BW_MAX_UM)
  if (!isTRUE(all.equal(clamped, bw)))
    message(sprintf("  CV bandwidth %.0f um clamped to %.0f um", bw, clamped))
  ## Keep the UNCLAMPED value. It is a stationarity diagnostic in its own
  ## right: a CV optimum spanning most of the 6.5 mm capture area means cross
  ## -validation preferred an essentially global fit, i.e. it found no spatial
  ## variation in the relationship worth modelling. Report the distribution of
  ## these across slides alongside the local coefficients.
  attr(clamped, "bw_cv_raw") <- as.numeric(bw)
  clamped
}

## ---------------------------------------------------------------------
## 4. Sample name parsing
## ---------------------------------------------------------------------
parse_sample_id <- function(folder) {
  nm <- basename(folder)
  m <- regmatches(nm, regexec("^#?UKF(\\d+)_([A-Za-z]+)_ST$", nm))[[1]]
  if (length(m) == 0) return(NULL)
  list(sample_id = sub("^#", "", nm),
       patient   = paste0("UKF", m[2]),
       tissue    = toupper(m[3]))
}

## Toroidal-shift null for the global within-slide tests.
## Spot-wise permutation destroys autocorrelation and is therefore strongly
## anti-conservative: with ~3000 autocorrelated spots essentially everything
## reaches p < 1e-10. Shifting the whole value field across the array with
## wrap-around preserves the autocorrelation structure while breaking the
## alignment between the two variables, which is the honest null here.
torus_shift_null <- function(value, array_row, array_col, n_perm = N_PERM,
                             stat_fun, seed = SEED) {
  set.seed(seed)
  key <- paste(array_row, array_col, sep = "_")
  rr <- range(array_row); cc <- range(array_col)
  nr <- diff(rr) + 1; nc <- diff(cc) + 1
  lookup <- setNames(value, key)
  out <- numeric(n_perm)
  for (p in seq_len(n_perm)) {
    dr <- sample.int(nr, 1) - 1
    dc <- 2 * (sample.int(floor(nc / 2), 1) - 1)   # keep hex parity intact
    r2 <- rr[1] + ((array_row - rr[1] + dr) %% nr)
    c2 <- cc[1] + ((array_col - cc[1] + dc) %% nc)
    shifted <- lookup[paste(r2, c2, sep = "_")]
    out[p] <- stat_fun(as.numeric(shifted))
  }
  out
}
