## =====================================================================
## 00_config.R -- paths, parameters, gene sets
## Reanalysis of Ravi et al., Cancer Cell 2022 (UKF Visium GBM cohort)
## Question: is proliferation lower in invasive spots than in tumour core?
## =====================================================================

## ---- paths ----------------------------------------------------------
## All scripts are run from the repository root. Every path can be overridden
## with an environment variable, so this file does not need editing per site.
PROJ_DIR  <- normalizePath(Sys.getenv("PROJ_DIR", getwd()), mustWork = FALSE)
DATA_DIR  <- Sys.getenv("DATA_DIR", file.path(PROJ_DIR, "data"))  # holds the #UKFxxx_Y_ST dirs

## Output lives under the project dir by default, but can be redirected
## (e.g. to a scratch file system):
##   export GBM_GWR_OUT=/path/to/scratch/ravi_gwr
OUT_DIR   <- Sys.getenv("GBM_GWR_OUT", file.path(PROJ_DIR, "results"))
CACHE_DIR <- file.path(OUT_DIR, "cache")
FIG_DIR   <- file.path(OUT_DIR, "figures")
TAB_DIR   <- file.path(OUT_DIR, "tables")
invisible(lapply(c(OUT_DIR, CACHE_DIR, FIG_DIR, TAB_DIR),
                 dir.create, recursive = TRUE, showWarnings = FALSE))

if (!dir.exists(DATA_DIR)) stop("DATA_DIR not found: ", DATA_DIR)
message("Data:   ", DATA_DIR)
message("Output: ", OUT_DIR)

## SIZE WARNING: cache/ will hold one SCTransformed Seurat object per slide
## plus the full inferCNV working directory. Reckon on 3-8 GB per slide, so
## 60-150 GB for the cohort. If disk quota is limited, point GBM_GWR_OUT at
## a scratch file system.

N_CORES <- max(1L, as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8")))

## ---- CNV route ------------------------------------------------------
##   "infercnv" -- inferCNV with your MATCHED CORTEX slides as reference.
##                 Same patient, same batch, same chemistry, so the reference
##                 absorbs technical variation a generic reference would leave
##                 behind and mistake for copy-number signal. The cohort has
##                 8 cortex slides covering 6 patients with paired T slides.
##   "spata2"   -- SPATA2's bundled healthy-brain reference. Uniform across
##                 all slides, including the patients with no cortex slide.
## Running both on 2-3 slides and comparing tumor_content shows how much the
## reference choice drives the purity estimates.
CNV_METHOD <- "infercnv"

## inferCNV gene-position file (e.g. hg38_gencode_v27.txt from the inferCNV
## resources at https://data.broadinstitute.org/Trinity/CTAT/cnv/).
GENE_ORDER_FILE <- Sys.getenv("GENE_ORDER_FILE",
                              file.path(PROJ_DIR, "ref", "hg38_gencode_v27.txt"))

## ---- excluded slides ------------------------------------------------
## Decided from R/00_qc_report.R, not from a threshold happening to fire.
## Excluding a slide explicitly is honest and reportable; letting an adaptive
## rule quietly rescue it into the analysis at 100 UMIs per spot is not.
##
##   UKF256_TC  median 99 UMI, 38 genes, 68% mitochondrial (90th pct 77%).
##              That is degraded or necrotic tissue / a failed library, not a
##              shallow one. No threshold choice makes these spots informative.
##   UKF265_T   median 49 UMI, 47 genes -- almost every UMI hits a distinct
##              gene, i.e. essentially no sequencing depth at all. Mito is
##              normal (2%), so the tissue was probably fine; the library was
##              not. Unusable either way.
##
## COST OF THESE EXCLUSIONS -- state this in any writeup:
##   * The TC/TI designed pair is gone. UKF256_TI survives (median 818 UMI,
##     73% of spots pass) but has no core counterpart, so it becomes just
##     another slide with transcriptionally defined regions.
##   * Patient UKF265 loses its tumour slide and drops out of the tumour
##     analysis; its cortex slide can still serve as CNV reference material.
##   * 16 tumour slides across 16 patients remain.
EXCLUDE_SAMPLES <- c("UKF256_TC_ST", "UKF265_T_ST")

## ---- QC thresholds --------------------------------------------------
## QC_MODE:
##   "absolute" -- the fixed cutoffs below, applied identically everywhere.
##                 Fine when slides have comparable depth; catastrophic when
##                 they do not (UKF256_TC lost 1850 of 1853 spots this way).
##   "adaptive" -- per-slide outlier detection on log counts and log genes
##                 (median - MAD_N * MAD), with the absolute values below
##                 demoted to hard floors. This keeps a shallow-but-real slide
##                 instead of deleting it, while still removing that slide's
##                 own worst spots. Run R/00_qc_report.R to see the
##                 distributions before choosing.
QC_MODE <- "adaptive"
MAD_N   <- 3

MIN_COUNTS   <- 500     # UMIs per spot   (absolute mode: cutoff; adaptive: floor)
MIN_FEATURES <- 250     # genes per spot  (adaptive floor is FLOOR_* below)
MAX_MT_PCT   <- 30      # mitochondrial fraction (necrotic / degraded spots)
## Note on mitochondrial content in brain tissue: a fixed 30% is wrong for
## cortex. Neurons are mitochondria-rich, and the cortex slides sit at 9-39%
## median mito while being otherwise healthy (UKF313_C: median 2369 UMI, 917
## genes, but 39% mito -- a fixed cutoff discarded 2529 of its 3517 spots).
## High mito in a TUMOUR slide suggests necrosis and should be filtered; high
## mito in CORTEX is largely neuronal biology and should not. The adaptive
## mito cutoff below is therefore max(MAX_MT_PCT, median + MAD_N*MAD): it can
## only ever relax the constant, never tighten it on an already-clean slide.

## Hard floors used in adaptive mode. Below these a spot carries too little
## information for a module score to mean anything, however shallow the slide.
FLOOR_COUNTS   <- 150
FLOOR_FEATURES <- 100

## Ravi et al. additionally called spots below the 10th UMI percentile with
## high necrosis likelihood as "necrosis". We drop the lowest UMI decile
## *within each slide* as a necrosis proxy, and test sensitivity to this.
DROP_LOW_UMI_DECILE <- TRUE

## Slides retaining fewer than this many spots after QC are skipped: a
## geographically weighted model needs a populated neighbourhood at every
## location, and a handful of scattered spots cannot provide one.
MIN_SPOTS_PER_SLIDE <- 200

## ---- normalisation --------------------------------------------------
## "sct"     -- SCTransform. Variance-stabilised residuals handle the ~20-fold
##              range in per-spot UMI well, but the vst fit fails on some
##              slides ("subscript out of bounds" inside get_model_pars),
##              typically when a slide has few spots or many near-empty genes.
## "lognorm" -- classic LogNormalize. Slower to break, and perfectly adequate
##              here because AddModuleScore already controls for expression
##              level via matched control gene bins, and every score is
##              z-scored within slide before it is used.
##
## IMPORTANT: do not end up with a mix. If any slide falls back, set this to
## "lognorm", delete the cache, and rerun all slides so every score is
## computed the same way.
NORM_METHOD <- "sct"        # "sct" or "lognorm"

## ---- spatial / GWR parameters --------------------------------------

## Visium geometry: 100 um centre-to-centre, 55 um spot diameter.
VISIUM_SPOT_PITCH_UM <- 100
BW_KERNEL   <- "bisquare"   # as in Ravi et al. (gwr.bisquare)
BW_ADAPTIVE <- FALSE        # non-adaptive: spot spacing is constant
BW_MIN_UM   <- 150          # ~1.5 spot rings; guards against degenerate CV optima
BW_MAX_UM   <- 800          # ~8 spot rings
N_PERM      <- 299          # Monte Carlo iterations, as in the paper
MC_ALPHA    <- 0.05         # two-sided; 2.5% in each tail of the ranked null

## ---- gene sets ------------------------------------------------------
## Primary readout: proliferation. Two independent definitions are scored so
## the conclusion does not hinge on one gene list.
GS <- list()

## (a) curated cycling metagene (Whitfield / Tirosh / Neftel overlap)
GS$PROLIFERATION <- c(
  "MKI67","TOP2A","CDK1","CCNB1","CCNB2","BIRC5","ZWINT","UBE2C","RRM2",
  "TYMS","PCNA","AURKA","AURKB","CENPF","ASPM","NUSAP1","TPX2","PLK1",
  "CDC20","KIF20A","HMGB2","TK1","MCM2","MCM7","GINS2","CDKN3","PTTG1"
)

## (b) parenchyma / neuronal signal -- the invasion axis.
## Infiltrating GBM spots retain neuronal and myelinated white-matter
## transcripts; cellular tumour spots do not.
GS$NEURONAL <- c(
  "SNAP25","SYT1","RBFOX3","NEFL","NEFM","NEFH","SYN1","STMN2","MAP2",
  "CAMK2A","GRIN1","GRIN2B","GABRA1","SLC17A7","NRGN","CALM1","THY1","UCHL1"
)
GS$OLIGO_WM <- c("MBP","PLP1","MOG","MAG","CNP","MOBP","CLDN11","TF","ERMN")

## (c) confounders that must be modelled, not ignored
GS$HYPOXIA_NECROSIS <- c(
  "VEGFA","ADM","NDRG1","CA9","SLC2A1","HILPDA","BNIP3","PGK1","LDHA",
  "ANGPTL4","EGLN3","P4HA1","DDIT3"
)
GS$INFLAMMATORY <- c(
  "CD68","AIF1","CD163","TYROBP","FCER1G","C1QA","C1QB","C1QC","ITGAM",
  "PTPRC","CCL3","CCL4","IL1B","TNF"
)
GS$REACTIVE_ASTRO <- c(
  "GFAP","AQP4","S100B","VIM","CD44","CHI3L1","SERPINA3","ID3","CLU","MT2A"
)

## Neftel-style states (abbreviated placeholders; 07_geneset_correlations.R
## replaces them with the full lists in gmt/neftel-states.tsv)
GS$MES_LIKE <- c("CHI3L1","ANXA1","ANXA2","CD44","VIM","LGALS1","LGALS3","CAV1","S100A11")
GS$AC_LIKE  <- c("GFAP","AQP4","ATP1A2","SPARCL1","MLC1","CLU","GJA1","HEPN1")
GS$OPC_LIKE <- c("PDGFRA","OLIG1","OLIG2","CSPG4","DLL3","SOX8","BCAN","APOD")
GS$NPC_LIKE <- c("DCX","SOX11","STMN2","CD24","TUBB3","NREP","DLL3","SOX4")

## ---- GWR cost controls ----------------------------------------------
## Measured on this cohort (~2500-3500 spots/slide), not guessed:
##   gwr.basic          -- SECONDS
##   bw.gwr (CV)        -- seconds to a minute
##   gwr.mixed          -- HOURS per slide. This is the real bottleneck. Its
##                         default diagnostic=TRUE runs a leave-one-out loop
##                         that refits the model at every location, so cost is
##                         roughly O(n^2) in an already expensive fit.
##   montecarlo.gwr     -- nsims full GWR refits; also hours at nsims=99
##
## Both heavy options are therefore OFF by default. What you lose:
##   gwr.mixed splits predictors into stationary (tumor_content) and local
##   (the rest). gwr.basic already gives per-location coefficients for all of
##   them -- the mixed model refines the decomposition, it does not supply the
##   answer. And with CV selecting near-global bandwidths on these slides, a
##   stationary/non-stationary split is a distinction the data barely supports.
## Enable either for a few representative slides only, not the whole cohort.
RUN_GWR_MIXED      <- FALSE
RUN_GWR_MONTECARLO <- FALSE
N_MC_GWR           <- 49     # only used when RUN_GWR_MONTECARLO is TRUE
GWR_MIXED_DIAGNOSTIC <- FALSE  # TRUE restores the slow leave-one-out diagnostics


## Cap spots per slide for the GW-correlation permutation test. The weight
## matrix is n x n, so cost grows quadratically; above ~4000 spots take a
## spatially systematic subsample (every k-th spot on the array) rather than
## a random one, so the lattice geometry is preserved.
MAX_SPOTS_GWCOR <- 4000


## Response and predictors used in the geographically weighted regression.
## NOTE the ordering: tumour_content enters FIRST because purity is the
## dominant confounder of any bulk-spot proliferation comparison.
GWR_RESPONSE   <- "prolif_z"
GWR_PREDICTORS <- c("tumor_content", "invasion_axis", "hypoxia_z")

## Discrete region labels, used only for the descriptive / per-slide summary.
## Assignment rules are in 03_spatial_models.R and are deliberately explicit.
CORE_TUMOR_MIN      <- 0.60   # tumour content above this = core/bulk
INFILTR_TUMOR_RANGE <- c(0.10, 0.55)
INFILTR_NEURONAL_Q  <- 0.60   # neuronal score above this within-slide quantile

SEED <- 42
set.seed(SEED)
