#!/usr/bin/env Rscript
# =============================================================================
# 08_correlation_heatmaps.R
#
# Clustered heatmaps and Ravi-style dot matrices of the cohort correlation
# matrices written by 07_geneset_correlations.R.
#
# Design decisions that matter for interpretation:
#
#  1. ONE ordering, shared across panels. Clustering raw and adjusted
#     separately gives two differently-ordered pictures that cannot be compared
#     by eye. The dendrogram is computed once (on the adjusted matrix by
#     default) and applied to all panels, so a block that fades between panels
#     is visibly the same block. Self-clustered versions go to separate files.
#
#  2. Shared-gene pairs are DRAWN, and MARKED. Their correlation is partly
#     arithmetic - the compositional null does not correct gene overlap - but
#     hiding them loses information about how the matrix is structured. They
#     are plotted on the same scale and carry an overlap glyph.
#
#  3. Colour limits ignore the overlap pairs by default (LIM_MODE=informative)
#     and those pairs saturate. With effect sizes of 0.01-0.15 after the null,
#     letting a 0.9 overlap pair set the scale would render every real result
#     as the same shade of white. LIM_MODE=full uses all values instead.
#
#  4. The delta panel carries the significance marks, because delta_r (not raw,
#     not adjusted) is the reportable quantity.
#
# Outputs (FIG_DIR):
#   08_heatmap_{raw,adj,delta}.pdf         base R, dendrograms on both margins
#   08_heatmap_{raw,adj,delta}_tiles.pdf   ggplot tiles, marked + starred
#   08_heatmap_panel.pdf                   tiles, all matrices side by side
#   08_heatmap_selfclust_{raw,delta}.pdf   independently clustered
#   08_dotplot_{raw,adj,delta}.pdf         dot matrix, area = |r|, fill = r
#   08_dotplot_panel.pdf                   dot matrices side by side
# Tables (TAB_DIR):
#   08_cluster_order.tsv                   leaf order and cluster assignment
#
# Env:
#   ADJ_MODE      which 07 run to plot (both | purity | depth | none)
#   ORDER_ON      matrix supplying the shared dendrogram (adj | raw | delta)
#   JACCARD_MARK  flag pairs above this gene overlap (default 0.1)
#   OVERLAP_GLYPH symbol drawn on flagged pairs (default "#")
#   LIM_MODE      informative | full
#   SIZE_BY       cor (area ~ |r|) | sig (area ~ -log10 p_BH)
#   TRIANGLE      lower | full
#   K_CLUSTERS    cut the dendrogram into k groups for the order table (0 = off)
#   FULL          1 = rebuild matrices over ALL sets from 07_meta.tsv
# =============================================================================

suppressPackageStartupMessages({ library(ggplot2); library(scales) })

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
mk(FIG_DIR); mk(TAB_DIR)

ADJ_MODE      <- Sys.getenv("ADJ_MODE", "both")
ORDER_ON      <- Sys.getenv("ORDER_ON", "adj")
# JACCARD_MASK kept as an accepted alias so older wrapper scripts still work.
JACCARD_MARK  <- as.numeric(Sys.getenv("JACCARD_MARK",
                     Sys.getenv("JACCARD_MASK", "0.1")))
OVERLAP_GLYPH <- Sys.getenv("OVERLAP_GLYPH", "#")
# Overlap pairs are drawn (not greyed), so by default the colour scale must
# cover them - otherwise a dot at r = 0.9 and one at r = 0.6 render as the same
# saturated red while their SIZES differ visibly, and the two legends contradict
# each other. "informative" keeps the old behaviour and squishes; it makes the
# small effects easier to see at the cost of that inconsistency.
LIM_MODE      <- Sys.getenv("LIM_MODE", "full")
SIZE_BY       <- Sys.getenv("SIZE_BY", "cor")
TRIANGLE      <- Sys.getenv("TRIANGLE", "lower")
K_CLUSTERS    <- as.integer(Sys.getenv("K_CLUSTERS", "0"))
FULL          <- Sys.getenv("FULL", "0") == "1"
# Which estimands to draw. The paper reports a SPATIALLY WEIGHTED correlation -
# computed inside one bandwidth and summarised - not a global one across the
# whole slide, and local correlations are systematically larger because the
# spatial weighting averages out independent measurement noise in both scores.
#   raw      global Spearman on unadjusted scores      (what we had)
#   adj      global Spearman on GWR residuals
#   delta    adj minus compositional null              (reportable)
#   local    spatially weighted, unadjusted            (comparable to the paper)
#   localadj spatially weighted, adjusted
#   disatt   raw, disattenuated for split-half reliability
MATRICES      <- strsplit(Sys.getenv("MATRICES", "raw,adj,delta"), ",")[[1]]
# Which gene sets appear. By default the primary set list from 07; SETS gives an
# explicit whitelist, ADD_SETS appends (e.g. Hallmark controls that 07 scored
# but left out of the primary matrix), DROP_SETS removes. All are resolved
# against 07_meta.tsv, so any set 07 scored can be drawn without rerunning it.
csv_env <- function(k) {
  v <- trimws(strsplit(Sys.getenv(k, ""), ",")[[1]])
  v[nzchar(v)]
}
SETS      <- csv_env("SETS")
ADD_SETS  <- csv_env("ADD_SETS")
DROP_SETS <- csv_env("DROP_SETS")
# Focus rows for the ranked strip plots: a few sets shown against every other
# set, columns sorted by correlation. Answers "what does X track?" directly,
# which a square matrix makes you hunt for.
FOCUS_SETS <- csv_env("FOCUS_SETS")
if (!length(FOCUS_SETS)) FOCUS_SETS <- c("BIOCARTA_INTEGRIN_PATHWAY", "PROLIFERATION")
# Focus strips span a much narrower range than the full matrix, so the shared
# scale renders them as a row of near-white dots. "own" rescales each strip to
# its own extremes; "shared" reuses the matrix scale for direct comparability.
FOCUS_LIM <- Sys.getenv("FOCUS_LIM", "own")
stopifnot(FOCUS_LIM %in% c("own", "shared"))
SHOW_DIAGONAL <- Sys.getenv("SHOW_DIAGONAL", "0") == "1"
stopifnot(SIZE_BY %in% c("cor", "sig"), TRIANGLE %in% c("lower", "full"),
          LIM_MODE %in% c("informative", "full"))
sfx <- if (ADJ_MODE == "both") "" else paste0("_", ADJ_MODE)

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


# ---- load -------------------------------------------------------------------
tabp <- function(f) file.path(TAB_DIR, sub("\\.tsv$", paste0(sfx, ".tsv"), f))

meta_path <- tabp("07_meta.tsv")
if (!file.exists(meta_path)) stop("run 07 first - missing ", meta_path)
meta <- read.delim(meta_path, stringsAsFactors = FALSE)

read_matrix <- function(f) {
  p <- tabp(f)
  if (!file.exists(p)) return(NULL)
  d <- read.delim(p, check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(d[, -1, drop = FALSE]); rownames(m) <- d[[1]]
  colnames(m) <- colnames(d)[-1]
  m
}

build_full <- function(col) {
  sets <- sort(unique(c(meta$set_a, meta$set_b)))
  m <- matrix(NA_real_, length(sets), length(sets), dimnames = list(sets, sets))
  diag(m) <- 1
  for (k in seq_len(nrow(meta))) {
    m[meta$set_a[k], meta$set_b[k]] <- meta[[col]][k]
    m[meta$set_b[k], meta$set_a[k]] <- meta[[col]][k]
  }
  m
}

META_COL <- c(raw = "mean_r_raw", adj = "mean_r_adj", delta = "delta_r",
              smooth = "mean_smooth_raw", smoothadj = "mean_smooth_adj",
              local = "mean_local_raw", localadj = "mean_local_adj",
              disatt = "mean_r_raw_disatt")
FILE_FOR <- c(raw = "07_cor_matrix_raw.tsv", adj = "07_cor_matrix_adj.tsv",
              delta = "07_cor_matrix_delta.tsv")

get_matrix <- function(nm) {
  if (!FULL && nm %in% names(FILE_FOR)) {
    m <- read_matrix(FILE_FOR[[nm]])
    if (!is.null(m)) return(m)
  }
  col <- META_COL[[nm]]
  if (is.na(col) || !col %in% colnames(meta)) {
    msg("skipping '", nm, "': column ", col, " not in 07_meta.tsv (rerun 07)")
    return(NULL)
  }
  build_full(col)
}

msg("requested matrices: ", paste(MATRICES, collapse = ", "))
M <- setNames(lapply(MATRICES, get_matrix), MATRICES)
M <- M[!vapply(M, is.null, logical(1))]
if (!length(M)) stop("no correlation matrices could be built")

# ---- set selection ----------------------------------------------------------
scored_sets <- sort(unique(c(meta$set_a, meta$set_b)))
want <- if (length(SETS)) SETS else rownames(M[[1]])
want <- unique(c(want, ADD_SETS))
want <- setdiff(want, DROP_SETS)
missing <- setdiff(want, scored_sets)
if (length(missing))
  msg("NOT AVAILABLE (not in 07_meta.tsv - rerun 07): ",
      paste(missing, collapse = ", "))
want <- intersect(want, scored_sets)
if (length(want) < 2) stop("fewer than 2 usable sets after selection")

# Any set outside the primary matrix has to come from meta, so rebuild every
# panel the same way rather than mixing file-derived and meta-derived matrices.
if (!setequal(want, rownames(M[[1]]))) {
  M <- setNames(lapply(MATRICES, function(nm) {
    col <- META_COL[[nm]]
    if (is.na(col) || !col %in% colnames(meta)) return(NULL)
    m <- build_full(col)
    m[want, want, drop = FALSE]
  }), MATRICES)
  M <- M[!vapply(M, is.null, logical(1))]
}
msg("drawing ", nrow(M[[1]]), " sets: ", paste(rownames(M[[1]]), collapse = ", "))
if (!setequal(names(M), MATRICES))
  msg("NOT DRAWN: ", paste(setdiff(MATRICES, names(M)), collapse = ", "),
      " - rerun 07 to generate the missing columns")
if (!length(M)) stop("no correlation matrices found in ", TAB_DIR)
msg(length(M), " matrices, ", nrow(M[[1]]), " sets", if (FULL) " (FULL)" else "")

# ---- companion matrices -----------------------------------------------------
lookup <- function(col) {
  sets <- rownames(M[[1]])
  m <- matrix(NA_real_, length(sets), length(sets), dimnames = list(sets, sets))
  if (!col %in% colnames(meta)) return(m)
  for (k in seq_len(nrow(meta))) {
    a <- meta$set_a[k]; b <- meta$set_b[k]
    if (a %in% sets && b %in% sets) { m[a, b] <- meta[[col]][k]; m[b, a] <- m[a, b] }
  }
  m
}
# Each panel gets the test that belongs to it: raw and adjusted are tested
# against zero across patients, delta against the compositional null. Using one
# p-value for all three would mark the raw panel with a test of a different
# quantity.
PVAL_FOR <- c(raw = "p_raw_bh", adj = "p_adj_bh", delta = "p_vs_null_bh",
              smooth = "p_raw_bh", smoothadj = "p_adj_bh",
              local = "p_raw_bh", localadj = "p_adj_bh", disatt = "p_raw_bh")

JAC  <- lookup("jaccard")
OVLC <- lookup("overlap_coef")
PB <- setNames(lapply(names(META_COL), function(nm) {
  col <- PVAL_FOR[[nm]]
  if (is.na(col) || !col %in% colnames(meta)) NULL else lookup(col)
}), names(META_COL))
have_p <- names(PB)[!vapply(PB, is.null, logical(1))]
msg("significance marks available for: ",
    if (length(have_p)) paste(have_p, collapse = ", ") else "(none - rerun 07)")
PBH  <- lookup("p_vs_null_bh")
CONC <- lookup("mean_local_concordance")

# Flag on EITHER measure. Jaccard misses the asymmetric case - a 27-gene set
# mostly contained inside a 200-gene one scores low on Jaccard while their
# correlation is largely arithmetic - which the overlap coefficient catches.
OVERLAP_COEF_MARK <- as.numeric(Sys.getenv("OVERLAP_COEF_MARK", "0.25"))
overlap <- (!is.na(JAC) & JAC > JACCARD_MARK) |
           (!is.na(OVLC) & OVLC > OVERLAP_COEF_MARK)
diag(overlap) <- FALSE
msg(sum(overlap) / 2, " pair(s) flagged (Jaccard > ", JACCARD_MARK,
    " or overlap coefficient > ", OVERLAP_COEF_MARK,
    "), drawn and marked '", OVERLAP_GLYPH, "'")

stars <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***",
                     ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", ""))))

# ---- ordering ---------------------------------------------------------------
# Distance on 1 - r, so anticorrelated sets sit far apart rather than being
# folded together by an absolute value.
cor_hclust <- function(m) {
  d <- as.dist(1 - m)
  d[!is.finite(d)] <- max(d[is.finite(d)], na.rm = TRUE)
  hclust(d, method = "ward.D2")
}
base_for_order <- if (ORDER_ON %in% names(M)) ORDER_ON else names(M)[1]
hc <- cor_hclust(M[[base_for_order]])
sets_ord <- rownames(M[[base_for_order]])[hc$order]
msg("shared ordering from the '", base_for_order, "' matrix")

ord_tbl <- data.frame(position = seq_along(sets_ord), set = sets_ord,
                      stringsAsFactors = FALSE)
if (K_CLUSTERS > 1) ord_tbl$cluster <- cutree(hc, k = K_CLUSTERS)[sets_ord]
write.table(ord_tbl, tabp("08_cluster_order.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# Save plot inputs BEFORE plotting: a ggplot error must not cost the ordering.
saveRDS(list(M = M, JAC = JAC, PBH = PBH, CONC = CONC, hc = hc,
             sets_ord = sets_ord, overlap = overlap),
        file.path(CACHE_ROOT, paste0("08_heatmap_input", sfx, ".rds")))

# ---- palette and limits -----------------------------------------------------
off_diag <- function(m) { x <- m; diag(x) <- NA; x }
all_vals <- unlist(lapply(M, off_diag))
sel_vals <- unlist(lapply(M, function(m) {
  x <- off_diag(m)
  if (LIM_MODE == "informative") x[!overlap] else x
}))
lim <- max(abs(sel_vals[is.finite(sel_vals)]), na.rm = TRUE)
lim <- min(1, ceiling(lim * 20) / 20)
n_squish <- sum(abs(all_vals) > lim, na.rm = TRUE) / 2
msg("scale limits +/-", lim, " (LIM_MODE=", LIM_MODE, ")")
if (n_squish > 0)
  msg("NOTE: ", n_squish, " pair(s) exceed the limits and are clipped in BOTH ",
      "colour and dot size - their magnitude is not readable from the figure")

# Size and colour must use the SAME limit and the SAME breaks, or a legend
# showing |r| up to 0.8 sits next to a colour bar topping out at 0.4 and the
# two describe different things.
# Panels grow with the set count, otherwise labels collide once Hallmark and
# the extra proliferation sets are added.
n_sets <- nrow(M[[1]])
fig_w <- max(9, 3 + 0.42 * n_sets)
fig_h <- max(8, 2.5 + 0.42 * n_sets)

brk <- pretty(c(0, lim), n = 4)
brk <- brk[brk > 0 & brk <= lim]
pal <- colorRampPalette(c("#2166AC", "#67A9CF", "#D1E5F0", "#F7F7F7",
                          "#FDDBC7", "#EF8A62", "#B2182B"))(101)

titles <- c(raw = "Global, unadjusted (mean r across patients)",
            adj = "Global, purity- and depth-adjusted",
            delta = "Adjusted minus compositional null (reportable)",
            smooth = "Spatially smoothed, unadjusted (paper-comparable)",
            smoothadj = "Spatially smoothed, adjusted",
            local = "Geographically weighted local correlation, unadjusted",
            localadj = "Spatially weighted, adjusted",
            disatt = "Unadjusted, disattenuated for score reliability")
ovl_note <- sprintf("'%s' = shared genes (Jaccard > %.2f or overlap coef > %.2f); correlation partly arithmetic",
                    OVERLAP_GLYPH, JACCARD_MARK, OVERLAP_COEF_MARK)

# ---- base R heatmaps with dendrograms --------------------------------------
dend <- as.dendrogram(hc)
for (nm in names(M)) {
  f <- file.path(FIG_DIR, paste0("08_heatmap_", nm, sfx, ".pdf"))
  pdf(f, width = 9, height = 8)
  heatmap(M[[nm]][sets_ord, sets_ord], Rowv = dend, Colv = dend,
          scale = "none", col = pal, zlim = c(-lim, lim), symm = TRUE,
          margins = c(14, 14), cexRow = 0.8, cexCol = 0.8,
          main = paste0(titles[[nm]], "  [", ADJ_MODE, "]"))
  dev.off()
  msg("wrote ", basename(f))
}
for (nm in intersect(c("raw", "delta", "local"), names(M))) {
  h <- cor_hclust(M[[nm]]); s <- rownames(M[[nm]])[h$order]
  pdf(file.path(FIG_DIR, paste0("08_heatmap_selfclust_", nm, sfx, ".pdf")),
      width = 9, height = 8)
  heatmap(M[[nm]][s, s], Rowv = as.dendrogram(h), Colv = as.dendrogram(h),
          scale = "none", col = pal, zlim = c(-lim, lim), symm = TRUE,
          margins = c(14, 14), cexRow = 0.8, cexCol = 0.8,
          main = paste0(titles[[nm]], " - self-clustered"))
  dev.off()
}

# ---- long form --------------------------------------------------------------
to_long <- function(m, nm) {
  d <- expand.grid(row = sets_ord, col = sets_ord, stringsAsFactors = FALSE)
  idx <- cbind(d$row, d$col)
  pm <- if (!is.null(PB[[nm]])) PB[[nm]] else PBH
  d$value   <- m[idx]
  d$jaccard <- JAC[idx]
  d$p       <- pm[idx]
  d$star    <- stars(d$p)
  d$overlap <- overlap[idx]
  d$panel   <- nm
  d$row <- factor(d$row, levels = sets_ord)
  d$col <- factor(d$col, levels = rev(sets_ord))
  d
}

# ---- tile heatmaps ----------------------------------------------------------
# oob = squish so an overlap pair beyond the informative limits saturates at the
# extreme colour rather than dropping out as NA.
tile_plot <- function(d, title, show_stars) {
  d <- d[is.finite(d$value), ]
  p <- ggplot(d, aes(row, col)) +
    geom_tile(aes(fill = value), colour = "white", linewidth = 0.2) +
    scale_fill_gradientn(colours = pal, limits = c(-lim, lim), name = "r",
                         breaks = sort(c(-brk, 0, brk)),
                         oob = scales::squish, na.value = "grey92") +
    coord_fixed() +
    labs(title = title, subtitle = ovl_note) +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.title = element_blank(), panel.grid = element_blank(),
          plot.title = element_text(face = "bold"))
  if (show_stars && any(nzchar(d$star)))
    p <- p + geom_text(data = d[nzchar(d$star) & !d$overlap, ],
                       aes(label = star), size = 2.4, vjust = 0.75)
  if (any(d$overlap))
    p <- p + geom_text(data = d[d$overlap, ], label = OVERLAP_GLYPH,
                       size = 2.6, colour = "grey15", fontface = "bold")
  p
}
for (nm in names(M)) {
  p <- tile_plot(to_long(M[[nm]], nm),
                 paste0(titles[[nm]], "  [", ADJ_MODE, "]"), TRUE)
  ggsave(file.path(FIG_DIR, paste0("08_heatmap_", nm, sfx, "_tiles.pdf")),
         p, width = fig_w, height = fig_h, limitsize = FALSE)
  msg("wrote 08_heatmap_", nm, sfx, "_tiles.pdf")
}

# ---- dot matrices -----------------------------------------------------------
# Dot AREA encodes |r|, dot FILL encodes signed r. Size cannot carry a sign,
# which is why magnitude and direction are split across the two channels.
# The diagonal is dropped: r = 1 would set the size scale and reduce every real
# correlation to a speck.
dot_data <- function(m, nm) {
  d <- to_long(m, nm)
  if (!SHOW_DIAGONAL) d <- d[as.character(d$row) != as.character(d$col), ]
  if (TRIANGLE == "lower") {
    ri <- match(as.character(d$row), sets_ord)
    ci <- match(as.character(d$col), sets_ord)
    d <- d[ri < ci, ]
  }
  d$size_val <- if (SIZE_BY == "cor") abs(d$value) else
    pmin(-log10(pmax(d$p, 1e-12)), 12)
  d$sig <- !is.na(d$p) & d$p < 0.05
  d[is.finite(d$value) & is.finite(d$size_val), ]
}
size_lab <- if (SIZE_BY == "cor") "|r|" else expression(-log[10](p[BH]))

dot_plot <- function(d, title, ring_sig = TRUE) {
  p <- ggplot(d, aes(row, col)) +
    geom_point(aes(size = size_val, fill = value,
                   colour = if (ring_sig) sig else FALSE),
               shape = 21, stroke = 0.5) +
    scale_fill_gradientn(colours = pal, limits = c(-lim, lim), name = "r",
                         breaks = sort(c(-brk, 0, brk)),
                         oob = scales::squish) +
    scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey60"),
                        guide = if (ring_sig) guide_legend(title = "p < 0.05") else "none") +
    scale_size_area(name = size_lab, max_size = 7,
                    limits = if (SIZE_BY == "cor") c(0, lim) else NULL,
                    breaks = if (SIZE_BY == "cor") brk else waiver(),
                    oob = scales::squish) +
    coord_fixed() +
    labs(title = title,
         subtitle = paste0("area = ",
           if (SIZE_BY == "cor") "|r|" else "-log10(p_BH)",
           ", fill = signed r; ", ovl_note)) +
    theme_minimal(base_size = 9) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          axis.title = element_blank(),
          panel.grid.major = element_line(colour = "grey94", linewidth = 0.3),
          plot.title = element_text(face = "bold"))
  # Glyph sits on top of the dot, so an overlap pair is still readable as a
  # correlation while being visibly disqualified.
  if (any(d$overlap))
    p <- p + geom_text(data = d[d$overlap, ], label = OVERLAP_GLYPH,
                       size = 2.4, colour = "grey10", fontface = "bold")
  p
}
for (nm in names(M)) {
  p <- dot_plot(dot_data(M[[nm]], nm),
                paste0(titles[[nm]], "  [", ADJ_MODE, "]"), ring_sig = TRUE)
  ggsave(file.path(FIG_DIR, paste0("08_dotplot_", nm, sfx, ".pdf")),
         p, width = fig_w + 0.5, height = fig_h, limitsize = FALSE)
  msg("wrote 08_dotplot_", nm, sfx, ".pdf")
}

# ---- side-by-side panels ----------------------------------------------------
panel_levels <- intersect(names(titles), names(M))
facet_it <- function(d) {
  d$panel <- factor(d$panel, levels = panel_levels, labels = titles[panel_levels])
  d
}

long_all <- facet_it(do.call(rbind, lapply(names(M), function(nm) to_long(M[[nm]], nm))))
long_all <- long_all[is.finite(long_all$value), ]
p <- ggplot(long_all, aes(row, col)) +
  geom_tile(aes(fill = value), colour = "white", linewidth = 0.1) +
  { if (any(long_all$overlap))
      geom_text(data = long_all[long_all$overlap, ], label = OVERLAP_GLYPH,
                size = 1.8, colour = "grey15", fontface = "bold") else NULL } +
  scale_fill_gradientn(colours = pal, limits = c(-lim, lim), name = "r",
                       breaks = sort(c(-brk, 0, brk)),
                       oob = scales::squish, na.value = "grey92") +
  facet_wrap(~panel, nrow = 1) + coord_fixed() +
  labs(title = "Gene-set cross-correlation across 12 patients",
       subtitle = paste0("shared clustering from '", base_for_order, "'; ", ovl_note)) +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_blank(), panel.grid = element_blank(),
        strip.text = element_text(face = "bold"))
ggsave(file.path(FIG_DIR, paste0("08_heatmap_panel", sfx, ".pdf")),
       p, width = (fig_w - 1) * length(M) + 2, height = fig_h, limitsize = FALSE)

dot_all <- facet_it(do.call(rbind, lapply(names(M), function(nm) dot_data(M[[nm]], nm))))
pdot <- ggplot(dot_all, aes(row, col)) +
  geom_point(aes(size = size_val, fill = value), shape = 21,
             colour = "grey30", stroke = 0.3) +
  { if (any(dot_all$overlap))
      geom_text(data = dot_all[dot_all$overlap, ], label = OVERLAP_GLYPH,
                size = 1.8, colour = "grey10", fontface = "bold") else NULL } +
  scale_fill_gradientn(colours = pal, limits = c(-lim, lim), name = "r",
                       breaks = sort(c(-brk, 0, brk)),
                       oob = scales::squish) +
  scale_size_area(name = size_lab, max_size = 5,
                  limits = if (SIZE_BY == "cor") c(0, lim) else NULL,
                  breaks = if (SIZE_BY == "cor") brk else waiver(),
                  oob = scales::squish) +
  facet_wrap(~panel, nrow = 1) + coord_fixed() +
  labs(title = "Gene-set cross-correlation across 12 patients",
       subtitle = paste0("area = magnitude, fill = direction; ", ovl_note)) +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title = element_blank(),
        panel.grid.major = element_line(colour = "grey94", linewidth = 0.3),
        strip.text = element_text(face = "bold"))
ggsave(file.path(FIG_DIR, paste0("08_dotplot_panel", sfx, ".pdf")),
       pdot, width = (fig_w - 0.8) * length(M) + 2, height = fig_h, limitsize = FALSE)

# ---- focus strips -----------------------------------------------------------
# Rows = the focus sets; columns = every other set, ordered by the correlation
# of ONE focus set (descending). One figure per ordering set, so the same data
# is shown ranked by each focus set in turn - the ordering is the point, and
# ranking by one set while showing both makes the comparison direct.
focus_avail <- intersect(FOCUS_SETS, rownames(M[[1]]))
if (length(focus_avail) < 1) {
  msg("no focus sets present in the drawn matrix - skipping focus strips")
} else {
  msg("focus strips for: ", paste(focus_avail, collapse = ", "))
  for (order_by in focus_avail) {
    for (nm in names(M)) {
      m <- M[[nm]]
      cols <- setdiff(rownames(m), focus_avail)
      if (!length(cols)) next
      v <- m[order_by, cols]
      cols <- cols[order(v, decreasing = TRUE, na.last = NA)]
      if (!length(cols)) next

      pm <- if (!is.null(PB[[nm]])) PB[[nm]] else PBH
      d <- expand.grid(focus = focus_avail, col = cols, stringsAsFactors = FALSE)
      idx <- cbind(d$focus, d$col)
      d$value   <- m[idx]
      d$p       <- pm[idx]
      d$overlap <- overlap[idx]
      d$star    <- stars(d$p)
      d$sig     <- !is.na(d$p) & d$p < 0.05
      d$size_val <- if (SIZE_BY == "cor") abs(d$value) else
        pmin(-log10(pmax(d$p, 1e-12)), 12)
      d <- d[is.finite(d$value) & is.finite(d$size_val), ]
      if (!nrow(d)) next
      d$col   <- factor(d$col, levels = cols)
      d$focus <- factor(d$focus, levels = rev(focus_avail))

      # Limits from this strip's own values. Overlap pairs are excluded from
      # the calculation when LIM_MODE=informative, exactly as in the matrix
      # panels, so one arithmetic pair cannot flatten the rest.
      fv <- if (LIM_MODE == "informative") d$value[!d$overlap] else d$value
      fv <- fv[is.finite(fv)]
      flim <- if (FOCUS_LIM == "own" && length(fv))
        min(1, max(0.05, ceiling(max(abs(fv)) * 50) / 50)) else lim
      fbrk <- pretty(c(0, flim), n = 4)
      fbrk <- fbrk[fbrk > 0 & fbrk <= flim]
      n_clip <- sum(abs(d$value) > flim, na.rm = TRUE)

      pf <- ggplot(d, aes(col, focus)) +
        geom_point(aes(size = size_val, fill = value, colour = sig),
                   shape = 21, stroke = 0.6) +
        scale_fill_gradientn(colours = pal, limits = c(-flim, flim), name = "r",
                             breaks = sort(c(-fbrk, 0, fbrk)), oob = scales::squish) +
        scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "grey65"),
                            guide = guide_legend(title = "p < 0.05")) +
        scale_size_area(name = size_lab, max_size = 8,
                        limits = if (SIZE_BY == "cor") c(0, flim) else NULL,
                        breaks = if (SIZE_BY == "cor") fbrk else waiver(),
                        oob = scales::squish) +
        labs(title = paste0(titles[[nm]], "  [", ADJ_MODE, "]"),
             subtitle = paste0("ordered by ", order_by,
                               " (most positive to most negative); scale +/-",
                               flim, if (FOCUS_LIM == "own") " (this panel)" else " (shared)",
                               if (n_clip > 0) paste0("; ", n_clip, " clipped") else "",
                               "; ", ovl_note)) +
        theme_minimal(base_size = 9) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1),
              axis.title = element_blank(),
              panel.grid.major.y = element_blank(),
              panel.grid.major.x = element_line(colour = "grey94", linewidth = 0.3),
              plot.title = element_text(face = "bold"))
      if (any(nzchar(d$star)))
        pf <- pf + geom_text(data = d[nzchar(d$star), ], aes(label = star),
                             size = 2.3, vjust = -1.4)
      if (any(d$overlap))
        pf <- pf + geom_text(data = d[d$overlap, ], label = OVERLAP_GLYPH,
                             size = 2.4, colour = "grey10", fontface = "bold")

      f <- file.path(FIG_DIR, paste0("08_focus_", tolower(gsub("[^A-Za-z0-9]+", "", order_by)),
                                     "_", nm, sfx, ".pdf"))
      ggsave(f, pf, width = max(8, 2.5 + 0.42 * length(cols)),
             height = 1.6 + 0.9 * length(focus_avail), limitsize = FALSE)
      msg("wrote ", basename(f))
    }
  }
}

msg("done. figures in ", FIG_DIR)
